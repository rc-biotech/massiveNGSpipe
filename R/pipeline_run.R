#' Run massive_NGS_pipe
#'
#' Leaves a final status note in \code{checklist.txt}'s title line no
#' matter how the run ends: \code{"(done after N.N hours)"},
#' \code{"(stopped gracefully after N.N hours)"} (a deliberate
#' \code{request_stop()}, R/pipeline_abort.R), or \code{"(aborted after
#' N.N hours)"} for anything else -- an uncaught R error propagating out
#' of \code{bplapply()} (e.g. a worker error re-raised in the master
#' under \code{stop.on.error = TRUE}), or an interrupt (Ctrl+C/Esc)
#' delivered to this R session. This is an \code{on.exit()} handler, so
#' it genuinely cannot catch everything: a hard kill of the whole R
#' process (\code{kill -9}, an OOM-killer, a container/machine crash)
#' gives no R code any chance to run at all -- in that case
#' checklist.txt just goes stale (its own timestamp stops advancing),
#' which is itself the signal, just not a labeled one.
#' @param pipelines list, output of pipeline_init_all
#' @param config list, output from pipeline_config(), the global config for your
#' NGS pipeline
#' @param wait numeric, default 10 (in seconds; was 100 until 2026-11-17, which added up to 100 s per stage transition). How long should each
#' partial pipeline wait if it done before it check for new results
#' ready to continue with.
#' @return invisible(NULL)
#' @export
run_pipeline <- function(pipelines, config, wait = 10) {

  pipelines <- drop_studies_failed_in_sessions(pipelines, config)
  if (!length(pipelines)) { message("run_pipeline: no studies left after skip_failed_sessions"); return(invisible(TRUE)) }
  config <- run_pipeline_set_up_session(pipelines, config)

  completed <- FALSE
  abort_reason <- ""
  on.exit({
    if (!completed) {
      # Unwinds that bypass the error/interrupt handlers below (2026-10-17 and 2026-10-20 sessions ended with
      # "Execution halted", an empty reason and no crash record, right after a stage worker exited): record what
      # R itself last saw, so the next occurrence leaves evidence.
      if (!nzchar(abort_reason)) {
        last_err <- trimws(tryCatch(geterrmessage(), error = function(e) ""))
        abort_reason <- paste0(": unhandled unwind", if (nzchar(last_err)) paste0(" (last R error: ", substr(last_err, 1, 300), ")"))
        try(pipeline_crash_record(config, "run_pipeline_unwind",
                                  simpleCondition(paste0("run_pipeline unwound without a handled condition; last R error: ",
                                                         last_err, "; pid ", Sys.getpid())),
                                  sys.calls()), silent = TRUE)
      }
      try(pipeline_checklist(pipelines, config, print = FALSE,
                             run_status = paste0("aborted after ", format_elapsed_hours(config$init_time),
                                                 abort_reason)),
         silent = TRUE)
    }
  }, add = TRUE)

  # Run pipeline. Any condition that ends the session (error, interrupt) is recorded with its message and call
  # stack in session_logs/<session>/crash_run_pipeline.rds and as a "crash" event before it propagates: two runs
  # ended with a bare "Execution halted" and no message on 2026-10-17.
  withCallingHandlers(
    BiocParallel::bplapply(seq_along(config$pipeline_steps),
                           function(i, config, pipelines, wait)
        parallel_wrap(config$pipeline_steps[[i]], pipelines, config,
                      config$flag_steps[[i]], wait,
                      stage_name = names(config$flag_steps)[i]),
      pipelines = pipelines, wait = wait, config = config,
      BPPARAM = config$BPPARAM_MAIN),
    error = function(e) {
      abort_reason <<- paste0(": ", error_one_line(e))
      pipeline_crash_record(config, "run_pipeline", e, sys.calls())
    },
    interrupt = function(e) {
      abort_reason <<- ": interrupted (signal or Ctrl+C)"
      pipeline_crash_record(config, "run_pipeline", simpleCondition("interrupt (SIGINT/Ctrl+C) received"))
    })

  completed <- TRUE
  all_done <- all(pipeline_checklist(pipelines, config, print = FALSE)$state == "done")
  final_label <- if (all_done) "done" else if (stop_requested(config)) "stopped gracefully" else "finished early"
  try(pipeline_checklist(pipelines, config, print = FALSE,
                         run_status = paste0(final_label, " after ", format_elapsed_hours(config$init_time))),
     silent = TRUE)

  return(run_pipeline_end_session(pipelines, config))
}

#' One stage-group's idle-poll loop
#'
#' Repeatedly calls `function_call(pipelines, config)` until every step in
#' `steps` is done for every experiment, or a graceful stop is requested
#' (`stop_requested()`), sleeping `wait` seconds and re-rendering the
#' checklist between rounds.
#' @param function_call function(pipelines, config), a `pipe_*()` wrapper
#' @param pipelines the pipelines list
#' @param config the mNGSp config object
#' @param steps character vector, this stage-group's step ids (one
#' element of `config$flag_steps`)
#' @param wait numeric, seconds to sleep between idle rounds
#' @param stage_name character, this stage-group's name (one name of
#' `config$flag_steps`), used to record its exit via `mark_stage_exited()`
#' @return invisible(NULL)
#' @noRd
parallel_wrap <- function(function_call, pipelines, config, steps, wait = 10,
                          stage_name = NULL) {
  steps_merged <- paste(steps, collapse = ", ", sep = ", ")
  message("Start step pipeline:\n", steps_merged)
  exps <- pipelines_names(pipelines)
  steps_done <- all_substeps_done_all(config, steps, exps)
  n_iter <- 0L
  repeat {
  while(!all(steps_done) && !stop_requested(config) && !all_pending_failed(config, pending_exps(config, steps, exps))) {
    # Per-study errors are caught inside function_call (report_failed_pipe()); anything that escapes is a stage
    # crash. Record it from inside this (forked) worker, whose console output may never reach the parent, then
    # let it propagate as before.
    stage_heartbeat_write(config, stage_name, "round", n_iter + 1L, steps_done, exps)
    withCallingHandlers(function_call(pipelines, config),
      error = function(e) pipeline_crash_record(config, stage_name %||% steps_merged, e, sys.calls()))
    steps_done <- all_substeps_done_all(config, steps, exps)
    n_iter <- n_iter + 1L
    stage_heartbeat_write(config, stage_name, "idle", n_iter, steps_done, exps)
    # Diagnostics for the 2026-11-25 "C stack usage ... too close to the limit" crash (37 h, ~6,600 rounds): one line
    # per 50 rounds with C stack use, R frame depth and memory, so a per-round growth is visible long before the crash.
    if (n_iter %% 50L == 1L) try(cat(format(Sys.time(), "%F %T"), stage_name %||% steps_merged, "round", n_iter,
        "cstack", Cstack_info()[["current"]], "nframe", sys.nframe(), "rss_mb", round(sum(gc()[, 2]), 0), "\n",
        file = file.path(pipeline_log_base(config), "loop_diag.log"), append = TRUE), silent = TRUE)
    reap_zombie_children()   # stage workers live for hours and mix callr with forks: see reap_zombie_children()
    if (!all(steps_done) && !stop_requested(config) && !all_pending_failed(config, pending_exps(config, steps, exps))) {
      Sys.sleep(wait)
      pipeline_checklist(pipelines, config)
    }
  }
  # pipeline_config(wait_for_upstream_stages = TRUE): do not exit while an earlier stage loop of this session can
  # still reset this stage's flags (e.g. rna_strand_invalidate() in the ofst step); see upstream_stages_running().
  if (!isTRUE(config$wait_for_upstream_stages) || !all(steps_done) || stop_requested(config)) break
  upstream <- upstream_stages_running(config, stage_name)
  steps_done <- all_substeps_done_all(config, steps, exps)
  if (!all(steps_done)) {
    message("Upstream stage reset flags of step pipeline (", steps_merged, "), running it again")
    next
  }
  if (!length(upstream)) break  # every earlier stage has exited and the flags are still set: done
  stage_heartbeat_write(config, stage_name, "idle", n_iter, steps_done, exps)
  Sys.sleep(wait)
  }
  if (!all(steps_done) && all_pending_failed(config, pending_exps(config, steps, exps))) {
    pend <- pending_exps(config, steps, exps)
    message("Giving up step pipeline (all remaining studies have error records this session):\n", steps_merged,
            "\nFailed studies: ", paste(pend, collapse = ", "))
    error_event_emit(config, list(event = "stage_gave_up", exp = paste(pend, collapse = ";"), step = stage_name %||% steps_merged,
                                  message = "all remaining studies of this stage have error records", hint = ""))
  }
  # Always mark this stage-group's loop as exited, whether it finished
  # naturally or honored a stop request -- see mark_stage_exited()'s own
  # doc for why "only mark on stop" would leave abort_session_when_next_study_done_per_step()
  # waiting forever on stages that simply finished before any stop was requested.
  mark_stage_exited(config, stage_name, stopped = !all(steps_done))
  stage_heartbeat_write(config, stage_name, "exited", n_iter, steps_done, exps)
  if (!all(steps_done)) {
    message("Stopped (graceful shutdown requested) for step pipeline:\n", steps_merged)
  } else {
    message("Done for step pipeline:\n", steps_merged)
  }
}

#' Earlier stage loops of this session that have not exited yet
#'
#' Stage order is the order of \code{config$flag_steps} (pipeline order). A stage loop has exited when its
#' \code{mark_stage_exited()} marker exists in the session directory. Used by \code{parallel_wrap()} with
#' \code{pipeline_config(wait_for_upstream_stages = TRUE)}.
#' @param config the mNGSp config object
#' @param stage_name character, this stage-group's name (NULL or unknown: none)
#' @return character, names of the earlier stage-groups still running
#' @noRd
upstream_stages_running <- function(config, stage_name) {
  stages <- names(config$flag_steps)
  i <- if (is.null(stage_name)) NA_integer_ else match(stage_name, stages)
  if (is.na(i) || i <= 1) return(character())
  up <- stages[seq_len(i - 1)]
  up[!file.exists(file.path(pipeline_log_base(config), "stage_stopped", paste0(up, ".rds")))]
}

#' Write this stage loop's heartbeat file
#'
#' One small JSON file per stage-group, \code{<session_dir>/stage_heartbeat/<stage>.json}, rewritten
#' atomically at the start of every round (phase "round"), after it (phase "idle") and when the loop
#' exits (phase "exited"). It holds the stage name, the pid of this (forked) stage worker, the round,
#' the first pending study, done/total studies and the epoch time. External watchers
#' (agent_sync progress_watch.py) map stage -> pid -> process-subtree CPU with it, so a stage that hangs
#' inside a round (0 CPU, waiting on a dead child's pipe) is told apart from a long busy round.
#' Never fails the pipeline; off with \code{options(massiveNGSpipe.stage_heartbeat = FALSE)}.
#' @param config the mNGSp config object
#' @param stage_name character, stage-group name (NULL: nothing is written)
#' @param phase one of "round", "idle", "exited"
#' @param round integer, round number
#' @param steps_done logical, one per (study, step) as returned by all_substeps_done_all()
#' @param exps character, study names
#' @return invisible path of the file, or NULL
#' @noRd
stage_heartbeat_write <- function(config, stage_name, phase, round, steps_done, exps) {
  if (is.null(stage_name) || !isTRUE(getOption("massiveNGSpipe.stage_heartbeat", TRUE))) return(invisible(NULL))
  suppressWarnings(try({
    d <- file.path(pipeline_log_base(config), "stage_heartbeat")
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    # steps_done comes from all_substeps_done_all(): one value per (study, step), studies in blocks
    k <- if (length(exps) && length(steps_done) %% length(exps) == 0) length(steps_done) %/% length(exps) else 0L
    exp_done <- if (k > 0) colSums(matrix(as.logical(steps_done), nrow = k)) == k else logical()
    pending <- exps[!exp_done]
    study <- if (k > 0 && length(pending)) pending[1] else ""
    txt <- sprintf(paste0('{"stage": "%s", "pid": %d, "phase": "%s", "round": %d, "study": "%s", ',
                          '"done": %d, "total": %d, "time": %.3f, "time_utc": "%s", "host": "%s"}'),
                   stage_name, Sys.getpid(), phase, as.integer(round), gsub('["\\\\]', "", study),
                   sum(exp_done), length(exp_done), as.numeric(Sys.time()),
                   format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), Sys.info()[["nodename"]])
    f <- file.path(d, paste0(stage_name, ".json"))
    tmp <- paste0(f, ".tmp", Sys.getpid())
    writeLines(txt, tmp)
    file.rename(tmp, f)
    return(invisible(f))
  }, silent = TRUE))
  invisible(NULL)
}

#' Validate inputs and initialize a run_pipeline() session
#'
#' Sets `config$BPPARAM_MAIN`/`init_time`/`error_dir`/`session_dir`,
#' creates the session directory, and writes its initial info file.
#' @inheritParams run_pipeline
#' @return `config`, with the session fields above set
#' @noRd
run_pipeline_set_up_session <- function(pipelines, config) {
  stopifnot(length(pipelines) > 0 & is(pipelines, "list"))
  stopifnot(!anyNA(names(pipelines)) & all(lengths(pipelines) == 3))
  message("---- Starting pipline:")
  config$BPPARAM_MAIN <- bpparam_from_config(config, "main")
  message("Number of workers: ", config$threads$default)
  message("Number of studies to run: ", length(pipelines))
  message("Steps to run: ", paste(names(config$flag), collapse = ", "))
  init_time <- Sys.time()
  init_time_char <- as.character.Date(init_time)
  config$init_time <- init_time
  config$error_dir <- file.path(config$project, "error_logs", init_time_char)
  config$session_dir <- file.path(config$project, "session_logs", init_time_char)
  dir.create(config$session_dir, recursive = TRUE, showWarnings = FALSE)
  session_info_save(config, pipelines)
  return(config)
}

#' Finalize a run_pipeline() session
#'
#' Determines success from whether `config$error_dir` has any recorded
#' errors, prints a progress report on success, updates the session's
#' info file status to "Completed"/"Failed", and optionally sends a
#' Discord notification.
#' @inheritParams run_pipeline
#' @return logical, TRUE if the session completed with no recorded errors
#' @noRd
run_pipeline_end_session <- function(pipelines, config) {
  # Done
  no_errors <- ifelse(!is.null(config$error_dir) && dir.exists(config$error_dir),
                      length(list.files(config$error_dir, "\\.rds$")) == 0,
                      TRUE)
  if (no_errors) {
    title_message <- "Pipeline is done, without any errors"
    progress_report(pipelines, config, show_stats = TRUE)
    info <- session_info_read(config)
    info$status <- "Completed"
    info$end_time <- Sys.time()
    saveRDS(info, file.path(config$session_dir, "session_info.rds"))

  } else {
    title_message <- paste("Pipeline is done, but had errors, skipping report.",
    "See the directory: ", config$error_dir, "for more information!")
    info <- session_info_read(config)
    info$status <- "Failed"
    info$end_time <- Sys.time()
    saveRDS(info, file.path(config$session_dir, "session_info.rds"))
  }
  message(title_message)
  if (!is.null(config$discord_webhook)) {
    exps <- pipelines_names(pipelines[1])
    exps_main <- gsub("-.*", "", exps)
    title_message <- paste0(config$preset, " ", title_message)
    message <- paste(title_message, "\n",
                     exps_main, "is done:\n" ,
                     "- experiments are named: ", paste(exps, collapse = " and "),
                     collapse = "\n")

    discord_connection_default_cached()
    discordr::send_webhook_message(message)
  }

  if (!is.null(config$init_time)) {
    cat("Total run time: "); print(round(Sys.time() - config$init_time, 2))
  }
  return(no_errors)
}

#' Pipeline experiment names
#'
#' Get all pipeline experiment names from pipeline
#' Remember all species per pipeline object is combined, so this
#' function unlists the whole when recursive is TRUE
#' @param pipelines a list, the pipelines object
#' @param recursive logical, default TRUE, If false return as list
#' @return character vector of experiment names, recursive TRUE gives list.
#' @export
pipelines_names <- function(pipelines, recursive = TRUE) {
  unlist(lapply(pipelines,
                function(x) lapply(x$organisms,
                                   function(o) o$conf["exp"])),
         recursive = recursive, use.names = FALSE)
}

#' Experiments of a stage-group with at least one step not done
#'
#' \code{all_substeps_done_all()} returns one value per experiment x step, so indexing \code{exps} with it is wrong for
#' multi-step stages (it produced NA and the give-up check never fired: ZM4 run hung 80 min, 2026-10-14).
#' @param config pipeline config
#' @param steps step ids of the stage-group
#' @param exps experiment names
#' @return character, the pending experiments
#' @noRd
pending_exps <- function(config, steps, exps) {
  exps[!vapply(exps, function(e) all(all_substeps_done(config, steps, e)), logical(1))]
}

#' Do all pending experiments have an error record this session?
#'
#' Failed studies are skipped for the rest of a session (\code{report_failed_pipe()}), so a stage loop waiting only on
#' them can never finish; without this check \code{run_pipeline()} idled forever after a single subprocess failure
#' (2026-10-14: fetch with a "~" log path, collapse with "cannot create R_TempDir"). Error records are keyed by study
#' accession, experiments by name, so both are checked.
#' @param config the mNGSp config object
#' @param pending character, experiment names not yet done for this stage
#' @return logical
#' @noRd
all_pending_failed <- function(config, pending) {
  if (!length(pending) || is.null(config$error_dir) || !dir.exists(config$error_dir)) return(FALSE)
  failed <- sub("\\.rds$", "", list.files(config$error_dir, "\\.rds$"))
  all(pending %in% failed | sub("-.*", "", pending) %in% failed)
}

#' Leave out studies with error records in previous sessions (pipeline_config(skip_failed_sessions))
#'
#' Read before the new session is set up, so index 1 is the last finished session. A study is left out when any of
#' its experiments (study-organism) has an error record in one of the selected sessions.
#' @param pipelines list, output of pipeline_init_all
#' @param config the mNGSp config object
#' @return pipelines without the failed studies
#' @noRd
drop_studies_failed_in_sessions <- function(pipelines, config) {
  idx <- config$skip_failed_sessions
  config$error_dir <- NULL
  if (is.character(idx) || inherits(idx, "POSIXt")) {           # all sessions started at or after this time
    dirs <- session_error_dirs(config)
    since <- as.POSIXct(idx[1], tz = "")
    started <- as.POSIXct(substr(basename(dirs), 1, 19), tz = "")
    idx <- which(!is.na(started) & started >= since)
  } else idx <- idx[!is.na(idx) & idx > 0]
  if (!length(idx) || !length(pipelines)) return(pipelines)
  failed <- unique(unlist(lapply(idx, function(i) pipeline_errors(config, index = i)$exp)))
  if (!length(failed)) return(pipelines)
  exps <- lapply(pipelines, function(p) unname(vapply(p$organisms, function(o) unname(o$conf["exp"]), character(1))))
  drop <- vapply(exps, function(e) any(e %in% failed), logical(1))
  if (any(drop)) message("skip_failed_sessions (", paste(idx, collapse = ", "), "): skipping ", sum(drop), " studies with errors: ",
                         paste(names(pipelines)[drop], collapse = ", "))
  pipelines[!drop]
}
