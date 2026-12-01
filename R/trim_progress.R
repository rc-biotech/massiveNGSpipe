#' Per-run progress of the trim stage, for the checklist
#'
#' The trim stage sets a run's sample marker only when the run is finished. Detection, the insert finder and the
#' genome-match gate of up to 8 runs at once can take hours (Valen 2026-12-01, PRJNA634994-rattus_norvegicus: 24 rat
#' runs, insert finder on 23). Without a per-run signal the checklist showed "active ... no per-sample progress" for that
#' whole time. It showed the same text when the run's processes had died, because "active" only means "first study not
#' done for this stage" (pipeline_checklist()).
#'
#' Each run being trimmed has one small file \code{<trim dir>/.trim_progress/<run>.txt}, holding the phase, pid, host
#' and epoch time. It is rewritten at every phase change by the process doing the work: the fork job in the parallel
#' trim, or the subprocess in the serial path. The checklist reads these files and checks whether each pid is alive
#' (same host only). That separates "7 runs in the insert finder" from "NO LIVE PROCESS: 7 runs left by dead
#' processes". The files are removed when the experiment's trim flag is set. A finished run is recognised by its sample
#' marker. Writing never fails the trim.
#' @name trim_progress
#' @noRd
NULL

trim_progress_dir <- function(trimmed_dir) file.path(path.expand(trimmed_dir), ".trim_progress")

#' Record the phase a run's trim has reached (never fails)
#' @param trimmed_dir the experiment's trim folder
#' @param run run id
#' @param phase short label, e.g. "detect", "insert finder (prefix)"
#' @return invisible path or NULL
#' @noRd
trim_progress_mark <- function(trimmed_dir, run, phase) {
  if (is.null(trimmed_dir) || is.null(run) || !length(run) || is.na(run)) return(invisible(NULL))
  suppressWarnings(try({
    d <- trim_progress_dir(trimmed_dir)
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    f <- file.path(d, paste0(run, ".txt"))
    tmp <- paste0(f, ".tmp", Sys.getpid())
    writeLines(paste(gsub("\t", " ", phase), Sys.getpid(), Sys.info()[["nodename"]],
                     sprintf("%.0f", as.numeric(Sys.time())), sep = "\t"), tmp)
    file.rename(tmp, f)
    return(invisible(f))
  }, silent = TRUE))
  invisible(NULL)
}

#' Remove all progress files of an experiment (its trim flag is set)
#' @noRd
trim_progress_clear <- function(trimmed_dir) {
  suppressWarnings(try(unlink(trim_progress_dir(trimmed_dir), recursive = TRUE), silent = TRUE))
  invisible(NULL)
}

#' Read the progress files of an experiment
#' @param trimmed_dir the experiment's trim folder
#' @param exclude run ids to leave out (runs whose sample marker is already set)
#' @param now time to compute ages against
#' @param host this host's name: pids of other hosts cannot be checked (alive = NA)
#' @return data.table(run, phase, pid, host, age_min, alive)
#' @noRd
trim_progress_read <- function(trimmed_dir, exclude = character(), now = Sys.time(),
                               host = Sys.info()[["nodename"]]) {
  empty <- data.table(run = character(), phase = character(), pid = integer(), host = character(),
                      age_min = numeric(), alive = logical())
  d <- trim_progress_dir(trimmed_dir)
  if (!dir.exists(d)) return(empty)
  files <- list.files(d, pattern = "\\.txt$", full.names = TRUE)
  runs <- sub("\\.txt$", "", basename(files))
  keep <- !(runs %in% exclude)
  files <- files[keep]; runs <- runs[keep]
  if (!length(files)) return(empty)
  rows <- lapply(seq_along(files), function(i) {
    x <- tryCatch(strsplit(readLines(files[i], n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]], error = function(e) character())
    if (length(x) < 4L) return(NULL)
    pid <- suppressWarnings(as.integer(x[2])); t <- suppressWarnings(as.numeric(x[4]))
    same_host <- identical(x[3], host)
    data.table(run = runs[i], phase = x[1], pid = pid, host = x[3],
               age_min = (as.numeric(now) - t) / 60,
               alive = if (same_host && !is.na(pid)) pid_alive(pid) else NA)
  })
  out <- rbindlist(rows)
  if (!nrow(out)) empty else out
}

#' One-line checklist label of an experiment's in-flight trim runs, or NA when none
#' @param progress output of trim_progress_read()
#' @param stale_min age after which a run of another host (liveness unknown) counts as possibly stalled
#' @return character(1) or NA_character_
#' @noRd
trim_progress_label <- function(progress, stale_min = 180) {
  if (is.null(progress) || !nrow(progress)) return(NA_character_)
  live <- progress[alive %in% TRUE]
  dead <- progress[alive %in% FALSE]
  unknown <- progress[is.na(alive)]
  phases <- function(x) {
    tab <- sort(table(x$phase), decreasing = TRUE)
    paste(paste(names(tab), as.integer(tab)), collapse = ", ")
  }
  age <- function(m) if (m < 90) sprintf("%.0f min", m) else sprintf("%.1f h", m / 60)
  parts <- character()
  if (nrow(live)) parts <- c(parts, sprintf("%d in progress: %s, last phase change %s ago", nrow(live), phases(live),
                                            age(min(live$age_min))))
  if (nrow(unknown)) {
    old <- unknown$age_min > stale_min
    parts <- c(parts, sprintf("%d on other host(s) %s: %s, last phase change %s ago%s", nrow(unknown),
                              paste(unique(unknown$host), collapse = "/"), phases(unknown), age(min(unknown$age_min)),
                              if (all(old)) " (stale?)" else ""))
  }
  if (nrow(dead)) {
    parts <- c(parts, sprintf("%s%d run(s) left by dead processes (%s, %s ago)",
                              if (!nrow(live)) "NO LIVE PROCESS: " else "", nrow(dead), phases(dead),
                              age(min(dead$age_min))))
  }
  paste(parts, collapse = "; ")
}

#' Is this stage's worker gone? Read from its heartbeat (R/pipeline_run.R)
#'
#' @param config the mNGSp config object
#' @param stage_name stage-group name
#' @param host this host's name
#' @return character(1) note when the heartbeat's worker pid is dead on this host while the loop never wrote
#'   "exited"; else NA_character_
#' @noRd
stage_worker_gone_note <- function(config, stage_name, host = Sys.info()[["nodename"]]) {
  f <- file.path(pipeline_log_base(config), "stage_heartbeat", paste0(stage_name, ".json"))
  if (!file.exists(f)) return(NA_character_)
  hb <- tryCatch(jsonlite::fromJSON(f), error = function(e) NULL)
  if (is.null(hb) || is.null(hb$pid) || identical(hb$phase, "exited")) return(NA_character_)
  if (!is.null(hb$host) && !identical(hb$host, host)) return(NA_character_)
  if (pid_alive(as.integer(hb$pid))) return(NA_character_)
  sprintf("NO LIVE PROCESS: stage worker pid %d gone (last heartbeat %s, round %s)", as.integer(hb$pid),
          if (is.null(hb$time_utc)) "?" else hb$time_utc, if (is.null(hb$round)) "?" else hb$round)
}
