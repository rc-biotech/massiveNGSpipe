pipeline_presets <- function() c("Ribo-seq", "RNA-seq", "disome", "SSU", "PAS-seq", "empty")

#' Define the library specific steps
#'
#' This is called flags
#' @param preset character, default "Ribo-seq".
#'  Alternatives: c("Ribo-seq", "RNA-seq", "disome", "SSU", "PAS-seq", "empty").
#'  "PAS-seq" (poly(A)-site / 3'-end sequencing, opt-in, R/pas_seq.R): poly(A) trim, end-to-end alignment, no
#'  P-shift; step "pas_sites" writes read 3' ends (poly(A) sites) as the pshifted files, so covRle, bigWig and
#'  count tables are 3'-end tracks.
#' @param mode either of c("online", "local"). Local will disable some steps
#' like the fetch step (as data is already presumed to exist locally etc)
#' @param contam logical, FALSE, do contamint removal, using a seperat made
#' STAR index during genome preparation step.
#' @param demultiplex logical, FALSE. Add the first stage "demultiplexed" for pooled lanes
#' (see \code{?demultiplex}, R/pipeline_demultiplex.R).
#' @param disome_pshift logical, default TRUE for preset "disome" (the only preset that allows it), else FALSE. Appends
#' "disome_pshifted" (leading and trailing P sites in separate files, R/disome_pshift.R), "disome_merged_lib" and
#' "disome_pcounts" (study pool per branch, count tables of the leading P sites, R/disome_branches.R). They come last, so
#' no flag or gate of another step changes, also for finished studies.
#' @return a character vector with names being the grouping in functions
libtype_flags <- function(preset, mode = "online", contam = FALSE, demultiplex = FALSE,
                          disome_pshift = identical(preset, "disome")) {
  valid_presets <- pipeline_presets()

  download_flags <- if (mode == "online") {
    c(fetch = "start", fetch = "fetch")
  } else {
    c()
  }
  if (demultiplex) download_flags <- c(download_flags, demultiplex = "demultiplexed")
  trim_flags <- c(trim_collapse = "trim", trim_collapse = "collapsed")
  align_flags <- c(align_clean = "aligned", align_clean = "cleanbam")
  if (contam) align_flags <- c(align_clean = "contam", align_flags)
  exp_flags <- c(exp_ofst = "exp", exp_ofst = "ofst")
  merge_flags <- c(merge_study = "merged_lib")

  lib_type_flags <- if (preset == "Ribo-seq") {
    c(pshift_and_validate = "pshifted", pshift_and_validate = "valid_pshift")
  } else if (preset %in% c("RNA-seq")) {
    trim_flags <- c()
    c(cigar_collapse = "cigar_collapse")
  } else if (preset == "PAS-seq") {
    c(pas_sites = "pas_sites")
  } else if (preset %in% c("SSU", "disome", "empty")) {
    c()
  } else stop("Currently valid preset pipelines are of types: ",
             paste(valid_presets, collapse = ", "))

  format_processing <- c(convert = "covrle", convert = "bigwig")
  count_tables <- c(counts = "pcounts")

  full_pipe <- c(download_flags, trim_flags, align_flags, exp_flags,
                 lib_type_flags, merge_flags, format_processing, count_tables)
  if (isTRUE(disome_pshift)) {
    if (preset != "disome") stop("disome_pshift = TRUE is only valid for preset 'disome'")
    full_pipe <- c(full_pipe, disome_pshift = "disome_pshifted",
                   disome_branches = "disome_merged_lib", disome_branches = "disome_pcounts")
  }
  names(full_pipe) <- paste0("pipe_", names(full_pipe))
  return(full_pipe)
}

#' Which of `steps` are done for a single experiment
#' @param config the mNGSp config object
#' @param steps character vector of step ids to check
#' @param exp character, one or more experiment ids -- a step counts as
#' done only if it's done for every element of `exp`
#' @return logical vector, one entry per element of `steps`
#' @noRd
all_substeps_done <- function(config, steps, exp) {
  steps_done <- c()
  for (step in steps) {
    step_done <- TRUE
    for (e in exp) {
      if (!step_is_done(config, step, e)) {
        step_done <- FALSE
        break
      }
    }
    steps_done <- c(steps_done, step_done)
  }
  return(steps_done)
}

#' Which of `steps` are done, for each of several experiments
#' @inheritParams all_substeps_done
#' @param exps character vector of experiment ids, checked independently
#' @return logical vector, `all_substeps_done()`'s result concatenated
#' across every element of `exps`
#' @noRd
all_substeps_done_all <- function(config, steps, exps) {
  if (length(exps) == 0) stop("exps must have length > 0")
  steps_done <- c()
  for (exp in exps) {
    steps_done <- c(steps_done, all_substeps_done(config, steps, exp))
  }
  return(steps_done)
}


#' Get all pipeline flags and set dirs
#'
#' @param project_dir pipeline directory
#' @inheritParams pipeline_config
#' @param flag_names named character vector of names of flag steps to include.
#' Names are the grouping inside functions and values are individual steps.
#' @param create_dirs logical, default TRUE. For test purpose you can turn of
#' dir creation if needed.
#' @return a named character vector of directories in 'project_dir'
#'  named as 'flag_sub' with names 'flag_sub'
#' @export
pipeline_flags <- function(project_dir, mode = c("online", "local")[1],
                           preset,
                           contam = FALSE,
                           create_dirs = TRUE,
                           demultiplex = FALSE,
                           flag_names = libtype_flags(preset, mode, contam, demultiplex, disome_pshift),
                           disome_pshift = identical(preset, "disome")
                           ) {
  if (preset == "empty") return(character())
  stopifnot(is(flag_names, "character"))

  flags <- file.path(flag_dir(project_dir), flag_names)
  stopifnot(length(flags) > 0)
  names(flags) <- flag_names
  attr(flags, "grouping") <- names(flag_names)
  if (create_dirs)
    lapply(flags, function(f) dir.create(f, showWarnings = FALSE, recursive = TRUE))
  return(flags)
}

#' The flags/ directory for a project
#' @inheritParams pipeline_flags
#' @return character, `file.path(project_dir, "flags")`
#' @noRd
flag_dir <- function(project_dir) {
  return(file.path(project_dir, "flags"))
}

#' Is a step done for an experiment?
#'
#' Vectorized over `experiment`.
#' @param config the mNGSp config object
#' @param step character, a valid step id (name in `config$flag`)
#' @param experiment character, one or more experiment ids
#' @return logical, same length as `experiment`
#' @noRd
step_is_done <- function(config, step, experiment) {
  step_dir <- config[["flag"]][step]
  flag_rds <- file.path(step_dir, paste0(experiment, ".rds"))
  return(file.exists(flag_rds))
}

#' Check if step is done, pipeline input
#'
#' @inheritParams set_flag_all
#' @return logical vector, TRUE if it is done.
#' @export
step_is_done_pipelines <- function(config, step, pipelines) {
  names(pipelines) <- NULL
  exp <- get_experiment_names(pipelines)
  return(exp[step_is_done(config, step, exp)])
}

#' Is `step` the next not-yet-done step for an experiment?
#'
#' TRUE only if every step before `step` (by position in
#' `names(config$flag)`) is already done AND `step` itself isn't -- the
#' real gating predicate almost every `pipeline_*()` function checks
#' before doing any work for an experiment.
#' @inheritParams step_is_done
#' @return logical, length 1
#' @noRd
step_is_next_not_done <- function(config, step, experiment
                                  ) {
  if (step == "fetch") stop("fetch should use step_is_done directly!")
  all_steps <- names(config[["flag"]])
  all_flags <- file.exists(file.path(config[["flag"]], paste0(experiment, ".rds")))
  index <- which(all_steps %in% step)
  if (length(index) == 0) stop("'", step,"'", " is not a valid flag step!")
  # The optional "contam" step (pipeline_config(contam = TRUE)) counts as satisfied for studies aligned
  # before it was enabled: their trimmed inputs may be deleted, and their downstream steps are complete.
  contam_i <- which(all_steps == "contam"); aligned_i <- which(all_steps == "aligned")
  if (length(contam_i) && length(aligned_i) && !all_flags[contam_i] && all_flags[aligned_i])
    all_flags[contam_i] <- TRUE
  all_previous_done <- if (index == 1) {
    TRUE
  } else all(all_flags[seq(index-1)])
  this_one_not_done <- !all_flags[index]
  return(all_previous_done & this_one_not_done)
}

#' Mark a step done for an experiment
#' @inheritParams step_is_done
#' @param value what to record, default TRUE
#' @return invisible(NULL)
#' @noRd
set_flag <- function(config, step, experiment, value = TRUE) {
  step_dir <- config[["flag"]][step]
  if (!dir.exists(step_dir)) stop(step, " is not a valid flag dir!")
  flag_rds <- file.path(step_dir, paste0(experiment, ".rds"))
  saveRDS(value, flag_rds)
  return(invisible(NULL))
}

#' Set flags for all pipelines specified
#'
#' Set all flags as done for all experiments in pipeline up to and included
#' the last step in steps. This will set for all organisms in per pipelines
#' object. Use set_flag_all_exp if you want organism seperation.
#' @inheritParams run_pipeline
#' @param steps, which flags to set to TRUE for given pipeline objects
#' @return invisible(NULL)
#' @export
set_flag_all <- function(config, steps = names(config$flag), pipelines) {
  exps <- pipelines_names(pipelines)
  set_flag_all_exp(config, steps = steps, exps)
  progress_report(pipelines, config, show_stats = FALSE)
  message("Flag set: Done")
  return(invisible(NULL))
}

#' Set flags for all pipeline exp specified
#'
#' Set all flags as done for all experiments in pipeline up to and included
#' the last step in steps. Remember this is exp subset of pipelines!
#' @inheritParams run_pipeline
#' @param exps name of experiments (i.e. subsets names of pipelines,
#'  split by organisms.)
#' @param steps, which flags to set to TRUE for given exp objects
#'  (i.e. a subset of pipelines)
#' @return invisible(NULL)
#' @export
set_flag_all_exp <- function(config, steps = names(config$flag), exps) {
  if (length(steps) == 1) {
    if (steps == "all") {
      steps <- names(config$flag)
    }
  }
  if (!all(steps %in% names(config$flag))) stop("Some steps given are not valid steps!")

  for (e in exps) {
    for (step in steps) set_flag(config, step, e, value = TRUE)
  }
  message("Updated flags for pipeline subset: ")
  message(paste(exps, collapse = ", "))
  return(invisible(NULL))
}

#' Delete a step's flag for an experiment
#' @inheritParams step_is_done
#' @param warning logical, default FALSE. If FALSE, suppress the warning
#' `file.remove()` raises when the flag doesn't exist to begin with.
#' @return invisible(NULL) (or the `file.remove()` result when
#' `warning = TRUE`)
#' @noRd
remove_flag <- function(config, step, experiment, warning = FALSE) {
  step_dir <- config[["flag"]][step]
  flag_rds <- file.path(step_dir, paste0(experiment, ".rds"))
  if (warning) {
    file.remove(flag_rds)
  } else suppressWarnings(file.remove(flag_rds))
}

#' Remove flags for all pipelines specified
#'
#' Set all flags specified as not done for all experiments in
#' for all pipeline objects specified.
#' @inheritParams run_pipeline
#' @param steps, which flags to set to FALSE (not done)
#'  for given pipeline objects
#' @return invisible(NULL)
#' @export
remove_flag_all <- function(config, steps = names(config$flag), pipelines) {
  exps <- pipelines_names(pipelines)
  remove_flag_all_exp(config, steps, exps)
  progress_report(pipelines, config, show_stats = FALSE)
  message("Flag remove: Done")
  return(invisible(NULL))
}

#' Remove flags for all pipelines specified
#'
#' Set all flags specified as not done for all experiments in
#' for all pipeline objects specified. Remember this is exp subset of pipelines!
#' @inheritParams set_flag_all_exp
#' @param steps, which flags to set to FALSE (not done)
#'  for given exp objects (i.e. a subset of pipelines)
#' @param samples logical, default FALSE. TRUE also deletes the per-sample markers of these steps
#'  (\code{<project>/sample_flags/<step>[_unique]/<exp>}). Use TRUE for a full re-run: per-sample markers make the
#'  stage skip those Runs, so with deleted intermediates (e.g. trimmed FASTQ) the next stage finds no input
#'  (2026-10-14: B. subtilis 168 re-run, trim skipped all Runs, collapse failed).
#' @return invisible(NULL)
#' @export
remove_flag_all_exp <- function(config, steps = names(config$flag), exps, samples = FALSE) {
  stopifnot(is_config(config))
  stopifnot(is.character(steps) & is.character(exps))
  if (length(steps) == 1 && steps == "all") {
    steps <- names(config$flag)
  }
  steps_given_are_not_valid <- !all(steps %in% names(config$flag))
  if (steps_given_are_not_valid) stop("Some steps given are not valid steps!")

  for (e in exps) {
    for (step in steps) remove_flag(config, step, e)
  }
  if (samples) remove_sample_flags(config, steps, exps)
  message("- Removed flags for pipeline subset:")
  message(paste(exps, collapse = ", "))
  return(invisible(NULL))
}

#' Remove flags for all pipelines specified
#'
#' Set all flags specified as not done for all experiments in
#' for all pipeline objects specified. Remember this is exp subset of pipelines!
#' @inheritParams set_flag_all_exp
#' @param from_step, which flag to set to FALSE (not done)
#'  for given exp objects (i.e. a subset of pipelines), and all steps higher
#'  than this one.
#' @param samples logical, default FALSE; TRUE also deletes their per-sample markers (see \code{remove_flag_all_exp})
#' @return invisible(NULL)
#' @export
remove_flag_all_exp_from <- function(config, from_step, exps, samples = FALSE) {
  stopifnot(is_config(config))
  stopifnot(is.character(from_step), length(from_step) == 1)
  stopifnot(is.character(exps))

  all_steps <- names(config$flag)

  if (!from_step %in% all_steps) {
    stop("from_step is not a valid pipeline step!")
  }

  from_idx <- match(from_step, all_steps)
  steps <- all_steps[from_idx:length(all_steps)]

  for (e in exps) {
    for (step in steps) {
      remove_flag(config, step, e)
    }
  }
  if (samples) remove_sample_flags(config, steps, exps)

  message("- Removed flags for pipeline subset from step: ", from_step)
  message("- Steps reset: ", paste(steps, collapse = ", "))
  message("- Experiments: ", paste(exps, collapse = ", "))

  invisible(NULL)
}

#' Add additional step to pipeline
#'
#' @param config list, a NGS pipeline object
#' @param short_name character, the flag id, a short identifier (differential expression could be: difexp etc)
#' @param FUN a function, the to be added
#' @param group_name character, name of the function FUN.
#' @param tail_or_head character, c("tail", "head")[1]. Default is to append last, can also front append.
#' @return list, the updated config object
#' @export
add_step_to_pipeline <- function(config, short_name, FUN, group_name = name_of_function(FUN), tail_or_head = "tail") {
  stopifnot(is.list(config) & !is.null(config$project))
  stopifnot(is.character(short_name))
  stopifnot(is.function(FUN))
  stopifnot(is.character(group_name))
  stopifnot(tail_or_head %in% c("tail", "head"))

  flags <- config$flag
  grouping <- attr(flags, "grouping") # Grouping attribute

  if (short_name %in% names(flags)) stop("Step short_name already exists in pipeline config!")
  if (group_name %in% grouping) stop("Function name already exist in config!")

  if (tail_or_head == "tail") {
    flags <- c(flags, file.path(dirname(flags[1]), short_name))
    names(flags)[length(flags)] <- short_name
    grouping <- c(grouping, group_name) # <---- name of new function
  } else {
    flags <- c(file.path(dirname(flags[1]), short_name), flags)
    names(flags)[1] <- short_name
    grouping <- c(group_name, grouping) # <---- name of new function
  }

  dir.create(flags[short_name], showWarnings = FALSE, recursive = TRUE)

  attr(flags, "grouping") <- grouping
  flag_steps <- flag_grouping(flags)

  pipeline_steps <- lapply(names(flag_steps), function(x) get(x, mode = "function"))
  config$flag <- flags
  config$flag_steps <- flag_steps
  config$pipeline_steps <- pipeline_steps
  return(config)
}

# Clear dependent study flags and only the rewritten runs' sample markers.
invalidate_pshift_dependents <- function(config, experiment, runs) {
  steps <- names(config$flag)
  pshift <- match("pshifted", steps)
  if (is.na(pshift) || pshift == length(steps)) return(invisible(NULL))
  downstream <- steps[seq_along(steps) > pshift]
  remove_sample_flags(config, downstream, experiment, runs = runs)
  for (step in downstream) remove_flag(config, step, experiment)
  invisible(NULL)
}

#' Delete per-sample markers of steps (and their _unique variants) for experiments
#' @param config pipeline config
#' @param steps step ids
#' @param exps experiment names
#' @param runs character or NULL (default). NULL deletes the whole marker folders (every sample); a vector of run IDs
#' deletes only those samples' markers (\code{<run>.rds}), so a reshift of a few libraries reprocesses only those
#' @return character, the deleted marker directories (invisibly)
#' @noRd
remove_sample_flags <- function(config, steps, exps, runs = NULL) {
  dirs <- unlist(lapply(c(steps, paste0(steps, "_unique")), function(s) vapply(exps, function(e) sample_flag_dir(config, s, e), "")))
  dirs <- dirs[dir.exists(dirs)]
  if (!is.null(runs)) {
    files <- as.character(unlist(lapply(dirs, function(d) file.path(d, paste0(runs, ".rds")))))
    if (length(files)) unlink(files[file.exists(files)])   # no marker folders (e.g. Valen imports): nothing to remove
    if (length(files)) message("- Removed per-sample markers of ", length(runs), " runs in ", length(dirs), " step/experiment folders")
    return(invisible(dirs))
  }
  unlink(dirs, recursive = TRUE)
  if (length(dirs)) message("- Removed per-sample markers: ", length(dirs), " step/experiment folders")
  invisible(dirs)
}
