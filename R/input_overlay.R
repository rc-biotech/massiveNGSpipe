#' Leave single Runs out of a build without changing the studies
#'
#' \code{input_overlay_build()} writes, for every study with excluded Runs, a filtered experiment CSV, filtered study pools (all
#' and unique mappers) and filtered count tables into its own folder. When \code{options(massiveNGSpipe.input_overlay = <folder>)}
#' or the environment variable \code{MNGSP_INPUT_OVERLAY} names that folder, \code{pipeline_merge_org()},
#' \code{pipeline_collection_org()}, \code{collection_precheck()} and \code{study_pool_freshness()} read these files in place of the
#' files of the study. Off by default. The study folders, study experiments and FINAL list are only read. The library paths in
#' the filtered CSV are those of the study, so a collection made from it does not refer to the overlay.
#'
#' A study whose Runs are all excluded is left out of the master and the collection. The folder has \code{excluded_runs.tsv},
#' \code{overlay_checks.tsv} (summed scores before and after), \code{experiments/} and \code{studies/<experiment>/aligned/}.
#' @param exclude data.table with columns experiment and Run (optional reason), or the path of a tsv/csv with them.
#'   Every Run must be in its study experiment.
#' @param config pipeline config
#' @param dir character, new folder of the overlay; must not exist, and must not be a study or experiment folder
#' @return data.table of the checks, invisibly
#' @export
input_overlay_build <- function(exclude, config, dir) {
  if (is.character(exclude)) exclude <- fread(exclude, colClasses = "character")
  exclude <- unique(as.data.table(exclude)[, intersect(c("experiment", "Run", "reason"), names(exclude)), with = FALSE])
  stopifnot(all(c("experiment", "Run") %in% names(exclude)), nrow(exclude) > 0, !anyDuplicated(exclude, by = c("experiment", "Run")))
  dir <- path.expand(dir); exp_dir <- path.expand(config$config[["exp"]])
  if (dir.exists(dir)) stop("overlay folder exists: ", dir)
  parent <- paste0(normalizePath(dirname(dir), mustWork = FALSE), "/")
  for (live in c(exp_dir, config$config[["bam"]]))
    if (startsWith(parent, paste0(normalizePath(path.expand(live), mustWork = FALSE), "/"))) stop("the overlay must not be inside ", live)
  tmp <- paste0(dir, ".partial"); unlink(tmp, recursive = TRUE)
  dir.create(file.path(tmp, "experiments"), recursive = TRUE)
  mappers <- c("all", "unique")[c(isTRUE(config$all_mappers), isTRUE(config$split_unique_mappers))]
  if (!length(mappers)) stop("config has no mapper branch (all_mappers, split_unique_mappers)")
  total <- function(f) sum(vapply(f, function(x) sum(as.numeric(fst::read_fst(x, columns = "score")$score)), 0))
  checks <- rbindlist(lapply(unique(exclude$experiment), function(e) {
    csv <- file.path(exp_dir, paste0(e, ".csv"))
    df <- ORFik::read.experiment(csv, in.dir = exp_dir, validate = FALSE, output.env = new.env())
    runs <- collection_run_ids(df); drop <- exclude$Run[exclude$experiment == e]
    if (length(setdiff(drop, runs))) stop(e, ": excluded Run(s) not in the experiment: ", paste(setdiff(drop, runs), collapse = ", "))
    keep <- which(!runs %in% drop)
    if (!length(keep)) return(data.table(experiment = e, mapper = mappers, runs = length(runs), excluded = length(drop),
                                         live_libraries = NA_real_, excluded_sum = NA_real_, pool_sum = NA_real_))
    lines <- readLines(csv)
    if (length(lines) != 4L + nrow(df)) stop(e, ": unexpected number of lines in ", csv)
    new_csv <- file.path(tmp, "experiments", paste0(e, ".csv"))
    writeLines(lines[c(1:4, 4L + keep)], new_csv)
    new <- ORFik::read.experiment(new_csv, in.dir = dirname(new_csv), validate = FALSE, output.env = new.env())
    stopifnot(identical(collection_run_ids(new), runs[keep]), identical(new$filepath, df$filepath[keep]))
    labels <- ORFik::bamVarName(df); new_labels <- ORFik::bamVarName(new)
    rbindlist(lapply(mappers, function(m) {
      d <- df; n <- new; uniqueMappers(d) <- m == "unique"; uniqueMappers(n) <- m == "unique"
      out <- overlay_branch(tmp, e, m)
      libs <- unlist(ORFik::filepath(d, "pshifted", base_folders = ORFik::libFolder(d, mode = "all")), use.names = FALSE)
      dir.create(file.path(out, "pshifted_merged"), recursive = TRUE)
      ORFik::mergeLibs(n, file.path(out, "pshifted_merged"), "lib", "pshifted", FALSE)
      pool <- file.path(out, "pshifted_merged", paste0(ORFik::libraryTypes(n), ".ofst"))
      live <- total(libs); gone <- total(libs[-keep]); got <- total(pool)
      if (!isTRUE(all.equal(got, live - gone, tolerance = 1e-12)))
        stop(e, " ", m, ": the filtered pool has ", got, " reads, expected ", live - gone)
      dir.create(file.path(out, "QC_STATS"))
      qc <- file.path(ORFik::libFolder(d), "QC_STATS")
      for (region in collection_count_regions()) {
        se <- ORFik::read_RDSQS(as.character(utils::getFromNamespace("countTablePath", "ORFik")(qc, region)))
        check_counts_match_labels(se, labels, e); drop_counts_run_key(se, runs, e)
        se <- se[, keep]; colnames(se) <- new_labels
        qs2::qs_save(se, file.path(out, "QC_STATS", paste0("countTable_", region, ".qs")))
      }
      data.table(experiment = e, mapper = m, runs = length(runs), excluded = length(drop),
                 live_libraries = live, excluded_sum = gone, pool_sum = got)
    }))
  }))
  fwrite(exclude, file.path(tmp, "excluded_runs.tsv"), sep = "\t")
  fwrite(checks, file.path(tmp, "overlay_checks.tsv"), sep = "\t")
  if (!file.rename(tmp, dir)) stop("Cannot create ", dir)
  invisible(checks)
}

#' Folder of the active input overlay, NULL when there is none (default)
#' @noRd
input_overlay_dir <- function() {
  dir <- getOption("massiveNGSpipe.input_overlay", Sys.getenv("MNGSP_INPUT_OVERLAY"))
  if (is.null(dir) || !nzchar(dir)) return(NULL)
  dir <- path.expand(dir)
  if (!file.exists(file.path(dir, "excluded_runs.tsv"))) stop("Not a finished input overlay: ", dir)
  dir
}

overlay_branch <- function(dir, experiment, mapper) {
  out <- file.path(dir, "studies", experiment, "aligned")
  if (mapper == "unique") file.path(out, "unique_mappers") else out
}

#' data.table(experiment, Run) of the active overlay (no rows without one)
#' @noRd
overlay_excluded <- function() {
  dir <- input_overlay_dir()
  if (is.null(dir)) return(data.table(experiment = character(), Run = character()))
  fread(file.path(dir, "excluded_runs.tsv"), colClasses = "character")
}

#' Experiment CSV of a study: the filtered one when the overlay has it
#' @noRd
overlay_csv <- function(experiment, live) {
  dir <- input_overlay_dir()
  if (is.null(dir)) return(live)
  csv <- file.path(dir, "experiments", paste0(experiment, ".csv"))
  if (file.exists(csv)) csv else live
}

#' Studies whose Runs are all excluded are not inputs
#' @noRd
overlay_keep_studies <- function(experiments) {
  dir <- input_overlay_dir()
  if (is.null(dir)) return(experiments)
  empty <- setdiff(overlay_excluded()$experiment, sub("\\.csv$", "", list.files(file.path(dir, "experiments"))))
  gone <- experiments %in% empty
  if (any(gone)) message("--- Input overlay: all Runs excluded, study left out: ", paste(experiments[gone], collapse = ", "))
  experiments[!gone]
}

#' Read a study experiment; with an overlay, the filtered experiment whose result folder is the overlay branch
#' @noRd
overlay_read_experiment <- function(experiment, mapper = "all", ...) {
  dir <- input_overlay_dir()
  csv <- if (!is.null(dir)) overlay_csv(experiment, "") else ""
  if (!nzchar(csv)) return(read.experiment(experiment, validate = FALSE, ...))
  df <- read.experiment(csv, in.dir = dirname(csv), validate = FALSE, ...)
  df@resultFolder <- overlay_branch(dir, experiment, mapper)
  df
}

#' Study pools: the filtered pool when the overlay has the study
#' @noRd
overlay_pools <- function(paths, experiments, mapper) {
  dir <- input_overlay_dir()
  if (is.null(dir)) return(paths)
  stopifnot(length(paths) == length(experiments))
  for (i in seq_along(paths)) if (file.exists(file.path(dir, "experiments", paste0(experiments[i], ".csv")))) {
    new <- file.path(overlay_branch(dir, experiments[i], mapper), "pshifted_merged", basename(paths[[i]]))
    if (!file.exists(new)) stop("Filtered pool missing: ", new)
    paths[[i]] <- new
  }
  paths
}
