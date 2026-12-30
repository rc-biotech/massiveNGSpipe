# After "disome_pshifted" (R/disome_pshift.R) a disome study continues as two branches with separate files at every step:
#   leading   aligned/disome_leading/   P site of the leading (stalled) ribosome, all libraries with disome-length reads
#   trailing  aligned/disome_trailing/  5' end + 11, 12 or 13 nt per length by the CDS frame, only RNase I libraries with a
#             clean stop peak. Libraries with a weak frame are marked (trailing_smeared), not dropped
# Each branch is an ORFik experiment view (disome_variant()), so the Ribo-seq functions run on it unchanged:
#   step "disome_merged_lib"  <branch>/pshifted_merged/disome.ofst (+ unique_mappers/)   study pool per branch
#   step "disome_pcounts"     disome_leading/QC_STATS/countTable_<region>.qs             LEADING ONLY: one count per disome
# The count tables of the whole reads (aligned/QC_STATS) stay as they are. A disome counts for the region that holds its
# leading P site, also when its trailing ribosome lies upstream in another region (e.g. a uORF).

disome_branches <- function() c("leading", "trailing")

#' One branch of a P-shifted disome study
#'
#' As \code{\link{disome_variant}}, but only with the libraries that have this branch.
#' @param df ORFik experiment of one disome study
#' @param variant character, "leading" (default), "trailing" or "trailing_5end"
#' @return the experiment view, or NULL when no library has the branch
#' @export
disome_branch <- function(df, variant = c("leading", "trailing", "trailing_5end")) {
  variant <- match.arg(variant)
  f <- file.path(dirname(disome_variant(df[1, ])$filepath), "disome_libraries.csv")
  if (!file.exists(f)) stop(name(df), ": not P-shifted (no disome_libraries.csv), run the disome_pshifted step first")
  lib <- fread(f)[!(refused)]
  if (variant == "trailing") lib <- lib[(trailing_psite)]
  view <- disome_variant(df, variant)
  view <- view[as.character(ORFik::runIDs(view)) %in% as.character(lib$Run), ]
  if (nrow(view) > 0 && variant == "trailing_5end") {
    stem <- ORFik:::remove.file_ext(view$filepath, basename = TRUE)
    view <- view[file.exists(file.path(dirname(view$filepath), "pshifted", paste0(stem, "_pshifted.ofst"))), ]
  }
  if (nrow(view) == 0) NULL else view
}

mapper_views <- function(df, config) {
  views <- list()
  if (config$all_mappers) { uniqueMappers(df) <- FALSE; views$all <- df }
  if (config$split_unique_mappers) { uniqueMappers(df) <- TRUE; views$unique <- df }
  views
}

# Study pool of each branch, same call as the merged_lib step
pipeline_disome_merge_study <- function(df_list, config) {
  for (df in df_list) {
    if (!disome_step_due(config, "disome_merged_lib", name(df))) next
    for (variant in disome_branches()) {
      view <- disome_branch(df, variant)
      if (is.null(view)) {   # a pool of an earlier run must not outlive its libraries
        root <- dirname(disome_variant(df[1, ], variant)$filepath)
        unlink(file.path(root, c("pshifted_merged", "unique_mappers/pshifted_merged")), recursive = TRUE)
        message(name(df), ": no library has a ", variant, " P site, no ", variant, " pool")
        next
      }
      for (v in mapper_views(view, config)) ORFik::mergeLibs(v, file.path(libFolder(v), "pshifted_merged"), "lib", "pshifted", FALSE)
    }
    set_flag(config, "disome_merged_lib", name(df))
  }
  invisible(NULL)
}

# Count tables of the leading P sites
pipeline_disome_counts <- function(df_list, config) {
  for (df in df_list) {
    if (!disome_step_due(config, "disome_pcounts", name(df))) next
    BPPARAM <- bpparam_from_config(config, "pcounts")
    view <- disome_branch(df, "leading")
    for (v in mapper_views(view, config)) {
      type <- pcounts_lib_type(v)
      if (type != "cov") stop(name(df), ": leading P-site coverage is missing or not one position per read")
      count_regions_by_library(v, BPPARAM = BPPARAM, lib.type = type)
    }
    set_flag(config, "disome_pcounts", name(df))
  }
  invisible(NULL)
}

# Pipeline: the two branches after the shift
pipe_disome_branches <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  todo <- unlist(lapply(exp, function(e) disome_step_due(config, "disome_merged_lib", e) || disome_step_due(config, "disome_pcounts", e)))
  for (experiment in exp[todo]) {
    if (exp_or_study_failed(config, experiment, acc_of[experiment])) next
    if (stop_requested(config)) break
    try <- try({
      df <- read.experiment(experiment, validate = FALSE, output.env = new.env())
      pipeline_disome_merge_study(list(df), config)
      pipeline_disome_counts(list(df), config)
    })
    report_failed_pipe(try, config, "disome_branches", experiment)
  }
  invisible(NULL)
}

#' Merged disome tracks per organism, one per branch
#'
#' Writes \code{all_merged-<Organism>_disome<suffix>/disome_<branch>/all.ofst} with covRle, covRleList and bigWig, for all
#' (and unique) mappers, plus \code{merge_input_files.csv}. Only studies with an accepted stop-peak status enter
#' (\code{\link{disome_merge_inputs}}). The whole-read master of \code{\link{pipeline_merge_org}} is a different track and is
#' not touched. Existing merged tracks are never overwritten: use a new \code{suffix}. No experiment is created, select
#' a branch of a master with \code{\link{disome_variant}}.
#' @param config the mNGSp config object
#' @param experiments named character, experiment names, names = organism. Default: studies done with "disome_pcounts"
#' @param pipelines pipelines list, used for the default of \code{experiments}
#' @param organisms organisms to merge, default all in \code{experiments}
#' @param branches character, default both
#' @param status study statuses to accept, default "anchored"
#' @param suffix character, added to the folder name, e.g. a date
#' @param out_dir_base character, default \code{config$config["bam"]}
#' @return data.table(organism, branch, mapper, studies, libraries, reads, folder), one row per track written
#' @export
pipeline_merge_disome_org <- function(config, pipelines = pipeline_init_all(config, only_complete_genomes = TRUE, gene_symbols = FALSE),
                                      experiments = step_is_done_pipelines(config, "disome_pcounts", pipelines),
                                      organisms = sort(unique(names(experiments))), branches = disome_branches(),
                                      status = "anchored", suffix = "", out_dir_base = config$config["bam"]) {
  branches <- match.arg(branches, disome_branches(), several.ok = TRUE)
  stopifnot(length(names(experiments)) > 0)
  done <- list()
  for (org in organisms) for (branch in branches) {
    exps <- unname(experiments[names(experiments) == org])
    master <- file.path(out_dir_base, paste0(organism_merged_exp_name(org), "_disome", suffix))
    message("-- ", org, ", ", branch)
    for (mapper in c(if (config$all_mappers) "all", if (config$split_unique_mappers) "unique")) {
      inp <- tryCatch(disome_merge_inputs(exps, status, mapper == "unique", branch),
                      error = function(e) if (grepl("no library has the variant", conditionMessage(e))) NULL else stop(e))
      if (!is.null(inp)) inp <- inp[(included)]
      if (is.null(inp) || !nrow(inp)) { message("--- no library for this track"); next }
      template <- ORFik::read.experiment(inp$experiment[1], validate = FALSE, output.env = new.env())[1, ]
      template@listData$filepath <- file.path(master, "all.ofst")
      view <- disome_variant(template, branch); uniqueMappers(view) <- mapper == "unique"
      out <- file.path(master, paste0("disome_", branch), if (mapper == "unique") "unique_mappers" else ".")
      if (file.exists(file.path(out, "all.ofst"))) stop("Merged track exists, use a new suffix: ", out)
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      before <- merge_input_file_inventory(inp$path, mapper)
      many <- template[rep(1L, nrow(inp)), ]; many@listData$filepath <- inp$path
      ORFik::mergeLibs(many, normalizePath(out), "all", "default", FALSE, paths = inp$path, lib_names_full = paste0("input_", seq_len(nrow(inp))))
      merged <- file.path(out, "all.ofst")
      score <- function(f) sum(as.numeric(fst::read_fst(f, columns = "score")$score))
      reads <- score(merged); expected <- sum(vapply(inp$path, score, 0))
      if (reads != expected) stop("Merged track lost reads: ", merged, " (", reads, " of ", expected, ")")
      convert_disome_formats(view, merged)
      if (!identical(before, merge_input_file_inventory(inp$path, mapper))) stop("Merge inputs changed while merging ", merged)
      write_csv_atomic(cbind(inp[, .(experiment, Run, status, trailing_smeared)], before), file.path(out, "merge_input_files.csv"))
      done[[length(done) + 1L]] <- data.table(organism = org, branch = branch, mapper = mapper, studies = uniqueN(inp$experiment),
                                              libraries = nrow(inp), reads = reads, folder = normalizePath(out))
    }
  }
  invisible(rbindlist(done))
}

#' Status of P-shifted disome studies
#' @param experiments character, experiment names, or a list of ORFik experiments
#' @param ... passed to \code{ORFik::read.experiment}
#' @return data.table, one row per study: stop-peak status and height, libraries shifted, refused, with a trailing
#'  P site and with smeared trailing frames, median share of trailing P sites on the first nt of a codon, aligned and shifted reads, frame-0 share. Studies not yet shifted have status "not shifted".
#' @export
disome_status_table <- function(experiments, ...) {
  rbindlist(lapply(experiments, function(e) {
    df <- if (is.character(e)) ORFik::read.experiment(e, validate = FALSE, output.env = new.env(), ...) else e
    if (any(df$libtype == "disome")) df <- df[df$libtype == "disome", ]
    dir <- dirname(disome_variant(df[1, ])$filepath)
    if (!file.exists(file.path(dir, "disome_status.csv"))) return(data.table(experiment = name(df), status = "not shifted", libraries = nrow(df)))
    s <- fread(file.path(dir, "disome_status.csv")); l <- fread(file.path(dir, "disome_libraries.csv"))
    data.table(experiment = name(df), status = s$status, libraries = nrow(df), peak_codon = s$peak_codon, peak_ratio = as.numeric(s$peak_ratio),
               refused = sum(l$refused), with_trailing_psite = sum(l$trailing_psite),
               smeared = sum(as.logical(l$trailing_smeared), na.rm = TRUE), trailing_frame0_share = stats::median(as.numeric(l$trailing_frame0_share), na.rm = TRUE), reads_aligned = sum(as.numeric(l$reads_aligned)),
               reads_shifted = sum(as.numeric(l$reads_shifted), na.rm = TRUE), frame0_share = as.numeric(s$frame0_share))
  }), fill = TRUE)
}

# Nuclease per Run: params$nuclease (named by Run, or a csv with columns Run and nuclease), else <project>/disome_nuclease.csv.
disome_nuclease_lookup <- function(params, config) {
  x <- params$nuclease
  if (is.null(x)) { x <- file.path(config$project, "disome_nuclease.csv"); if (length(x) != 1L || !file.exists(x)) return(NULL) }
  if (!is.null(names(x))) return(x)
  tab <- fread(x, colClasses = "character")
  if (!all(c("Run", "nuclease") %in% names(tab))) stop("Nuclease table needs the columns Run and nuclease: ", x)
  tab <- unique(tab[!is.na(nuclease) & nzchar(trimws(nuclease)), .(Run, nuclease)])
  if (anyDuplicated(tab$Run)) stop("Nuclease table gives two enzymes for one Run: ", x)
  setNames(tab$nuclease, tab$Run)
}
