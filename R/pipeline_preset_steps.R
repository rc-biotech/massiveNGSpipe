# Error records are keyed by the study accession (fetch, trim, exp/ofst) or by the per-organism experiment name (align,
# pshift, convert, counts). Per-organism stages also honour the study-level record, so a failed download/trim of a study
# is not aligned or shifted on partial data (2026-10-24: a fetch error keyed "PRJNA1092679" did not stop the align stage
# of "PRJNA1092679-escherichia_coli").
exp_accessions <- function(pipelines) {
  unlist(lapply(pipelines, function(p) {
    e <- vapply(p$organisms, function(o) unname(o$conf["exp"]), character(1))
    stats::setNames(rep(p$accession, length(e)), e)
  }))
}
exp_or_study_failed <- function(config, exp, accession) {
  any(file.exists(report_failed_pipe_path(config, unique(c(exp, accession)))))
}

# Pipeline 1: Download
# TRUE (with a message) when new downloads should wait: drive usage at/above the cap or too many downloaded studies not yet
# trimmed. run_pipeline() calls pipe_fetch() again later, so a pause only defers the remaining studies.
fetch_paused <- function(pipelines, config) {
  drive_cap <- config$stop_downloading_new_data_at_drive_usage
  if (as.numeric(gsub("%", "", get_system_usage()$Drive_Usage_Percent)) >= drive_cap) {
    message("Disc is nearly full, will pause downloading data for a while..")
    return(TRUE)
  }
  if (unprocessed_downloads_count(pipelines, config) > config$max_unprocessed_downloads) {
    message("Max unprocessed downloads reached, will pause downloading data for a while..")
    return(TRUE)
  }
  FALSE
}

pipe_fetch <- function(pipelines, config) {
  for (pipeline in pipelines) {
    exp <- pipeline$accession
    if (file.exists(report_failed_pipe_path(config, exp))) next
    if (stop_requested(config)) break
    # Re-checked before every study: checking only once per pipe_fetch() call let one call download all remaining
    # studies past both caps (valen01 2026-10-24: 85 unprocessed downloads > cap 30, drive filling)
    if (fetch_paused(pipelines, config)) break
    try <- try(
      pipeline_download(pipeline, config, pipelines)
    )
    report_failed_pipe(try, config, "fetch", exp)
  }
}

pipe_trim_collapse <- function(pipelines, config) {
  do_trim <- "trim" %in% names(config$flag)
  do_collapse <- "collapsed" %in% names(config$flag)
  for (pipeline in pipelines) {
    exp <- pipeline$accession
    if (file.exists(report_failed_pipe_path(config, exp))) next
    if (stop_requested(config)) break
    try <- try({
      if (do_trim)
        pipeline_trim(pipeline, config, pipelines)
    })
    status <- report_failed_pipe(try, config, "trim", pipeline$accession)
    if (status) {
      try <- try({
        if (do_collapse)
          pipeline_collapse(pipeline, config, pipelines)
      })
      report_failed_pipe(try, config, "collapse", pipeline$accession)
    }
  }
}

# Pipeline: trim -> bam files
#
# Dispatches at (study, organism) granularity, sorted by organism name
# (stable, so studies sharing an organism keep their original relative
# order and run back-to-back), instead of one call per whole study.
# Two independent reasons:
#
# 1. Efficiency: pipeline_align_one_organism() keeps an organism's STAR
#    genome index loaded in shared memory across samples; processing
#    every study of one organism contiguously means that index gets
#    loaded from disk once per organism per run, not once per study.
# 2. Correctness: a study's organisms already proceed fully
#    independently at every later stage (cleanbam, exp/ofst, pshift,
#    counts, ... all key their own flag/resume state and I/O
#    directories off the per-organism experiment name, conf["exp"], not
#    the whole-study accession) -- this flattened dispatch extends that
#    same independence to align/contam/cleanup too, so one organism's
#    failure (or slow contaminant removal) in a mixed-organism study
#    can no longer block, or get wrongly marked as failed alongside, a
#    sibling organism that already succeeded.
#
# See R/star_index_lock.R for the cross-process safety half of this
# (two independent run_pipeline() processes -- or just a manual script
# -- aligning the same organism concurrently): sorting alone only
# avoids unnecessary RELOADS within THIS one process's own dispatch, it
# cannot know about a different process's schedule, hence the separate
# claim/release mechanism inside pipeline_align_one_organism() itself.
pipe_align_clean <- function(pipelines, config) {
  do_contamint_removal <- "contam" %in% names(config$flag)

  units <- do.call(rbind, lapply(seq_along(pipelines), function(pipeline_index) {
    organisms <- names(pipelines[[pipeline_index]]$organisms)
    if (length(organisms) == 0) return(NULL)
    data.frame(organism = organisms, pipeline_index = pipeline_index,
              stringsAsFactors = FALSE)
  }))
  if (is.null(units) || nrow(units) == 0) return(invisible(NULL))
  units <- units[order(units$organism), , drop = FALSE]

  for (i in seq_len(nrow(units))) {
    pipeline <- pipelines[[units$pipeline_index[i]]]
    organism <- units$organism[i]
    conf <- pipeline$organisms[[organism]]$conf
    exp <- conf["exp"]
    if (exp_or_study_failed(config, exp, pipeline$accession)) next
    if (stop_requested(config)) break

    keep_loaded_after <- i < nrow(units) && units$organism[i + 1] == organism

    try <- try({
      if (do_contamint_removal)
        pipeline_align_contaminants_one_organism(pipeline, organism, config, pipelines)

      pipeline_align_one_organism(pipeline, organism, config, pipelines,
                                  keep_loaded_after = keep_loaded_after)
    })
    status <- report_failed_pipe(try, config, "align", exp)
    if (status) {
      try <- try({
        pipeline_cleanup_one_organism(pipeline, organism, config)
      })
      report_failed_pipe(try, config, "clean", exp)
    }
  }
}

# Pipeline: exp -> ofst
pipe_exp_ofst <- function(pipelines, config) {
  for (pipeline in pipelines) {
    exp <- pipeline$accession
    if (file.exists(report_failed_pipe_path(config, exp))) next
    if (stop_requested(config)) break
    # Initialized before try(): if pipeline_create_experiment() errors
    # partway through, the df_list <- assignment inside try() never
    # completes, so df_list would otherwise not exist at all here --
    # masking the real error behind "object 'df_list' not found"
    # instead of surfacing report_failed_pipe()'s actual recorded one.
    # Confirmed live, PRJNA770650-homo_sapiens, 2026-10-06.
    df_list <- NULL
    try <- try({
      df_list <- pipeline_create_experiment(pipeline, config)
    })
    status <- report_failed_pipe(try, config, "exp", pipeline$accession)
    if (is.null(df_list)) next
    if (status) {
      try <- try({
        pipeline_create_ofst(df_list,                   config)
      })
      report_failed_pipe(try, config, "ofst", pipeline$accession)
    }
  }
}

# Pipeline: pshifts -> validated pshifts
pipe_pshift_and_validate <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  done_exp <- unlist(lapply(exp, function(e)
    step_is_next_not_done(config, "pshifted", e) |
      step_is_next_not_done(config, "valid_pshift", e)))

  for (experiments in exp[done_exp]) {
    if (exp_or_study_failed(config, experiments[1], acc_of[experiments[1]])) next
    if (stop_requested(config)) break

    try <- try({
      df_list <- lapply(experiments, function(e)
        read.experiment(e, validate = FALSE, output.env = new.env()))
      pipeline_pshift(df_list, config)
    })
    status <- report_failed_pipe(try, config, "pshift", experiments[1])
    if (status) {
      try <- try({
        pipeline_validate_shifts(df_list, config)
      })
      report_failed_pipe(try, config, "valid_pshift", experiments[1])
    }

  }
}
#TODO: Add possibility to fix wrong pshifting


# Pipeline 4: Merge libraries: per study -> all merged per organism
pipe_convert <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  done_exp <- unlist(lapply(exp, function(e)
    step_is_next_not_done(config, "covrle", e) || step_is_next_not_done(config, "bigwig", e)))

  for (experiments in exp[done_exp]) {
    if (exp_or_study_failed(config, experiments[1], acc_of[experiments[1]])) next
    if (stop_requested(config)) break
    try <- try({
      df_list <- lapply(experiments, function(e) read.experiment(e, validate = F))
      pipeline_convert_covRLE(df_list, config)
      pipeline_convert_bigwig(df_list, config)
    })
    report_failed_pipe(try, config, "covRLE_bigwig", experiments[1])
  }
}

pipe_counts <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  done_exp <- unlist(lapply(exp, function(e) step_is_next_not_done(config, "pcounts", e)))

  for (experiments in exp[done_exp]) {
    if (exp_or_study_failed(config, experiments[1], acc_of[experiments[1]])) next
    if (stop_requested(config)) break
    try <- try({
      df_list <- lapply(experiments, function(e) read.experiment(e, validate = F,
                                                                 output.env = new.env()))
      pipeline_count_table_psites(df_list, config)
      pipeline_junctions(df_list)  # optional (option massiveNGSpipe.junctions), never fails the step
    })
    report_failed_pipe(try, config, "counts", experiments[1])
  }
  return(invisible(NULL))
}

#' Create the superset collection of all samples of all organisms
#' Also updates \code{metadata_done_samples.csv} in the pipeline dir from ALL done experiments
#' (\code{\link{update_done_samples_metadata}}), and its cell line extended version used by
#' RiboCrypt (\code{\link{extend_done_samples_metadata}}, sheet read only).
#' @inheritParams pipeline_merge_org
#' @inheritParams update_done_samples_metadata
#' @param path_suffix character, default "". Add suffix to saved collection name, like a date to seperate version.
#' @param extend_metadata logical, default TRUE. Also update metadata_done_samples_extended.csv.
#' @param force_metadata logical, default FALSE. Passed as \code{force} to update_done_samples_metadata.
#' @param allow_removed Run ids allowed to leave metadata_done_samples.csv (not counted toward
#'  \code{max_removed}), see \code{\link{update_done_samples_metadata}}. Default: env MNGSP_ALLOW_REMOVED.
#' @param done_samples_experiments named character (organism names) of experiments for metadata_done_samples.csv, default
#' NULL = every pcounts-flagged experiment of the project (previous behaviour).
#' @return invisible(NULL)
#' @export
#' @examples
#' #pipeline_collection_master(config = pipeline_config())
pipeline_collection_master <- function(config, pipelines = pipeline_init_all(config, gene_symbols = FALSE, only_complete_genomes = TRUE,
                                                                             show_status_per_exp = FALSE, verbose_load_annotation = FALSE),
                                    done_experiments = step_is_done_pipelines(config, "pcounts", pipelines),
                                    done_organisms = unique(names(done_experiments)),
                                    path_suffix = "", BPPARAM = MulticoreParam(workers = resource_threads("collection", bpparam()$workers),
                                                                               exportglobals = FALSE, progressbar = TRUE,
                                                                               log = FALSE, force.GC = FALSE, fallback = T),
                                    extend_metadata = TRUE, max_removed = 0, force_metadata = FALSE,
                                    done_samples_experiments = NULL,
                                    allow_removed = Sys.getenv("MNGSP_ALLOW_REMOVED")) {
  message("- Collection of all samples of all organism")
  done_organisms <- unique(done_organisms)
  stopifnot(length(names(done_experiments)) > 0)

  exps_species <- done_experiments[names(done_experiments) %in% done_organisms]
  message("-- Organism: ", length(done_organisms), " (", length(exps_species), " studies)")
  message("Loading studies..")
  df_list <- bplapply(exps_species, function(e)
    read.experiment(e, validate = FALSE), BPPARAM = BPPARAM)
  df <- do.call(rbind, df_list)

  libtype_df <- libraryTypes(df)
  if (length(libtype_df) != 1) stop("Only single libtype experiments supported for merging")
  if (libtype_df == "") stop("Libtype of experiment must be defined!")
  exp_name <- "all_samples-all_species"
  if (libtype_df != "RFP") exp_name <- paste0(exp_name, "_", libtype_df)
  message("Total samples done: ", nrow(df))

  out_dir <- file.path(config$config["bam"], exp_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fraction <- df$fraction
  #fraction <- gsub("auto_.*", "", df$fraction)
  study_size <- unlist(lapply(df_list, function(e) nrow(e)))
  studies <- rep(unlist(exps_species, use.names = FALSE), study_size)
  studies <- gsub("-.*", "", studies)
  fraction <- paste(fraction, studies, sep = "_")
  fraction <- gsub("^_", "",fraction)
  fraction <- gsub("^NA_", "",fraction)
  fraction <- paste0(fraction, "_", seq(length(fraction)))

  create.experiment(out_dir, exper = exp_name,
                    txdb = df@txdb, fa = df@fafile, organism = "all_species",
                    libtype = df$libtype,
                    condition = df$condition, rep = df$rep,
                    stage = df$stage, fraction = fraction,
                    files = df$filepath, result_folder = out_dir, runIDs = runIDs(df))
  message("Saved collection as: ", exp_name)
  message("--- Trying to load created collection")
  df <- read.experiment(exp_name, output.env = new.env())

  # Metadata of ALL done samples of the project (independent of the subset merged here), then the
  # cell line extended version used by RiboCrypt (sheet read only).
  # done_samples_experiments restricts it, e.g. to the studies of a release when pcounts-flagged studies are held back
  # from the collections (Release 4, 2026-11-10: 48 studies held back after QC).
  all_done <- if (is.null(done_samples_experiments)) step_is_done_pipelines(config, "pcounts", pipelines) else done_samples_experiments
  dt_complete <- update_done_samples_metadata(config, pipelines, done_experiments = all_done,
                                              max_removed = max_removed, force = force_metadata,
                                              allow_removed = allow_removed)
  if (extend_metadata) {
    tryCatch(extend_done_samples_metadata(config),
             error = function(e) warning("Extended metadata not updated: ", conditionMessage(e)))
  }
  return(dt_complete)
}

#' Create the superset collection of all samples per organism
#' @inheritParams pipeline_merge_org
#' @param count_tables logical, default TRUE. Also column-bind the study count tables into the collection's
#'  QC_STATS. FALSE writes only the collection experiment, e.g. to start the per-library caches of a side-by-side
#'  build (megafst, frames, motifs) before the studies' count tables are final; rerun with TRUE later.
#'  With \code{config$count_fst = TRUE} (or \code{options(massiveNGSpipe.count_fst = TRUE)}) every table is also
#'  written as fst count tables (\code{QC_STATS/countTable_fst/<region>/}, see \code{collection_count_fst()}).
#' @param disome_branch NULL (default) or "leading" / "trailing": collection of one branch of the P-shifted disome
#'  studies, named with that suffix (e.g. \code{..._disome_leading}). Counts exist for the leading branch only.
#' @return invisible(NULL)
#' @export
#' @examples
#' config <- pipeline_config()
#' pipelines <- pipeline_init_all(config, gene_symbols = FALSE, only_complete_genomes = TRUE)
#' dirs <- lapply(pipelines, function(p) {
#' dirs_pipe <- list_dirs_of_pipeline(pipeline = p)
#' names(dirs_pipe) <- tolower(names(dirs_pipe))
#' lapply(dirs_pipe, function(exp) {
#'   all(dir.exists(exp[-which(names(exp) %in% c("fastq", "trim", "exp"))]))
#' })
#' })
#' exists <- unlist(dirs, use.names = TRUE)
#' names(exists) <- sub("\\.", "-", names(exists))
#' names(exists) <- sub(" ", "_", names(exists))
#' sum(exists / length(exists))
#' all_exp_names <- unlist(get_experiment_names(pipelines), use.names = FALSE)
#' stopifnot(all(names(exists) %in% all_exp_names))
#' done_experiments <- names(exists)[exists]
#' length(done_experiments)
#' names(done_experiments) <- stringr::str_to_sentence(sub("_", " ", sub(".*-", "", done_experiments)))
#' pipeline_collection_org(config, pipelines, done_organisms = "Homo sapiens", done_experiments, path_suffix = "_13_06_2025")
#' #pipeline_collection_org(config, done_organisms = "Homo sapiens", path_suffix = "_10_02_2025")
pipeline_collection_org <- function(config, pipelines = pipeline_init_all(config, gene_symbols = FALSE, only_complete_genomes = TRUE),
                                    done_experiments = step_is_done_pipelines(config, if (is.null(disome_branch)) "pcounts" else "disome_pcounts", pipelines),
                                    done_organisms = unique(names(done_experiments)),
                                    path_suffix = "", BPPARAM = MulticoreParam(workers = resource_threads("collection", bpparam()$workers),
                                                                               exportglobals = FALSE,
                                                                               log = FALSE, force.GC = FALSE, fallback = T),
                                    count_tables = TRUE, disome_branch = NULL) {
  if (!is.null(disome_branch)) {
    disome_branch <- match.arg(disome_branch, disome_branches())
    if (disome_branch != "leading") count_tables <- FALSE   # only leading P sites are counted
  }
  message("- Collection of all samples per organism")
  done_organisms <- unique(done_organisms)
  stopifnot(length(names(done_experiments)) > 0)
  done_experiments <- overlay_keep_studies(done_experiments)
  for (org in done_organisms) {
    exps_species <- done_experiments[names(done_experiments) == org]
    message("-- Organism: ", org, " (", length(exps_species), " studies)")
    df_list <- bplapply(exps_species, function(e)
      overlay_read_experiment(e), BPPARAM = BPPARAM)
    if (!is.null(disome_branch)) {
      df_list <- lapply(df_list, function(e) disome_branch(e, variant = disome_branch))
      has_branch <- !vapply(df_list, is.null, NA)
      if (!any(has_branch)) { message("--- no library has a ", disome_branch, " P site"); next }
      df_list <- df_list[has_branch]; exps_species <- exps_species[has_branch]
    }
    df <- do.call(rbind, df_list)

    libtype_df <- libraryTypes(df)
    if (length(libtype_df) != 1) stop("Only single libtype experiments supported for merging")
    if (libtype_df == "") stop("Libtype of experiment must be defined!")
    exp_name <- organism_collection_exp_name(org)
    if (libtype_df != "RFP") exp_name <- paste0(exp_name, "_", libtype_df)
    if (!is.null(disome_branch)) exp_name <- paste0(exp_name, "_", disome_branch)
    exp_name <- paste0(exp_name, path_suffix)
    if (config$mode == "local") exp_name <- paste0("local", "_", exp_name)
    out_dir <- file.path(config$config["bam"], exp_name)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(input_overlay_dir())) file.copy(file.path(input_overlay_dir(), "excluded_runs.tsv"), out_dir, overwrite = TRUE)
    fraction <- df$fraction
    #fraction <- gsub("auto_.*", "", df$fraction)
    study_size <- unlist(lapply(df_list, function(e) nrow(e)))
    studies <- rep(unlist(exps_species, use.names = FALSE), study_size)
    studies <- gsub("-.*", "", studies)
    fraction <- paste(fraction, studies, sep = "_")
    fraction <- gsub("^_", "",fraction)
    fraction <- gsub("^NA_", "",fraction)
    # Run ids of the studies (as the count tables' colData Run below); the file-name search (SRR/ERR/DRR) is only
    # the fallback when a study has no Run column. Local studies have other ids (e.g. "7-RNA") and lost Run.
    runs <- collection_run_ids(df)
    create.experiment(out_dir, exper = exp_name,
                      txdb = df@txdb, fa = df@fafile, organism = org,
                      libtype = df$libtype,
                      condition = df$condition, rep = df$rep,
                      stage = df$stage, fraction = fraction,
                      files = df$filepath, result_folder = out_dir, runIDs = runs)
    message("--- Validating created collection")
    # the BAM paths of a disome branch only name its folder, they do not exist
    df <- read.experiment(exp_name, output.env = new.env(), validate = is.null(disome_branch))
    if (!isTRUE(count_tables)) {
      message("--- Count tables skipped (count_tables = FALSE)")
      next
    }
    message("--- CBind count tables from studies")
    count_folder <- QCfolder(df)
    dir.create(count_folder, recursive = TRUE, showWarnings = FALSE)
    # Run keys once per study (bamVarName()/runIDs() are not free; were recomputed for every region)
    study_ids <- gsub("-.*", "", exps_species)
    study_labels <- lapply(df_list, bamVarName)
    study_runs <- lapply(df_list, ORFik::runIDs)
    # opt-in fst copies of the count tables (fast per-gene reads), gene ids once per organism
    count_fst <- collection_count_fst_enabled(config)
    count_fst_genes <- if (count_fst) collection_count_fst_genes(df)
    for (region in collection_count_regions()) {
      message("---- ", region)
      count_lists <- bplapply(df_list,
                              function(e, region) {
                                tryCatch(suppressMessages(countTable(e, region, type = "summarized")),
                                         error = function(err) stop("Failed loading counts for exp ", name(e),
                                                                    " (", region, "): ", conditionMessage(err), call. = FALSE))
      }, region = region, BPPARAM = BPPARAM)
      names(count_lists) <- exps_species
      # Run-keyed identity: every study's columns are validated against its experiment labels, then Run + study
      # are set once on the combined table (setting colData per study cost ~40% of the step in S4 validity checks;
      # result identical to add_run_keys_to_counts() per study + cbind)
      for (k in seq_along(count_lists)) {
        check_counts_match_labels(count_lists[[k]], study_labels[[k]], study_ids[k])
        count_lists[[k]] <- drop_counts_run_key(count_lists[[k]], study_runs[[k]], study_ids[k])
      }
      count_list <- safe_se_cbind(count_lists)
      cd <- SummarizedExperiment::colData(count_list)
      cd$Run <- unlist(study_runs, use.names = FALSE)
      cd$study <- rep(study_ids, vapply(study_runs, length, integer(1)))
      SummarizedExperiment::colData(count_list) <- cd
      stopifnot(ncol(count_list) == sum(vapply(count_lists, ncol, integer(1))), !anyDuplicated(count_list$Run))
      # temp file + rename: a reader (app, swap check) never sees a half-written table (review 2026-12-02)
      saveName <- file.path(count_folder, paste0("countTable_", region, ".qs"))
      tmp <- paste0(saveName, ".tmp")
      qs2::qs_save(count_list, file = tmp, nthreads = resource_threads("io", 5))
      if (!file.rename(tmp, saveName)) stop("Cannot publish ", saveName)
      if (count_fst) collection_write_count_fst(count_list, count_folder, region, count_fst_genes, source = saveName)
      # library totals keyed by Run (RiboCrypt CPM looks sizes up by Run; label names are not unique, LIBSIZES.md)
      save_rds_atomic(collection_total_counts(count_list),
                      file.path(count_folder, paste0("totalCounts_", region, ".rds")))
      if (region == "mrna") {
        save_rds_atomic(collection_gene_lib_sizes(count_list, df,
                                                  count_table = file.path(count_folder, "countTable_mrna.qs")),
                        file.path(count_folder, "libSizes_gene_mrna.rds"))
      }
    }
  }
  # RiboCrypt Ortholog view index: rebuild organisms whose inputs changed (never fails this step)
  if (path_suffix == "" && is.null(disome_branch)) refresh_ortholog_species_index(done_organisms, config)
  invisible(NULL)
}

#' Run ids for a collection experiment
#'
#' The Run column of the rbind-ed study experiments when every row has one, else ORFik's default search for
#' SRR/ERR/DRR ids in the file names (create.experiment's default, the previous behaviour).
#' @param df rbind of the study experiments
#' @return character, one per row ("" everywhere = no Run column)
#' @noRd
collection_run_ids <- function(df) {
  runs <- as.character(ORFik::runIDs(df))
  if (length(runs) == nrow(df) && !anyNA(runs) && all(nzchar(runs))) return(runs)
  ORFik:::extract_run_id(df$filepath)
}

#' Library totals of a collection count table, keyed by Run
#' @param se SummarizedExperiment with colData Run (unique, no NA)
#' @return named numeric, colSums of the assay, names = Run, in column order
#' @noRd
collection_total_counts <- function(se) {
  runs <- as.character(se$Run)
  if (length(runs) != ncol(se) || anyNA(runs) || anyDuplicated(runs))
    stop("Collection count table needs a unique Run per column for library totals")
  stats::setNames(as.numeric(colSums(SummarizedExperiment::assay(se))), runs)
}

#' Gene-level library size of a collection (CPM denominator), keyed by Run
#'
#' Per Run, the sum over genes of the mrna count of ONE isoform per gene: the gene's pick in
#' \code{<reference folder>/primary_isoforms.csv} when that isoform is in the table, else longest CDS, longest
#' transcript, name. Format v1 of LIBSIZES.md (rcv2-libsizes 2026-12-01): RiboCrypt reads
#' \code{QC_STATS/libSizes_gene_mrna.rds} first for CPM.
#' @param se mrna count table (rows = transcripts, colData Run)
#' @param df the collection ORFik experiment (for the annotation)
#' @param tx_lengths data.table tx_name, gene_id, tx_len, cds_len (default: ORFik optimized txLengths of df)
#' @param primary_file path of the primary isoform table (missing file = length fallback for all genes)
#' @param count_table path recorded in the attributes
#' @return named numeric with attributes version, definition, n_genes, n_genes_primary_table, ...
#' @noRd
collection_gene_lib_sizes <- function(se, df, tx_lengths = ORFik::optimizedTranscriptLengths(df, TRUE, TRUE),
                                      primary_file = file.path(dirname(df@txdb), "primary_isoforms.csv"),
                                      count_table = NA_character_) {
  totals <- collection_total_counts(se)
  rn <- rownames(se)
  tl <- data.table::as.data.table(tx_lengths)[, c("tx_name", "gene_id", "tx_len", "cds_len"), with = FALSE]
  tl <- tl[tl$tx_name %in% rn]
  if (nrow(tl) != length(rn)) stop("Count table rows missing from the transcript lengths: ", length(rn) - nrow(tl))
  has_table <- length(primary_file) == 1 && !is.na(primary_file) && file.exists(primary_file)
  prim_tx <- if (has_table) data.table::fread(primary_file, select = "tx_name")$tx_name else character()
  tl[, prim := tx_name %in% prim_tx]
  data.table::setorderv(tl, c("gene_id", "prim", "cds_len", "tx_len", "tx_name"), c(1L, -1L, -1L, -1L, 1L))
  pick <- tl[!duplicated(tl$gene_id)]
  m <- SummarizedExperiment::assay(se)[match(pick$tx_name, rn), , drop = FALSE]
  gl <- stats::setNames(as.numeric(colSums(m)), names(totals))
  if (anyNA(gl)) stop("NA in gene-level library sizes")
  attr(gl, "version") <- "1"
  attr(gl, "definition") <- paste(
    "Per Run: sum over genes of the score-weighted count of ONE isoform per gene in QC_STATS/countTable_mrna.qs",
    "(ORFik region mrna); isoform = references/<org>/primary_isoforms.csv pick, else longest CDS, longest transcript, name.")
  attr(gl, "n_genes") <- nrow(pick)
  attr(gl, "n_genes_primary_table") <- sum(pick$prim)
  attr(gl, "primary_isoform_table") <- if (has_table) primary_file else NA_character_
  attr(gl, "count_table") <- count_table
  attr(gl, "created") <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  gl
}

#' saveRDS through a temp file + rename (readers never see a half-written file)
#' @noRd
save_rds_atomic <- function(object, file) {
  tmp <- paste0(file, ".tmp")
  saveRDS(object, file = tmp)
  if (!file.rename(tmp, file)) stop("Cannot publish ", file)
  invisible(file)
}

#' Add Run and study to the colData of a study count table
#'
#' The study's count table columns follow the experiment rows (labels = \code{bamVarName(df)}); this is asserted
#' before the Run IDs are attached, so collections carry Run-keyed sample identity.
#' @param se SummarizedExperiment count table of one study
#' @param df the study's ORFik experiment
#' @param study study accession
#' @return se with colData columns Run and study
#' @noRd
add_run_keys_to_counts <- function(se, df, study) {
  check_counts_match_labels(se, bamVarName(df), study)
  SummarizedExperiment::colData(se)$Run <- ORFik::runIDs(df)
  SummarizedExperiment::colData(se)$study <- study
  se
}

#' Assert a study count table's columns are exactly the experiment labels
#' @param se SummarizedExperiment count table of one study
#' @param labels character, \code{bamVarName(df)} of the study
#' @param study study accession (for the error)
#' @return invisible(TRUE)
#' @noRd
check_counts_match_labels <- function(se, labels, study) {
  if (ncol(se) != length(labels)) stop(study, ": count table has ", ncol(se), " columns for ", length(labels), " samples")
  if (!identical(colnames(se), labels))
    stop(study, ": count table columns do not match the experiment labels (run refresh_study_labels or pcounts first)")
  invisible(TRUE)
}

#' Verify and drop the Run colData column of a study count table
#'
#' ORFik count tables carry colData Run when the experiment has run ids. The collection step sets Run + study on the
#' combined table, so the per-study column is checked against the experiment runs and removed (count tables with and
#' without the column can then be combined).
#' @param se SummarizedExperiment of one study
#' @param runs character, ORFik::runIDs() of the study experiment
#' @param study character, study id for messages
#' @return se without colData Run
#' @noRd
drop_counts_run_key <- function(se, runs, study) {
  cd <- SummarizedExperiment::colData(se)
  if (!("Run" %in% names(cd))) return(se)
  have <- as.character(cd$Run)
  ok <- is.na(have) | have == as.character(runs)
  if (length(have) != length(runs) || !all(ok))
    stop(study, ": count table Run column does not match the experiment runs (count table made from another experiment version)")
  cd$Run <- NULL
  SummarizedExperiment::colData(se) <- cd
  se
}

#' Give all SummarizedExperiments the same colData columns (missing ones as NA)
#' @param count_lists list of SummarizedExperiment
#' @return list, or NULL if nothing to harmonize
#' @noRd
harmonize_coldata_columns <- function(count_lists) {
  if (!all(vapply(count_lists, methods::is, logical(1), "SummarizedExperiment"))) return(NULL)
  cols <- lapply(count_lists, function(x) names(SummarizedExperiment::colData(x)))
  all_cols <- unique(unlist(cols))
  if (all(vapply(cols, function(x) identical(x, all_cols), logical(1)))) return(NULL)
  lapply(count_lists, function(x) {
    cd <- SummarizedExperiment::colData(x)
    for (cl in setdiff(all_cols, names(cd))) cd[[cl]] <- rep(NA, nrow(cd))
    SummarizedExperiment::colData(x) <- cd[, all_cols, drop = FALSE]
    x
  })
}

#' cbind a list of SummarizedExperiments, with a useful error on mismatch
#'
#' On the happy path, identical to `do.call(BiocGenerics::cbind, count_lists)`.
#' On failure (mismatched row counts), reports exactly which named
#' elements' `nrow()` differ from the majority, instead of a generic
#' cbind error.
#' @param count_lists named list of SummarizedExperiment (or similar) objects
#' @return the cbind'd object
#' @noRd
safe_se_cbind <- function(count_lists) {
  check_count_rownames(count_lists)
  out <- try(do.call(BiocGenerics::cbind, count_lists), silent = TRUE)

  if (!inherits(out, "try-error")) {
    return(out)
  }
  # Count tables made before / after ORFik added Run to colData differ in colData columns: fill with NA and retry
  harmonized <- harmonize_coldata_columns(count_lists)
  if (!is.null(harmonized)) {
    out <- try(do.call(BiocGenerics::cbind, harmonized), silent = TRUE)
    if (!inherits(out, "try-error")) return(out)
  }

  nr <- sapply(count_lists, nrow)
  tab <- sort(table(nr), decreasing = TRUE)
  common_nrow <- as.integer(names(tab)[1])

  bad <- which(nr != common_nrow)

  msg <- paste0(
    "cbind failed: row ranges are not compatible.\n",
    "Most common nrow: ", common_nrow, "\n",
    "Non-matching elements:\n",
    paste(
      paste0(
        names(count_lists)[bad], "(", bad, ")",
        " -> nrow=", nr[bad]
      ),
      collapse = "\n"
    )
  )

  stop(msg, call. = FALSE)
}

#' Stop when count tables of equal or unequal size have different rows
#'
#' Count tables made on different annotation caches (e.g. before / after ORFik
#' leaves out transcripts wrapping the origin of a circular sequence) must not be
#' column-bound: names the studies whose row names differ from the majority.
#' @param count_lists named list of SummarizedExperiment (or similar) objects
#' @return invisible TRUE, or an error naming the stale elements
#' @noRd
check_count_rownames <- function(count_lists) {
  rn <- lapply(count_lists, rownames)
  if (length(rn) < 2 || any(vapply(rn, is.null, logical(1)))) return(invisible(TRUE))
  keys <- vapply(rn, function(x) paste(x, collapse = "\r"), character(1))
  if (length(unique(keys)) == 1) return(invisible(TRUE))
  ref <- rn[[which(keys == names(sort(table(keys), decreasing = TRUE))[1])[1]]]
  bad <- which(keys != paste(ref, collapse = "\r"))
  lab <- if (is.null(names(count_lists))) as.character(bad) else names(count_lists)[bad]
  detail <- vapply(bad, function(i) {
    miss <- setdiff(ref, rn[[i]]); extra <- setdiff(rn[[i]], ref)
    paste0(" nrow=", length(rn[[i]]), ", missing ", length(miss), ", extra ", length(extra),
           if (length(miss) + length(extra) == 0) " (same rows, other order)" else "",
           if (length(extra)) paste0(" e.g. ", paste(head(extra, 3), collapse = ", ")) else "",
           if (length(miss)) paste0(" missing e.g. ", paste(head(miss, 3), collapse = ", ")) else "")
  }, character(1))
  stop("cbind refused: count tables have different rows than the majority (nrow=", length(ref), ").\n",
       paste0(lab, ":", detail, collapse = "\n"),
       "\nFix: recount these studies on the current annotation cache (reset their pcounts flag).",
       call. = FALSE)
}

#' Merge all studies per organism
#'
#' Collected
#' @inheritParams run_pipeline
#' @param path_suffix character, default "". Add suffix to saved experiment name,
#'  like a date to seperate version.
#' @param done_experiments named character vector, default:
#' step_is_done_pipelines(config, "pcounts", pipelines). Set of experiments to merge
#' per species.
#' @param done_organisms Scientific name (e.g. Homo sapiens), which organisms to run merging for, default
#' unique(names(done_experiments))
#' @param exclude_inhibitors character, default NULL (whole-study pools). INHIBITOR values (from
#'  config$complete_metadata) to leave out of the master, matched as "_"-separated tokens, e.g.
#'  c("harr", "ltm", "lactim") keeps initiation-drug libraries (also "chx_harr") out of the pooled elongation track.
#'  Mixed studies then contribute per-sample P-shifted files; a merge_manifest.csv (included/excluded runs) is
#'  written to the master directory.
#'  A successful organism merge also writes merge_input_files.csv with the actual
#'  input paths, mapper mode, size and UTC modification time. A study-level pool
#'  appears as one input file and does not by itself enumerate its constituent runs.
#' @param parallel_mappers logical, default TRUE. Merge and convert the all- and unique-mapper tracks in parallel
#'  (forked processes; about twice the peak memory of one branch) and run bigWig, both strands and the count-table
#'  regions concurrently. FALSE gives the sequential order; the output files are identical.
#' @param merge_filter NULL (default: today's mergeLibs call) or a list opting an over-cap RNA master into the
#'  ORFik fold rescue, e.g. \code{list(filter_method = "fold", remove_softclips = TRUE, fold_engine = "units",
#'  scratch = "/home/rstudio/livemount/ssd/tmp/<job>")}. Applied only when \code{libtype_to_merge == "RNA"} and the
#'  summed input rows of a mapper branch exceed \code{2^31 - 2}; otherwise ignored (with a message), so Ribo-seq,
#'  disome, SSU and RNA masters under the cap keep the default call. \code{scratch} becomes filter_tmpdir
#'  (per mapper subfolder); the master folder is the fallback scratch.
#' @return invisible(NULL)
#' @export
#' @examples
#' #config <- pipeline_config()
#' # Elongation master without initiation-drug libraries:
#' # pipeline_merge_org(config, exclude_inhibitors = c("harr", "ltm", "lactim"))
#'
pipeline_merge_org <- function(config, pipelines = pipeline_init_all(config, only_complete_genomes = TRUE,
                                                                     gene_symbols = FALSE),
                               done_experiments = step_is_done_pipelines(config, "pcounts", pipelines),
                               done_organisms = sort(unique(names(done_experiments))),
                               libtype_to_merge = libtype_long_to_short(config$preset),
                               suffix = "",
                               out_dir_base = config$config["bam"],
                               exclude_inhibitors = NULL, parallel_mappers = TRUE, merge_filter = NULL) {
  message("- Merge all samples per organism")
  done_organisms <- unique(done_organisms)
  stopifnot(length(names(done_experiments)) > 0)
  if (!is.null(input_overlay_dir()) && length(exclude_inhibitors)) stop("exclude_inhibitors cannot be combined with an input overlay")
  done_experiments <- overlay_keep_studies(done_experiments)
  for (org in done_organisms) {
    exps_species <- done_experiments[names(done_experiments) == org]
    message("-- Organism: ", org, " (", length(exps_species), " studies)")
    df_list <- lapply(done_experiments[names(done_experiments) == org], function(e)
      read.experiment(e, validate = F)[1,])
    stopifnot(length(df_list) > 0)
    df <- do.call(rbind, df_list)
    df <- df[df$libtype == libtype_to_merge,]
    df_raw <- df

    # Overwrite default paths to merged
    libtype_df <- libraryTypes(df)
    df <- update_path_per_sample(df, libtype_df, libtype_to_merge = libtype_to_merge)

    exp_name <- organism_merged_exp_name(org)
    if (libtype_df != "RFP") exp_name <- paste0(exp_name, "_", libtype_df)
    exp_name <- paste0(exp_name, suffix)

    out_dir <- file.path(out_dir_base, exp_name)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    # A previous inventory must not describe a merge that has just failed.
    inventory_path <- file.path(out_dir, "merge_input_files.csv")
    if (file.exists(inventory_path) && !file.remove(inventory_path))
      stop("Cannot remove stale merge input inventory: ", inventory_path)
    input_inventory <- list()
    sel <- NULL
    if (length(exclude_inhibitors)) {
      sel <- merge_org_select_samples(exps_species, config, libtype_to_merge, exclude_inhibitors)
      dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
      fwrite(sel$manifest, file.path(out_dir, "merge_manifest.csv"))
    }
    # The all- and unique-mapper branches are independent: merge both (in parallel), create the experiment, then
    # build both branches' formats (in parallel). Outputs are identical to the former sequential order.
    merge_df <- if (is.null(sel)) df else sel$df
    merge_names <- if (is.null(sel)) bamVarName(merge_df, skip.libtype = FALSE) else paste0("input_", seq_len(nrow(sel$df)))
    paths <- list()
    if (config$all_mappers)
      paths$all <- if (is.null(sel)) filepath(df, "default", base_folders = libFolder(df, mode = "all")) else sel$paths_all
    if (config$split_unique_mappers) {
      paths$unique <- if (is.null(sel)) {
        df_unique <- df_raw
        uniqueMappers(df_unique) <- TRUE
        df_unique <- update_path_per_sample(df_unique, libtype_df, libtype_to_merge = libtype_to_merge)
        stopifnot(all(grepl("unique", filepath(df_unique, "default"))))
        filepath(df_unique, "default", base_folders = libFolder(df_unique, mode = "all"))
      } else sel$paths_unique
      if (!config$all_mappers) stop("split_unique_mappers needs all_mappers (the merged experiment is created from the all-mapper track)")
    }
    if (!is.null(input_overlay_dir())) {
      merged_exps <- unname(unlist(exps_species))[vapply(df_list, function(d) d$libtype[1] == libtype_to_merge, NA)]
      for (mp in names(paths)) paths[[mp]] <- overlay_pools(paths[[mp]], merged_exps, mp)
      file.copy(file.path(input_overlay_dir(), "excluded_runs.tsv"), out_dir, overwrite = TRUE)
    }
    for (mp in names(paths)) input_inventory[[mp]] <- merge_input_file_inventory(paths[[mp]], mp)
    out_dirs <- c(all = out_dir, unique = file.path(out_dir, "unique_mappers"))
    message("--- Merging ", paste(names(paths), collapse = " + "), " mappers", if (parallel_mappers && length(paths) > 1) " (in parallel)")
    run_forked(lapply(setNames(names(paths), names(paths)), function(mp) function() {
      extra <- merge_filter_args(merge_filter, libtype_to_merge, paths[[mp]], mp, out_dirs[[mp]])
      if (!is.null(extra$fold_engine)) {
        old <- options(ORFik.ofst_fold_engine = extra$fold_engine); on.exit(options(old), add = TRUE)
        extra$fold_engine <- NULL
      }
      do.call(ORFik::mergeLibs, c(list(merge_df, out_dirs[[mp]], "all", "default", FALSE, paths = paths[[mp]],
                                       lib_names_full = merge_names, filter_chunk_rows = 5e8), extra))
    }),
      parallel = parallel_mappers && length(paths) > 1)
    if (length(paths)) {
      df_merged <- make_merged_experiment(merge_df[1, ], exp_name, out_dir)
      formats <- list(all = function() make_additional_formats_internal(df_merged[1, ], parallel = parallel_mappers))
      if (!is.null(paths$unique)) {
        df_unique_merged <- df_merged; uniqueMappers(df_unique_merged) <- TRUE
        stopifnot(identical(normalizePath(libFolder(df_unique_merged)), normalizePath(out_dirs[["unique"]])))
        formats$unique <- function() make_additional_formats_internal(df_unique_merged[1, ], parallel = parallel_mappers)
      }
      # ofst_derive (ORFik) is OpenMP: in a child forked after this process used OpenMP (fst, data.table) libgomp
      # waits forever for the parent's pool threads (all threads in futex_wait, 0% CPU). The one-pass derive runs
      # multi-threaded itself, so the branches then run one after the other here; the fallback steps still fork.
      run_forked(formats, parallel = parallel_mappers && length(formats) > 1 && !derive_master_available())
    }
    if (length(input_inventory)) {
      inventory <- rbindlist(input_inventory, use.names = TRUE)
      now <- merge_input_file_inventory(inventory$path, inventory$mapper)
      if (!identical(inventory, now)) stop("Merge inputs changed while merging ", exp_name,
                                           "; input inventory was not written")
      write_csv_atomic(inventory, inventory_path)
    }
  }
  # RiboCrypt Ortholog view index: rebuild organisms whose merged tracks changed (never fails this step)
  if (suffix == "" && !length(exclude_inhibitors)) refresh_ortholog_species_index(done_organisms, config)
  return(invisible(NULL))
}

#' Snapshot the actual input files of an organism merge
#' @noRd
merge_input_file_inventory <- function(paths, mapper) {
  paths <- normalizePath(as.character(paths), winslash = "/", mustWork = TRUE)
  info <- file.info(paths)
  if (anyNA(info$size) || anyNA(info$mtime) || any(info$isdir))
    stop("Cannot stat all organism merge input files")
  data.table(mapper = rep_len(mapper, length(paths)), path = paths,
             size_bytes = as.numeric(info$size),
             modified_utc = format(info$mtime, "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC"))
}

#' Select organism-master inputs, leaving out samples by inhibitor
#'
#' Studies without excluded samples contribute their whole-study pool (pshifted_merged/<libtype>.ofst), studies where
#' every sample is excluded are dropped, and mixed studies contribute the per-sample P-shifted files of the retained
#' samples. Inhibitors come from config$complete_metadata (Run -> INHIBITOR).
#' @param exps named character, study experiment names of one organism
#' @param config pipeline config
#' @param libtype_to_merge library type, e.g. "RFP"
#' @param exclude_inhibitors character, INHIBITOR tokens to leave out, matched as "_"-separated tokens
#'  (so "harr" also removes "chx_harr"), e.g. c("harr", "ltm", "lactim")
#' @return list(df, paths_all, paths_unique, manifest)
#' @noRd
merge_org_select_samples <- function(exps, config, libtype_to_merge, exclude_inhibitors) {
  meta <- fread(config$complete_metadata, select = c("Run", "INHIBITOR"))
  rows <- list(); pa <- character(); pu <- character(); man <- list()
  for (e in unname(exps)) {
    d <- read.experiment(e, validate = FALSE)
    d <- d[d$libtype == libtype_to_merge, ]
    if (nrow(d) == 0) next
    runs <- ORFik::runIDs(d)
    inh <- meta$INHIBITOR[match(runs, meta$Run)]
    inh[is.na(inh)] <- ""
    drop <- vapply(strsplit(tolower(inh), "_", fixed = TRUE), function(t) any(t %in% tolower(exclude_inhibitors)), logical(1))
    mode <- if (!any(drop)) "study_pool" else if (all(drop)) "excluded_study" else "per_sample"
    man[[e]] <- data.table(experiment = e, Run = runs, INHIBITOR = inh, included = !drop, input = mode)
    if (mode == "excluded_study") next
    if (mode == "study_pool") {
      r <- d[1, ]
      du <- r; uniqueMappers(du) <- TRUE
      pool <- function(x) file.path(libFolder(x, mode = "all"), "pshifted_merged", paste0(libtype_to_merge, ".ofst"))
      rows[[e]] <- r; pa <- c(pa, pool(r)); pu <- c(pu, pool(du))
    } else {
      r <- d[!drop, ]
      du <- r; uniqueMappers(du) <- TRUE
      rows[[e]] <- r
      pa <- c(pa, filepath(r, "pshifted", base_folders = libFolder(r, mode = "all")))
      pu <- c(pu, filepath(du, "pshifted", base_folders = libFolder(du, mode = "all")))
    }
  }
  if (!length(rows)) stop("No inputs left after excluding inhibitors: ", paste(exclude_inhibitors, collapse = ", "))
  df <- do.call(rbind, unname(rows))
  df@listData$rep <- seq_len(nrow(df))
  man <- rbindlist(man)
  stopifnot(length(pa) == nrow(df), length(pu) == nrow(df), grepl("unique_mappers", pu))
  missing <- c(pa[!file.exists(pa)], pu[!file.exists(pu)])
  if (length(missing)) stop("Missing master inputs: ", paste(head(missing, 10), collapse = ", "))
  message("--- Inputs: ", sum(man[, any(input == "study_pool"), by = experiment]$V1), " study pools, ",
          uniqueN(man[input == "per_sample"]$experiment), " studies per sample (", sum(man$input == "per_sample" & man$included),
          " samples), ", uniqueN(man[input == "excluded_study"]$experiment), " studies excluded; ",
          sum(!man$included), " samples left out")
  list(df = df, paths_all = pa, paths_unique = pu, manifest = man)
}

#' Convert library type from long name to short name
#' @param long a character of long names
#' @return a character of short names
#' @export
libtype_long_to_short <- function(long) {
  short <- long
  short[long == "Ribo-seq"] <- "RFP"
  short[long == "RNA-seq"] <- "RNA"
  return(short)
}

#' Convert library type from short name to long name
#' @param short a character of short names
#' @return a character of long names
#' @export
libtype_short_to_long <- function(short) {
  long <- short
  long[long == "RFP"] <- "Ribo-seq"
  long[long == "RNA"] <-  "RNA-seq"
  return(long)
}

#' Allowed LibraryStrategy values
#' @return fixed character vector
#' @noRd
library_strategies_allowed <- function() {
  c("RNA-Seq", "Ribo-seq","ssRNA-seq", "ncRNA-Seq", "miRNA-Seq", "OTHER")
}

#' Make additional formats for an experiment
#'
#' Creates a new experiment and new file formats.
#' This is used for custom merge experiments mostly like all samples
#' per organism.
#' @param df_ref an ORFik experiment with only 1 libtype, giving info for new.
#' @param exp_name name of experiment to be made
#' @param out_dir_exp folder path, where study files are found.
#' @return invisible(NULL)
#' @export
make_additional_formats <- function(df_ref, exp_name, out_dir_exp) {
  df <- make_merged_experiment(df_ref, exp_name, out_dir_exp)
  return(make_additional_formats_internal(df))
}

#' Create the experiment of a merged track (one library per mapper folder) and read it back
#' @inheritParams make_additional_formats
#' @return the experiment
#' @noRd
make_merged_experiment <- function(df_ref, exp_name, out_dir_exp) {
  message(exp_name)
  stopifnot(is(df_ref, "experiment"))
  libtype_df_ref <- libraryTypes(df_ref)
  stopifnot(length(libtype_df_ref) == 1)
  create.experiment(out_dir_exp, exper = exp_name,
                    txdb = df_ref@txdb,
                    libtype = libtype_df_ref,  fa = df_ref@fafile,
                    organism = organism(df_ref))
  read.experiment(exp_name, output.env = new.env())
}

#' Make additional formats for an experiment
#'
#' With pre-created experiment
#' @param df_ref an ORFik experiment
#' @return invisible(NULL)
#' @export
make_additional_formats_internal <- function(df, libtype_df_ref =
                                               identical(libraryTypes(df), "RFP"),
                                             parallel = TRUE) {
  if (libtype_df_ref) {
    message("- covRle & Bigwig method: ORFik (5' ends)")

  } else {
    message("- covRle & Bigwig method: full read")
  }
  # One pass over the sorted P-site table (ORFik::ofst_derive): covRleList, covRle, bigWig and count tables, files
  # identical to the separate steps below, which stay as the fallback (older ORFik, non-point data, option off)
  if (libtype_df_ref && derive_master_formats(df)) {
    suppressWarnings(remove.experiments(df))
    return(invisible(NULL))
  }
  if (!(libtype_df_ref && make_point_covrle(df))) convert_to_covRleList(df)
  # bigWig and the count tables only read the covRle: run them concurrently (outputs identical to the serial order)
  # Count tables: RFP (P sites) count the covRle (= P-site counts); RNA masters count READS (score-weighted ofst rows,
  # each read once per transcript it overlaps, as the study tables since 715aeb7), not full-read base coverage
  # (D00b, 2026-12-02): row chunks of the master OFST, summed (count_ofst_reads()).
  counts <- if (libtype_df_ref) {
    function() ORFik::countTable_regions(df, lib.type = "cov", forceRemake = TRUE,
                                         BPPARAM = if (parallel) BiocParallel::MulticoreParam(4, exportglobals = FALSE, log = FALSE)
                                                   else SerialParam())
  } else function() count_regions_by_library(df, lib.type = "ofst",
                                              chunk_BPPARAM = if (parallel) BiocParallel::MulticoreParam(4, exportglobals = FALSE, log = FALSE)
                                                              else SerialParam())
  run_forked(list(bigwig = function() master_bigwig(df, parallel = parallel), counts = counts), parallel = parallel)
  suppressWarnings(remove.experiments(df))
  return(invisible(NULL))
}

#' All derived formats of a one-library P-site master in one pass
#'
#' Calls ORFik's \code{ofst_derive_experiment()} (ORFik >= 1.29.17), which writes cov_RLE_List, cov_RLE,
#' bigwig/<lib>_forward/_reverse.bigWig and QC_STATS/countTable_<region> from one read of the point OFST table:
#' the same files as make_point_covrle() + master_bigwig() + countTable_regions(lib.type = "cov").
#' Set \code{options(massiveNGSpipe.ofst_derive = FALSE)} to use the separate steps. Threads: chosen per call
#' by \code{derive_threads_dynamic()} from the idle CPUs and free memory (a fixed \code{ORFik.derive_threads}
#' option overrides it).
#' @param df an ORFik experiment of point OFST libraries: a merged master (one library) or group tracks (one library per
#'  group; ORFik >= 1.29.25 derives each library in one pass and binds the count tables, older ORFik returns FALSE)
#' @return TRUE if all files were written, FALSE when the caller must run the separate steps (option off, ORFik
#'  without ofst_derive, several libraries on ORFik < 1.29.25, not sorted point data, unstranded, or an error)
#' @noRd
derive_master_formats <- function(df) {
  if (!derive_master_available() || nrow(df) < 1) return(FALSE)
  if (nrow(df) > 1 && utils::packageVersion("ORFik") < "1.29.25") return(FALSE)
  derive <- utils::getFromNamespace("ofst_derive_experiment", "ORFik")
  # OpenMP teams of > 1 thread deadlock in a forked child (libgomp is not fork-safe): one thread there
  th <- if (in_forked_child()) 1L else derive_threads_dynamic()
  old_opt <- options(ORFik.derive_threads = th); on.exit(options(old_opt), add = TRUE)
  t0 <- Sys.time()
  res <- tryCatch(derive(df), error = function(e) {
    warning("ofst_derive failed (", conditionMessage(e), "), using the separate steps", call. = FALSE)
    FALSE
  })
  if (isFALSE(res)) return(FALSE)
  message("- covRle, covRleList, bigWig & count tables: one pass (ofst_derive, ", th, " threads, ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  TRUE
}

#' TRUE when the one-pass ofst_derive path is enabled and the loaded ORFik has it
#' @noRd
derive_master_available <- function() {
  isTRUE(getOption("massiveNGSpipe.ofst_derive", TRUE)) &&
    !is.null(tryCatch(utils::getFromNamespace("ofst_derive_experiment", "ORFik"), error = function(e) NULL))
}

#' TRUE inside a process forked by parallel::mcparallel / mclapply / BiocParallel::MulticoreParam
#' @noRd
in_forked_child <- function() {
  isTRUE(tryCatch(utils::getFromNamespace("isChild", "parallel")(), error = function(e) FALSE))
}

#' Thread count for ofst_derive that keeps the server responsive
#'
#' A fixed \code{options(ORFik.derive_threads = n)} wins. Otherwise: idle CPUs (cores minus the 1-min load
#' average), capped by free memory above a reserve (MemAvailable - \code{massiveNGSpipe.mem_reserve_gb}, default 80,
#' at \code{massiveNGSpipe.derive_gb_per_thread}, default 2 GB per thread; ~30 GB peak at 16 threads on human),
#' with a floor of \code{massiveNGSpipe.derive_min_threads} (default 4) on a busy host unless memory is short,
#' bounded to 1..16. Where /proc is unavailable it falls back to data.table's thread count.
#' @return integer thread count
#' @noRd
derive_threads_dynamic <- function(snapshot = NULL) {
  fixed <- getOption("ORFik.derive_threads", NULL)
  if (!is.null(fixed)) return(resource_threads("ofst_derive", max(1L, as.integer(fixed)), cores_per_worker = 0,
                                               per_worker_gb = NA, snapshot = snapshot))
  # one formula (R/resources.R): idle CPUs, MemAvailable above the reserve, floor 4, max 16, + resource mode cap
  as.integer(resource_threads("ofst_derive", 16L, per_worker_gb = getOption("massiveNGSpipe.derive_gb_per_thread", 2),
                              min = getOption("massiveNGSpipe.derive_min_threads", 4L), snapshot = snapshot))
}

#' bigWig of a master from its covRle; one-library masters write forward and reverse strand concurrently,
#' multi-library experiments (group tracks) go through convert_to_bigWig()
#'
#' Same files as \code{convert_to_bigWig(df, in_files = filepath(df, "cov"))}: <lib>_forward.bigWig and
#' <lib>_reverse.bigWig for stranded data, <lib>.bigWig otherwise.
#' @noRd
master_bigwig <- function(df, parallel = TRUE) {
  in_file <- filepath(df, "cov")
  # Group tracks (all_cell_lines etc.) hold several libraries: use the general converter (pre-e20ccd4 path)
  if (length(in_file) != 1) return(convert_to_bigWig(df, in_files = in_file))
  out_dir <- file.path(libFolder(df), "bigwig"); dir.create(out_dir, showWarnings = FALSE)
  file <- file.path(out_dir, ORFik:::remove.file_ext(basename(in_file)))
  x <- fimport(in_file)
  stranded <- strandMode(x) && ORFik:::rna_strand_resolve(in_file) != "unstranded"
  if (!stranded) return(convert_to_bigWig(df, in_files = in_file))
  # The RleList is written directly: byte-identical to export.bw(GRanges(<RleList>)) (md5 checked) without building
  # a GRanges of every run first. The C writer (zlib) is ~85% of the time, so the two strands run concurrently.
  run_forked(list(forward = function() rtracklayer::export.bw(f(x), paste0(file, "_forward.bigWig")),
                  reverse = function() rtracklayer::export.bw(r(x), paste0(file, "_reverse.bigWig"))),
             parallel = parallel)
  invisible(NULL)
}

#' Run independent functions in forked processes (or in sequence) and fail if any failed
#' @param funs named list of functions without arguments
#' @param parallel logical, FALSE runs them in order in this process
#' @param timeout seconds to wait for all children (option \code{massiveNGSpipe.fork_timeout}, default Inf =
#'  wait forever). On timeout the children and their descendants are killed and an error is raised, so a fork
#'  deadlock fails instead of hanging.
#' @return list of results
#' @noRd
run_forked <- function(funs, parallel = TRUE, timeout = getOption("massiveNGSpipe.fork_timeout", Inf)) {
  if (!parallel || .Platform$OS.type == "windows") return(lapply(funs, function(f) f()))
  # results are wrapped in a list so that a function returning NULL is not mistaken for a killed process
  jobs <- lapply(funs, function(f) parallel::mcparallel(list(f()), mc.set.seed = FALSE))
  if (is.finite(timeout)) {
    pids <- vapply(jobs, function(j) as.integer(j$pid), integer(1))
    res <- vector("list", length(jobs)); names(res) <- names(funs); got <- logical(length(jobs))
    deadline <- Sys.time() + timeout
    while (!all(got)) {
      left <- as.numeric(difftime(deadline, Sys.time(), units = "secs"))
      if (left <= 0) {
        kill_process_trees(pids[!got])
        # read the closed pipes so that parallel forgets the killed children
        tryCatch(suppressWarnings(parallel::mccollect(jobs[!got], wait = TRUE)), error = function(e) NULL)
        for (p in pids) tryCatch(suppressWarnings(sys::exec_status(p, wait = TRUE)), error = function(e) NULL)
        reap_zombie_children()
        stop("forked job '", names(funs)[!got][1], "' did not finish within ", timeout,
             " s (killed; fork deadlock?)")
      }
      r <- parallel::mccollect(jobs[!got], wait = FALSE, timeout = min(left, 2))
      for (p in names(r)) { i <- match(as.integer(p), pids); res[i] <- list(r[[p]]); got[i] <- TRUE }
    }
  } else res <- lapply(jobs, function(j) parallel::mccollect(j, wait = TRUE)[[1]])
  # mccollect does not reap after a callr call in this process, and it returns once the result is read, possibly
  # before the child has exited: wait for our own children (ECHILD = already reaped), then reap any others
  for (j in jobs) tryCatch(suppressWarnings(sys::exec_status(j$pid, wait = TRUE)), error = function(e) NULL)
  reap_zombie_children()

  died <- vapply(res, is.null, logical(1)); failed <- vapply(res, inherits, logical(1), "try-error")
  if (any(died)) stop("forked job '", names(funs)[died][1], "' died without a result (killed or out of memory?)")
  if (any(failed)) stop("forked job '", names(funs)[failed][1], "' failed: ", as.character(res[failed][[1]]))
  lapply(res, `[[`, 1)
}

#' covRle + covRleList of a P-site master track straight from its OFST table
#'
#' Uses ORFik's point-coverage builder when available (identical output to
#' convert_to_covRleList, without the GRanges import and per read length passes).
#' @param df an ORFik experiment (one or more libraries, e.g. group collections)
#' @return TRUE if the files were written, FALSE to use convert_to_covRleList
#' @noRd
make_point_covrle <- function(df) {
  builder <- tryCatch(utils::getFromNamespace(".convert_point_ofst_cov", "ORFik"), error = function(e) NULL)
  if (is.null(builder)) return(FALSE)
  # every library of the experiment (group collections have one per group): the point builder sums in double, the fallback
  # convert_to_covRleList overflows integer coverage on very large groups ("NAs produced by integer overflow")
  in_files <- filepath(df, "pshifted")
  out_dir <- file.path(libFolder(df)[1], "cov_RLE_List")
  out_dir_merged <- file.path(libFolder(df)[1], "cov_RLE")
  dir.create(out_dir, showWarnings = FALSE); dir.create(out_dir_merged, showWarnings = FALSE)
  done <- all(vapply(in_files, function(in_file) {
    lib_name <- ORFik:::remove.file_ext(basename(in_file))
    isTRUE(builder(in_file, file.path(out_dir, lib_name), file.path(out_dir_merged, lib_name), seqinfo(df), "qs"))
  }, logical(1)))
  if (done) message("- covRle & covRleList: built from point OFST table")
  done
}

#' Gather all modalities per organism into exp
#'
#' Using libtype modalities like Ribo-seq, RNA-seq, disome-seq, create
#' a new experiment. Only applies to organisms with > 1 modality completed.
#' @param all_exp data.table of all done experiment,
#'  default: list.experiments(validate = FALSE)
#' @param out_dir_base = ORFik::config()["bam"], will make directory internally
#' called name of exp (e.g. all_merged-Homo_sapiens_modalities)
#' @return invisible(NULL)
#' @export
#' @examples
#' all_exp <- list.experiments(validate = FALSE, pattern = "all_merged")
#' all_exp <- all_exp[organism == "Homo sapiens"]
#' pipeline_merge_org_modalities(all_exp[grep("04_oct_2024", name, invert = T)])
pipeline_merge_org_modalities <- function(all_exp = list.experiments(validate = FALSE, pattern = "all_merged"),
                                          out_dir_base = ORFik::config()["bam"]) {
  message("- All modalities per organism")
  candidates <- organism_merged_exp_name(unique(all_exp$organism))

  all_done <- all_exp[grep(paste(candidates, collapse = "|"), all_exp$name),]
  all_done <- all_done[!grepl("_modalities$", name),]
  modalities <- table(all_done$organism)
  done_organisms <- names(modalities[modalities > 1])
  for (org in done_organisms) {
    message("-- Organism: ", org)
    all_modalities_org <- all_done[organism == org,]
    df_list <- lapply(all_modalities_org$name, function(e)
      read.experiment(e, validate = F)[1,])
    df <- do.call(rbind, df_list)
    # Overwrite default paths to merged
    libtype_df <- unique(df$libtype)
    if (length(libtype_df) == 1) stop("Minimum 2 libtypes required for merge")
    if (any(libtype_df == "")) stop("Libtype of experiment must be defined!")
    if (length(libtype_df) != length(df$libtype)) {
      message("Here are the duplicates:")
      tab <- table(df$libtype)
      print(tab[tab > 1])
      stop("Organism have > 1 all_merged track of the same type")
    }
    exp_name <- organism_merged_modalities_exp_name(org)
    create.experiment(NULL, exper = exp_name,
                      txdb = df@txdb,
                      libtype = libtype_df, fa = df@fafile,
                      organism = org, files = df$filepath,
                      result_folder = file.path(out_dir_base, exp_name))
    message("--- Trying to load modalities experiment..")
    df <- read.experiment(exp_name)
    message("- Merging count tables")
    qc_folder <- QCfolder(df)
    regions <- c("mrna", "leaders", "cds", "trailers")
    dir.create(qc_folder, recursive = TRUE, showWarnings = FALSE)
    invisible(lapply(regions, function(region) {
      message("-- ", region)
      sum_exp <- do.call(BiocGenerics::cbind, lapply(seq(nrow(df)), function(i) {
        df_sub <- df[i,]
        df_sub@resultFolder <- libFolder(df[i,])
        countTable(df_sub, region = region, type = "summarized")
      }))
      save_RDSQS(sum_exp, file.path(qc_folder, paste0("countTable_", region, ".qs")))
    }))
  }
  message("Modalities done")
  return(invisible(NULL))
}

pipeline_merge_exp_modalities <- function(all_exp = list.experiments(validate = FALSE)) {
  message("- All modalities per organism")
  exp_name <- sub("-.*", "", all_exp$name)
  candidates <- !grepl("^all_|_modalities$", all_exp$name)

  all_done <- all_exp[candidates,]
  exp_name <- exp_name[candidates]
  all_done[, exp_short := exp_name]
  libtypes_per_exp <- all_done[, table(exp_short, organism)]
  libtypes_per_exp <- rowSums(libtypes_per_exp > 1)
  libtypes_per_exp <- libtypes_per_exp[libtypes_per_exp > 0]

  multi_modals <- names(libtypes_per_exp)
  all_done <- all_done[exp_short %in% multi_modals]
  for (exp in multi_modals) {
    message("-- Experiment: ", exp)
    all_modalities <- all_done[exp_short == exp,]
    df_list <- lapply(all_modalities$name, function(e)
      read.experiment(e, validate = F))
    df <- do.call(rbind, df_list)
    # Overwrite default paths to merged
    libtype_df <- unique(df$libtype)
    if (length(libtype_df) == 1) stop("Minimum 2 libtypes required for merge")
    if (any(libtype_df == "")) stop("Libtype of experiment must be defined!")
    author <- ifelse(is.null(df$author), "", df$author)
    org <- organism(df)
    exp_name <- paste0(exp, "_", gsub(" ", "_", tolower(org)), "_modalities")
    create.experiment("", exper = exp_name, author = author,
                      txdb = df@txdb, libtype = df$libtype, rep = df$rep,
                      condition = df$condition, stage = df$stage,
                      fraction = df$fraction, runIDs = runIDs(df),
                      fa = df@fafile, organism = org, files = df$filepath)
    df <- read.experiment(exp_name, output.env = new.env())
  }
  return(invisible(NULL))
}

# Extra mergeLibs arguments for an opted-in over-cap RNA master (see pipeline_merge_org(merge_filter)); empty list
# = today's call. Only RNA, only when the summed input rows exceed the 32-bit row cap.
merge_filter_args <- function(merge_filter, libtype, paths, mapper, out_dir, cap = 2^31 - 2) {
  if (is.null(merge_filter)) return(list())
  if (!identical(libtype, "RNA")) {
    message("merge_filter ignored: only RNA masters opt in (libtype ", libtype, ")")
    return(list())
  }
  rows <- sum(vapply(paths, function(p) as.double(fst::metadata_fst(p)$nrOfRows), 0))
  if (rows <= cap) {
    message("merge_filter ignored for ", mapper, " mappers: ", format(rows, big.mark = ","), " input rows <= cap")
    return(list())
  }
  allowed <- c("filter_method", "remove_softclips", "fold_engine", "scratch", "filter_seed", "max_filter_score")
  bad <- setdiff(names(merge_filter), allowed)
  if (length(bad)) stop("merge_filter: unknown fields ", paste(bad, collapse = ", "))
  extra <- merge_filter[intersect(names(merge_filter), setdiff(allowed, "scratch"))]
  if (!is.null(merge_filter$scratch)) {
    tmp <- file.path(merge_filter$scratch, mapper)
    dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
    extra$filter_tmpdir <- tmp
    extra$filter_fallback_dir <- out_dir
  }
  message("merge_filter applied for ", mapper, " mappers (", format(rows, big.mark = ","), " input rows): ",
          paste(names(extra), unlist(lapply(extra, as.character)), sep = "=", collapse = ", "))
  extra
}
