# Collection product "depletion_oligos": the depletion oligo tables (R/qc_oligos.R) of every RFP collection, also small
# ones, in <collection>/QC/. Read by RiboCrypt (R/qc_depletion_oligos.R).
#
# Two cache levels: (a) the product driver skips the collection when the Runs, the collapsed files, the fastp reports,
# the adapter tables, the references, the parameters and OLIGO_PRODUCT_VERSION are unchanged (nothing is read);
# (b) otherwise only new or changed libraries are read and only unknown sequences are aligned (R/oligo_cache.R).
# Collections without a usable rRNA reference or library are skipped with the reason in QC/oligo_status.json.
# Viruses (coronavirus collections): skipped, the genome has no rRNA; their rRNA reads come from the host cells.
# Host x construct collections: the rRNA of the host is used.

OLIGO_PRODUCT_VERSION <- 1L

oligo_product_parameters <- function() list(top_n = 5000L, rpf_lengths = 25:35, min_share = 1e-3, n_overrepresented = 10L,
                                            n_peaks_by_study = 100L)

#' Parameters that decide staleness: the exclusions only when used, so that tables built without them stay fresh
#' @noRd
oligo_ctx_parameters <- function(ctx) {
  p <- oligo_product_parameters()
  excluded <- oligo_ctx_excluded(ctx)
  if (length(excluded)) p$exclude_runs <- paste(excluded, collapse = ",")
  if (oligo_old_collapsed_mode() == "exclude") p$old_collapsed <- "exclude"
  p
}

oligo_ctx_excluded <- function(ctx) oligo_excluded_runs(getOption("massiveNGSpipe.oligo_exclude_runs"), ctx$runs)

#' Libraries of a product context without the excluded Runs (synthetic contexts: study folders next to the collection folder)
#' @noRd
oligo_ctx_libraries <- function(ctx) {
  lib <- if (!is.null(ctx$df)) oligo_libraries(ctx$df) else
    data.table(Run = ctx$runs, study_dir = file.path(dirname(ctx$dir), ctx$study), study = ctx$study)
  lib[!(Run %in% oligo_ctx_excluded(ctx))]
}

#' Cache folder of a collection, see ?oligo_cache
#' @noRd
oligo_ctx_cache_dir <- function(ctx) {
  opt <- getOption("massiveNGSpipe.oligo_cache_dir")
  if (!is.null(opt)) return(path.expand(opt))
  sub_dir <- file.path("qc_cache", "depletion_oligos")
  if (!is.null(ctx$qc_file)) return(file.path(dirname(path.expand(ctx$qc_file)), sub_dir))
  project <- file.path(dirname(dirname(ctx$dir)), "NGS_pipeline")
  if (!startsWith(ctx$name, "local") && dir.exists(project)) return(file.path(project, sub_dir))
  collection_product_path(ctx, file.path("QC", ".oligo_cache"))
}

oligo_ctx_spec <- function(ctx) oligo_rrna_spec(ctx$organism, txdb = if (!is.null(ctx$df)) ctx$df@txdb,
                                                genome = if (!is.null(ctx$df)) ctx$df@fafile)

oligo_ctx_library_files <- function(ctx) {
  lib <- oligo_ctx_libraries(ctx)
  rbindlist(lapply(split(lib, lib$study_dir), function(x) oligo_library_files(x$study_dir[1L], x$Run)))
}

oligo_product_inputs <- function(ctx) {
  files <- oligo_ctx_library_files(ctx)
  lib <- oligo_ctx_libraries(ctx)
  # a new alignment can change the answer of the check
  logs <- if (oligo_old_collapsed_mode() == "exclude")
    unlist(lapply(split(lib, lib$study_dir), function(x) oligo_star_logs(x$study_dir[1L], x$Run)$star_log), use.names = FALSE)
  org <- oligo_reference_organism(ctx$organism)
  ref <- oligo_reference_dir(org)
  trna <- file.path(ref, "trna_qc", "v1", paste0(oligo_organism_folder(org), "_tRNA_qc_v1.fa"))
  c(files$collapsed[!is.na(files$collapsed)], files$report, logs[!is.na(logs)],
    file.path(unique(lib$study_dir), "trim", "adapter_barcode_table.csv"),
    oligo_ctx_spec(ctx)$files, trna, file.path(dirname(trna), "classes.tsv"),
    file.path(ref, c("tRNA.fasta", "gene_symbol_tx_table.fst", "biotype_per_gene.fst")),
    file.path(ref, "STAR_index", "contaminants_genomeDir", c("SA", "chrName.txt")))
}

#' Is there a library to read, or a stored one? Stops at the first study that has one
#' @noRd
oligo_any_library <- function(ctx) {
  lib <- oligo_ctx_libraries(ctx)
  if (any(file.exists(file.path(oligo_ctx_cache_dir(ctx), "libraries", paste0(unique(lib$study), ".qs2"))))) return(TRUE)
  for (x in split(lib, lib$study_dir)) {
    f <- oligo_library_files(x$study_dir[1L], x$Run)
    if (any(!is.na(f$collapsed) & !is.na(f$report_size))) return(TRUE)
  }
  FALSE
}

oligo_product_skip <- function(ctx) {
  reason <- oligo_ctx_spec(ctx)$reason
  if (!nzchar(reason) && !nrow(oligo_ctx_libraries(ctx))) return("every library is excluded")
  if (!nzchar(reason)) return(if (oligo_any_library(ctx)) "" else "no library has a collapsed read file and a fastp report")
  if (grepl("virus", ctx$organism, ignore.case = TRUE))
    return("virus: the genome has no rRNA; the rRNA reads come from the host cells, see the tables of the host organism")
  reason
}

#' Expected seconds of a build: libraries to read, sequences to align and the tables (measured 2026-12-30, 8 cores)
#' @noRd
oligo_product_estimate <- function(ctx, old, sig) {
  n <- length(ctx$runs)
  collapsed <- function(x) x[grepl("collapsed_trimmed_", basename(x$path)), ]
  changed <- if (!is.null(old$inputs)) {
    now <- collapsed(sig$inputs); before <- collapsed(old$inputs)
    sum(!paste(now$path, now$size, now$mtime) %in% paste(before$path, before$size, before$mtime))
  } else {
    lib <- oligo_ctx_libraries(ctx)
    sum(!file.exists(file.path(oligo_ctx_cache_dir(ctx), "libraries", paste0(lib$study, ".qs2"))))
  }
  round(20 + 0.08 * n + 0.05 * changed)
}

oligo_product_build <- function(ctx, outputs) {
  cache <- oligo_ctx_cache_dir(ctx)
  workers <- as.integer(getOption("massiveNGSpipe.oligo_workers", 4L))
  bp <- if (workers > 1L) BiocParallel::MulticoreParam(workers, exportglobals = FALSE, log = FALSE) else BiocParallel::SerialParam()
  out <- do.call(oligo_candidates_build, c(list(oligo_ctx_libraries(ctx), collection = ctx$name, organism = ctx$organism,
    txdb = if (!is.null(ctx$df)) ctx$df@txdb, genome = if (!is.null(ctx$df)) ctx$df@fafile, work_dir = NULL,
    tmp_dir = file.path(cache, "tmp", paste0(ctx$name, "_", Sys.getpid())),
    excluded = oligo_ctx_excluded(ctx), old_collapsed = oligo_old_collapsed_mode(),
    threads = as.integer(getOption("massiveNGSpipe.oligo_threads", 4L)), BPPARAM = bp, cache_dir = cache),
    oligo_product_parameters()))
  oligo_write_tables(out, stats::setNames(outputs, names(OLIGO_FILES)))   # same order as outputs(ctx)
}

collection_product_register("depletion_oligos", overwrite = TRUE, version = OLIGO_PRODUCT_VERSION,
  description = "Depletion oligo candidates: rRNA fragment peaks with antisense oligos, adapters and overrepresented sequences (QC/oligo_*.csv)",
  outputs = function(ctx) stats::setNames(file.path("QC", OLIGO_FILES), names(OLIGO_FILES)),
  inputs = oligo_product_inputs,
  params = oligo_ctx_parameters,
  enabled = function(ctx) !is.null(ctx$organism) && !identical(gsub(" ", "_", ctx$organism), "all_species") &&
    (is.na(ctx$libtype) || identical(ctx$libtype, "RFP")),
  skip = oligo_product_skip, estimate = oligo_product_estimate, status_file = file.path("QC", "oligo_status.json"),
  # imports add files all day: a library file that changes during a build makes the next run stale, not this one fail
  strict_inputs = FALSE, small_collections = TRUE,
  builder = oligo_product_build)
