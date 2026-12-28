# fst count tables of collections (ORFik::countTable_fst_write): one gene of every library in
# milliseconds instead of loading QC_STATS/countTable_<region>.qs (human: 0.7-0.8 GB, 2-3 s warm,
# up to a minute cold). Written next to the qs tables as QC_STATS/countTable_fst/<region>/.
# Opt-in (non-breaking): config$count_fst = TRUE or options(massiveNGSpipe.count_fst = TRUE) makes
# pipeline_collection_org() write them after each qs table; collection_count_fst() converts the
# tables of an existing collection.
#
# Since ORFik 1.29.46 each region directory is a symlink to a generation under
# QC_STATS/countTable_fst/.ctfst_gen/<region>/, so a rewrite is published with one rename and a
# reader never sees a missing table. Copy a collection with "rsync -a" or "cp -a" (the relative
# link and the hidden generation store come along); a copy made with a tool that follows symlinks
# is a plain directory, which ORFik still reads and the next write turns back into a generation.
#
# Since ORFik 1.29.47 the directory also holds an empty lock file per region
# (QC_STATS/countTable_fst/.<region>.wlock): one writer at a time holds an flock(2) on it, and the
# kernel releases it when that process dies. It is never removed, and copying it along is harmless.
# The one swap that turns a plain directory back into a generation is the only step that can be
# left half done by a killed writer; a reader of a region in that state reads the pending data
# where it lies and says so, and ORFik::countTable_fst_recover(file.path(QCfolder(df),
# "countTable_fst"), region) finishes it (so does the next write of that region).
#
# Since ORFik 1.29.48 ORFik::countTable_fst_append() is disabled: a table is only ever written
# whole. When a collection gains libraries, its qs count table is rebuilt and this function writes
# the region again (a human region takes about a minute, and the new generation is published with
# one rename, so readers keep the whole old table until the new one is there). Nothing here ever
# appended, so nothing changes for the pipeline.
#
# Since ORFik 1.29.49 the manifest is format version 2 and a read is content-addressed: every file
# that is opened is checked against the digests the writer recorded (always its size and the
# xxhash64 of its first and last blocks, the index files whole), the manifest must name exactly
# the files that are there, and ORFik's index cache is keyed on the hash of those bytes rather
# than on sizes and mtimes. A table written by ORFik <= 1.29.48 is REFUSED on read with "rebuild
# it": run collection_count_fst(collection_dir) once per collection that already has fst tables
# (a human collection takes ~3 min for its four regions). A read of a human gene costs a few
# milliseconds more than it did (the hashes), which is what makes "the counts are right or the
# read errors" true for every case the five reviews probed.
#
# Since ORFik 1.29.50 a read also COPIES every file it parses to a private temporary file first
# (the bytes it hashes must be the bytes it parses: a review replaced an index file atomically
# between the two and got another library's counts). Two consequences for the pipeline: a read
# needs room for the largest file it opens - one gene chunk (18 MB at the default chunk_size,
# 4.5 MB at 512) or the whole ~1 GB column file of a library-layout read - and one gene of a
# 6827-library human collection costs 38 ms at chunk_size 2048 and 17 ms at 512 (it was 14 and
# 11 ms without the copy), so write big collections with chunk_size = 512. The format is
# unchanged (version 2): tables written by 1.29.49 are read by 1.29.50 and the other way round.
#
# Since ORFik 1.29.51 those copies are made BESIDE THE TABLE, on the drive that already holds it
# (<QC_STATS>/.ORFik_ctfst_snapshots_<user> for a table in <QC_STATS>/countTable_fst), and never
# in tempdir(): / and /tmp are shared by the OS and every container here, so nothing of this
# pipeline writes a gigabyte of scratch there (the same rule as group_tracks(), which stages
# beside its output). Nothing has to be configured for a read or for the read-back validation of
# a write; options(ORFik.ctfst_snapshot_dir = ) or ORFIK_CTFST_SNAPSHOT_DIR move the copies
# somewhere else, and a directory that is missing, not private or full is an error naming it and
# how much room the drive has, never a fall back to /tmp. Since ORFik 1.29.52 "private" covers
# EVERY directory above it as well, up to /: one that is group- or world-writable without the
# sticky bit, or that belongs to another user, is refused, because whoever may rename there could
# substitute the copy between the hash and the parse (the 02775 <user>:<user> data directories of
# this server pass: their group grants write to nobody but the owner). A read holds an flock(2) on
# a lock file inside every copy while it parses it, so a copy left behind by a KILLED reader is
# removed by the next read of that table by the same user straight away, and a copy another reader
# is using is never removed - not even when both readers run in containers where they have the
# same pid.

#' Are fst count tables wanted for this run?
#' @param config pipeline config (list) or NULL
#' @return logical(1)
#' @keywords internal
collection_count_fst_enabled <- function(config = NULL) {
  isTRUE(if (!is.null(config) && !is.null(config[["count_fst"]])) config[["count_fst"]] else
    getOption("massiveNGSpipe.count_fst", FALSE))
}

#' Does the loaded ORFik have the fst count table functions?
#' @keywords internal
collection_count_fst_available <- function() {
  exists("countTable_fst_write", envir = asNamespace("ORFik"), inherits = FALSE)
}

#' Transcript -> gene table of an annotation for the fst count tables
#' @param df ORFik experiment or NULL
#' @param reference_dir references/<organism> or NULL (newest ORFik_optimized/*_txLengths.fst)
#' @return data.table(tx_name, gene_id) or NULL
#' @keywords internal
collection_count_fst_genes <- function(df = NULL, reference_dir = NULL) {
  tl <- NULL
  if (!is.null(df)) tl <- tryCatch(ORFik::optimizedTranscriptLengths(df, TRUE, TRUE), error = function(e) NULL)
  if (is.null(tl) && !is.null(reference_dir)) {
    cand <- Sys.glob(file.path(reference_dir, "ORFik_optimized", "*_txLengths.fst"))
    if (length(cand)) tl <- fst::read_fst(cand[which.max(file.mtime(cand))], columns = c("tx_name", "gene_id"))
  }
  if (is.null(tl)) return(NULL)
  data.table::as.data.table(tl)[, c("tx_name", "gene_id"), with = FALSE]
}

#' Write the fst count table of one region (never fails the caller)
#'
#' @param count_table SummarizedExperiment (the collection table just saved) or path to its qs
#' @param qc_dir the collection's QC_STATS folder
#' @param region region name
#' @param genes data.frame(tx_name, gene_id) or NULL
#' @param source path of the qs table recorded in the manifest
#' @return the manifest, or NULL with a warning when ORFik lacks the functions or the write failed
#' @keywords internal
collection_write_count_fst <- function(count_table, qc_dir, region, genes = NULL, source = NULL) {
  if (!collection_count_fst_available()) {
    warning("fst count tables need ORFik >= 1.29.44 (countTable_fst_write); skipped ", region, call. = FALSE)
    return(NULL)
  }
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch(ORFik::countTable_fst_write(count_table, file.path(qc_dir, "countTable_fst"), region,
                                              gene_ids = genes, source = source),
                  error = function(e) {
                    # the qs table is already the new one, so an fst table left from an earlier run
                    # is stale: ORFik::countTable_fst() errors on it until it is rebuilt
                    warning("fst count table ", region, " not written: ", conditionMessage(e),
                            if (dir.exists(file.path(qc_dir, "countTable_fst", region)))
                              paste0(" (the fst table of ", region, " in ", qc_dir,
                                     " is now stale and will error on read until it is rebuilt with",
                                     " collection_count_fst())") else "", call. = FALSE)
                    NULL })
  if (!is.null(out)) message("---- fst count table ", region, " (", round(proc.time()[["elapsed"]] - t0, 1), " s)")
  out
}

#' Build fst count tables for an existing collection
#'
#' Converts \code{<collection>/QC_STATS/countTable_<region>.qs} to
#' \code{<out_dir>/<region>/} with \code{ORFik::countTable_fst_write()} (exact; validated on
#' write). Read with \code{ORFik::countTable_fst(out_dir, region, genes = ...)}.
#' @param collection_dir collection directory (processed_data/all_samples-<Organism>) or a study
#' folder holding QC_STATS (e.g. aligned/ or aligned/unique_mappers/)
#' @param reference_dir references/<organism>, for gene ids (NULL: transcripts are their own genes)
#' @param regions regions to convert (those with a qs table)
#' @param out_dir output directory, default \code{<collection>/QC_STATS/countTable_fst}; use a
#' staging directory to build beside a live collection
#' @param ... further arguments to \code{ORFik::countTable_fst_write()}
#' @return invisibly a list of manifests, one per region
#' @export
#' @examples
#' # collection_count_fst("~/livemount/Bio_data/processed_data/all_samples-Saccharomyces_cerevisiae",
#' #                      "~/livemount/Bio_data/references/saccharomyces_cerevisiae",
#' #                      out_dir = tempfile())
collection_count_fst <- function(collection_dir, reference_dir = NULL, regions = collection_count_regions(),
                                 out_dir = file.path(collection_dir, "QC_STATS", "countTable_fst"), ...) {
  if (!collection_count_fst_available()) stop("fst count tables need ORFik >= 1.29.44 (countTable_fst_write)")
  qc <- file.path(collection_dir, "QC_STATS")
  genes <- collection_count_fst_genes(NULL, reference_dir)
  out <- list()
  for (region in regions) {
    f <- file.path(qc, paste0("countTable_", region, ".qs"))
    if (!file.exists(f)) { message("No ", basename(f), " in ", qc); next }
    message("- fst count table: ", region)
    out[[region]] <- ORFik::countTable_fst_write(f, out_dir, region, gene_ids = genes, ...)
  }
  invisible(out)
}
