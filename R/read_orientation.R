#' Opt-in read orientation for libraries sequenced from the RNA 3' side
#'
#' Some Ribo-seq libraries are read antisense to the RNA (read 1 starts at the 3' adapter side, e.g. reverse-oriented
#' small-RNA or oligo-dT designs; 2026-10-14 barcode audit: PRJNA453992, PRJNA835330). Their alignments land on the
#' opposite strand, which breaks P-shifting and counting. For runs explicitly listed in
#' \code{<trim dir>/reads_reverse_manual.csv} (columns \code{Run}, \code{reverse} TRUE/FALSE, \code{source}, \code{note}),
#' the collapsed FASTA is reverse-complemented right after collapsing and before the sample's collapsed flag is set.
#' Headers (and so the collapsed read-multiplicity weights) and lengths are unchanged. A per-run transaction sidecar
#' (\code{.orientation/<Run>.json}) makes it idempotent and crash-safe (see \code{orient_collapsed_fasta}). Default is off; paired-end runs are refused (orientation of read 1 must be confirmed separately).
#' @name read_orientation
NULL

#' @noRd
reads_reverse_manual_path <- function(trimmed_dir) file.path(trimmed_dir, "reads_reverse_manual.csv")

#' Per-run orientation transaction sidecar (no shared file between parallel collapse workers)
#' @noRd
orientation_state_path <- function(trimmed_dir, run) file.path(trimmed_dir, ".orientation", paste0(run, ".json"))

#' Runs of a study marked for reverse-complementing (strict parsing)
#' @param trimmed_dir the study's trim directory
#' @return character vector of Run ids with reverse == TRUE
#' @noRd
reads_reverse_runs <- function(trimmed_dir) {
  f <- reads_reverse_manual_path(trimmed_dir)
  if (!file.exists(f)) return(character())
  x <- fread(f, colClasses = "character")
  if (!all(c("Run", "reverse") %in% names(x))) stop(f, " must have columns Run, reverse")
  v <- toupper(trimws(x$reverse))
  if (any(!v %in% c("TRUE", "FALSE"))) stop(f, ": reverse must be TRUE or FALSE (got ", paste(unique(x$reverse[!v %in% c("TRUE", "FALSE")]), collapse = ", "), ")")
  if (anyDuplicated(x$Run)) stop(f, ": duplicated Run entries: ", paste(unique(x$Run[duplicated(x$Run)]), collapse = ", "))
  x$Run[v == "TRUE"]
}

#' @noRd
file_md5 <- function(path) unname(tools::md5sum(path))

#' @noRd
write_json_atomic <- function(obj, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(path, ".tmp", Sys.getpid())
  jsonlite::write_json(obj, tmp, auto_unbox = TRUE)
  if (!file.rename(tmp, path)) { unlink(tmp); stop("cannot write ", path) }
}

#' Reverse-complement one collapsed FASTA if its run is marked (idempotent, crash-safe)
#'
#' Transaction per run in \code{<trim>/.orientation/<Run>.json}: the input md5 and the planned output md5 are recorded
#' (state "prepared") before the atomic replacement, and state "done" after it. On a retry the current file's md5
#' decides: equal to the recorded output -> already flipped (state repaired to done); equal to the recorded input or
#' a new file (re-collapsed) -> flip. Each run has its own sidecar, so parallel collapse workers never share state.
#' @param collapsed_file path to collapsed_<run>.fasta(.gz)
#' @param run Run id
#' @param trimmed_dir the study's trim directory (holds the manual table and sidecars)
#' @param paired logical, TRUE refuses (read-1 orientation must be confirmed separately)
#' @return "flipped", "already_flipped" or "not_marked", invisibly
#' @noRd
orient_collapsed_fasta <- function(collapsed_file, run, trimmed_dir, paired = FALSE) {
  if (!run %in% reads_reverse_runs(trimmed_dir)) return(invisible("not_marked"))
  if (paired) stop("reads_reverse_manual: paired-end run ", run, " refused; confirm read-1 orientation separately")
  stopifnot(file.exists(collapsed_file))
  sp <- orientation_state_path(trimmed_dir, run)
  st <- if (file.exists(sp)) jsonlite::read_json(sp) else NULL
  cur <- file_md5(collapsed_file)
  if (!is.null(st) && identical(st$output_md5, cur)) {
    if (!identical(st$state, "done")) { st$state <- "done"; write_json_atomic(st, sp) }   # crash after replace: repair
    return(invisible("already_flipped"))
  }
  seqs <- Biostrings::readDNAStringSet(collapsed_file)
  rc <- Biostrings::reverseComplement(seqs)
  stopifnot(identical(names(rc), names(seqs)), identical(width(rc), width(seqs)))
  gz <- grepl("\\.gz$", collapsed_file)
  tmp <- file.path(dirname(collapsed_file), paste0(".", basename(collapsed_file), ".orient_tmp", Sys.getpid(), if (gz) ".gz" else ""))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  # width: the default of 80 wraps longer reads over several lines, but collapsed files are read as two lines per read
  Biostrings::writeXStringSet(rc, tmp, compress = gz, width = 20000L)
  st <- list(Run = run, file = basename(collapsed_file), input_md5 = cur, output_md5 = file_md5(tmp), n_seqs = length(rc),
             state = "prepared", time = format(Sys.time(), tz = "UTC", usetz = TRUE))
  write_json_atomic(st, sp)                                         # planned output recorded BEFORE the replacement
  if (!file.rename(tmp, collapsed_file)) stop("orientation: cannot replace ", collapsed_file, " (original left unchanged)")
  st$state <- "done"; write_json_atomic(st, sp)
  invisible("flipped")
}

#' Stop before aligning collapsed files that were not turned although their run is marked
#'
#' The turn happens where the file is collapsed. A file collapsed elsewhere (backfill on another server) without
#' \code{reads_reverse_manual.csv}, or copied over a turned file, is still in the direction of the sequencer. This
#' happened for 24 runs of PRJNA453992 and PRJNA819566 (found 2026-12-30). The sidecar holds the md5 of the turned file,
#' so a missing sidecar or another md5 means that the file on disk is not the turned one. Only marked runs are read.
#' Runs taken from read 2, or listed in \code{mate_override_manual.csv}, are turned by the mate step and are not checked.
#' @param trimmed_dir the study's trim directory
#' @param runs Run ids about to be aligned
#' @return character, the marked runs that were checked, invisibly
#' @noRd
assert_marked_runs_oriented <- function(trimmed_dir, runs) {
  runs <- setdiff(intersect(runs, reads_reverse_runs(trimmed_dir)), mate_overrides(trimmed_dir)$Run)
  auto <- mate_override_auto_path(trimmed_dir)
  if (length(runs) && file.exists(auto)) {
    a <- fread(auto, colClasses = "character")
    runs <- setdiff(runs, a$Run[a$mate == "2"])
  }
  files <- file.path(trimmed_dir, "SINGLE", paste0("collapsed_trimmed_", runs, ".fasta.gz"))
  runs <- runs[file.exists(files)]; files <- files[file.exists(files)]
  turned <- vapply(seq_along(runs), function(i) {
    sp <- orientation_state_path(trimmed_dir, runs[i])
    file.exists(sp) && identical(jsonlite::read_json(sp)$output_md5, file_md5(files[i]))
  }, logical(1))
  if (any(!turned)) stop("reads_reverse_manual: the collapsed file of ", paste(runs[!turned], collapse = ", "),
                         " has no matching record in ", file.path(trimmed_dir, ".orientation"),
                         ": it was probably collapsed elsewhere and not turned. Check its strand, then turn it with ",
                         "orient_collapsed_fasta() or collapse the run again")
  invisible(runs)
}

#' Tables that decide how a study is trimmed and collapsed
#'
#' Everything a trim + collapse outside the study folder (backfill, other server) needs to give the same file. Use
#' \code{copy_trim_tables()} instead of a list of names in the script: the batch 8 and 9 backfill scripts had their own
#' list without \code{reads_reverse_manual.csv}, and wrote 24 collapsed files in the wrong direction.
#' @param from,to trim directories (source and target)
#' @return \code{trim_table_names()}: file names; \code{copy_trim_tables()}: names of the copied files, invisibly.
#' Tables that the source does not have are removed from \code{to}, so an earlier copy cannot stay in use.
#' @export
trim_table_names <- function() c("barcodes_manual.csv", "adapters_manual.csv", "anchored_front_manual.csv",
                                 "mate_override_manual.csv", "mate_override_auto.csv", "reads_reverse_manual.csv",
                                 "pas_protocol_manual.csv")

#' @rdname trim_table_names
#' @export
copy_trim_tables <- function(from, to) {
  stopifnot(dir.exists(from), normalizePath(from) != normalizePath(to, mustWork = FALSE))
  dir.create(to, showWarnings = FALSE, recursive = TRUE)
  f <- trim_table_names(); has <- file.exists(file.path(from, f))
  unlink(file.path(to, f[!has]))
  if (!all(file.copy(file.path(from, f[has]), file.path(to, f[has]), overwrite = TRUE))) stop("cannot copy the trim tables of ", from)
  invisible(f[has])
}

#' Study summary of orientation transactions (read outside parallel workers)
#' @param trimmed_dir the study's trim directory
#' @return data.table, one row per run sidecar
#' @noRd
orientation_summary <- function(trimmed_dir) {
  f <- list.files(file.path(trimmed_dir, ".orientation"), "\\.json$", full.names = TRUE)
  rbindlist(lapply(f, function(x) as.data.table(jsonlite::read_json(x))), fill = TRUE)
}

#' Mark runs for reverse-complementing (or undo) and reset their processing from collapse
#'
#' Writes/updates \code{reads_reverse_manual.csv} (upsert by Run) and an audit row in
#' \code{<project>/read_orientation_log.csv}, then clears the runs' per-sample markers from \code{collapsed} onward
#' and the experiment flags from \code{collapsed} onward, so the next standard run re-collapses (needs the trimmed
#' reads; for online data with deleted intermediates also clear \code{trim} / \code{fetch}, e.g. via
#' \code{apply_trim_fix_to_sample()}), re-orients, re-aligns and re-shifts with fresh offsets.
#' @param exp experiment name
#' @param runs Run ids
#' @param reverse logical (TRUE = reverse-complement, FALSE = native orientation)
#' @param config pipeline config
#' @param source,note evidence (e.g. "raw reads: insert + RC small-RNA 5' adapter") and free text
#' @return invisible(NULL)
#' @export
set_read_orientation <- function(exp, runs, reverse, config, source, note = "") {
  df <- read.experiment(exp, validate = FALSE, output.env = new.env())
  stopifnot(all(runs %in% ORFik::runIDs(df)), is.logical(reverse), length(reverse) == 1, nzchar(source))
  trimmed_dir <- file.path(dirname(libFolder(df)), "trim")
  f <- reads_reverse_manual_path(trimmed_dir)
  cur <- if (file.exists(f)) fread(f, colClasses = "character") else data.table(Run = character(), reverse = character(),
                                                                                 source = character(), note = character())
  cur <- cur[!Run %in% runs]
  new <- data.table(Run = runs, reverse = as.character(reverse), source = source, note = note)
  fwrite(rbind(cur, new, fill = TRUE), f)
  log_f <- file.path(config$project, "read_orientation_log.csv")
  fwrite(cbind(data.table(time = format(Sys.time(), tz = "UTC", usetz = TRUE), experiment = exp), new),
         log_f, append = file.exists(log_f))
  steps <- names(config$flag); steps <- steps[which(steps == "collapsed"):length(steps)]
  for (s in intersect(steps, c("collapsed", "aligned", "ofst", "ofst_unique", "covrle", "bigwig")))
    for (r in runs) unlink(file.path(sample_flag_dir(config, s, exp), paste0(r, ".rds")))
  remove_flag_all_exp(config, steps = steps, exps = exp)
  # stale state for the affected runs only (siblings untouched): orientation sidecars, and their P-shift offsets in the
  # shifting tables (all and unique mappers), so reuse_shifts_if_existing cannot reuse opposite-strand offsets
  unlink(orientation_state_path(trimmed_dir, runs))
  drop_run_shift_offsets(libFolder(df), runs)
  message(exp, ": ", length(runs), " runs set to reverse = ", reverse, "; flags reset from collapsed; their shift offsets dropped")
  invisible(NULL)
}

#' Record the read strand of footprint libraries after the ofst step, and warn when a run is antisense
#'
#' Only a record and a warning: nothing is stopped or turned. The pipeline assumed that read 1 is sense, so
#' PRJNA1416871 (6 of 6 runs antisense) was only noticed because its P-shifting failed. Writes
#' \code{aligned/QC_STATS/strand_qc.csv} (the table of \code{strand_qc()}) and \code{antisense_runs} in the QC diagnostics.
#' RNA-seq is not checked: stranded kits are antisense on purpose and have their own strand step. An error here is only
#' a message, because a missing check must not fail the study.
#' @param exp experiment name (for the messages)
#' @param libtype library type of each run of the experiment
#' @param bam_dir the study folder (holds \code{aligned})
#' @param qc function(i): \code{strand_qc()} table of the runs with row numbers i
#' @return the table, or NULL if nothing was checked; invisibly
#' @noRd
record_strand_qc <- function(exp, libtype, bam_dir, qc) {
  i <- which(toupper(as.character(libtype)) %in% toupper(footprint_library_types()))
  if (!length(i)) return(invisible(NULL))
  res <- tryCatch({
    x <- qc(i)
    path <- qc_diagnostics_path(bam_dir)
    update_qc_diagnostics(path, antisense_runs = x$Run[x$verdict == "antisense"])
    fwrite(x, file.path(dirname(path), "strand_qc.csv"))
    x
  }, error = function(e) { message("-- strand check skipped for ", exp, ": ", conditionMessage(e)); NULL })
  bad <- res$Run[res$verdict == "antisense"]
  if (length(bad)) warning(exp, ": reads are antisense to the CDS in ", paste(bad, collapse = ", "),
                           ". P-shifts and counts of these runs are wrong; if the library was read from the RNA 3' side, ",
                           "mark the runs with set_read_orientation()", call. = FALSE)
  invisible(res)
}

#' Drop the P-shift offsets of runs from every shifting_table.rds below a library folder (backup first)
#'
#' Entries are matched per Run with \code{shift_table_run_hits()} (whole Run id, token boundaries): a substring match dropped the
#' offsets of siblings whose Run id contains the Run id (SRR999999 also dropped SRR9999990), so their reviewed offsets
#' were lost and they were re-detected.
#' @param lib_folder the experiment's library folder (\code{libFolder(df)})
#' @param runs character, Run ids
#' @return invisible character, the shift tables that were changed
#' @noRd
drop_run_shift_offsets <- function(lib_folder, runs) {
  changed <- character(); matched <- character()
  runs <- as.character(runs)
  for (sh in list.files(lib_folder, "^shifting_table\\.rds$", recursive = TRUE, full.names = TRUE)) {
    tab <- readRDS(sh)
    # all entries of a Run (a table can hold its .ofst and .bam keys), not only a unique one
    hits <- shift_table_run_entries(names(tab), runs)
    matched <- union(matched, runs[lengths(hits) > 0])
    drop <- seq_along(tab) %in% unlist(hits)
    if (any(drop)) {
      file.copy(sh, paste0(sh, ".bak_orientation_", format(Sys.time(), "%Y%m%d_%H%M%S")))
      saveRDS(tab[!drop], sh); changed <- c(changed, sh)
    }
  }
  unmatched <- setdiff(runs, matched)
  if (length(unmatched)) warning("drop_run_shift_offsets(): no unique shift-table entry for Run(s) ",
                                 paste(unmatched, collapse = ", "), " under ", lib_folder,
                                 "; their offsets (if any) were not dropped", call. = FALSE)
  invisible(changed)
}

#' Strand QC: fraction of CDS-overlapping reads on the sense strand, per sample
#'
#' Ribo-seq footprints should be sense to the CDS. A sample with mostly antisense CDS reads was probably sequenced from
#' the RNA 3' side (see \code{set_read_orientation()}). This only FLAGS; it never changes orientation. Uses the pre-shift
#' ofst (score-weighted), up to \code{max_rows} alignments per sample; samples with few CDS reads stay "unknown".
#' Reads overlapping annotated ncRNA (either strand) are ignored: rRNA reads otherwise count as antisense where dubious
#' ORFs are annotated antisense to rRNA (yeast rDNA YLR154W-A..F / YLR162W gave 0.07-0.66 "sense" in good libraries).
#' The verdict uses the gene-level fraction (share of CDS transcripts with >= \code{min_gene_reads} reads whose reads
#' are mostly sense, each transcript weighted equally), so a few huge pileups on unannotated rRNA cannot decide it
#' (C. remanei: two predicted genes held 99\% of the antisense reads; read-level 0.11-0.61, all other species ~1).
#' @param exp experiment name, or an ORFik experiment
#' @param max_rows maximum alignment rows read per sample
#' @param min_cds_reads minimum weighted CDS-overlapping reads for a verdict
#' @param n_samples check at most this many samples (first ones), e.g. 2 for a server-wide sweep
#' @param min_gene_reads minimum weighted reads for a transcript to count in the gene-level fraction
#' @return data.table(Run, cds_reads, sense_frac (read level), genes, gene_sense_frac, verdict: sense / antisense /
#' mixed / unknown, from gene_sense_frac)
#' @export
strand_qc <- function(exp, max_rows = 2e6, min_cds_reads = 1000, n_samples = Inf, min_gene_reads = 10) {
  df <- if (is.character(exp)) read.experiment(exp, validate = FALSE, output.env = new.env()) else exp
  if (nrow(df) > n_samples) df <- df[seq_len(n_samples), ]
  cds_grl <- loadRegion(df, "cds")
  cds <- unlist(cds_grl, use.names = FALSE); cds_tx <- rep(seq_along(cds_grl), lengths(cds_grl))
  nc <- tryCatch(unlist(loadRegion(df, "ncRNA"), use.names = FALSE), error = function(e) GenomicRanges::GRanges())
  rbindlist(lapply(seq_len(nrow(df)), function(i) {
    f <- tryCatch(filepath(df[i, ], "ofst"), error = function(e) NA_character_)
    if (is.na(f) || !file.exists(f)) return(data.table(Run = ORFik::runIDs(df)[i], cds_reads = NA_real_, sense_frac = NA_real_,
                                                       genes = NA_integer_, gene_sense_frac = NA_real_, verdict = "unknown"))
    x <- ORFik::fimport(f)
    if (length(x) > max_rows) x <- x[sort(sample.int(length(x), max_rows))]
    gr <- GenomicRanges::granges(x); w <- if (!is.null(S4Vectors::mcols(x)$score)) S4Vectors::mcols(x)$score else rep(1, length(x))
    sense <- IRanges::overlapsAny(gr, cds, ignore.strand = FALSE)
    any_ <- IRanges::overlapsAny(gr, cds, ignore.strand = TRUE)
    anti <- any_ & !sense
    if (length(nc)) { keep <- !IRanges::overlapsAny(gr, nc, ignore.strand = TRUE); sense <- sense & keep; anti <- anti & keep }
    tot <- sum(as.numeric(w[sense | anti])); sf <- if (tot > 0) sum(as.numeric(w[sense])) / tot else NA_real_
    use <- which(sense | anti)
    ov <- GenomicRanges::findOverlaps(gr[use], cds, ignore.strand = TRUE)
    pairs <- unique(data.table(read = use[S4Vectors::queryHits(ov)], tx = cds_tx[S4Vectors::subjectHits(ov)],
                               same = as.character(BiocGenerics::strand(gr[use][S4Vectors::queryHits(ov)])) ==
                                      as.character(BiocGenerics::strand(cds[S4Vectors::subjectHits(ov)]))))
    pairs <- pairs[, .(same = any(same)), by = .(read, tx)]
    pairs[, w := as.numeric(w[read])]
    per_tx <- pairs[, .(s = sum(w[same]), a = sum(w[!same])), by = tx][s + a >= min_gene_reads]
    gsf <- if (nrow(per_tx)) mean(per_tx$s > per_tx$a) else NA_real_
    v <- if (tot < min_cds_reads || nrow(per_tx) < 20) "unknown" else if (gsf >= 0.8) "sense" else if (gsf <= 0.2) "antisense" else "mixed"
    data.table(Run = ORFik::runIDs(df)[i], cds_reads = tot, sense_frac = round(sf, 3), genes = nrow(per_tx),
               gene_sense_frac = round(gsf, 3), verdict = v)
  }))
}
