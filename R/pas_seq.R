# PAS-seq preset (poly(A)-site / 3'-end sequencing; opt-in: pipeline_config(preset = "PAS-seq")).
#
# Processing option B (Håkon 2026-12-15, w221): poly(A) trimming, STAR end-to-end alignment, 3'-end coverage,
# no P-shift. All supported protocols (PAS-Seq of Ricci 2014 / Shepard 2011 style, QuantSeq FWD, PAT-seq) give
# sense-strand reads: [synthetic 5' prefix] insert [poly(A) tail] [3' adapter]. The read's 3' end after removing
# the tail is the cleavage / poly(A) site.
#
# Stages: trim (pas_trim_runs: front cut, adapter cut, poly(A) cut, collapse; poly(A) reads get the lowest seq ids,
# the id limit goes to trim/pas/<Run>_pas_trim.json) -> align (STAR --alignEndsType EndToEnd) -> exp -> ofst ->
# pas_sites (3' ends of the poly(A) reads written as pshifted/<Run>_pshifted.ofst, 1 nt with score and size, so
# covRle, bigWig, study pool and count tables are 3'-end tracks without further changes) + QC (aligned/pas_qc/):
# fraction of reads with a poly(A) tail, internal-priming flag (A-rich genomic window downstream of the site;
# reported, never filtered) and the fraction of site reads within +-50 nt of an annotated transcript end.

#' Is this config the PAS-seq preset?
#' @param config the mNGSp config object
#' @return logical(1)
#' @noRd
is_pas_preset <- function(config) identical(config$preset, "PAS-seq")

#' Trimming rules of the 3'-end protocols of the PAS-seq preset
#'
#' Read structures measured on 100,000 reads per protocol (2026-12-15,
#' open_workspace/claude-megafst/passeq_project_20261215/preset_b_20261215/inspect_reads.txt):
#' \itemize{
#'  \item \code{pas_seq} (Ricci 2014 GSE52447, 43 nt): 3 random nt + fixed CC, sense insert, poly(A), degraded TruSeq
#'  adapter. The front is detected (fixed-base positions), 5 nt on that data.
#'  \item \code{quantseq_fwd} (Lexogen QuantSeq FWD, PRJEB42048, 101 nt): sense insert, poly(A), TruSeq adapter;
#'  the first 12 nt (random-primer region) are removed as Lexogen recommends.
#'  \item \code{pat_seq} (PRJNA649751, 151 nt): sense insert, long poly(A), TruSeq adapter; no front cut.
#'  \item \code{auto}: front detected from fixed-base positions, otherwise like \code{pat_seq}.
#' }
#' @return data.table with protocol, front (NA = detect), adapter, polya_min (run length that marks a tail inside the
#'  read), polya_min_end (run length that marks a tail at the read end), min_length
#' @export
pas_protocol_rules <- function() {
  adapter <- "AGATCGGAAG"
  data.table(protocol = c("auto", "pas_seq", "quantseq_fwd", "pat_seq"),
             front = c(NA_integer_, NA_integer_, 12L, 0L),
             adapter = adapter, polya_min = 10L, polya_min_end = 6L, min_length = 20L)
}

#' Detect a synthetic 5' prefix from fixed-base read positions
#'
#' A position whose most common base has a share >= \code{min_share} cannot be transcript sequence; the front cut is
#' the last such position within the first \code{max_front} nt (+1). Random positions before it go with it.
#' @param seqs character, raw reads
#' @param max_front integer, only the first max_front positions are searched
#' @param min_share numeric, top-base share that marks a fixed base
#' @return integer(1), number of 5' nt to remove
#' @export
pas_detect_front <- function(seqs, max_front = 8L, min_share = 0.9) {
  seqs <- seqs[nchar(seqs) >= max_front]
  if (length(seqs) == 0) return(0L)
  share <- vapply(seq_len(max_front), function(p) {
    b <- table(substr(seqs, p, p))
    max(b) / sum(b)
  }, numeric(1))
  fixed <- which(share >= min_share)
  if (length(fixed) == 0) 0L else as.integer(max(fixed))
}

#' Apply the PAS-seq trimming rule to reads
#'
#' Order: front cut, adapter cut (first exact \code{adapter} seed), poly(A) cut at the first run of
#' >= \code{polya_min} A, or a run of >= \code{polya_min_end} A that ends the (adapter-cut) read. The poly(A) cut
#' removes the tail and everything after it (degraded adapter after long homopolymers). Genomic A's directly before
#' the tail go with it (the site is then the last non-A base; same convention as the published PAS-Seq tools).
#' @param seqs character, raw reads
#' @param front integer, 5' nt to remove
#' @param adapter character, 3' adapter seed ("" = none)
#' @param polya_min,polya_min_end integer, see details
#' @param min_length integer, shorter inserts are dropped
#' @return data.table(seq, polyA, class) with class in kept, too_short, polyA_short (tail found but insert too short)
#' @export
pas_trim_reads <- function(seqs, front = 0L, adapter = "AGATCGGAAG", polya_min = 10L, polya_min_end = 6L,
                           min_length = 20L) {
  s <- if (front > 0) substring(seqs, front + 1L) else seqs
  if (nzchar(adapter)) {
    ad <- regexpr(adapter, s, fixed = TRUE)
    hit <- ad > 0
    s[hit] <- substr(s[hit], 1L, ad[hit] - 1L)
  }
  pa <- regexpr(paste0("A{", polya_min, ",}|A{", polya_min_end, ",}$"), s, perl = TRUE)
  polyA <- pa > 0
  s[polyA] <- substr(s[polyA], 1L, pa[polyA] - 1L)
  short <- nchar(s) < min_length
  cls <- ifelse(!short, "kept", ifelse(polyA, "polyA_short", "too_short"))
  data.table(seq = s, polyA = polyA, class = cls)
}

#' Read a FASTQ in chunks of sequences
#' @param file fastq(.gz)
#' @param chunk_size reads per chunk
#' @param FUN function(character) called per chunk
#' @param max_reads stop after this many reads (Inf = all)
#' @return invisible(total reads)
#' @noRd
pas_fastq_chunks <- function(file, chunk_size, FUN, max_reads = Inf) {
  con <- gzfile(file, "r")
  on.exit(close(con))
  n <- 0
  repeat {
    want <- min(chunk_size, max_reads - n)
    if (want <= 0) break
    lines <- readLines(con, n = 4 * want)
    if (length(lines) == 0) break
    seqs <- lines[seq(2L, length(lines), by = 4L)]
    n <- n + length(seqs)
    FUN(seqs)
    if (length(lines) < 4 * want) break
  }
  invisible(n)
}

#' Trim and collapse one PAS-seq run
#'
#' Writes \code{<trimmed_dir>/SINGLE/collapsed_trimmed_<run>.fasta.gz} (ORFik collapsed headers
#' \code{seq<i>_x<count>}; poly(A) reads are seq1..seqP) and \code{<trimmed_dir>/pas/<run>_pas_trim.json} (counts per
#' class, front, protocol and \code{polyA_max_id} = P).
#' @param file raw fastq(.gz) (read 1)
#' @param run Run id
#' @param trimmed_dir the study's trim dir
#' @param protocol one of \code{pas_protocol_rules()$protocol}
#' @param front integer or NULL (NULL = from the protocol, detected when NA)
#' @param chunk_size reads per chunk
#' @return data.table, one row (the trim marker / adapter_barcode_table row)
#' @export
pas_trim_collapse_file <- function(file, run, trimmed_dir, protocol = "auto", front = NULL, chunk_size = 2e6) {
  rules <- pas_protocol_rules()
  want <- match.arg(protocol, rules$protocol)
  rule <- rules[rules$protocol == want]
  if (is.null(front) || is.na(front)) front <- rule$front
  if (is.na(front)) {
    first <- character()
    pas_fastq_chunks(file, 2e5, function(s) first <<- s, max_reads = 2e5)
    front <- pas_detect_front(first)
  }
  counts <- list()
  pas_fastq_chunks(file, chunk_size, function(seqs) {
    tr <- pas_trim_reads(seqs, front, rule$adapter, rule$polya_min, rule$polya_min_end, rule$min_length)
    counts[[length(counts) + 1L]] <<- tr[, .(n = .N), by = .(seq, polyA, class)]
  })
  all <- rbindlist(counts)
  all <- all[, .(n = sum(n)), by = .(seq, polyA, class)]
  class_n <- all[, .(n = sum(n)), by = class]
  getn <- function(cl) { v <- class_n[class == cl, n]; if (length(v)) as.numeric(v) else 0 }
  kept <- all[class == "kept"]
  # one record per sequence; a sequence seen with and without a tail counts as poly(A) (the tail proves a site)
  kept <- kept[, .(n = sum(n), polyA = any(polyA)), by = seq]
  setorder(kept, -polyA, -n)
  n_polyA_reads <- kept[(polyA), sum(n)]
  polyA_max_id <- kept[, sum(polyA)]
  out_dir <- file.path(trimmed_dir, "SINGLE")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(out_dir, paste0("collapsed_trimmed_", run, ".fasta.gz"))
  tmp <- paste0(out, ".tmp.gz")
  con <- gzfile(tmp, "w")
  if (nrow(kept) > 0)
    writeLines(as.vector(rbind(paste0(">seq", seq_len(nrow(kept)), "_x", kept$n), kept$seq)), con)
  close(con)
  if (!file.rename(tmp, out)) stop("PAS trim: cannot write ", out)
  total <- sum(class_n$n)
  stats <- list(run = run, protocol = rule$protocol, front = as.integer(front), adapter = rule$adapter,
                polya_min = rule$polya_min, polya_min_end = rule$polya_min_end, min_length = rule$min_length,
                reads_total = total, reads_kept = getn("kept"), reads_polyA_kept = as.numeric(n_polyA_reads),
                reads_polyA_short = getn("polyA_short"), reads_too_short = getn("too_short"),
                unique_kept = nrow(kept), polyA_max_id = as.integer(polyA_max_id),
                polyA_fraction = if (total > 0) (as.numeric(n_polyA_reads) + getn("polyA_short")) / total else NA_real_)
  pas_dir <- file.path(trimmed_dir, "pas")
  dir.create(pas_dir, showWarnings = FALSE, recursive = TRUE)
  jsonlite::write_json(stats, file.path(pas_dir, paste0(run, "_pas_trim.json")), auto_unbox = TRUE, digits = NA)
  data.table(id = run, trim_engine = "pas", pas_protocol = rule$protocol, barcode5p_size = as.integer(front),
             barcode3p_size = 0L, adapter = rule$adapter, reads_total = total,
             reads_kept = stats$reads_kept, reads_polyA_kept = stats$reads_polyA_kept,
             polyA_fraction = stats$polyA_fraction)
}

#' Read the PAS trim stats of a run
#' @param trimmed_dir trim dir
#' @param run Run id
#' @return list (see pas_trim_collapse_file) or NULL
#' @export
pas_trim_stats <- function(trimmed_dir, run) {
  f <- file.path(trimmed_dir, "pas", paste0(run, "_pas_trim.json"))
  if (!file.exists(f)) return(NULL)
  jsonlite::read_json(f, simplifyVector = TRUE)
}

#' Protocol per run for the PAS-seq trim
#'
#' \code{<trimmed_dir>/pas_protocol_manual.csv} (Run, protocol, optional front) wins, then
#' \code{config$pas_protocol} (one protocol or a vector named by Run), else "auto".
#' @param runs character, Run ids
#' @param trimmed_dir trim dir
#' @param config the mNGSp config object
#' @return data.table(Run, protocol, front)
#' @export
pas_protocol_for_runs <- function(runs, trimmed_dir, config) {
  res <- data.table(Run = runs, protocol = "auto", front = NA_integer_)
  cp <- config$pas_protocol
  if (!is.null(cp)) {
    if (is.null(names(cp)) && length(cp) == 1) res[, protocol := cp]
    else { hit <- runs[runs %in% names(cp)]; res[match(hit, Run), protocol := unname(cp[hit])] }
  }
  manual <- file.path(trimmed_dir, "pas_protocol_manual.csv")
  if (file.exists(manual)) {
    m <- fread(manual, colClasses = list(character = c("Run", "protocol")))
    if (!"front" %in% names(m)) m[, front := NA_integer_]
    m[, front := as.integer(front)]
    m <- m[Run %in% runs]
    res[m, on = "Run", `:=`(protocol = i.protocol, front = i.front)]
  }
  bad <- setdiff(res$protocol, pas_protocol_rules()$protocol)
  if (length(bad)) stop("Unknown PAS protocol(s): ", paste(bad, collapse = ", "))
  res
}

#' Trim + collapse all pending runs of one PAS-seq experiment (pipeline_trim branch)
#' @param runs data.table of study rows (Run, LibraryLayout)
#' @param all_files list of file vectors per run (run_files_organizer)
#' @param trimmed_dir trim dir
#' @param config the mNGSp config object
#' @param experiment experiment name
#' @return invisible(list of marker rows)
#' @noRd
pas_trim_runs <- function(runs, all_files, trimmed_dir, config, experiment) {
  proto <- pas_protocol_for_runs(runs$Run, trimmed_dir, config)
  res <- lapply(seq_len(nrow(runs)), function(i) {
    run <- runs$Run[i]
    files <- all_files[[i]]
    if (length(files) > 1 && !is.na(files[2]))
      message("PAS trim: ", run, " is paired-end; using read 1 only (3'-end protocols are read-1 assays)")
    p <- proto[Run == run]
    message("PAS trim: ", run, " protocol ", p$protocol)
    row <- pas_trim_collapse_file(files[1], run, trimmed_dir, p$protocol, p$front)
    set_sample_flag(config, "trim", experiment, run, value = row)
    set_sample_flag(config, "collapsed", experiment, run)
    row
  })
  invisible(res)
}

#' 3' ends (poly(A) sites) of the aligned reads of one PAS-seq library
#' @param bam BAM of a collapsed PAS run (qnames seq<i>_x<count>)
#' @param polyA_max_id integer, reads with id <= this had a poly(A) tail (NA = unknown, all reads are used)
#' @param reads "polyA" (sites from tailed reads only, default) or "all"
#' @param unique_only logical, keep NH == 1 alignments only
#' @return GRanges, 1 nt at the read 3' end, mcols score (reads) and size (aligned read width)
#' @export
pas_site_ends <- function(bam, polyA_max_id = NA_integer_, reads = c("polyA", "all"), unique_only = FALSE) {
  reads <- match.arg(reads)
  ga <- GenomicAlignments::readGAlignments(bam, param = Rsamtools::ScanBamParam(what = "qname", tag = "NH"))
  qn <- mcols(ga)$qname
  id <- as.integer(sub("^seq(\\d+)_x\\d+$", "\\1", qn))
  sc <- as.integer(sub(".*_x", "", qn))
  if (anyNA(id) || anyNA(sc)) stop("PAS sites: ", bam, " has qnames outside the collapsed seq<i>_x<count> format")
  keep <- rep(TRUE, length(ga))
  if (reads == "polyA" && !is.na(polyA_max_id)) keep <- id <= polyA_max_id
  if (unique_only) { nh <- mcols(ga)$NH; keep <- keep & !is.na(nh) & nh == 1L }
  ga <- ga[keep]; sc <- sc[keep]
  gr <- GenomicRanges::resize(GenomicRanges::granges(ga), 1L, fix = "end")
  dt <- data.table(seqnames = as.character(seqnames(gr)), pos = start(gr), strand = as.character(strand(gr)),
                   size = GenomicAlignments::qwidth(ga), score = sc)
  dt <- dt[, .(score = sum(score)), by = .(seqnames, pos, strand, size)]
  out <- GenomicRanges::GRanges(dt$seqnames, IRanges::IRanges(dt$pos, width = 1L), dt$strand)
  mcols(out) <- S4Vectors::DataFrame(size = dt$size, score = dt$score)
  seqlevels(out) <- seqlevels(ga)
  seqinfo(out) <- seqinfo(ga)
  sort(out)
}

#' Internal-priming flag of poly(A) sites
#'
#' Oligo(dT) can prime on A-rich genomic stretches inside transcripts. A site is flagged when the genomic window of
#' \code{window} nt directly downstream of it (strand aware) has >= \code{min_A} A (Beaudoing 2000 style rule). Flagged
#' sites are reported, never removed.
#' @param sites GRanges, 1-nt sites
#' @param genome FaFile or a path to an indexed fasta
#' @param window,min_A integer
#' @return logical, one per site (NA when the window leaves the chromosome)
#' @export
pas_internal_priming <- function(sites, genome, window = 10L, min_A = 6L) {
  if (length(sites) == 0) return(logical())
  fa <- if (is(genome, "FaFile")) genome else Rsamtools::FaFile(genome)
  si <- seqinfo(fa)
  down <- GenomicRanges::flank(sites, window, start = FALSE)
  len <- seqlengths(si)[as.character(seqnames(down))]
  ok <- !is.na(len) & start(down) >= 1 & end(down) <= len
  res <- rep(NA, length(sites))
  if (any(ok)) {
    sq <- Biostrings::getSeq(fa, down[ok]) # reverse complemented on the minus strand
    res[ok] <- Biostrings::letterFrequency(sq, "A")[, 1] >= min_A
  }
  res
}

#' Fraction of site reads within a distance of annotated transcript 3' ends
#' @param sites GRanges with score
#' @param tx_ends GRanges, 1-nt annotated transcript ends (stranded)
#' @param max_dist integer
#' @return numeric(1)
#' @export
pas_fraction_near_ends <- function(sites, tx_ends, max_dist = 50L) {
  if (length(sites) == 0) return(NA_real_)
  d <- GenomicRanges::distanceToNearest(sites, tx_ends, ignore.strand = FALSE)
  near <- rep(FALSE, length(sites))
  hit <- S4Vectors::queryHits(d)[!is.na(mcols(d)$distance) & mcols(d)$distance <= max_dist]
  near[hit] <- TRUE
  sum(sites$score[near]) / sum(sites$score)
}

#' Annotated transcript 3' ends of an experiment
#' @param df ORFik experiment
#' @return GRanges, 1 nt per transcript end (unique)
#' @noRd
pas_tx_ends <- function(df) {
  txdb <- ORFik::loadTxdb(df)
  tx <- GenomicFeatures::transcripts(txdb)
  unique(GenomicRanges::granges(GenomicRanges::resize(tx, 1L, fix = "end")))
}

#' PAS sites + QC of one library
#' @param df_one_row ORFik experiment with one row
#' @param config the mNGSp config object
#' @param tx_ends GRanges of annotated transcript ends
#' @param unique_only logical, unique-mapper branch
#' @return data.table, one QC row
#' @noRd
pas_sites_one <- function(df_one_row, config, tx_ends, unique_only = FALSE) {
  bam <- df_one_row$filepath
  aligned_dir <- dirname(bam)
  run <- if ("Run" %in% colnames(df_one_row)) df_one_row$Run else ORFik:::remove.file_ext(bam, basename = TRUE)
  trimmed_dir <- file.path(dirname(aligned_dir), "trim")
  stats <- pas_trim_stats(trimmed_dir, run)
  reads <- if (is.null(config$pas_site_reads)) "polyA" else config$pas_site_reads
  if (is.null(stats)) {
    warning("PAS sites: no trim stats for ", run, " (", trimmed_dir, "): all reads are used")
    reads <- "all"
  }
  sites <- pas_site_ends(bam, if (is.null(stats)) NA_integer_ else stats$polyA_max_id, reads, unique_only)
  ip <- pas_internal_priming(sites, df_one_row@fafile)
  lib <- ORFik::libFolder(df_one_row, unique_mappers = unique_only)
  out_dir <- file.path(lib, "pshifted")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(out_dir, paste0(ORFik:::remove.file_ext(bam, basename = TRUE), "_pshifted.ofst"))
  ORFik::export.ofst(sites, out)
  qc_dir <- file.path(lib, "pas_qc")
  dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)
  site_dt <- data.table(seqnames = as.character(seqnames(sites)), pos = start(sites),
                        strand = as.character(strand(sites)), size = sites$size, score = sites$score,
                        internal_priming = ip)
  fst::write_fst(site_dt, file.path(qc_dir, paste0(run, "_sites.fst")))
  w <- sites$score
  data.table(Run = run, mapper = if (unique_only) "unique" else "all", site_reads = reads,
             reads_total = if (is.null(stats)) NA_real_ else stats$reads_total,
             polyA_fraction = if (is.null(stats)) NA_real_ else stats$polyA_fraction,
             site_reads_aligned = sum(as.numeric(w)), sites = length(sites),
             internal_priming_fraction = if (length(w)) sum(w[ip %in% TRUE]) / sum(w) else NA_real_,
             near_tx_end_50nt = pas_fraction_near_ends(sites, tx_ends, 50L))
}

#' PAS-seq sites step: 3'-end tracks (as pshifted files) and QC for each experiment
#' @param df_list list of ORFik experiments
#' @param config the mNGSp config object
#' @return invisible(NULL)
#' @noRd
pipeline_pas_sites <- function(df_list, config) {
  for (df in df_list) {
    if (!step_is_next_not_done(config, "pas_sites", name(df))) next
    tx_ends <- pas_tx_ends(df)
    modes <- c(if (config$all_mappers) FALSE, if (config$split_unique_mappers) TRUE)
    for (unique_only in modes) {
      step_id <- if (unique_only) "pas_sites_unique" else "pas_sites"
      done <- samples_done(config, step_id, name(df))
      rows <- list()
      for (i in seq_len(nrow(df))) {
        d1 <- df[i, ]
        run <- if ("Run" %in% colnames(d1)) d1$Run else ORFik:::remove.file_ext(d1$filepath, basename = TRUE)
        if (run %in% done) next
        qc <- pas_sites_one(d1, config, tx_ends, unique_only)
        set_sample_flag(config, step_id, name(df), run, value = qc)
      }
      qc_all <- rbindlist(sample_flag_values(config, step_id, name(df)), fill = TRUE)
      fwrite(qc_all, file.path(ORFik::libFolder(df, unique_mappers = unique_only), "pas_qc", "pas_qc_summary.csv"))
    }
    set_flag(config, "pas_sites", name(df))
  }
  invisible(NULL)
}

# Pipeline: PAS sites (PAS-seq preset, instead of P-shifting)
pipe_pas_sites <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  todo <- unlist(lapply(exp, function(e) step_is_next_not_done(config, "pas_sites", e)))
  for (experiments in exp[todo]) {
    if (exp_or_study_failed(config, experiments[1], acc_of[experiments[1]])) next
    if (stop_requested(config)) break
    try <- try({
      df_list <- lapply(experiments, function(e) read.experiment(e, validate = FALSE, output.env = new.env()))
      pipeline_pas_sites(df_list, config)
    })
    report_failed_pipe(try, config, "pas_sites", experiments[1])
  }
  invisible(NULL)
}
