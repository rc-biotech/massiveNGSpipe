#' Insert-finder trimming: settings, compact reference, genome-match gate and the per-read trim pass
#'
#' The trim stage of Ribo-seq (RFP) single-end libraries can cut every read at the biological insert boundaries found by
#' \code{\link{find_read_inserts}} (it07 sequence-only by default; optional gated STAR refinement and pooling) instead of
#' one adapter plus fixed 5'/3' barcode widths. Order of precedence per run:
#' \enumerate{
#'  \item a row for the run in \code{trim/barcodes_manual.csv} or \code{trim/adapters_manual.csv}, a mate override or an
#'   anchored front table: the classic trim with those values (manual overrides always win);
#'  \item \code{insert_finder = "it07"} (default for new trims): the insert finder, with the genome-match gate; since w66
#'   (2026-12-02) its per-read calls are guarded by the classic detector's call (\code{insert_guard = "detector"},
#'   default; \code{"off"} = unguarded it07 as before). If the finder abstains (mixed layout) the classic trim is used;
#'  \item \code{insert_finder = "off"}: the classic adapter + barcode detector, with the genome-match gate on its cuts.
#' }
#' Genome-match gate (2026-11-30, w05_t1_and_mito_20261130/REPORT.md; manual rows and de novo adapters since
#' trim_shift_audit_20261130/REPORT.md, where 21 of 71 barcodes_manual groups and 122 of 461 detector groups cut
#' genomic bases, and adapter_denovo() took rRNA fragments for adapters): bases removed at a read end are compared with the
#' reference just outside the aligned insert (inserts aligned end-to-end, unique, to a compact reference). Random
#' barcode/UMI bases match about 25\% (positive control GSE76117 SRR3029402: 21-32\%), genomic bases 75-100\%. Starting
#' at the base next to the insert, every removed position with a match rate of at least \code{genome_match_max_rate}
#' is genomic and is given back to the insert: the cut on that side shrinks by that many bases (to 0 when all removed
#' bases are genomic). The same gate checks the cuts of \code{barcodes_manual.csv} rows (\code{genome_match_gate_manual})
#' and every de novo adapter (\code{\link{denovo_adapter_genome_gate}}).
#' Since the 39a882b review: a position is genomic only with match evidence beyond base composition (kappa, see
#' \code{genome_gate_widths()}); a side with a cut that could not be tested makes the status "untestable", never "pass".
#' Not gated: retained paired-end runs and explicit mate_override.csv rows. Config lists without
#' \code{genome_match_gate_manual} default to TRUE; set it FALSE to keep barcodes_manual.csv widths.
#' @name insert_trim
#' @noRd
NULL

#' Guard of the insert finder from the classic detector's row (insert_guard = "detector")
#'
#' @param barcode_dt one-row detector table (adapter, barcode5p_size, barcode3p_size)
#' @return list(adapter, cut5, cut3) for \code{insert_guard_args()}; adapter "" unless an ACGT sequence of >= 5 nt
#'   (poly(A) or a de novo adapter is kept), or a comma-separated list of them from column adapter_mixed
#'   (\code{mixed_adapter_scan()}); NULL when a barcode width is missing or invalid
#' @noRd
insert_detector_guard <- function(barcode_dt) {
  a <- as.character(barcode_dt$adapter)
  cut5 <- suppressWarnings(as.integer(barcode_dt$barcode5p_size))
  cut3 <- suppressWarnings(as.integer(barcode_dt$barcode3p_size))
  if (length(cut5) != 1L || length(cut3) != 1L || is.na(cut5) || is.na(cut3) || cut5 < 0L || cut3 < 0L) return(NULL)
  adapter <- if (length(a) == 1L && !is.na(a) && grepl("^[ACGT]{5,}$", a)) a else ""
  # detector v4 (F2, F6): mixed adapters ("A1,A2,..."): the insert finder cuts each read at the adapter it carries;
  # a single entry is the upstream adapter that replaces a detected downstream piece (OTTR)
  m <- barcode_dt[["adapter_mixed"]]
  if (nzchar(adapter) && length(m) == 1L && !is.na(m) && grepl("^[ACGT]{5,}(,[ACGT]{5,})*$", m)) adapter <- m
  # detector v4 (F3): no adapter found, but a known adapter prefix is enriched at the 3' end of short reads
  pa <- barcode_dt[["adapter_partial"]]
  if (!nzchar(adapter) && length(pa) == 1L && !is.na(pa) && grepl("^[ACGT]{5,}$", pa)) adapter <- pa
  list(adapter = adapter, cut5 = cut5, cut3 = cut3)
}

#' Insert-finder and genome-gate settings of the trim stage, from the pipeline config
#'
#' Missing config fields take the \code{\link{pipeline_config}} defaults.
#' @param config list, the pipeline config (or any list with the same fields)
#' @return named list of validated settings
#' @noRd
insert_trim_settings <- function(config = list()) {
  get <- function(name, default) {
    v <- if (is.list(config)) config[[name, exact = TRUE]] else NULL
    if (is.null(v)) default else v
  }
  s <- list(insert_finder = get("insert_finder", "it07"),
            insert_refine = get("insert_refine", FALSE),
            insert_pool = get("insert_pool", FALSE),
            insert_refine_amb5 = get("insert_refine_amb5", 0.3),
            insert_pool_median_drop = get("insert_pool_median_drop", 1),
            insert_min_length = get("insert_min_length", 19L),
            insert_keep_unresolved = get("insert_keep_unresolved", TRUE),
            insert_sample_reads = get("insert_sample_reads", 18000L),
            insert_guard = get("insert_guard", "detector"),
            genome_match_gate = get("genome_match_gate", TRUE),
            genome_match_gate_manual = get("genome_match_gate_manual", TRUE),
            genome_match_max_rate = get("genome_match_max_rate", 0.5),
            genome_match_reads = get("genome_match_reads", 2e5))
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  count <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == trunc(x)
  if (!(is.character(s$insert_finder) && length(s$insert_finder) == 1L && s$insert_finder %in% c("it07", "off")))
    stop("insert_finder must be \"it07\" or \"off\"")
  if (!(is.character(s$insert_guard) && length(s$insert_guard) == 1L && s$insert_guard %in% c("off", "detector")))
    stop("insert_guard must be \"off\" or \"detector\"")
  for (k in c("insert_refine", "insert_pool", "insert_keep_unresolved", "genome_match_gate", "genome_match_gate_manual"))
    if (!flag(s[[k]])) stop(k, " must be TRUE or FALSE")
  for (k in c("insert_min_length", "insert_sample_reads", "genome_match_reads"))
    if (!count(s[[k]])) stop(k, " must be a positive integer")
  rate <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x <= 1
  if (!rate(s$genome_match_max_rate)) stop("genome_match_max_rate must be in (0, 1]")
  if (!(is.numeric(s$insert_refine_amb5) && length(s$insert_refine_amb5) == 1L && s$insert_refine_amb5 >= 0 &&
        s$insert_refine_amb5 <= 1)) stop("insert_refine_amb5 must be a proportion")
  if (!(is.numeric(s$insert_pool_median_drop) && length(s$insert_pool_median_drop) == 1L &&
        s$insert_pool_median_drop > 0)) stop("insert_pool_median_drop must be positive")
  s$insert_min_length <- as.integer(s$insert_min_length)
  s$insert_sample_reads <- as.integer(s$insert_sample_reads)
  s
}

#' Settings in effect in this process (set by pipeline_trim() in its subprocess), else the defaults
#' @noRd
insert_trim_options <- function() {
  s <- getOption("massiveNGSpipe.insert_trim", NULL)
  if (is.null(s)) insert_trim_settings() else s
}

#' Does the trim stage need the compact reference for these settings?
#' @noRd
insert_reference_needed <- function(settings) {
  isTRUE(settings$genome_match_gate) || (settings$insert_finder != "off" && isTRUE(settings$insert_refine))
}

#' Compact reference for the genome-match gate and insert refinement: build once per organism, then reuse
#'
#' Small genomes (at most \code{max_genome_bases}, e.g. bacteria and yeast) are used whole; larger ones are reduced to
#' the longest mRNA per gene (with UTRs, so footprint flanks at CDS starts are present). rRNA.fasta and tRNA.fasta next
#' to the genome are added. Written to \code{out_dir} (default \code{<reference dir>/insert_reference}: ref.fa, a STAR
#' index in star/, ready.json) under a directory lock; an existing ready.json is reused.
#' @param annotation named character with "genome" and "gtf" (pipeline$organisms[[organism]]$annotation)
#' @param index the organism's STAR_index directory (pipeline$organisms[[organism]]$index)
#' @param out_dir output directory
#' @param star STAR executable
#' @param max_genome_bases genomes up to this size are used whole
#' @param wait_minutes how long to wait for another process building the same reference
#' @return list(star, fasta) or NULL when the reference cannot be built
#' @noRd
insert_reference_build <- function(annotation, index, out_dir = file.path(dirname(index), "insert_reference"),
                                   star = STAR.install(), max_genome_bases = 1e8, wait_minutes = 60) {
  out_dir <- path.expand(out_dir)                       # STAR gets quoted paths: no shell "~" expansion
  result <- function() list(star = file.path(out_dir, "star"), fasta = file.path(out_dir, "ref.fa"))
  ready <- file.path(out_dir, "ready.json")
  # ready.json counts only with the index and fasta next to it (a deleted or partial index must not reach STAR)
  ready_ok <- function() file.exists(ready) && file.exists(file.path(out_dir, "star", "SA")) &&
    file.exists(file.path(out_dir, "star", "Genome")) && file.exists(file.path(out_dir, "ref.fa"))
  if (ready_ok()) return(result())
  genome <- unname(annotation[["genome"]]); gtf <- unname(annotation[["gtf"]])
  if (is.null(genome) || is.na(genome) || !file.exists(genome)) {
    message("insert reference: no genome fasta, genome-match gate unavailable"); return(NULL)
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  lock <- file.path(out_dir, ".build_lock")
  deadline <- Sys.time() + wait_minutes * 60
  while (!dir.create(lock, showWarnings = FALSE)) {
    if (ready_ok()) return(result())
    pid <- lock_owner_pid(lock)   # NA while the owner has created the lock but not yet written its pid
    stale <- (length(pid) == 1L && !is.na(pid) && !pid_alive(pid)) ||
      difftime(Sys.time(), file.info(lock)$mtime, units = "hours") > 3
    if (isTRUE(stale)) { unlink(lock, recursive = TRUE); next }
    if (Sys.time() > deadline) { message("insert reference: timed out waiting for ", lock); return(NULL) }
    Sys.sleep(10)
  }
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (ready_ok()) return(result())
  if (file.exists(ready)) {
    message("insert reference: ", ready, " without a complete STAR index / ref.fa (stale): rebuilding")
    unlink(ready)
  }
  message("insert reference: building ", out_dir)
  fai <- paste0(genome, ".fai")
  genome_bases <- if (file.exists(fai)) sum(as.numeric(data.table::fread(fai, header = FALSE)$V2)) else file.size(genome)
  if (genome_bases <= max_genome_bases) {
    seqs <- Biostrings::readDNAStringSet(genome); group <- "genome"
  } else {
    db <- if (file.exists(paste0(gtf, ".db"))) paste0(gtf, ".db") else gtf
    txdb <- ORFik::loadTxdb(db)
    tx <- ORFik::filterTranscripts(txdb, minFiveUTR = 0, minCDS = 1, minThreeUTR = 0, longestPerGene = TRUE)
    mrna <- ORFik::loadRegion(txdb, "mrna", names.keep = tx)
    seqs <- ORFik::txSeqsFromFa(mrna, genome, is.sorted = FALSE); group <- "mrna"
  }
  names(seqs) <- paste0(group, "_", seq_along(seqs))
  parts <- list(seqs)
  for (extra in c("rRNA", "tRNA")) {
    path <- file.path(dirname(genome), paste0(extra, ".fasta"))
    if (!file.exists(path) || file.size(path) == 0) next
    x <- Biostrings::readBStringSet(path)
    x <- Biostrings::BStringSet(gsub("[^ACGTN]", "N", chartr("U", "T", toupper(as.character(x)))))
    x <- Biostrings::DNAStringSet(x)
    names(x) <- paste0(extra, "_", seq_along(x))
    parts[[length(parts) + 1L]] <- x
  }
  all <- do.call(c, unname(parts))
  all <- all[Biostrings::width(all) >= 20]
  tmp_fa <- file.path(out_dir, "ref.fa.tmp")
  Biostrings::writeXStringSet(all, tmp_fa)
  file.rename(tmp_fa, file.path(out_dir, "ref.fa"))
  star_dir <- file.path(out_dir, "star")
  unlink(star_dir, recursive = TRUE); dir.create(star_dir)
  total <- sum(as.numeric(Biostrings::width(all)))
  sa <- min(14L, max(4L, as.integer(floor(log2(total) / 2 - 1))))
  bin <- min(18L, as.integer(floor(log2(max(total / length(all), 100)))))
  log <- suppressWarnings(system2(star, c("--runMode", "genomeGenerate", "--runThreadN", 4, "--genomeDir", shQuote(star_dir),
                                          "--genomeFastaFiles", shQuote(file.path(out_dir, "ref.fa")),
                                          "--genomeSAindexNbases", sa, "--genomeChrBinNbits", bin,
                                          "--limitGenomeGenerateRAM", format(16e9, scientific = FALSE),
                                          "--outFileNamePrefix", shQuote(paste0(out_dir, "/"))),
                                  stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(log, "status")) || !file.exists(file.path(star_dir, "SA"))) {
    message("insert reference: STAR index build failed: ", paste(utils::tail(log, 5), collapse = "\n")); return(NULL)
  }
  jsonlite::write_json(list(genome = genome, gtf = gtf, source = group, sequences = length(all), bases = total,
                            built = format(Sys.time(), tz = "UTC", usetz = TRUE)), ready, auto_unbox = TRUE)
  result()
}

#' Pid recorded in a directory lock (\code{<lock>/pid}), NA when the file is missing, empty or unreadable
#'
#' The owner creates the lock directory first and writes the pid file after it, so another process can find the lock
#' without a pid file; reading it must not fail then.
#' @noRd
lock_owner_pid <- function(lock) {
  f <- file.path(lock, "pid")
  if (!file.exists(f)) return(NA_integer_)
  x <- tryCatch(readLines(f, n = 1L, warn = FALSE), error = function(e) character())
  if (!length(x)) return(NA_integer_)
  suppressWarnings(as.integer(x[1]))
}

pid_alive <- function(pid) {
  isTRUE(tryCatch(tools::pskill(pid, 0L), error = function(e) FALSE)) || dir.exists(file.path("/proc", pid))
}

reference_cache <- new.env(parent = emptyenv())
reference_sequences <- function(fasta) {
  key <- normalizePath(fasta)
  if (is.null(reference_cache[[key]])) reference_cache[[key]] <- Biostrings::readDNAStringSet(fasta)
  reference_cache[[key]]
}

#' Match rate of removed read-end bases with the reference just outside the aligned insert
#'
#' @param removed5 character, bases removed at the 5' end of each read ("" when none)
#' @param insert character, the insert kept from each read
#' @param removed3 character, bases removed at the 3' end between insert and adapter ("" when none or unknown)
#' @param reference list(star, fasta) from insert_reference_build()
#' @param work_dir directory for the alignment scratch files (a data drive, not /tmp)
#' @param max_reads reads aligned at most (the first ones with removed bases)
#' @param threads STAR threads
#' @param star STAR executable
#' @param max_multimap inserts aligning to more places are dropped; 1 (default) = unique alignments only. With more,
#'   the primary alignment is used (rRNA fragments of multi-copy operons for the de novo adapter gate).
#' @return data.table(side = "5p"/"3p", distance (1 = next to the insert), tested, matched, rate, chance, kappa).
#'   chance: match rate expected from the base composition of the removed bases and of the reference bases alone
#'   (sum over bases of the two frequencies); kappa = (rate - chance) / (1 - chance), NA when chance is 1. A constant
#'   synthetic base in front of a constant genomic base matches 100\% by chance (kappa NA/0), a genomic base by
#'   templating (kappa near 1).
#' @noRd
genome_match_rates <- function(removed5, insert, removed3, reference, work_dir, max_reads = 50000L, threads = 2L,
                               star = STAR.install(), max_multimap = 1L) {
  empty <- data.table(side = character(), distance = integer(), tested = integer(), matched = integer(),
                      rate = numeric(), chance = numeric(), kappa = numeric())
  stopifnot(length(removed5) == length(insert), length(removed3) == length(insert))
  idx <- which(nchar(insert) >= 18L & (nchar(removed5) > 0L | nchar(removed3) > 0L) & !grepl("N", insert))
  if (!length(idx)) return(empty)
  idx <- idx[seq_len(min(length(idx), max_reads))]
  sam <- genome_align_inserts(insert, idx, reference, work_dir, threads, star, max_multimap)
  if (!nrow(sam)) return(empty)
  genome_match_rates_sam(sam, removed5, insert, removed3, reference, empty)
}

#' Align inserts end-to-end (at most 1 mismatch, no introns) to the compact reference
#' @param idx which inserts to align (their index is the read name)
#' @return data.table(id, flag, rname, pos, cigar): one full-length alignment per placed insert
#' @noRd
genome_align_inserts <- function(insert, idx, reference, work_dir, threads = 2L, star = STAR.install(),
                                 max_multimap = 1L) {
  empty <- data.table(id = integer(), flag = integer(), rname = character(), pos = integer(), cigar = character())
  td <- tempfile("genome_gate_", tmpdir = path.expand(work_dir))
  dir.create(td, recursive = TRUE); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  reads_fa <- file.path(td, "inserts.fa")
  writeLines(paste0(">", idx, "\n", insert[idx]), reads_fa)
  log <- suppressWarnings(system2(star, c("--runThreadN", threads, "--genomeDir", shQuote(reference$star),
    "--readFilesIn", shQuote(reads_fa), "--outFileNamePrefix", shQuote(paste0(td, "/")), "--outSAMtype", "SAM",
    "--outSAMunmapped", "None", "--outSAMattributes", "None", "--alignEndsType", "EndToEnd",
    "--outFilterMultimapNmax", max_multimap, "--outSAMprimaryFlag", "OneBestScore",
    "--outFilterMismatchNmax", 1, "--alignIntronMax", 1, "--outSAMmode", "NoQS"),
    stdout = TRUE, stderr = TRUE))
  sam_file <- file.path(td, "Aligned.out.sam")
  if (!is.null(attr(log, "status")) || !file.exists(sam_file)) stop("genome gate: STAR failed: ", paste(log, collapse = "\n"))
  lines <- readLines(sam_file)
  lines <- lines[!startsWith(lines, "@")]
  if (!length(lines)) return(empty)
  f <- strsplit(lines, "\t", fixed = TRUE)
  sam <- data.table(id = as.integer(vapply(f, `[`, "", 1L)), flag = as.integer(vapply(f, `[`, "", 2L)),
                    rname = vapply(f, `[`, "", 3L), pos = as.integer(vapply(f, `[`, "", 4L)),
                    cigar = vapply(f, `[`, "", 6L))
  sam <- sam[flag %in% c(0L, 16L) & cigar == paste0(nchar(insert[id]), "M")]
  sam[!duplicated(id)]                             # several equally good primaries (OneBestScore ties): keep one
}

#' rates part of genome_match_rates() (alignments in sam)
#' @noRd
genome_match_rates_sam <- function(sam, removed5, insert, removed3, reference, empty) {
  ref <- reference_sequences(reference$fasta)
  ri <- match(sam$rname, names(ref))
  rlen <- Biostrings::width(ref)[ri]
  minus <- sam$flag == 16L
  w <- nchar(insert[sam$id])
  comp <- function(x) chartr("ACGT", "TGCA", x)
  # sel: the alignments (rows of sam) p belongs to; ri/rlen must be subset the same way as p
  ref_base <- function(p, flip, sel) {
    ok <- p >= 1L & p <= rlen[sel]
    out <- rep(NA_character_, length(p))
    if (any(ok)) out[ok] <- as.character(Biostrings::subseq(ref[ri[sel][ok]], start = p[ok], width = 1L))
    ifelse(flip, comp(out), out)
  }
  side_rates <- function(removed, five) {
    r <- removed[sam$id]; L <- nchar(r)
    if (!any(L > 0L)) return(empty)
    rbindlist(lapply(seq_len(max(L)), function(d) {
      has <- L >= d
      # 5': d-th base before the insert; 3': d-th base after it. A minus-strand alignment is the reverse complement.
      read_base <- if (five) substr(r, L - d + 1L, L - d + 1L) else substr(r, d, d)
      p <- if (five) ifelse(minus, sam$pos + w - 1L + d, sam$pos - d) else ifelse(minus, sam$pos - d, sam$pos + w - 1L + d)
      g <- rep(NA_character_, length(p)); g[has] <- ref_base(p[has], minus[has], which(has))
      ok <- has & !is.na(g) & read_base != "N"
      n <- sum(ok); m <- sum(ok & read_base == g)
      chance <- if (n) sum(vapply(c("A", "C", "G", "T"), function(b) mean(read_base[ok] == b) * mean(g[ok] == b), 0)) else
        NA_real_
      kappa <- if (n && chance < 1 - 1e-9) (m / n - chance) / (1 - chance) else NA_real_
      data.table(side = if (five) "5p" else "3p", distance = d, tested = n, matched = m,
                 rate = if (n) m / n else NA_real_, chance = chance, kappa = kappa)
    }))
  }
  rbind(side_rates(removed5, TRUE), side_rates(removed3, FALSE))
}

#' Number of removed bases next to the insert that are genomic (to give back), per side
#'
#' Counts consecutive positions from the insert boundary outward with at least \code{min_tested} tested reads, a
#' match rate of at least \code{max_rate} and evidence beyond base composition: chance match rate (from the base
#' frequencies of the removed and the reference bases) at most \code{chance_max} and kappa at least \code{min_kappa}
#' (review of 39a882b: a 1-nt synthetic A tag in front of inserts all preceded by a genomic A matched 100\%, chance
#' 100\%, and undid a correct manual cut). A position whose composition makes the match ambiguous stops the count:
#' the cut is kept there.
#' @param rates output of genome_match_rates()
#' @param composition apply the chance/kappa requirement (FALSE for the de novo adapter gate: its candidate is a
#'   constant sequence by definition and one dominant fragment family is exactly what it must catch)
#' @return named integer c("5p", "3p")
#' @noRd
genome_gate_widths <- function(rates, max_rate = 0.5, min_tested = 200L, min_kappa = 0.5, chance_max = 0.85,
                               composition = TRUE) {
  has_kappa <- composition && all(c("chance", "kappa") %in% names(rates))
  one <- function(s) {
    x <- rates[side == s][order(distance)]
    g <- 0L
    for (k in seq_len(nrow(x))) {
      if (x$distance[k] != g + 1L || x$tested[k] < min_tested || is.na(x$rate[k]) || x$rate[k] < max_rate) break
      if (has_kappa && (is.na(x$kappa[k]) || is.na(x$chance[k]) || x$chance[k] > chance_max ||
                        x$kappa[k] < min_kappa)) break
      g <- g + 1L
    }
    g
  }
  c("5p" = one("5p"), "3p" = one("3p"))
}

#' Gate status from the rates: every side with a cut must have been tested next to the insert
#'
#' "shrunk" (genomic bases given back), "pass" (every cut side tested, none genomic) or "untestable" (a cut side with
#' fewer than \code{min_tested} reads placed next to the insert, or a composition there with chance above
#' \code{chance_max}, e.g. one fragment family: that cut is kept unchecked). \code{untested} names the
#' untested cut sides ("5p", "3p", "5p,3p" or "") and goes to column genome_gate_untested, also next to "shrunk".
#' @noRd
genome_gate_status <- function(rates, g, cut5, cut3, min_tested = 200L, chance_max = 0.85) {
  # tested: enough reads next to the insert, and a base composition that can tell genomic from synthetic bases
  informative <- if (all(c("chance", "kappa") %in% names(rates))) !is.na(rates$kappa) & rates$chance <= chance_max else
    rep(TRUE, nrow(rates))
  tested <- function(s) nrow(rates) > 0L &&
    any(rates$side == s & rates$distance == 1L & rates$tested >= min_tested & informative)
  untested <- c("5p", "3p")[c(isTRUE(cut5 > 0L) && !tested("5p"), isTRUE(cut3 > 0L) && !tested("3p"))]
  list(status = if (any(g > 0L)) "shrunk" else if (length(untested)) "untestable" else "pass",
       untested = paste(untested, collapse = ","))
}

#' One-line summary of gate rates for logs and the barcode table
#' @noRd
genome_gate_summary <- function(rates) {
  if (!nrow(rates)) return("")
  paste(vapply(c("5p", "3p"), function(s) {
    x <- rates[side == s][order(distance)]
    if (!nrow(x)) return(paste0(s, ": -"))
    paste0(s, ": ", paste(round(100 * x$rate), collapse = ","))
  }, ""), collapse = " | ")
}

#' Is the run listed in a manual trim table (barcodes_manual.csv or adapters_manual.csv)?
#' @noRd
trim_manually_specified <- function(trimmed_dir, run) {
  barcode_manually_specified(trimmed_dir, run) || adapter_manually_specified(trimmed_dir, run)
}

#' Should this run be trimmed by the insert finder?
#' @noRd
insert_trim_eligible <- function(study_sample, trimmed_dir, file, file2 = NULL, settings = insert_trim_options()) {
  run <- study_sample$Run
  paired <- !is.null(file2) && length(file2) > 0L && !all(is.na(file2))
  settings$insert_finder != "off" && is_ribo_library(study_sample) && !paired && length(file) == 1L &&
    grepl("\\.(fastq|fq)(\\.gz)?$", file) && !trim_manually_specified(trimmed_dir, run) &&
    is.null(anchored_front_settings(trimmed_dir, run, paired = FALSE)) && fast_trim_enabled(file, NULL, "disable")
}

read_insert_layout <- function(path) {
  x <- utils::read.delim(path, header = FALSE, fill = TRUE, colClasses = "character", quote = "")
  stats::setNames(x$V2, x$V1)
}
layout_int <- function(layout, key) {
  v <- suppressWarnings(as.integer(layout[key]))
  if (length(v) != 1L || is.na(v)) 0L else v
}

#' Run find_read_inserts() with the configured gates
#' @noRd
insert_finder_call <- function(file, calls, layout, settings, reference, reads_to_process = NULL, guarded = NULL) {
  use_ref <- isTRUE(settings$insert_refine) && !is.null(reference)
  args <- list(file = file, calls = calls, layout = layout, sample_reads = settings$insert_sample_reads,
               reads_to_process = reads_to_process, guarded = guarded,
               insert_refine_amb5 = settings$insert_refine_amb5, insert_pool = settings$insert_pool,
               insert_pool_median_drop = settings$insert_pool_median_drop,
               insert_min_length = settings$insert_min_length)
  if (use_ref) args <- c(args, list(reference = reference$star, reference_fasta = reference$fasta,
                                    star = STAR.install()))
  do.call(find_read_inserts, args)
}

#' Genome-match rates of the insert finder's cuts on a prefix of the raw file
#' @param w3 3' flank width between insert and adapter (layout random3 + fixed3_width, or the guarded tail)
#' @noRd
insert_prefix_gate <- function(file, calls_file, w3, reference, work_dir) {
  calls <- data.table::fread(calls_file, select = c("start", "end", "status", "raw_length", "keep"))
  reads <- as.character(Biostrings::readDNAStringSet(file, format = "fastq", nrec = nrow(calls), use.names = FALSE))
  if (length(reads) != nrow(calls)) stop("insert gate: calls and reads differ in number")
  ok <- calls$keep == 1L
  reads <- reads[ok]; calls <- calls[ok]
  insert <- substr(reads, calls$start + 1L, calls$end)
  removed5 <- substr(reads, 1L, calls$start)
  has3 <- w3 > 0L & calls$status == "called" & calls$end + w3 <= calls$raw_length
  removed3 <- ifelse(has3, substr(reads, calls$end + 1L, calls$end + w3), "")
  list(rates = genome_match_rates(removed5, insert, removed3, reference, work_dir),
       cut5 = as.integer(stats::median(calls$start)), kept = mean(ok))
}

#' Does the insert finder abstain on this library? (reason, or NULL when it calls reads)
#'
#' A mixed layout makes every call "abstain" (insertfinder.cpp locate()); a prefix where nearly every read abstains
#' (fixed 5' block not found) is treated the same way. Such runs get the classic trim.
#' @noRd
insert_prefix_abstained <- function(layout, prefix_calls, max_abstain = 0.99) {
  if (identical(unname(layout["mixed"]), "1")) return("mixed layout")
  st <- data.table::fread(prefix_calls, select = "status")$status
  if (length(st) && mean(st == "abstain") >= max_abstain)
    return(paste0(round(100 * mean(st == "abstain")), "% of prefix reads abstain"))
  NULL
}

#' Can the full calls be streamed into trimcollapse? (sequence-only calls: no reference refinement, no pooling)
#' @noRd
insert_stream_possible <- function(settings, reference) {
  isTRUE(getOption("massiveNGSpipe.insert_stream", TRUE)) && !isTRUE(settings$insert_pool) &&
    !(isTRUE(settings$insert_refine) && !is.null(reference))
}

#' Insert-finder trim pass of one run: prefix layout, genome-match gate, full calls, per-read trim + collapse
#'
#' Writes the usual trim outputs (trim/report_<id>.json, trim/SINGLE/collapsed_trimmed_<id>.fasta.gz) plus
#' trim/insert_finder/<id>_layout.tsv and <id>_genome_gate.csv. The per-read calls file is temporary.
#' @param barcode_dt the classic detector's row (kept in classic_* columns for comparison)
#' @return barcode_dt row describing the cuts applied, or NULL when the insert finder abstains on the library
#'   (\code{insert_prefix_abstained()}): the caller then uses the classic trim
#' @noRd
insert_trim_pass <- function(barcode_dt, study_sample, target_dir, trimmed_dir, file,
                             settings = insert_trim_options(),
                             reference = getOption("massiveNGSpipe.insert_reference", NULL)) {
  run <- study_sample$Run
  id <- trimcollapse_id(file)
  work <- file.path(path.expand(trimmed_dir), "insert_finder")
  dir.create(work, showWarnings = FALSE, recursive = TRUE)
  tmp <- tempfile(paste0(id, "_"), tmpdir = work)
  dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  # insert_guard = "detector" (v3.2 option): the classic detector's call (barcode_dt) fixes the insert finder's widths
  guard0 <- NULL
  if (identical(settings$insert_guard, "detector")) {
    guard0 <- insert_detector_guard(barcode_dt)
    if (is.null(guard0)) message("Insert finder: no usable detector call (barcode widths missing), unguarded it07")
  }
  message("Insert finder (it07", if (settings$insert_refine) " + refine", if (settings$insert_pool) " + pool",
          if (!is.null(guard0)) paste0(" + detector guard ", guard0$cut5, "/", guard0$cut3), "): ", run)
  trim_progress_mark(trimmed_dir, run, "insert finder prefix")
  # 1. layout and calls on a prefix: what the full pass will do, for the gate
  insert_finder_call(file, file.path(tmp, "prefix_calls.tsv"), file.path(tmp, "prefix_layout.tsv"), settings, reference,
                     reads_to_process = settings$genome_match_reads, guarded = guard0)
  layout <- read_insert_layout(file.path(tmp, "prefix_layout.tsv"))
  # The finder abstains on every read of a mixed layout (two competing 3' contexts, layout "mixed" 1; e.g.
  # PRJNA634994, PRJNA200706, PRJNA944112): a per-read trim would drop the whole library. Classic trim instead.
  abstained <- insert_prefix_abstained(layout, file.path(tmp, "prefix_calls.tsv"))
  if (!is.null(abstained)) {
    message("Insert finder abstains (", abstained, "): classic trim for ", run)
    return(NULL)
  }
  adapter <- unname(layout["adapter"]); if (is.na(adapter)) adapter <- ""
  if (!is.null(guard0) && nzchar(guard0$adapter)) adapter <- guard0$adapter
  w3 <- if (is.null(guard0)) layout_int(layout, "random3") + layout_int(layout, "fixed3_width") else guard0$cut3
  gate <- "off"; g <- c("5p" = 0L, "3p" = 0L); rates_txt <- ""; guarded <- guard0; untested <- ""
  cut5 <- NA_integer_
  if (settings$genome_match_gate) {
    if (is.null(reference)) {
      gate <- "no_reference"
      message("Genome-match gate: no compact reference for this organism, gate skipped")
    } else {
      trim_progress_mark(trimmed_dir, run, "genome gate")
      pg <- insert_prefix_gate(file, file.path(tmp, "prefix_calls.tsv"), w3, reference, tmp)
      cut5 <- pg$cut5
      g <- genome_gate_widths(pg$rates, settings$genome_match_max_rate)
      rates_txt <- genome_gate_summary(pg$rates)
      data.table::fwrite(pg$rates, file.path(work, paste0(id, "_genome_gate.csv")))
      st <- genome_gate_status(pg$rates, g, cut5, w3)
      gate <- if (!nrow(pg$rates)) "no_cut" else st$status
      untested <- st$untested
      message("Genome-match gate (% removed bases matching the reference, from the insert outward): ", rates_txt,
              " -> ", gate)
      if (any(g > 0L)) {
        # Give genomic bases back to the insert: rerun with fixed widths (the it07 5' median minus the genomic run)
        guarded <- list(adapter = if (grepl("^[ACGT]{5,}(,[ACGT]{5,})*$", adapter)) adapter else "",
                        cut5 = max(0L, cut5 - g[["5p"]]), cut3 = max(0L, w3 - g[["3p"]]))
        message("Genome-match gate: cuts set to 5' ", guarded$cut5, " / 3' ", guarded$cut3, " nt (was ", cut5, " / ", w3, ")")
      }
    }
  }
  # 2. full calls, then the per-read trim + collapse
  calls <- file.path(tmp, "calls.tsv"); layout_file <- file.path(tmp, "layout.tsv")
  label <- if (grepl("^[ACGT]+(,|$)", adapter)) sub(",.*", "", adapter) else "disable"   # report label only
  if (insert_stream_possible(settings, reference)) {
    # Sequence-only calls (the default) are streamed into trimcollapse: no calls TSV (1-2 GB per run) is written and
    # read back, and the single-threaded finder runs alongside the trim + collapse instead of before it. Same calls.
    trim_progress_mark(trimmed_dir, run, "insert finder + trim+collapse (streamed)")
    trimcollapse_run(file, target_dir, label, min.length = settings$insert_min_length,
                     cuts_command = insert_finder_stream_command(file, layout_file, settings$insert_sample_reads,
                                                                 guarded, settings$insert_min_length),
                     cuts_keep_unresolved = settings$insert_keep_unresolved)
    insert_layout_sequence_method(layout_file)
  } else {
    trim_progress_mark(trimmed_dir, run, "insert finder full")
    insert_finder_call(file, calls, layout_file, settings, reference, guarded = guarded)
    trim_progress_mark(trimmed_dir, run, "trim+collapse")
    trimcollapse_run(file, target_dir, label, min.length = settings$insert_min_length, cuts = calls,
                     cuts_keep_unresolved = settings$insert_keep_unresolved)
  }
  layout_full <- read_insert_layout(layout_file)
  file.copy(layout_file, file.path(work, paste0(id, "_layout.tsv")), overwrite = TRUE)
  report <- jsonlite::fromJSON(file.path(trimmed_dir, paste0("report_", id, ".json")))
  before <- report$summary$before_filtering$total_reads; after <- report$summary$after_filtering$total_reads
  out <- data.table::copy(barcode_dt)
  for (k in c("adapter", "barcode5p_size", "barcode3p_size")) out[, (paste0("classic_", k)) := barcode_dt[[k]]]
  final5 <- if (is.null(guarded)) layout_int(layout_full, "front") else guarded$cut5
  final3 <- if (is.null(guarded)) w3 else guarded$cut3
  insert_adapter <- if (nzchar(adapter)) adapter else "passed"   # not inside j: there `adapter` is the column
  out[, `:=`(adapter = insert_adapter,
             barcode_detected = final5 > 0 || final3 > 0,
             barcode5p_size = final5, barcode3p_size = final3,
             trim_engine = "insert_finder_it07",
             insert_method = unname(layout_full["insert_method"]),
             insert_reason = unname(layout_full["insert_reason"]),
             insert_kept_fraction = if (before) round(after / before, 4) else NA_real_,
             insert_rejected_reads = if (is.null(report$filtering_result$insert_rejected_reads)) NA_real_ else
               report$filtering_result$insert_rejected_reads,
             genome_gate = gate, genome_gate_untested = untested, genome_gate_5p_genomic = g[["5p"]],
             genome_gate_3p_genomic = g[["3p"]], genome_gate_rates = rates_txt)]
  out
}

#' Genome-match gate on the classic trim's cuts: detector calls and barcodes_manual.csv rows
#'
#' Adapter-trims a prefix of the raw file with the trim adapter, removes the 5'/3' widths and compares the removed
#' bases with the reference. Returns barcode_dt with the widths shrunk by the genomic bases. One implementation for
#' every cut source: the detector (insert_finder = "off" or runs it does not handle) and manual rows (since
#' 2026-11-30, \code{genome_match_gate_manual}); the insert finder uses the same rates and widths on its own calls.
#' @param source "detector" or "manual": recorded in column genome_gate_source; manual rows are gated only when
#'   \code{settings$genome_match_gate_manual} is TRUE
#' @param min_tested reads needed at a position for it to count (fewer at every position: genome_gate "untestable",
#'   cut kept)
#' @noRd
classic_genome_gate <- function(barcode_dt, file, adapter, trimmed_dir, settings = insert_trim_options(),
                                reference = getOption("massiveNGSpipe.insert_reference", NULL),
                                source = c("detector", "manual"), min_tested = 200L) {
  source <- match.arg(source)
  b5 <- as.integer(barcode_dt$barcode5p_size); b3 <- as.integer(barcode_dt$barcode3p_size)
  out <- data.table::copy(barcode_dt)
  enabled <- settings$genome_match_gate && (source == "detector" || !isFALSE(settings$genome_match_gate_manual))
  if (!enabled || (b5 == 0L && b3 == 0L) || !grepl("\\.(fastq|fq)(\\.gz)?$", file) ||
      !(adapter == "disable" || grepl("^[ACGT]+$", adapter))) return(out)
  out[, genome_gate_source := source]
  if (is.null(reference)) {
    message("Genome-match gate: no compact reference for this organism, gate skipped")
    out[, genome_gate := "no_reference"]
    return(out)
  }
  work <- file.path(path.expand(trimmed_dir), "insert_finder")
  dir.create(work, showWarnings = FALSE, recursive = TRUE)
  tmp <- tempfile("classic_gate_", tmpdir = work); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  fq <- file.path(tmp, "adapter_trimmed.fastq")
  trimcollapse_run(file, tmp, adapter, min.length = b5 + b3 + 18L, reads_to_process = settings$genome_match_reads,
                   fastq_out = fq, json = file.path(tmp, "report.json"))
  trimmed <- Biostrings::readDNAStringSet(fq, format = "fastq", use.names = TRUE)
  reads <- as.character(trimmed); w <- nchar(reads)
  # 3' molecule end: the adapter was found in the read (trimmed shorter than its raw read; review of 39a882b: reads
  # tied at the longest trimmed length were skipped, so libraries of equal-length inserts were never 3'-tested).
  # Without an adapter ("disable", pre-trimmed reads) a read shorter than the longest raw read ends at the molecule.
  raw_set <- Biostrings::readDNAStringSet(file, format = "fastq", nrec = settings$genome_match_reads, use.names = TRUE)
  raw <- stats::setNames(Biostrings::width(raw_set), names(raw_set)); rm(raw_set)
  raw_w <- unname(raw[match(names(trimmed), names(raw))])
  if (adapter == "disable" || anyNA(raw_w) || anyDuplicated(names(raw))) raw_w <- rep(max(raw), length(w))
  ends3 <- if (adapter == "disable") w < max(raw) else w < raw_w
  insert <- substr(reads, b5 + 1L, w - b3)
  removed5 <- substr(reads, 1L, b5)
  removed3 <- ifelse(!ends3 | b3 == 0L, "", substr(reads, w - b3 + 1L, w))
  rates <- genome_match_rates(removed5, insert, removed3, reference, tmp)
  g <- genome_gate_widths(rates, settings$genome_match_max_rate, min_tested)
  txt <- genome_gate_summary(rates)
  data.table::fwrite(rates, file.path(work, paste0(trimcollapse_id(file), "_genome_gate.csv")))
  st <- genome_gate_status(rates, g, b5, b3, min_tested)
  message("Genome-match gate on ", source, " cuts ", b5, "/", b3, " (% matching the reference): ", txt)
  if (nzchar(st$untested)) message("Genome-match gate: too few reads placed next to the insert on side ", st$untested,
                                   "; ", source, " cut kept there (review)")
  if (any(g > 0L)) message("Genome-match gate: ", source, " cuts set to 5' ", max(0L, b5 - g[["5p"]]), " / 3' ",
                           max(0L, b3 - g[["3p"]]), if (source == "manual") " (barcodes_manual.csv row not changed)")
  out[, `:=`(classic_barcode5p_size = b5, classic_barcode3p_size = b3,
             barcode5p_size = max(0L, b5 - g[["5p"]]), barcode3p_size = max(0L, b3 - g[["3p"]]),
             genome_gate = st$status, genome_gate_untested = st$untested,
             genome_gate_5p_genomic = g[["5p"]], genome_gate_3p_genomic = g[["3p"]], genome_gate_rates = txt)]
  out[, barcode_detected := barcode5p_size > 0 | barcode3p_size > 0]
  out
}

#' Genome-match gate on a de novo adapter: the constant sequence of a real adapter is not in the genome
#'
#' \code{adapter_denovo()} takes the most frequent 12-mer of the read 3' parts. In pre-trimmed submissions that is an
#' abundant RNA fragment (trim_shift_audit_20261130: SRR23176618 CGCGACCTCAGA, SRR057521 CTTTGGTGACTC, SRR12651183
#' ATGTACACGGAG). Reads holding the candidate at position p are tested with \code{genome_match_rates()} (multi-mapping
#' alignments allowed: fragments of multi-copy rRNA) in one of two ways:
#' \itemize{
#'  \item p > 18: the part before the candidate is the insert, the candidate and the next bases are the removed 3'
#'   bases. A real adapter matches the reference next to the insert ~25\% from its first base, a fragment continues
#'   it: rejected when the first \code{min_genomic} removed positions are genomic.
#'  \item 1 < p <= 18 and at least 18 nt from p to the read end: the candidate segment is the "insert" and the bases
#'   before it the removed 5' bases. A real adapter segment does not align to the reference at all; a fragment
#'   aligns and the bases before it continue the reference: rejected when the 3 bases before it are genomic.
#'  \item p = 1 (the upstream walk of \code{adapter_denovo()} reached the read start: no variable insert before the
#'   candidate in most reads; review of 39a882b): the reads from the candidate on (at least 18 nt) are aligned; a
#'   real adapter (adapter dimers) does not align, a fragment does: rejected when at least \code{min_placed} of
#'   them align end-to-end.
#' }
#' Alignment errors (e.g. a stale reference path) leave the candidate untested and accepted, as without a reference.
#' @param reads character, raw read sequences (the scan sample)
#' @param adapter the de novo adapter
#' @return list(accept, genomic3, genomic5, rates, reason)
#' @noRd
denovo_adapter_genome_gate <- function(reads, adapter, reference, work_dir, settings = insert_trim_options(),
                                       ext = 20L, min_genomic = 6L, min_genomic_before = 3L, min_tested = 200L,
                                       min_placed = 0.5, max_start_reads = 5000L) {
  keep <- function(reason, rates = data.table())
    list(accept = TRUE, genomic3 = NA_integer_, genomic5 = NA_integer_, rates = rates, reason = reason)
  if (!isTRUE(settings$genome_match_gate)) return(keep("gate off"))
  if (is.null(reference)) return(keep("no compact reference: not tested"))
  pos <- regexpr(adapter, reads, fixed = TRUE)
  after <- pos > 18L                                               # insert before the candidate
  within <- pos > 1L & pos <= 18L & nchar(reads) - pos + 1L >= 18L # candidate segment long enough to align
  at_start <- pos == 1L & nchar(reads) >= 18L                     # walked to the read start: whole read is the segment
  if (sum(after) + sum(within) < min_tested && sum(at_start) < min_tested)
    return(keep("too few reads with the adapter: not tested"))
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
  res <- tryCatch({
    if (sum(at_start) >= min_tested) {
      seg <- utils::head(reads[at_start], max_start_reads)
      seg <- seg[!grepl("N", seg)]
      placed <- if (length(seg)) nrow(genome_align_inserts(seg, seq_along(seg), reference, work_dir,
                                                         max_multimap = 20L)) / length(seg) else 0
      if (length(seg) >= min_tested && placed >= min_placed)
        return(list(accept = FALSE, genomic3 = NA_integer_, genomic5 = NA_integer_, rates = data.table(),
                    reason = paste0("de novo adapter ", adapter, " starts ", sum(at_start), " reads and ",
                                    round(100 * placed), "% of those reads align to the reference: an abundant ",
                                    "fragment, not an adapter: rejected")))
    }
    if (sum(after) + sum(within) < min_tested) return(keep("too few reads with the adapter inside the read: not tested"))
    r <- reads[after | within]; p <- pos[after | within]; a <- after[after | within]
    insert <- ifelse(a, substr(r, 1L, p - 1L), substr(r, p, nchar(r)))
    removed3 <- ifelse(a, substr(r, p, p + ext - 1L), "")
    removed5 <- ifelse(a, "", substr(r, 1L, p - 1L))
    genome_match_rates(removed5, insert, removed3, reference, work_dir, max_multimap = 20L)
  }, error = function(e) keep(paste("gate failed, not tested:", trimws(conditionMessage(e)))))
  if (!is.data.frame(res)) return(res)
  rates <- res
  g <- genome_gate_widths(rates, settings$genome_match_max_rate, min_tested, composition = FALSE)
  txt <- genome_gate_summary(rates)
  if (!nrow(rates) || !any(rates$distance == 1L & rates$tested >= min_tested)) {
    # no adapter segment aligned and too few inserts before it: what a real adapter of a pre-trimmed library gives
    return(keep(paste("too few reads placed in the reference: not tested", txt), rates))
  }
  if (g[["3p"]] >= min(min_genomic, nchar(adapter)) || g[["5p"]] >= min_genomic_before)
    return(list(accept = FALSE, genomic3 = g[["3p"]], genomic5 = g[["5p"]], rates = rates,
                reason = paste0("de novo adapter ", adapter, " is in the reference, continuous with the read (", txt,
                                "): an abundant fragment, not an adapter: rejected")))
  list(accept = TRUE, genomic3 = g[["3p"]], genomic5 = g[["5p"]], rates = rates, reason = paste0("not genomic (", txt, ")"))
}
