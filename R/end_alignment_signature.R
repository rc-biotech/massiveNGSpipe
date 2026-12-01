#' Technical bases at the read ends from a pilot alignment ("alignment fingerprint", detector v3.1)
#'
#' A STAR \code{--alignEndsType Local} pass with the mNGSp genome-step settings shows bases that were not copied from
#' the RNA (UMI, barcode, linker, untemplated additions) in three ways (simulation on chr22, 2026-12-01,
#' insert_detection_v3_20261201/REVIEW.md):
#' \itemize{
#'  \item a terminal spliced block of 5-\code{max_k} nt whose junction is not annotated (a "mini-exon": the tag is
#'  placed somewhere in the 0-590 kb intron window, e.g. \code{8M16820N7M4526N25M} for an 8 nt 5' UMI);
#'  \item a soft clip;
#'  \item an extension into tag bases that match the genome by chance, which shortens the clip by j bases with
#'  probability about (1/4)^j: the clip length then has its mode at k with a short tail below k.
#' }
#' Per read end (5' / 3' in read orientation, strand-aware), the technical length estimate of a read is
#' e = soft clip + (length of the terminal block when it is adjacent to an unannotated junction and at most
#' \code{max_k} nt). The library call is the e with the largest drop to e + 1 (a tag stops at k; chance extensions only
#' shorten e), when e = k and e = k-2 .. k hold enough of the mapped reads.
#'
#' @param bam_or_sam path to a BAM or SAM file of the pilot pass (adapter-trimmed reads, all alignments; only primary
#' alignments are used). The SEQ of unmapped records (\code{--outSAMunmapped Within}) is used for the base entropy.
#' @param sjdb annotated junctions: NULL (every junction counts as unannotated, with a warning), a STAR index directory
#' (its \code{sjdbList.out.tab}), a path to a \code{sjdbList.out.tab} / \code{SJ.out.tab}-style table (chr, first and
#' last intron base) or a data.frame with those 3 columns
#' @param max_k largest technical length reported (and largest mini-exon counted)
#' @param genome NULL or an indexed FASTA (path or \code{Rsamtools::FaFile}) for the per-position mismatch rate; when
#' NULL the MD tag is used if present, else the mismatch profile is NA
#' @param mismatch_reads unspliced, indel-free primary alignments used for the mismatch profile at most
#' @param min_reads mapped primary reads needed for a call
#' @param min_support share of mapped reads with e = k needed for a call
#' @param min_window share of mapped reads with e in k-2 .. k needed for a call
#' @param min_support_short share needed for k <= 2 (a clean library has single-base untemplated additions and
#' terminal sequencing errors at the read ends)
#' @param min_excess NA (off) or the share of reads with e >= k, minus the same share at the other end of the same
#' reads, needed for a call (reported as "excess" either way; off by default since a tag at both ends has no excess)
#' @param tail_ratio e = k must hold at least this many times the reads of e = k + 1 (a real tag of k nt stops at k:
#' only clips longer than the tag, from errors or a next technical block, lie above it)
#' @param fixed_share mean top-base share over the k end positions at or above which the tag is "fixed" (barcode),
#' otherwise "random" (UMI)
#' @param strata number of read-length strata (quantiles of the read length of the mapped primary reads) in which the
#' call is repeated (detector v3.2: a short tag is only cut when its call is stable across read lengths); 0 or 1: off
#' @param min_strata_reads mapped reads a stratum needs to be tested
#' @param strata_tolerance a tested stratum may call k +- this many nt and still count as stable (column stable:
#' all tested strata call within the tolerance and those calling exactly k hold more than half of their reads)
#' @return list: \code{calls} data.table (side, k, type, support, window = share of mapped reads with e in k-2 .. k,
#' i.e. reads that carry the tag, excess, confidence, n_mapped, call TRUE/FALSE, reason, strata_tested, strata_agree,
#' strata_share, stable: TRUE when at least 2 strata were tested, all called k +- strata_tolerance and the strata at
#' exactly k hold most of their reads; NA when fewer than 2 were tested),
#' \code{strata} data.table (side, stratum, len_min, len_max, n, k, call), \code{hist} data.table (side, e, clip, mini_exon, combined: share of mapped primary reads), \code{mismatch}
#' data.table (side, pos = aligned base from the read end 1..18, rate, n), \code{entropy} data.table (side, pos, top,
#' entropy of the read bases), \code{n} counts
#' @examples
#' \dontrun{
#' sig <- end_alignment_signature("pilot_Aligned.out.sam", sjdb = "references/homo_sapiens/STAR_index/genomeDir")
#' sig$calls
#' }
#' @export
end_alignment_signature <- function(bam_or_sam, sjdb = NULL, max_k = 18L, genome = NULL, mismatch_reads = 1e5,
                                    min_reads = 300L, min_support = 0.1, min_window = 0.35, min_support_short = 0.5,
                                    min_excess = NA, tail_ratio = 2, fixed_share = 0.75, strata = 3L,
                                    min_strata_reads = 300L, strata_tolerance = 1L) {
  max_k <- as.integer(max_k)
  aln <- read_alignment_ends(bam_or_sam)
  junc <- read_sjdb_junctions(sjdb)
  prim <- aln[bitwAnd(flag, 4L + 256L + 2048L) == 0L & cigar != "*"]
  n_total <- sum(bitwAnd(aln$flag, 256L + 2048L) == 0L)
  ends <- cigar_end_blocks(prim$cigar, prim$pos)
  minus <- bitwAnd(prim$flag, 16L) > 0
  annotated <- function(start, end) {
    if (is.null(junc)) return(rep(FALSE, length(start)))
    !is.na(start) & paste(prim$rname, start, end) %chin% junc
  }
  annL <- annotated(ends$intronL_start, ends$intronL_end)
  annR <- annotated(ends$intronR_start, ends$intronR_end)
  miniL <- ifelse(!is.na(ends$intronL_start) & !annL & ends$blockL <= max_k, ends$blockL, 0L)
  miniR <- ifelse(!is.na(ends$intronR_start) & !annR & ends$blockR <= max_k, ends$blockR, 0L)
  per_read <- data.table::data.table(
    clip5 = ifelse(minus, ends$clipR, ends$clipL), clip3 = ifelse(minus, ends$clipL, ends$clipR),
    mini5 = ifelse(minus, miniR, miniL), mini3 = ifelse(minus, miniL, miniR))
  per_read[, `:=`(e5 = pmin(clip5 + mini5, max_k + 1L), e3 = pmin(clip3 + mini3, max_k + 1L),
                  len = nchar(prim$seq))]
  n_mapped <- nrow(per_read)
  hist <- signature_hist(per_read, max_k)

  # read bases in read orientation, all primary records (mapped and unmapped)
  seqs <- aln[bitwAnd(flag, 256L + 2048L) == 0L & seq != "*"]
  rd <- ifelse(bitwAnd(seqs$flag, 16L) > 0, rev_comp_chr(seqs$seq), seqs$seq)
  entropy <- data.table::rbindlist(lapply(c("5p", "3p"), function(s) end_base_entropy(rd, s, max_k)))

  mismatch <- end_mismatch_profile(prim, ends, minus, genome, n = mismatch_reads)

  call_hist <- function(hist, n, min_n) data.table::rbindlist(lapply(c("5p", "3p"), function(s) {
    h <- hist[side == s]$combined; other <- hist[side != s]$combined
    signature_call(h, other, entropy[side == s], s, n, max_k, min_n, min_support, min_window,
                   min_support_short, min_excess, tail_ratio, fixed_share)
  }))
  calls <- call_hist(hist, n_mapped, min_reads)
  # the same call within read-length strata (v3.2 stability check)
  strata_tab <- data.table::data.table(side = character(), stratum = integer(), len_min = integer(),
                                       len_max = integer(), n = integer(), k = integer(), call = logical())
  if (strata >= 2L && n_mapped > 0L) {
    br <- unique(stats::quantile(per_read$len, seq(0, 1, length.out = strata + 1L), names = FALSE, type = 1))
    st <- if (length(br) >= 2L) findInterval(per_read$len, br[-c(1L, length(br))], left.open = TRUE) + 1L else
      rep(1L, n_mapped)
    strata_tab <- data.table::rbindlist(lapply(sort(unique(st)), function(j) {
      pr <- per_read[st == j]
      cj <- call_hist(signature_hist(pr, max_k), nrow(pr), min_strata_reads)
      data.table::data.table(side = cj$side, stratum = j, len_min = min(pr$len), len_max = max(pr$len),
                             n = nrow(pr), k = cj$k, call = cj$call)
    }))
  }
  tested <- strata_tab[n >= min_strata_reads]
  calls[, `:=`(strata_tested = vapply(side, function(s) nrow(tested[side == s]), 0L),
               strata_agree = vapply(seq_len(.N), function(i)
                 sum(tested[side == calls$side[i]]$call & tested[side == calls$side[i]]$k == calls$k[i]), 0L))]
  # stable: every tested stratum calls a tag within strata_tolerance nt of k and the strata calling exactly k hold
  # the majority of the tested reads (real libraries: the longest-read stratum, mostly reads without an adapter,
  # often calls k + 1: SRR27177526 2/2/3, SRR28976196 4/4/5)
  near <- vapply(seq_len(nrow(calls)), function(i) {
    t <- tested[side == calls$side[i]]
    if (!nrow(t)) return(NA_real_)
    if (!all(t$call & abs(t$k - calls$k[i]) <= strata_tolerance)) return(0)
    sum(t$n[t$k == calls$k[i]]) / sum(t$n)
  }, 0)
  calls[, strata_share := round(near, 4)]
  calls[, stable := ifelse(strata_tested >= 2L, call & !is.na(near) & near > 0.5, NA)]
  list(calls = calls, strata = strata_tab, hist = hist, mismatch = mismatch, entropy = entropy,
       n = c(records = n_total, mapped_primary = n_mapped,
             spliced = sum(!is.na(ends$intronL_start)),
             mini_exon_5p = sum(per_read$mini5 > 0), mini_exon_3p = sum(per_read$mini3 > 0)))
}

#' Technical-length histograms (clip, mini-exon, combined) of per-read ends, as shares of the reads
#' @param per_read data.table with clip5, clip3, mini5, mini3, e5, e3
#' @noRd
signature_hist <- function(per_read, max_k) {
  share <- function(x) tabulate(x + 1L, max_k + 2L) / max(1L, length(x))
  data.table::rbindlist(lapply(c("5p", "3p"), function(s) {
    cl <- per_read[[paste0("clip", substr(s, 1, 1))]]; mi <- per_read[[paste0("mini", substr(s, 1, 1))]]
    e <- per_read[[paste0("e", substr(s, 1, 1))]]
    data.table::data.table(side = s, e = 0:(max_k + 1L), clip = share(pmin(cl, max_k + 1L)),
                           mini_exon = share(pmin(mi, max_k + 1L)), combined = share(e))
  }))
}

#' Call k at one read end from the combined technical-length histogram
#'
#' k is the e with the largest drop to e + 1: a tag of k nt gives e = k - j with j the chance extension (about
#' geometric, mostly 0) and almost never e > k. When STAR keeps only a few reads (both ends tagged, 10-12 nt each: 85-98\%
#' "too short"), the kept reads are those with long extensions and the mode moves below k, but the drop stays at k.
#' @param h share of mapped reads with e = 0 .. max_k + 1 at this end
#' @param other the same at the other end
#' @noRd
signature_call <- function(h, other, ent, side, n_mapped, max_k, min_reads, min_support, min_window,
                           min_support_short, min_excess, tail_ratio, fixed_share) {
  window <- NA_real_
  res <- function(k, call, reason, support = NA_real_, excess = NA_real_, type = NA_character_, conf = "none")
    data.table::data.table(side = side, k = as.integer(k), type = type, support = round(support, 4),
                           window = round(window, 4), excess = round(excess, 4), confidence = conf, n_mapped = n_mapped, call = call,
                           reason = reason)
  if (n_mapped < min_reads) return(res(0L, FALSE, paste0("too few mapped reads (", n_mapped, " < ", min_reads, ")")))
  e <- 0:(max_k + 1L)
  cand <- 1:max_k
  drop <- h[cand + 1L] - h[cand + 2L]
  k <- cand[which.max(drop)]
  support <- h[k + 1L]
  window <- sum(h[(max(1L, k - 2L):k) + 1L])
  excess <- sum(h[e >= k]) - sum(other[e >= k])
  above <- h[k + 2L]                                     # e = k + 1 (bin max_k + 1 is "longer than max_k")
  top <- ent[pos <= k]$top
  type <- if (length(top) && mean(top) >= fixed_share) "fixed" else "random"
  why <- character()
  if (k <= 2L && support < min_support_short)
    why <- c(why, paste0("e=", k, " holds ", round(support, 3), " < ", min_support_short, " (k <= 2)"))
  if (support < min_support) why <- c(why, paste0("e=", k, " holds ", round(support, 3), " < ", min_support))
  if (window < min_window) why <- c(why, paste0("e=", max(1L, k - 2L), "..", k, " hold ", round(window, 3), " < ",
                                                min_window))
  if (!is.na(min_excess) && excess < min_excess) why <- c(why, paste0("excess over the other end ", round(excess, 3),
                                                                      " < ", min_excess))
  if (support < tail_ratio * above) why <- c(why, paste0("no drop after k (", round(support, 3), " vs ",
                                                          round(above, 3), " at e=", k + 1L, ")"))
  if (length(why)) return(res(0L, FALSE, paste0("best drop at e=", k, ": ", paste(why, collapse = "; ")), support,
                              excess))
  conf <- if (window >= 2 * min_window && support >= 2 * min_support) "high" else "medium"
  res(k, TRUE, paste0("drop after e=", k, ": ", round(100 * support), "% of mapped reads at k, ", round(100 * window),
                      "% at k-2..k"), support, excess, type, conf)
}

#' Primary fields of a BAM or SAM for end_alignment_signature()
#' @return data.table qname, flag, rname, pos, cigar, seq, md (NA when absent)
#' @noRd
read_alignment_ends <- function(file) {
  stopifnot(length(file) == 1, file.exists(file))
  if (grepl("\\.bam$", file, ignore.case = TRUE)) {
    if (!requireNamespace("Rsamtools", quietly = TRUE)) stop("end_alignment_signature(): BAM input needs Rsamtools")
    p <- Rsamtools::ScanBamParam(what = c("qname", "flag", "rname", "pos", "cigar", "seq"), tag = "MD")
    b <- Rsamtools::scanBam(file, param = p)[[1]]
    md <- if (is.null(b$tag$MD)) rep(NA_character_, length(b$flag)) else as.character(b$tag$MD)
    return(data.table::data.table(qname = b$qname, flag = b$flag, rname = as.character(b$rname),
                                  pos = b$pos, cigar = ifelse(is.na(b$cigar), "*", b$cigar),
                                  seq = as.character(b$seq), md = md))
  }
  # line based: SAM records have a variable number of tag columns, which makes fread() stop early
  l <- readLines(file)
  l <- l[!startsWith(l, "@") & nzchar(l)]
  if (!length(l)) return(data.table::data.table(qname = character(), flag = integer(), rname = character(),
                                                pos = integer(), cigar = character(), seq = character(),
                                                md = character()))
  x <- data.table::tstrsplit(l, "\t", fixed = TRUE, keep = c(1:4, 6L, 10L))
  m <- regexpr("\tMD:Z:[^\t]+", l)
  md <- rep(NA_character_, length(l)); md[m > 0] <- substring(regmatches(l, m), 7L)
  data.table::data.table(qname = x[[1]], flag = as.integer(x[[2]]), rname = x[[3]], pos = as.integer(x[[4]]),
                         cigar = x[[5]], seq = x[[6]], md = md)
}

#' Annotated junction keys "chr start end" (first and last intron base)
#' @noRd
read_sjdb_junctions <- function(sjdb) {
  if (is.null(sjdb)) {
    warning("end_alignment_signature(): no sjdb given, every junction counts as unannotated")
    return(NULL)
  }
  if (is.character(sjdb)) {
    if (dir.exists(sjdb)) sjdb <- file.path(sjdb, "sjdbList.out.tab")
    if (!file.exists(sjdb)) stop("end_alignment_signature(): sjdb file not found: ", sjdb)
    if (file.size(sjdb) == 0) return(character())   # index without annotated junctions
    sjdb <- data.table::fread(sjdb, header = FALSE, sep = "\t", colClasses = list(character = 1))
  }
  sjdb <- data.table::as.data.table(sjdb)
  unique(paste(sjdb[[1]], as.integer(sjdb[[2]]), as.integer(sjdb[[3]])))
}

#' Terminal soft clips, blocks and junctions of CIGAR strings (vectorised)
#'
#' Left/right as on the reference. blockL: read bases (M, I, =, X) before the first N; intronL_start/end: first and
#' last base of that intron (NA when unspliced); blockR / intronR_*: the same after the last N. Hard clips are ignored.
#' @noRd
cigar_end_blocks <- function(cigar, pos) {
  nr <- length(cigar)
  ops <- suppressWarnings(GenomicAlignments::explodeCigarOps(cigar))        # deprecated for cigarillo in >= 1.45.5
  lens <- suppressWarnings(GenomicAlignments::explodeCigarOpLengths(cigar))
  O <- unlist(ops, use.names = FALSE); L <- unlist(lens, use.names = FALSE)
  R <- rep.int(seq_len(nr), lengths(ops))
  keep <- O != "H"; O <- O[keep]; L <- L[keep]; R <- R[keep]
  n <- tabulate(R, nr); last <- cumsum(n); first <- last - n + 1L
  readc <- O %in% c("M", "I", "=", "X"); refc <- O %in% c("M", "D", "N", "=", "X")
  CR <- cumsum(as.numeric(L) * readc); CF <- cumsum(as.numeric(L) * refc)
  CR0 <- c(0, CR)[first]; CF0 <- c(0, CF)[first]
  clipL <- ifelse(O[first] == "S", L[first], 0L); clipR <- ifelse(O[last] == "S", L[last], 0L)
  iN <- which(O == "N")
  fN <- iN[match(seq_len(nr), R[iN])]; riN <- rev(iN); lN <- riN[match(seq_len(nr), R[riN])]
  sp <- !is.na(fN)
  blockL <- blockR <- rep(NA_integer_, nr)
  iLs <- iLe <- iRs <- iRe <- rep(NA_integer_, nr)
  if (any(sp)) {
    f <- fN[sp]; l <- lN[sp]
    blockL[sp] <- as.integer(CR[f - 1L] - CR0[sp])
    blockR[sp] <- as.integer(CR[last[sp]] - CR[l])
    iLs[sp] <- as.integer(pos[sp] + CF[f - 1L] - CF0[sp]); iLe[sp] <- iLs[sp] + L[f] - 1L
    iRs[sp] <- as.integer(pos[sp] + CF[l - 1L] - CF0[sp]); iRe[sp] <- iRs[sp] + L[l] - 1L
  }
  data.table::data.table(clipL = as.integer(clipL), clipR = as.integer(clipR), blockL = blockL, blockR = blockR,
                         intronL_start = iLs, intronL_end = iLe, intronR_start = iRs, intronR_end = iRe,
                         simple = vapply(ops, function(o) all(o %in% c("M", "S", "H")), logical(1)))
}

rev_comp_chr <- function(x) {
  if (!length(x)) return(character())
  as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
}

#' Top-base share and entropy of the read bases at end positions 1..max_k (read orientation)
#' @noRd
end_base_entropy <- function(rd, side, max_k) {
  rd <- rd[nchar(rd) >= max_k + 10L]
  if (side == "3p") rd <- as.character(Biostrings::reverse(Biostrings::BStringSet(rd)))
  if (length(rd) > 2e5) rd <- rd[seq_len(2e5)]
  if (!length(rd)) return(data.table::data.table(side = side, pos = seq_len(max_k), top = NA_real_,
                                                 entropy = NA_real_))
  cm <- Biostrings::consensusMatrix(Biostrings::DNAStringSet(substr(rd, 1, max_k)), as.prob = TRUE)
  cm <- cm[c("A", "C", "G", "T"), , drop = FALSE]; cm <- sweep(cm, 2, pmax(colSums(cm), 1e-9), "/")
  ent <- apply(cm, 2, function(p) { p <- p[p > 0]; -sum(p * log2(p)) })
  data.table::data.table(side = side, pos = seq_len(max_k), top = round(apply(cm, 2, max), 4),
                         entropy = round(ent, 4))
}

#' Mismatch rate of the first and last w (default 18) aligned bases (read orientation)
#'
#' On unspliced, indel-free primary alignments (M and S only), at most \code{n}. Reference from \code{genome}
#' (indexed FASTA) or else from the MD tag; NA rates when neither is available.
#' @noRd
end_mismatch_profile <- function(prim, ends, minus, genome = NULL, n = 1e5, w = 18L) {
  empty <- data.table::data.table(side = rep(c("5p", "3p"), each = w), pos = rep(seq_len(w), 2), rate = NA_real_,
                                  n = 0L)
  ok <- which(ends$simple)
  if (!length(ok)) return(empty)
  clipL <- ends$clipL[ok]; clipR <- ends$clipR[ok]
  A <- nchar(prim$seq[ok]) - clipL - clipR
  ok <- ok[A >= 2L * w]; if (!length(ok)) return(empty)
  if (length(ok) > n) ok <- ok[seq_len(n)]
  clipL <- ends$clipL[ok]; A <- nchar(prim$seq[ok]) - clipL - ends$clipR[ok]
  rseq <- substr(prim$seq[ok], clipL + 1L, clipL + A)
  mm <- NULL
  if (!is.null(genome)) {
    fa <- if (is.character(genome)) Rsamtools::FaFile(genome) else genome
    gr <- GenomicRanges::GRanges(prim$rname[ok], IRanges::IRanges(prim$pos[ok], width = A))
    ref <- as.character(Rsamtools::getSeq(fa, gr))
    mm <- lapply(seq_along(ok), function(i) {   # left w and right w aligned bases
      a <- utf8ToInt(rseq[i]); b <- utf8ToInt(toupper(ref[i])); x <- a != b
      c(x[seq_len(w)], x[(A[i] - w + 1L):A[i]])
    })
  } else if (any(!is.na(prim$md[ok]))) {
    has <- !is.na(prim$md[ok]); ok <- ok[has]; A <- A[has]
    mm <- lapply(seq_along(ok), function(i) {
      tk <- regmatches(prim$md[ok[i]], gregexpr("[0-9]+|\\^[A-Z]+|[A-Z]", prim$md[ok[i]]))[[1]]
      x <- unlist(lapply(tk, function(t) if (grepl("^[0-9]", t)) rep(FALSE, as.integer(t)) else if (startsWith(t, "^"))
        logical() else TRUE))
      if (length(x) != A[i]) return(rep(NA, 2L * w))
      c(x[seq_len(w)], x[(A[i] - w + 1L):A[i]])
    })
  }
  if (is.null(mm)) return(empty)
  M <- do.call(rbind, mm); M <- M[stats::complete.cases(M), , drop = FALSE]
  mn <- minus[ok][stats::complete.cases(do.call(rbind, mm))]
  left <- M[, seq_len(w), drop = FALSE]; right <- M[, w + rev(seq_len(w)), drop = FALSE]   # right: pos 1 = last base
  m5 <- rbind(left[!mn, , drop = FALSE], right[mn, , drop = FALSE])
  m3 <- rbind(right[!mn, , drop = FALSE], left[mn, , drop = FALSE])
  data.table::data.table(side = rep(c("5p", "3p"), each = w), pos = rep(seq_len(w), 2),
                         rate = round(c(colMeans(m5), colMeans(m3)), 5), n = nrow(M))
}

#' Alignment fingerprint of a detection sample from a 1M-read pilot STAR pass (detector v3.2 pipeline path)
#'
#' Aligns the first \code{n_reads} adapter-trimmed reads of \code{fastq} with the mNGSp genome-step settings
#' (\code{--alignEndsType Local --outFilterMatchNmin 20 --outFilterMismatchNmax 3 --outFilterMultimapNmax 10
#' --alignIntronMax 0}, STAR defaults otherwise; the settings are never changed here) and returns
#' \code{\link{end_alignment_signature}} of the result. The pilot BAM is written to \code{work_dir} and removed.
#' @param fastq adapter-trimmed reads (the detector's detection sample)
#' @param genome_dir STAR genomeDir of the organism (its sjdbList.out.tab marks annotated junctions)
#' @param work_dir scratch directory (on the data drive: the trim directory), removed afterwards
#' @param n_reads reads aligned at most
#' @param threads STAR threads
#' @param star STAR binary
#' @param genome_load STAR --genomeLoad (NoSharedMemory: the pilot never touches a shared-memory genome)
#' @param ... passed to \code{\link{end_alignment_signature}}
#' @return the signature list, NULL (with a message) when the genome directory is missing
#' @export
pilot_alignment_signature <- function(fastq, genome_dir, work_dir, n_reads = 1e6, threads = 4L,
                                      star = getOption("massiveNGSpipe.star_binary", ORFik::STAR.install()),
                                      genome_load = "NoSharedMemory", ...) {
  if (is.null(genome_dir) || !file.exists(file.path(genome_dir, "SA"))) {
    message("Pilot alignment: no STAR index (", genome_dir, "), no alignment signature")
    return(NULL)
  }
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  reads <- file.path(work_dir, "pilot.fastq")
  # first n_reads records only (4 lines each)
  con <- if (grepl("\\.gz$", fastq)) gzfile(fastq, "r") else file(fastq, "r")
  writeLines(readLines(con, n = 4L * n_reads), reads); close(con)
  prefix <- paste0(normalizePath(work_dir), "/")
  log <- suppressWarnings(system2(star, c("--runThreadN", threads, "--genomeDir", shQuote(genome_dir),
    "--genomeLoad", genome_load, "--readFilesIn", shQuote(reads), "--outFileNamePrefix", shQuote(prefix),
    "--outSAMtype", "BAM", "Unsorted", "--outSAMunmapped", "Within", "--outSAMattributes", "NH", "HI", "AS", "nM", "MD",
    pilot_star_genome_args(), "--outTmpDir", shQuote(file.path(prefix, "star_tmp"))), stdout = TRUE, stderr = TRUE))
  bam <- file.path(work_dir, "Aligned.out.bam")
  if (!is.null(attr(log, "status")) || !file.exists(bam)) stop("pilot alignment: STAR failed: ", paste(log, collapse = "\n"))
  sig <- end_alignment_signature(bam, sjdb = genome_dir, ...)
  message("Pilot alignment signature (", sig$n[["mapped_primary"]], " mapped): ",
          paste(sig$calls$side, ifelse(sig$calls$call, paste0(sig$calls$k, " nt"), "none"), collapse = ", "))
  sig
}

#' The mNGSp genome-step STAR settings used by the pilot pass (production: never changed by the detector)
#' @noRd
pilot_star_genome_args <- function() {
  c("--alignEndsType", "Local", "--outFilterMatchNmin", "20", "--outFilterMismatchNmax", "3",
    "--outFilterMultimapNmax", "10", "--alignIntronMax", "0")
}

#' Should barcode_detector_single() run a pilot alignment? options(massiveNGSpipe.alignment_signature): TRUE, FALSE
#' or NULL (default: TRUE under detector policy "v32")
#' @noRd
pilot_signature_wanted <- function() {
  o <- getOption("massiveNGSpipe.alignment_signature", NULL)
  if (is.null(o)) detector_policy() == "v32" else isTRUE(o)
}
