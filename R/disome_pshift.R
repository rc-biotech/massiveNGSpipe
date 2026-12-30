# P-site shifting of disome (collided ribosome) libraries: step "disome_pshifted" of the disome preset (default; switch off with
# pipeline_config(preset = "disome", disome_pshift = FALSE)). R/disome_branches.R continues with study pools and count tables.
#
# A disome footprint covers two ribosomes. The main product holds the LEADING P site (the downstream ribosome, the one
# that stalls), one position per read, placed from the read 3' end with an offset per library and read length that is
# anchored at the stop codon. The start codon cannot calibrate disomes (no start peak), so ORFik's 80S rule is not used.
#
# Format variants, each a complete library folder beside the whole reads, selected by name with disome_variant():
#   whole         aligned/                       aligned reads, unchanged
#   leading       aligned/disome_leading/        leading P site (default product)
#   trailing_5end aligned/disome_trailing_5end/  read 5' end + read length (size): marks the trailing ribosome, no codon claim
#   trailing      aligned/disome_trailing/       5' end + 11, 12 or 13 nt per library and length, set so that most CDS reads lie on
#                 the first nt of a codon; only RNase I libraries with a clean stop peak (others get trailing_5end).
#                 The frame is measured, the codon is NOT: frame cannot tell whole codons apart, and placing the trailing P
#                 site from the 5' end was not shown to be better than a fixed distance behind the leader (2026-12-30)
# The same folder names are used inside merged tracks (all_merged-<Organism>_disome/disome_leading/all.ofst), and a
# collection experiment is switched as a whole. Variants are never added into one track.
#
# Each folder is a normal ORFik library folder (pshifted/, cov_RLE/, cov_RLE_List/, bigwig/, unique_mappers/...). They are deliberately NOT written to
# aligned/pshifted/: ORFik::filepath(df, "pshifted") would then return shifted reads while filepath(df, "cov") still
# returns whole-read coverage, and existing merges and count tables would silently mix the two.

#' Parameters of the disome P-shift step
#'
#' @param ... named values that replace defaults
#' @return a list: \code{lengths} read lengths written to the shifted track; \code{calibration_lengths} read lengths
#'  calibrated; \code{leading_range} nt from the 3' end searched for the stop peak; \code{trailing_offset} nt from the 5'
#'  end to the trailing P site where neither the library nor the study shows a CDS frame (see
#'  \code{\link{disome_trailing_offsets}}); \code{smear_frame0_share} a library whose trailing P sites have a smaller share
#'  on the first nt of the codon is marked as smeared (default 0.56, the dip between the two groups of the 283 eukaryotic
#'  disome libraries of 2026-12); \code{frame_gene_cap} largest weight of one gene in the frame of the trailing side, as share
#'  of the reads of that length: one strong stall site must not set the offset. With fewer than 100 genes an equal share per gene; \code{nuclease} enzyme of the disome digestion,
#'  named by Run, or a csv file with the columns Run and nuclease; default NULL reads \code{<project>/disome_nuclease.csv}
#'  if it exists. A library that is not listed counts as unknown and gets no trailing P site; \code{min_reads} CDS-interior reads needed per library and length;
#'  \code{min_peak_ratio}, \code{min_peak_reads} stop peak of one length (over the mean 60-150 nt upstream; raw reads);
#'  \code{interior} codons left out at both CDS ends; \code{flank} nt around the CDS; \code{min_disome_share} smallest
#'  share of aligned reads within \code{lengths}, libraries below it are refused; \code{study_peak_ratio} height of the
#'  study stop peak needed for the status "anchored"; \code{variants} format variants to write, "leading" (always
#'  written), "trailing" (default) and optionally "trailing_5end" for all libraries, see \code{\link{disome_variant}};
#'  \code{chunk_rows} ofst rows read at a time.
#' @export
disome_pshift_params <- function(...) {
  p <- list(lengths = 55:70, calibration_lengths = 50:75, leading_range = 12:21, trailing_offset = 13L, smear_frame0_share = 0.56, frame_gene_cap = 0.01, nuclease = NULL,
            min_reads = 300, min_peak_ratio = 3, min_peak_reads = 10, interior = 15L, flank = 150L,
            min_disome_share = 0.001, study_peak_ratio = 2, variants = c("leading", "trailing"), chunk_rows = 1e7)
  new <- list(...)
  if (length(new) == 1 && is.null(names(new)) && is.list(new[[1]])) new <- new[[1]]
  unknown <- setdiff(names(new), names(p))
  if (length(unknown) || (length(new) && is.null(names(new))))
    stop("Unknown disome P-shift parameter(s): ", paste(unknown, collapse = ", "))
  p[names(new)] <- new
  if (length(p$trailing_offset) != 1L || is.na(p$trailing_offset)) stop("disome P-shift: 'trailing_offset' must be one number")
  if (!is.null(p$nuclease) && is.null(names(p$nuclease)) && !(length(p$nuclease) == 1L && file.exists(p$nuclease)))
    stop("disome P-shift: 'nuclease' must be named by Run or be an existing csv file")
  if (!all(p$variants %in% disome_variants())) stop("disome P-shift: variants must be among ", paste(disome_variants(), collapse = ", "))
  p$variants <- union("leading", p$variants)
  if (!all(p$lengths %in% p$calibration_lengths)) stop("disome P-shift: 'lengths' must be within 'calibration_lengths'")
  p
}

disome_variants <- function() c("leading", "trailing_5end", "trailing")

#' Select a disome format variant by name
#'
#' Returns the same samples with another library folder, so all ORFik functions find the files of that variant with
#' \code{filepath(df, "pshifted" / "cov" / "covl" / "bigwig")}, also with \code{uniqueMappers(df) <- TRUE}. Works for a
#' single study, for a merged track and for a collection of libraries of many studies (use
#' \code{base_folders = libFolder(df, mode = "all")} in \code{filepath()}, as for every collection).
#' \describe{
#'  \item{leading}{leading P site, one position per read (default)}
#'  \item{trailing_5end}{read 5' end with the read length in \code{size}: marks the trailing ribosome without naming a codon}
#'  \item{trailing}{trailing P site, 5' end + 11 to 13 nt, set per library and length by the CDS reading frame
#'  (\code{\link{disome_trailing_offsets}}); only RNase I libraries with a clean stop-codon peak. Other libraries get
#'  trailing_5end instead. The whole codon rests on a model, not on a known position}
#'  \item{whole}{the aligned whole reads}
#' }
#' The BAM paths of a shifted variant do not exist: read whole reads through variant "whole".
#' @param df ORFik experiment of disome libraries, in any variant
#' @param variant character, name of the variant
#' @param check logical, default FALSE. TRUE stops when a library lacks the variant (e.g. a study not yet shifted).
#' @return the experiment with replaced file paths
#' @export
disome_variant <- function(df, variant = c("leading", "trailing_5end", "trailing", "whole"), check = FALSE) {
  variant <- match.arg(variant)
  folder <- sub(paste0("/disome_(", paste(disome_variants(), collapse = "|"), ")$"), "", dirname(df$filepath))
  if (variant != "whole") folder <- file.path(folder, paste0("disome_", variant))
  df@listData$filepath <- file.path(folder, basename(df$filepath))
  if (check) {
    f <- ORFik::filepath(df, if (variant == "whole") "ofst" else "pshifted", base_folders = libFolder(df, mode = "all"))
    bad <- !file.exists(f) | !startsWith(f, folder)
    if (any(bad)) stop("Disome variant '", variant, "' is missing for ", sum(bad), " of ", length(bad), " libraries, e.g. ", basename(df$filepath)[bad][1])
  }
  df
}

# ---- reads ----------------------------------------------------------------------------------------------------------

# Stream the reads of the wanted lengths of one ofst. Length = aligned reference nt without introns and soft clips, the
# length ORFik::shiftFootprints() uses. fun(chunk) gets data.table(seqnames, start, cigar, strand, score, size).
# Returns list(chunks = list of fun results, total, selected (score-weighted reads)).
disome_stream_ofst <- function(path, lengths, fun, chunk_rows = 1e7) {
  meta <- fst::metadata_fst(path)
  need <- c("seqnames", "start", "cigar", "strand")
  if (!all(need %in% meta$columnNames)) stop("Not an ofst of aligned reads (needs ", paste(need, collapse = ", "), "): ", path)
  has_score <- "score" %in% meta$columnNames
  if (meta$nrOfRows == 0) return(list(chunks = list(), total = 0, selected = 0))
  cig <- fst::read_fst(path, columns = "cigar")$cigar
  if (!is.factor(cig)) cig <- factor(cig)
  cigars <- levels(cig); code <- as.integer(cig); rm(cig)
  size <- as.integer(ORFik:::cigarWidthAlongReferenceSpace_compat(cigars, N.regions.removed = TRUE))
  wanted <- size %in% lengths
  out <- list(); total <- selected <- 0
  for (from in seq(1, meta$nrOfRows, by = chunk_rows)) {
    to <- min(meta$nrOfRows, from + chunk_rows - 1)
    x <- setDT(fst::read_fst(path, columns = c("seqnames", "start", "strand", if (has_score) "score"), from = from, to = to))
    if (!has_score) x[, score := 1L]
    total <- total + sum(as.numeric(x$score))
    cc <- code[from:to]
    keep <- which(wanted[cc] & as.character(x$strand) %in% c("+", "-"))
    if (!length(keep)) next
    x <- x[keep]
    x[, cigar := cigars[cc[keep]]]
    set(x, j = "size", value = size[cc[keep]])
    selected <- selected + sum(as.numeric(x$score))
    out[[length(out) + 1L]] <- fun(x)
  }
  list(chunks = out, total = total, selected = selected)
}

# ---- calibration transcripts ------------------------------------------------------------------------------------------

# One transcript per gene (longest CDS) that is nuclear, in frame and ends in a stop codon, with a window of flank nt on
# both sides of the CDS along the mRNA (extended genomically where the UTR is shorter).
# cds, mrna: GRangesList (named by transcript); gene: gene id per name of cds; fa: FaFile or path.
# Returns list(windows, cds_offset (window nt before the CDS), codons (incl. stop), tx).
disome_calibration_axis <- function(cds, mrna, gene, fa, flank = 150L) {
  tab <- data.table(tx = names(cds), gene_id = as.character(gene), nt = as.integer(sum(BiocGenerics::width(cds))),
                    chr = as.character(unlist(GenomicRanges::seqnames(ORFik::firstExonPerGroup(cds)), use.names = FALSE)))
  tab <- tab[nt %% 3L == 0L & nt >= 9L & !is.na(gene_id) & tx %in% names(mrna) &
               !(toupper(chr) %in% c("MT", "M", "CHRM", "MITO", "CHRMT"))]
  setorder(tab, gene_id, -nt)
  tab <- tab[!duplicated(gene_id)]
  if (!nrow(tab)) stop("disome P-shift: no usable CDS for calibration")
  cds <- cds[tab$tx]
  s <- as.character(ORFik::txSeqsFromFa(cds, fa, is.sorted = TRUE))
  has_stop <- substr(s, nchar(s) - 2L, nchar(s)) %in% c("TAA", "TAG", "TGA")
  tab <- tab[has_stop]; cds <- cds[has_stop]
  if (!nrow(tab)) stop("disome P-shift: no CDS ends in a stop codon (does the annotation exclude stop codons?)")
  windows <- ORFik::extendTrailers(ORFik::extendLeaders(mrna[tab$tx], flank), flank)
  pm <- GenomicFeatures::pmapToTranscripts(ORFik::startSites(cds, asGR = TRUE, is.sorted = TRUE), windows)
  ok <- BiocGenerics::width(pm) > 0L
  list(windows = windows[ok], cds_offset = as.integer(BiocGenerics::start(pm))[ok] - 1L,
       codons = tab$nt[ok] %/% 3L, tx = tab$tx[ok])
}

disome_calibration_axis_df <- function(df, flank = 150L) {
  cds <- ORFik::loadRegion(df, "cds"); mrna <- ORFik::loadRegion(df, "mrna")
  tx <- AnnotationDbi::select(ORFik::loadTxdb(df), keys = names(cds), columns = "GENEID", keytype = "TXNAME")
  disome_calibration_axis(cds, mrna, tx$GENEID[match(names(cds), tx$TXNAME)], ORFik::findFa(df), flank)
}

# Reads -> CDS nucleotide coordinates (nt 1 = first nt of the start codon). Only reads whose two ends map to one window
# at a splice-consistent distance are kept. Returns data.table(tx, nt5, len, n).
disome_reads_to_cds <- function(x, axis) {
  empty <- data.table(tx = integer(), nt5 = integer(), len = integer(), n = numeric())
  if (!nrow(x)) return(empty)
  st <- as.character(x$strand); plus <- st == "+"; sn <- as.character(x$seqnames)
  en <- x$start + ORFik:::cigarWidthAlongReferenceSpace_compat(x$cigar) - 1L
  end_map <- function(pos) {
    gr <- GenomicRanges::GRanges(sn, IRanges::IRanges(pos, width = 1L), st)
    h <- suppressWarnings(GenomicFeatures::mapToTranscripts(gr, axis$windows))
    data.table(i = mcols(h)$xHits, tx = mcols(h)$transcriptsHits, pos = BiocGenerics::start(h))
  }
  d <- merge(end_map(ifelse(plus, x$start, en)), end_map(ifelse(plus, en, x$start)), by = c("i", "tx"), suffixes = c("5", "3"))
  d[, len := x$size[i]]
  d <- d[pos3 - pos5 + 1L == len]
  d <- d[!(i %in% d$i[duplicated(d$i)])]
  if (!nrow(d)) return(empty)
  d[, nt5 := pos5 - axis$cds_offset[tx]]
  d[, n := as.numeric(x$score[i])]
  d[, .(n = sum(n)), by = .(tx, nt5, len)]
}

# ---- offsets ----------------------------------------------------------------------------------------------------------

frame0_share <- function(nt, w) if (sum(w) > 0) sum(w[(nt - 1L) %% 3L == 0L]) / sum(w) else NA_real_

#' Leading P-site offsets of disome reads, per read length
#'
#' Leading P site = 3' end - leading_offset. Candidate: position of the 3'-end peak at the stop codon, so that the
#' leading P site lies on the last sense codon with the stop codon in the A site; reads are scaled per transcript, so a
#' few genes cannot make the peak. Final: the candidate or its neighbour +-1 nt that puts most CDS-interior reads in
#' frame 0. Without a stop peak the candidate is 17 nt and the offset rests on the frame only (\code{ok} FALSE).
#' The trailing P site is placed from the 5' end, see \code{\link{disome_trailing_offsets}}.
#' @param d data.table(tx, nt5, len, n), reads of one library or a pooled study in CDS coordinates
#' @param codons integer, codons including the stop codon, indexed by \code{d$tx}
#' @param params list, see \code{\link{disome_pshift_params}}
#' @return data.table, one row per length
#' @export
disome_calibrate_offsets <- function(d, codons, params = disome_pshift_params()) {
  p <- params
  d <- copy(d)[len %in% p$calibration_lengths]
  d[, nc := codons[tx]]
  d[, stop_nt := 3L * (nc - 1L) + 1L]
  d[, nt3 := nt5 + len - 1L]
  d[, inside := nt5 > 3L * p$interior & nt3 <= 3L * (nc - p$interior)]
  d[, w := n / (sum(n) / nc[1L]), by = tx]
  rbindlist(lapply(p$calibration_lengths, function(L) {
    dl <- d[len == L]; di <- dl[(inside)]
    reads <- sum(di$n)
    row <- data.table(length = as.integer(L), reads = reads, leading_offset = NA_integer_,
                      stop_peak_offset = NA_integer_, stop_peak_ratio = NA_real_, ok = FALSE, why = "no reads")
    if (reads == 0) return(row)
    ends <- dl[, .(w = sum(w), raw = sum(n)), by = .(o = nt3 - stop_nt + 3L)]
    background <- max(1e-9, sum(ends[o %in% -150:-60]$w) / 91)
    cand <- ends[o %in% p$leading_range]
    peak <- if (nrow(cand)) cand[which.max(w)] else NULL
    anchored <- !is.null(peak) && peak$raw >= p$min_peak_reads && peak$w >= p$min_peak_ratio * background
    near <- (if (anchored) peak$o else 17L) + (-1L:1L)
    lead <- near[which.max(vapply(near, function(o) frame0_share(di$nt3 - o, di$n), 0))]
    data.table(length = as.integer(L), reads = reads, leading_offset = as.integer(lead),
               stop_peak_offset = if (is.null(peak)) NA_integer_ else as.integer(peak$o),
               stop_peak_ratio = if (is.null(peak)) NA_real_ else peak$w / background,
               ok = reads >= p$min_reads && anchored,
               why = if (reads < p$min_reads) "few reads" else if (!anchored) "no stop peak" else "")
  }))
}

#' Final offsets of one library: its own where calibrated, else those of the pooled study
#' @param own,pooled output of \code{\link{disome_calibrate_offsets}} for the library and for the pooled study
#' @return \code{own} with final offsets, \code{source} ("own", "pooled", "pooled_weak" = no stop peak in the pooled
#'  study either, frame only; "none" = no reads of this length in the study, these reads are dropped) and
#'  \code{offsets_start}, the same leading shift counted from the 5' end as in ORFik shifting tables
#' @export
disome_final_offsets <- function(own, pooled) {
  own <- copy(own)
  m <- pooled[match(own$length, pooled$length)]
  own[, leading_offset := fifelse(ok, leading_offset, m$leading_offset)]
  own[, source := fifelse(ok, "own", fifelse(m$ok, "pooled", "pooled_weak"))]
  own[is.na(leading_offset), source := "none"]
  own[, offsets_start := -(length - 1L - leading_offset)]
  own[]
}

# Stop-codon profile of the leading P sites of a study, each transcript (>= 64 reads) scaled by its mean CDS density.
# codon 0 = stop codon, -1 = last sense codon.
disome_stop_profile <- function(leading, codons, min_tx_reads = 64) {
  x <- leading[, .(n = sum(n)), by = .(tx, j)]
  x[, nc := codons[tx]]
  dens <- x[j >= 1L & j <= nc, .(dens = sum(n) / nc[1L], reads = sum(n)), by = tx][reads >= min_tx_reads]
  prof <- data.table(codon = -40:10, density = 0)
  if (!nrow(dens)) return(prof[, ratio := NA_real_][])
  x[, codon := j - nc]
  x <- dens[x[codon %between% c(-40L, 10L)], on = "tx", nomatch = NULL]
  n_tx <- nrow(dens)
  x <- x[, .(density = sum(n / dens) / n_tx), by = codon]
  prof[x, density := i.density, on = "codon"]
  prof[, ratio := density / max(1e-9, mean(density[codon <= -25L]))][]
}

#' Status of a disome study from its stop-codon profile
#' @param profile data.table(codon, ratio)
#' @param min_ratio numeric, peak height needed for "anchored"
#' @return list(status, peak_codon, peak_ratio); status "anchored" (peak on the last sense codon), "weak" (peak there
#'  but lower than min_ratio) or "no_stop_peak"
#' @noRd
disome_study_status <- function(profile, min_ratio = 2) {
  if (!nrow(profile) || all(is.na(profile$ratio)) || max(profile$ratio, na.rm = TRUE) <= 0)
    return(list(status = "no_stop_peak", peak_codon = NA_integer_, peak_ratio = NA_real_))
  top <- profile[which.max(ratio)]
  list(status = if (top$codon != -1L) "no_stop_peak" else if (top$ratio >= min_ratio) "anchored" else "weak",
       peak_codon = as.integer(top$codon), peak_ratio = top$ratio)
}

# Where the trailing position of a library comes from. Only RNase I and a clean own stop peak allow a P site.
disome_trailing_source <- function(stop_status, nuclease) {
  rnase1 <- !is.na(nuclease) & grepl("^rnase[ _-]*(i|1)$", trimws(nuclease), ignore.case = TRUE)
  fifelse(is.na(nuclease), "read 5' end only: nuclease not given",
          fifelse(!rnase1, "read 5' end only: not RNase I",
                  fifelse(stop_status != "anchored", "read 5' end only: no clean stop peak", "5' end + 11-13 nt by CDS frame")))
}

#' Trailing P-site offsets of disome reads, per library and read length
#'
#' The frame class of the read 5' ends in the CDS body (ORFik's \code{shift_frame_class}, the first step of its P-shift:
#' at least 200 reads, top class at least 1.1 times the second) gives the one offset among 11, 12 and 13 nt that puts most
#' reads on the first nt of a codon. Each gene counts for at most \code{params$frame_gene_cap} of the reads of a length. These three keep the main group of reads in the codon that holds 5' end + 13 nt.
#' A length without a clear class takes the class of the pooled study, then \code{params$trailing_offset}.
#' The reading frame cannot decide between whole codons (11 or 14 nt give the same frame): the codon is a model choice,
#' least certain at offset 11, where 14 is often supported equally well.
#' @param reads named list (Run) of data.table(tx, nt5, len, n), reads in CDS coordinates
#' @param codons integer, codons including the stop codon, indexed by \code{tx}
#' @param params list, see \code{\link{disome_pshift_params}}
#' @return list(offsets = data.table(Run, length, trailing_offset, trailing_offset_source "library"/"study"/"default",
#'  trailing_reads, trailing_nt1, trailing_nt2, trailing_nt3: share per codon position after the shift, in the CDS body, genes capped),
#'  libraries = data.table(Run, trailing_frame0_share, trailing_smeared)), the latter over \code{params$lengths}; NA with
#'  fewer than 200 reads
#' @export
disome_trailing_offsets <- function(reads, codons, params = disome_pshift_params()) {
  p <- params; offset_of <- c(12L, 11L, 13L); lengths <- as.integer(p$calibration_lengths)   # by class 0, 1, 2
  body <- rbindlist(lapply(Filter(nrow, reads), function(d) d[len %in% lengths & nt5 > 3L * p$interior & nt5 + len - 1L <= 3L * (codons[tx] - p$interior),
                                                .(n = sum(n)), by = .(fraction = len, tx, frame = (nt5 - 1L) %% 3L)]), idcol = "Run")
  if (!nrow(body)) body <- data.table(Run = character(), fraction = integer(), tx = integer(), frame = integer(), n = numeric())
  body[, total := sum(n), by = .(Run, fraction)]; body[, gene := sum(n), by = .(Run, fraction, tx)]
  body[, genes := uniqueN(tx), by = .(Run, fraction)]   # with few genes: never below an equal share
  body <- body[, .(norm = sum(n * pmin(1, pmax(p$frame_gene_cap, 1 / genes) * total / gene)), n = sum(n)), by = .(Run, fraction, frame)]
  study <- ORFik:::shift_frame_class(body[, .(norm = sum(norm)), by = .(fraction, frame)], lengths)
  offsets <- rbindlist(lapply(setNames(nm = names(reads)), function(r) {
    x <- body[Run == r]; own <- ORFik:::shift_frame_class(x, lengths)
    class <- ifelse(is.na(own), study, own)
    o <- ifelse(is.na(class), as.integer(p$trailing_offset), offset_of[class + 1L])
    m <- matrix(0, length(lengths), 3); m[cbind(match(x$fraction, lengths), (x$frame + o[match(x$fraction, lengths)]) %% 3L + 1L)] <- x$norm
    reads_of <- x[, .(n = sum(n)), by = fraction][.(lengths), on = "fraction"]$n; reads_of[is.na(reads_of)] <- 0
    total <- rowSums(m); share <- m / ifelse(total > 0, total, NA)
    data.table(length = lengths, trailing_offset = as.integer(o),
               trailing_offset_source = ifelse(!is.na(own), "library", ifelse(!is.na(study), "study", "default")),
               trailing_reads = reads_of, trailing_nt1 = share[, 1], trailing_nt2 = share[, 2], trailing_nt3 = share[, 3])
  }), idcol = "Run")
  libraries <- offsets[length %in% p$lengths, .(reads = sum(trailing_reads), first = sum(trailing_reads * trailing_nt1, na.rm = TRUE)), by = Run]
  libraries[, trailing_frame0_share := fifelse(reads >= 200, first / reads, NA_real_)]
  libraries[, trailing_smeared := trailing_frame0_share < p$smear_frame0_share]
  list(offsets = offsets, libraries = libraries[, .(Run, trailing_frame0_share, trailing_smeared)])
}

# ---- shifting ---------------------------------------------------------------------------------------------------------

# Reads (disome_stream_ofst chunk) -> one P site per read with ORFik::shiftFootprints(), collapsed.
# The leading P site is counted from the 3' end: the strand is flipped for the shift, so a read with an indel is still
# placed at the right distance from its 3' end (a 5' offset of length - 1 - offset would be off by the indel).
disome_shift_reads <- function(x, offsets, site = disome_variants()) {
  site <- match.arg(site)
  shifts <- if (site == "trailing_5end") rep(0L, nrow(offsets)) else offsets[[paste0(site, "_offset")]]
  off <- data.table(length = offsets$length, nt = shifts)[!is.na(nt)]
  x <- x[size %in% off$length]
  if (!nrow(x)) return(data.table(seqnames = character(), start = integer(), strand = character(), size = integer(), score = numeric()))
  true_strand <- as.character(x$strand)
  shift_strand <- if (site == "leading") ifelse(true_strand == "+", "-", "+") else true_strand
  ga <- GenomicAlignments::GAlignments(as.character(x$seqnames), as.integer(x$start), x$cigar,
                                       BiocGenerics::strand(shift_strand), score = as.numeric(x$score), plus = true_strand == "+")
  ps <- ORFik::shiftFootprints(ga, data.frame(fraction = off$length, offsets_start = -off$nt), sort = FALSE)
  data.table(seqnames = as.character(GenomicRanges::seqnames(ps)), start = BiocGenerics::start(ps),
             strand = ifelse(ps$plus, "+", "-"), size = as.integer(ps$size), score = ps$score)[
               , .(score = sum(score)), by = .(seqnames, start, strand, size)]
}

# Shift one ofst file and write it in the Ribo-seq P-shifted ofst layout (seqnames, start, width, strand, size, score).
disome_shift_file <- function(ofst, out, offsets, site, params) {
  off <- offsets[length %in% params$lengths]
  res <- disome_stream_ofst(ofst, params$lengths, function(x) disome_shift_reads(x, off, site), params$chunk_rows)
  d <- rbindlist(res$chunks)
  if (!nrow(d)) stop("No disome read could be shifted: ", ofst)
  d <- d[, .(score = sum(score)), by = .(seqnames, start, strand, size)]
  if (max(d$score) > .Machine$integer.max) stop("Read count above the integer limit at one position: ", ofst)
  gr <- GenomicRanges::GRanges(d$seqnames, IRanges::IRanges(d$start, width = 1L), d$strand, size = d$size, score = as.integer(d$score))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  ORFik::export.ofst(sort(GenomeInfoDb::sortSeqlevels(gr)), out)
  data.table(reads_total = res$total, reads_selected = res$selected, reads_shifted = sum(d$score))
}

# ---- pipeline step ----------------------------------------------------------------------------------------------------

disome_run_param <- function(paths, config) {
  step <- if (is.null(config$threads[["disome_pshifted", exact = TRUE]])) "default" else "disome_pshifted"
  usage <- get_system_usage()
  workers <- ofst_worker_count(file.size(paths), config$threads[[step]], (usage$Memory_Total_GB - usage$Memory_Usage_GB) * 1e9)
  message("Disome P-shift workers: ", workers)
  bpparam_from_config(config, step, workers = workers)
}

#' Calibrate the disome offsets of one study
#' @param paths named character (Run), all-mapper ofst files
#' @param axis calibration transcripts (\code{disome_calibration_axis()})
#' @param params,BPPARAM parameters, BiocParallel param
#' @return list(offsets, libraries, profile, status)
#' @noRd
disome_calibrate_study <- function(paths, axis, params, BPPARAM = BiocParallel::SerialParam()) {
  libs <- BiocParallel::bplapply(paths, function(f, axis, params) {
    res <- disome_stream_ofst(f, params$calibration_lengths, function(x) list(
      cds = disome_reads_to_cds(x, axis), n = sum(as.numeric(x$score[x$size %in% params$lengths]))), params$chunk_rows)
    cds <- rbindlist(lapply(res$chunks, function(z) z$cds))
    if (nrow(cds)) cds <- cds[, .(n = sum(n)), by = .(tx, nt5, len)]
    list(cds = cds, total = res$total, disome = sum(vapply(res$chunks, function(z) z$n, 0)))
  }, axis = axis, params = params, BPPARAM = BPPARAM)
  names(libs) <- names(paths)
  info <- data.table(Run = names(paths), reads_aligned = vapply(libs, function(l) l$total, 0),
                     reads_disome_length = vapply(libs, function(l) l$disome, 0))
  info[, disome_share := fifelse(reads_aligned > 0, reads_disome_length / reads_aligned, 0)]
  info[, refused := disome_share < params$min_disome_share]
  span <- paste0(min(params$lengths), "-", max(params$lengths), " nt")
  if (any(info$refused))
    message("REFUSED, no disome-length reads (< ", 100 * params$min_disome_share, "% of aligned reads at ", span, "): ",
            paste(info[(refused)]$Run, collapse = ", "))
  if (all(info$refused))
    stop("no library has disome-length reads (", span, "; highest share ", signif(100 * max(info$disome_share), 2),
         "%): these are not disome footprints, the study cannot be P-shifted", call. = FALSE)
  used <- info[!(refused)]$Run
  reads <- lapply(libs[used], function(l) l$cds); rm(libs)
  if (!sum(vapply(reads, nrow, 0L))) stop("no disome-length read maps to a CDS, offsets cannot be calibrated", call. = FALSE)
  pooled <- rbindlist(reads)[, .(n = sum(n)), by = .(tx, nt5, len)]
  pooled <- disome_calibrate_offsets(pooled, axis$codons, params)
  offsets <- rbindlist(lapply(setNames(used, used), function(r) {
    own <- if (nrow(reads[[r]])) reads[[r]] else data.table(tx = integer(), nt5 = integer(), len = integer(), n = numeric())
    disome_final_offsets(disome_calibrate_offsets(own, axis$codons, params), pooled)
  }), idcol = "Run")
  sites <- lapply(setNames(used, used), function(r) {
    if (!nrow(reads[[r]])) return(NULL)
    o <- offsets[Run == r & length %in% params$lengths & !is.na(leading_offset), .(len = length, leading_offset, source)]
    x <- o[reads[[r]], on = "len", nomatch = NULL]
    x[, nt := nt5 + len - 1L - leading_offset]
    x[, nc := axis$codons[tx]]
    x[, inside := nt5 > 3L * params$interior & nt5 + len - 1L <= 3L * (nc - params$interior)]
    x
  })
  qc <- rbindlist(lapply(sites, function(x) if (is.null(x)) NULL else data.table(
    cds_reads = sum(x$n), frame0_share = frame0_share(x[(inside)]$nt, x[(inside)]$n),
    own_offset_share = sum(x[source == "own"]$n) / sum(x$n))), idcol = "Run")
  info <- qc[info, on = "Run"]
  codons_of <- function(x) if (is.null(x)) data.table(tx = integer(), j = integer(), n = numeric()) else x[, .(tx, j = (nt - 1L) %/% 3L + 1L, n)]
  # the trailing P site is named only in RNase I libraries whose own leading stop peak is clean; others keep the 5' end
  lib <- rbindlist(lapply(setNames(used, used), function(r)
    as.data.table(disome_study_status(disome_stop_profile(codons_of(sites[[r]]), axis$codons), params$study_peak_ratio))), idcol = "Run")
  setnames(lib, c("status", "peak_codon", "peak_ratio"), c("stop_status", "stop_peak_codon", "stop_peak_ratio"))
  lib[, nuclease := if (is.null(params$nuclease)) NA_character_ else as.character(params$nuclease[Run])]
  lib[, trailing_source := disome_trailing_source(stop_status, nuclease)]
  lib[, trailing_psite := startsWith(trailing_source, "5' end +")]
  info <- lib[info, on = "Run"]
  info[is.na(trailing_psite), trailing_psite := FALSE]
  # frame of the trailing side: measured in every library, used as offset where a trailing P site is allowed
  trail <- disome_trailing_offsets(reads, axis$codons, params)
  offsets <- merge(offsets, trail$offsets, by = c("Run", "length"), all.x = TRUE, sort = FALSE)
  offsets[!(Run %in% info[(trailing_psite)]$Run) | is.na(leading_offset), trailing_offset := NA_integer_]
  info <- trail$libraries[info, on = "Run"]
  leading <- rbindlist(lapply(sites, codons_of))
  profile <- disome_stop_profile(leading, axis$codons)
  status <- as.data.table(disome_study_status(profile, params$study_peak_ratio))
  status[, runs_shifted := length(used)]
  status[, runs_refused := sum(info$refused)]
  status[, runs_smeared := sum(info$trailing_smeared, na.rm = TRUE)]
  list(offsets = offsets, pooled = pooled, libraries = info, profile = profile, status = status)
}

# Studies aligned before unique mappers were split have no unique-mapper ofst: make the missing ones from the BAM.
disome_ensure_unique_ofst <- function(df, BPPARAM = BiocParallel::SerialParam()) {
  one <- df; uniqueMappers(one) <- TRUE
  want <- file.path(dirname(df$filepath), "unique_mappers", "ofst", paste0(ORFik:::remove.file_ext(df$filepath, basename = TRUE), ".ofst"))
  missing <- which(!file.exists(want))
  if (!length(missing)) return(invisible(NULL))
  if (!all(file.exists(df$filepath[missing]))) stop("Unique-mapper ofst missing and no BAM to make it from: ",
                                                    paste(runIDs(df)[missing], collapse = ", "))
  message(name(df), ": writing ", length(missing), " unique-mapper ofst files from the BAM")
  BiocParallel::bplapply(missing, function(i) disome_unique_ofst(df[i, ], dirname(want[i])), BPPARAM = BPPARAM)
  invisible(NULL)
}

# Most reads of a disome library are multi-mapping rRNA: keep the NH = 1 records first (streamed), so only those are loaded.
disome_unique_ofst <- function(one, out_dir) {
  tmp <- tempfile("unique_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  small <- file.path(tmp, basename(one$filepath))
  Rsamtools::filterBam(Rsamtools::BamFile(one$filepath, yieldSize = 2e6), small, indexDestination = FALSE,
                       param = Rsamtools::ScanBamParam(what = "flag", tagFilter = list(NH = 1L)))
  one@listData$filepath <- small
  ORFik::convert_bam_to_ofst_modes(one, modes = "unique", out_dirs = c(unique = out_dir))
}

# A disome step is due when the whole-read steps are finished (last flag: pcounts) and the disome steps before it are done.
# Not step_is_next_not_done(): older studies lack flags of steps that were added later (e.g. "collapsed").
disome_step_due <- function(config, step, experiment) {
  order <- c("pcounts", "disome_pshifted", "disome_merged_lib", "disome_pcounts")
  before <- order[seq_len(match(step, order) - 1L)]
  all(vapply(before, function(s) step_is_done(config, s, experiment), NA)) && !step_is_done(config, step, experiment)
}

#' P-shift the disome libraries of each experiment (leading P site)
#'
#' Reads the all-mapper ofst files, calibrates offsets per library and read length, and writes ofst, covRleList, covRle
#' and bigWig files of the leading P site to \code{aligned/disome_leading/}. Unique mappers
#' (\code{config$split_unique_mappers}) use the all-mapper offsets, as for Ribo-seq, and go to
#' \code{aligned/disome_leading/unique_mappers/}. The whole-read files are not changed. Tables written next to them:
#' \code{disome_offsets.csv} (Run x read length, with \code{source}), \code{disome_libraries.csv},
#' \code{disome_stop_profile.csv} and \code{disome_status.csv} (read by \code{\link{disome_merge_inputs}}).
#' @param df_list list of ORFik experiments
#' @param config the mNGSp config object
#' @param params list, default \code{config$disome_pshift_params}
#' @return invisible(NULL)
#' @noRd
pipeline_disome_pshift <- function(df_list, config, params = disome_pshift_params(as.list(config$disome_pshift_params))) {
  for (df in df_list) {
    experiment <- name(df)
    if (!disome_step_due(config, "disome_pshifted", experiment)) next
    is_disome <- df$libtype == "disome"
    if (!any(is_disome)) stop(experiment, ": disome P-shifting needs libtype 'disome', found ", paste(unique(df$libtype), collapse = ", "))
    if (!all(is_disome)) message(experiment, ": only the ", sum(is_disome), " disome libraries are shifted, not ",
                                 paste(sort(unique(df$libtype[!is_disome])), collapse = ", "))
    df <- df[is_disome, ]
    uniqueMappers(df) <- FALSE
    runs <- runIDs(df)
    paths <- setNames(ofst_filepath(df), runs)
    if (!all(grepl("\\.ofst$", paths))) stop(experiment, ": ofst files are missing")
    BPPARAM <- disome_run_param(paths, config)
    axis <- disome_calibration_axis_df(df, params$flank)
    params$nuclease <- disome_nuclease_lookup(params, config)
    if (config$split_unique_mappers) disome_ensure_unique_ofst(df, BPPARAM)
    cal <- tryCatch(disome_calibrate_study(paths, axis, params, BPPARAM),
                    error = function(e) stop(experiment, ": disome P-shifting refused: ", conditionMessage(e), call. = FALSE))
    out_dir <- libFolder(disome_variant(df))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    status_file <- file.path(out_dir, "disome_status.csv")
    unlink(status_file)   # written last: a study without it is unfinished and cannot be merged
    fwrite(cal$offsets, file.path(out_dir, "disome_offsets.csv"))
    fwrite(cal$profile, file.path(out_dir, "disome_stop_profile.csv"))
    if (cal$status$status != "anchored")
      warning(experiment, ": status '", cal$status$status, "': the leading P site is not anchored at the stop codon; ",
              "it may be one or more codons off and is left out of merged tracks by default", call. = FALSE)
    shifted <- df[runs %in% unique(cal$offsets$Run), ]
    for (unique_only in c(if (config$all_mappers) FALSE, if (config$split_unique_mappers) TRUE)) {
      counts <- disome_shift_libraries(shifted, config, cal$offsets, params, unique_only, BPPARAM)
      if (!unique_only || !config$all_mappers) cal$libraries <- counts[cal$libraries, on = "Run"]
    }
    fwrite(cal$libraries, file.path(out_dir, "disome_libraries.csv"))
    fwrite(cbind(experiment = experiment, cal$status, frame0_share = cal$libraries[!(refused), sum(frame0_share * cds_reads, na.rm = TRUE) / sum(cds_reads, na.rm = TRUE)],
                 ORFik_version = as.character(utils::packageVersion("ORFik"))), status_file)
    set_flag(config, "disome_pshifted", experiment)
  }
  invisible(NULL)
}

# covRleList, covRle and bigWig of one shifted library, the same calls as the covrle and bigwig steps of Ribo-seq.
# bigWig writer: rtracklayer, unless the user set one. ORFik's own writer (1.29.53) adds ~50 MB per file on the human
# genome for these sparse tracks (51 MB vs 1.5 MB with identical signal).
convert_disome_formats <- function(view, ofst, seq_info = seqinfo(view)) {
  if (is.null(getOption("ORFik.bigwig_writer"))) {
    old <- options(ORFik.bigwig_writer = "rtracklayer")
    on.exit(options(old), add = TRUE)
  }
  ORFik::convert_to_covRleList(view, in_files = ofst, seq_info = seq_info, verbose = FALSE)
  ORFik::convert_to_bigWig(view, in_files = filepath(view, "cov"), seq_info = seq_info, verbose = FALSE)
}

# Shift + convert the libraries of one mapper branch. The sample marker holds the offsets used, so a rerun redoes only
# libraries whose offsets changed (e.g. a new library changed the pooled fallback).
disome_shift_libraries <- function(df, config, offsets, params, unique_only, BPPARAM) {
  uniqueMappers(df) <- unique_only
  step_id <- if (unique_only) "disome_pshifted_unique" else "disome_pshifted"
  experiment <- name(df); runs <- runIDs(df)
  old <- sample_flag_values(config, step_id, experiment)
  res <- BiocParallel::bplapply(seq_along(runs), function(i) {
    run <- runs[i]; one <- df[i, ]
    off <- offsets[Run == run]
    # a library without a trailing P site gets the 5' end track instead
    psite <- any(!is.na(off$trailing_offset))
    variants <- if ("trailing" %in% params$variants && !psite) union(setdiff(params$variants, "trailing"), "trailing_5end") else params$variants
    recipe <- list(length = off$length, leading = off$leading_offset, trailing = if ("trailing" %in% variants) off$trailing_offset,
                   lengths = params$lengths, variants = variants)
    if (!is.null(old[[run]]) && identical(old[[run]]$recipe, recipe)) return(old[[run]]$counts)
    ofst <- filepath(one, "ofst")
    if (unique_only && !grepl("/unique_mappers/", ofst, fixed = TRUE)) stop("Unique-mapper ofst missing for ", run)
    if (!psite) unlink(unlist(lapply(c("pshifted", "cov_RLE", "cov_RLE_List", "bigwig"), function(d) # left from an earlier run
      list.files(file.path(libFolder(disome_variant(one, "trailing")), if (unique_only) "unique_mappers" else ".", d),
                 paste0("^", ORFik:::remove.file_ext(ofst, basename = TRUE), "[_.]"), full.names = TRUE))))
    for (site in variants) {
      view <- disome_variant(one, site)
      out <- file.path(libFolder(view), "pshifted", paste0(ORFik:::remove.file_ext(ofst, basename = TRUE), "_pshifted.ofst"))
      n <- disome_shift_file(ofst, out, off, site, params)
      if (site == "leading") counts <- n
      convert_disome_formats(view, out)
    }
    set_sample_flag(config, step_id, experiment, run, value = list(recipe = recipe, counts = counts))
    counts
  }, BPPARAM = BPPARAM)
  names(res) <- runs
  rbindlist(res, idcol = "Run")[, .(Run, reads_shifted)]
}

#' Shifted disome libraries that may enter a merged track
#'
#' Merge the returned paths with \code{ORFik::mergeLibs(mode = "all", keep_all_scores = FALSE)} into
#' \code{<merged folder>/disome_<variant>/}: \code{\link{disome_variant}} then finds the merged track by name.
#' Every study is stored, also those without a stop peak. The latter have frame-only offsets, so their leading P site may lie on a wrong codon. They are left
#' out unless \code{status} asks for them, and every excluded study is reported.
#' @param experiments character, experiment names (\code{<study>-<organism>_disome}), or a list of ORFik experiments
#' @param status character, study statuses to accept, default "anchored". Others: "weak", "no_stop_peak".
#' @param unique_mappers logical, default FALSE
#' @param variant character, format variant to merge, see \code{\link{disome_variant}}
#' @param ... passed to \code{ORFik::read.experiment}
#' @return data.table(experiment, Run, status, peak_codon, peak_ratio, trailing_smeared, included, path); path is NA when
#'  excluded. \code{trailing_smeared} is only a mark: smeared libraries stay included.
#' @export
disome_merge_inputs <- function(experiments, status = "anchored", unique_mappers = FALSE, variant = "leading", ...) {
  variant <- match.arg(variant, disome_variants())
  allowed <- c("anchored", "weak", "no_stop_peak")
  if (length(status) == 0 || !all(status %in% allowed)) stop("status must be one or more of: ", paste(allowed, collapse = ", "))
  res <- rbindlist(lapply(experiments, function(e) {
    df <- if (is.character(e)) ORFik::read.experiment(e, validate = FALSE, output.env = new.env(), ...) else e
    uniqueMappers(df) <- FALSE
    view <- disome_variant(df)
    f <- file.path(libFolder(view), "disome_status.csv")
    if (!file.exists(f)) stop(name(df), ": not P-shifted (no disome_status.csv), run the disome_pshifted step first")
    s <- fread(f)
    libraries <- fread(file.path(libFolder(view), "disome_libraries.csv"))
    out <- libraries[(refused)]$Run
    if (variant == "trailing") {
      no_site <- libraries[!(refused) & !(trailing_psite)]$Run
      if (length(no_site)) message(name(df), ": no trailing P site (read 5' end only) for ", paste(no_site, collapse = ", "))
      out <- c(out, no_site)
    }
    view <- view[!(runIDs(view) %in% out), ]
    if (nrow(view) == 0) return(NULL)
    view <- disome_variant(view, variant)
    uniqueMappers(view) <- unique_mappers
    path <- file.path(libFolder(view, mode = "all"), "pshifted",
                      paste0(ORFik:::remove.file_ext(view$filepath, basename = TRUE), "_pshifted.ofst"))
    data.table(experiment = name(df), Run = runIDs(view), status = s$status, peak_codon = s$peak_codon,
               peak_ratio = as.numeric(s$peak_ratio), trailing_smeared = as.logical(libraries$trailing_smeared)[match(as.character(runIDs(view)), as.character(libraries$Run))],
               path = path)
  }))
  if (!nrow(res)) stop("no library has the variant '", variant, "'")
  accept <- status
  res[, included := status %in% accept]
  gone <- unique(res[!(included), .(experiment, status)])
  if (nrow(gone)) message("Left out of the merged disome track (status not in ", paste(status, collapse = ", "), "): ",
                          paste0(gone$experiment, " [", gone$status, "]", collapse = ", "))
  missing <- res[(included) & !file.exists(path)]$path
  if (length(missing)) stop("Missing shifted files: ", paste(utils::head(missing, 5), collapse = ", "))
  res[!(included), path := NA_character_]
  setcolorder(res, c("experiment", "Run", "status", "peak_codon", "peak_ratio", "trailing_smeared", "included", "path"))
  res[]
}

# Pipeline: disome P-shifting (after the steps shared with the other presets)
pipe_disome_pshift <- function(pipelines, config) {
  exp <- get_experiment_names(pipelines)
  acc_of <- exp_accessions(pipelines)
  todo <- unlist(lapply(exp, function(e) disome_step_due(config, "disome_pshifted", e)))
  for (experiment in exp[todo]) {
    if (exp_or_study_failed(config, experiment, acc_of[experiment])) next
    if (stop_requested(config)) break
    try <- try({
      df <- read.experiment(experiment, validate = FALSE, output.env = new.env())
      pipeline_disome_pshift(list(df), config)
    })
    report_failed_pipe(try, config, "disome_pshift", experiment)
  }
  invisible(NULL)
}
