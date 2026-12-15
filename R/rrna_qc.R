#' rRNA QC (opt-in, QC and labels only)
#'
#' These functions only measure rRNA; they never change trimming, alignment, filtering or any pipeline output.
#' No pipeline step calls them by default (no contaminant depletion: ncRNA / rRNA reads are kept).
#' Human (and other) contaminant/ncRNA fastas lack 18S/28S/45S, so rRNA counted against them is under-counted;
#' use a versioned rRNA QC fasta (45S pre-rRNA split into ETS/18S/ITS1/5.8S/ITS2/28S/ETS, 5S, mt-rRNA) with a
#' \code{classes.tsv} (seqname, class) next to it. Reference build and pilot:
#' open_workspace/claude-megafst/rrna_qc_20261215.
#' @name rrna_qc
NULL

#' Build (once) a small STAR index of an rRNA QC fasta
#' @param fasta rRNA QC fasta
#' @param index_dir output directory (created)
#' @param star path to STAR
#' @return index_dir, invisibly
#' @keywords internal
rrna_qc_index <- function(fasta, index_dir = file.path(dirname(fasta), "STAR_index"),
                          star = getOption("massiveNGSpipe.star_binary", ORFik::STAR.install())) {
  if (file.exists(file.path(index_dir, "SA"))) return(invisible(index_dir))
  dir.create(index_dir, showWarnings = FALSE, recursive = TRUE)
  len <- sum(Biostrings::fasta.seqlengths(fasta))
  nbases <- max(4L, min(14L, floor(log2(len) / 2 - 1)))
  st <- system2(star, c("--runMode", "genomeGenerate", "--genomeDir", index_dir, "--genomeFastaFiles", fasta,
                        "--genomeSAindexNbases", nbases, "--runThreadN", 2,
                        "--outFileNamePrefix", paste0(index_dir, "/")), stdout = FALSE, stderr = FALSE)
  if (st != 0 || !file.exists(file.path(index_dir, "SA"))) stop("STAR genomeGenerate failed for ", fasta)
  invisible(index_dir)
}

#' rRNA fraction of a library from its collapsed trimmed reads
#'
#' Aligns the collapsed reads (ORFik::collapse.fastq names \code{<id>_x<count>}) end-to-end without splicing,
#' up to \code{mismatches} mismatches, to the small rRNA QC index only (no genome realignment) and sums the read
#' multiplicities per rRNA class. Fractions are of all trimmed reads.
#' @param collapsed_fasta collapsed trimmed reads (fasta, may be gzipped)
#' @param index_dir STAR index from \code{rrna_qc_index}
#' @param classes data.table / path of classes.tsv (columns seqname, class)
#' @param mismatches max mismatches (default 2)
#' @param threads STAR threads
#' @param tmp_dir scratch directory (keep it on a data drive, not / or /tmp)
#' @param star path to STAR
#' @return data.table, one row: total_reads, rRNA_reads, rRNA_frac, nuclear/mt fractions, frac_<class>
#' @export
rrna_qc_collapsed <- function(collapsed_fasta, index_dir, classes = file.path(dirname(index_dir), "classes.tsv"),
                              mismatches = 2L, threads = 4L, tmp_dir,
                              star = getOption("massiveNGSpipe.star_binary", ORFik::STAR.install())) {
  if (is.character(classes)) classes <- fread(classes)
  classes <- as.data.table(classes)
  stopifnot(all(c("seqname", "class") %in% names(classes)), anyDuplicated(classes$seqname) == 0)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
  pre <- file.path(tmp_dir, paste0(sub("\\.(fasta|fa)(\\.gz)?$", "", basename(collapsed_fasta)), "_rrnaqc_"))
  args <- c("--genomeDir", index_dir, "--readFilesIn", collapsed_fasta, "--runThreadN", threads,
            "--alignIntronMax", 1, "--alignEndsType", "EndToEnd", "--outFilterMismatchNmax", mismatches,
            "--outFilterMultimapNmax", 1000, "--outSAMmultNmax", 1, "--outSAMprimaryFlag", "OneBestScore",
            "--outSAMmode", "NoQS", "--outSAMunmapped", "None", "--outSAMtype", "SAM",
            "--outFileNamePrefix", pre, "--outTmpDir", paste0(pre, "tmp"))
  if (grepl("\\.gz$", collapsed_fasta)) args <- c(args, "--readFilesCommand", "zcat")
  st <- system2(star, args, stdout = FALSE, stderr = FALSE)
  sam <- paste0(pre, "Aligned.out.sam")
  on.exit(unlink(c(sam, paste0(pre, c("Log.out", "Log.progress.out", "SJ.out.tab", "Log.final.out")))), add = TRUE)
  if (st != 0 || !file.exists(sam)) stop("STAR rRNA QC alignment failed for ", collapsed_fasta)
  hits <- tryCatch(suppressWarnings(fread(cmd = paste("grep -v '^@'", shQuote(sam)), sep = "\t", header = FALSE,
                                           select = 1:3, col.names = c("qname", "flag", "seqname"))),
                   error = function(e) NULL)
  if (is.null(hits) || ncol(hits) < 3) hits <- data.table(qname = character(), flag = integer(), seqname = character())
  hits <- hits[bitwAnd(flag, 256L) == 0L]
  hits[, n := rrna_qc_multiplicity(qname)]
  hits <- merge(hits, classes[, .(seqname = as.character(seqname), class)], by = "seqname", all.x = TRUE)
  names_all <- Biostrings::fasta.seqlengths(collapsed_fasta)  # names carry the multiplicity
  total <- sum(rrna_qc_multiplicity(sub(" .*", "", names(names_all))))
  by_class <- hits[, .(n = sum(as.numeric(n))), by = class]
  cls <- unique(classes$class)
  res <- data.table(file = collapsed_fasta, total_reads = total, unique_seqs = length(names_all),
                    rRNA_reads = sum(by_class$n))
  res[, rRNA_frac := rRNA_reads / total_reads]
  res[, nuclear_rRNA_frac := sum(by_class[!startsWith(class, "mt_"), n]) / total_reads]
  res[, mt_rRNA_frac := sum(by_class[startsWith(class, "mt_"), n]) / total_reads]
  res[, sense_frac_of_rRNA := if (nrow(hits)) sum(as.numeric(hits[bitwAnd(flag, 16L) == 0L, n])) / rRNA_reads
      else NA_real_]
  for (k in cls) set(res, j = paste0("frac_", k), value = sum(by_class[class == k, n]) / total)
  res[]
}

rrna_qc_multiplicity <- function(qname) {
  m <- suppressWarnings(as.numeric(sub("^.*_x([0-9]+)$", "\\1", qname)))
  m[is.na(m)] <- 1
  m
}

#' Flag rRNA-like all-mapper summits from stored ofst files (no realignment)
#'
#' A multi-mapping rRNA read gets the full read weight at every alignment in the all-mapper branch, so a 28S
#' fragment with one spurious spliced alignment can build a summit on an mRNA (E19: PIDD1, 7M13004N14M, NH 9).
#' Candidate summits are 5' end positions with >= \code{min_count} all-mapper reads outside rDNA carrier contigs
#' and a unique-mapper share < \code{unique_max}. For the dominant read at each candidate its genome-derived
#' sequence is matched to the rRNA QC fasta (both strands, <= \code{mismatches}); the NH proxy counts all-mapper
#' rows with the same multiplicity, query width and a genome sequence within 2 * \code{mismatches} of it.
#' @param all_ofst all-mapper ofst of a library (aligned/ofst/<Run>.ofst)
#' @param unique_ofst unique-mapper ofst (aligned/unique_mappers/ofst/<Run>.ofst), NULL if missing
#' @param qc_fasta rRNA QC fasta
#' @param genome_fasta indexed genome fasta of the study
#' @param carrier data.table(seqnames, from, to) of rDNA carrier regions to skip (rRNA expected there)
#' @param min_count,max_candidates,unique_max,nh_min,mismatches thresholds
#' @return data.table per candidate summit with rRNA_like_summit and multimapper_summit flags
#' @export
rrna_like_summits <- function(all_ofst, unique_ofst = NULL, qc_fasta, genome_fasta,
                              carrier = data.table(seqnames = c("21", "GL000220.1", "KI270733.1"),
                                                   from = c(8100000L, 1L, 1L), to = c(8500000L, 2e9, 2e9)),
                              min_count = 50, max_candidates = 5000L, unique_max = 0.2, nh_min = 5L,
                              mismatches = 2L) {
  qc <- Biostrings::readDNAStringSet(qc_fasta); names(qc) <- sub(" .*", "", names(qc))
  qc_both <- c(qc, Biostrings::reverseComplement(qc))
  names(qc_both) <- c(names(qc), paste0(names(qc), "(-)"))
  fa <- Rsamtools::FaFile(genome_fasta)
  a <- rrna_qc_read_ofst(all_ofst)
  ca <- a[, .(all_count = sum(as.numeric(score))), by = .(seqnames, strand, pos5)][all_count >= min_count]
  ca[, carrier_region := FALSE]
  for (i in seq_len(nrow(carrier))) {
    ca[seqnames == carrier$seqnames[i] & pos5 >= carrier$from[i] & pos5 <= carrier$to[i], carrier_region := TRUE]
  }
  cand <- ca[carrier_region == FALSE]
  if (!is.null(unique_ofst) && file.exists(unique_ofst)) {
    u <- rrna_qc_read_ofst(unique_ofst)
    cu <- u[, .(unique_count = sum(as.numeric(score))), by = .(seqnames, strand, pos5)]
    cand <- merge(cand, cu, by = c("seqnames", "strand", "pos5"), all.x = TRUE, sort = FALSE)
    cand[is.na(unique_count), unique_count := 0]
  } else cand[, unique_count := NA_real_]
  cand[, unique_share := unique_count / all_count]
  cand <- cand[!is.na(unique_share) & unique_share < unique_max][order(-all_count)][seq_len(min(.N, max_candidates))]
  empty <- cand[0][, `:=`(dom_score = integer(), dom_cigar = character(), seq = character(),
                          rrna_record = character(), NH_proxy = integer(), alignments = character(),
                          multimapper_summit = logical(), rRNA_like_summit = logical())]
  if (nrow(cand) == 0) return(empty[])
  at <- a[cand[, .(seqnames, strand, pos5)], on = .(seqnames, strand, pos5), nomatch = NULL]
  dom <- at[order(-score)][, .SD[1], by = .(seqnames, strand, pos5)]
  dom[, seq := rrna_qc_genome_seq(dom, fa)]
  dom[, rrna_record := vapply(seq, function(s) {
    if (nchar(s) < 18) return(NA_character_)
    n <- Biostrings::vcountPattern(s, qc_both, max.mismatch = mismatches)
    if (any(n > 0)) names(qc_both)[which(n > 0)[1]] else NA_character_
  }, character(1), USE.NAMES = FALSE)]
  dom[, qwidth := GenomicAlignments::cigarWidthAlongQuerySpace(cigar)]
  a[, qwidth := GenomicAlignments::cigarWidthAlongQuerySpace(cigar)]
  keys <- unique(dom[score >= 5, .(score, qwidth)])  # lower multiplicities are too common to identify a read
  same <- a[keys, on = .(score, qwidth), nomatch = NULL]
  if (nrow(same)) {
    same <- same[same[, .I[.N <= 20000], by = .(score, qwidth)]$V1]
    same[, gseq := rrna_qc_genome_seq(same, fa)]
  }
  nh <- rep(NA_integer_, nrow(dom)); loci <- rep(NA_character_, nrow(dom))
  for (i in which(dom$score >= 5)) {
    sc <- dom$score[i]; qw <- dom$qwidth[i]
    ci <- same[score == sc & qwidth == qw]
    if (nrow(ci) == 0) next
    d <- vapply(ci$gseq, function(x) if (nchar(x) != nchar(dom$seq[i])) 99L else
      sum(utf8ToInt(x) != utf8ToInt(dom$seq[i])), integer(1), USE.NAMES = FALSE)
    hit <- ci[d <= 2L * mismatches]
    nh[i] <- nrow(hit)
    loci[i] <- paste(utils::head(paste0(hit$seqnames, ":", hit$start, ":", hit$cigar), 12), collapse = ";")
  }
  dom[, `:=`(NH_proxy = nh, alignments = loci)]
  out <- merge(cand, dom[, .(seqnames, strand, pos5, dom_score = score, dom_cigar = cigar, seq, rrna_record,
                             NH_proxy, alignments)], by = c("seqnames", "strand", "pos5"), all.x = TRUE, sort = FALSE)
  out[, multimapper_summit := TRUE]
  out[, rRNA_like_summit := !is.na(rrna_record) & !is.na(NH_proxy) & NH_proxy >= nh_min]
  setorder(out, -all_count)
  out[]
}

rrna_qc_read_ofst <- function(path) {
  x <- setDT(fst::read_fst(path, columns = c("seqnames", "start", "cigar", "strand", "score")))
  x[, `:=`(seqnames = as.character(seqnames), cigar = as.character(cigar), strand = as.character(strand))]
  x[, end := start + GenomicAlignments::cigarWidthAlongReferenceSpace(cigar) - 1L]
  x[, pos5 := fifelse(strand == "+", start, end)]
  x[]
}

rrna_qc_genome_seq <- function(rows, fa) {
  ga <- GenomicAlignments::GAlignments(seqnames = rows$seqnames, pos = rows$start, cigar = rows$cigar,
                                       strand = GenomicRanges::strand(rows$strand))
  grl <- GenomicAlignments::grglist(ga)
  pieces <- unlist(grl, use.names = FALSE); BiocGenerics::strand(pieces) <- "+"
  s <- as.character(Rsamtools::getSeq(fa, pieces))
  s <- Biostrings::unstrsplit(IRanges::relist(s, grl), sep = "")
  minus <- rows$strand == "-"
  s[minus] <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(s[minus])))
  unname(s)
}

#' Versioned rRNA QC fasta of an organism
#'
#' Resolves \code{<ref_dir>/<organism>/rrna_qc/<version>/<organism>_rRNA_qc_<version>.fa} (with \code{classes.tsv},
#' \code{MANIFEST.json} and a README next to it). QC and labels only: never a depletion or alignment reference.
#' @param organism organism folder name or scientific name ("homo_sapiens", "Homo sapiens")
#' @param version reference version folder, default "v1"
#' @param ref_dir references directory, default \code{ORFik::config()["ref"]}
#' @param must_exist logical, default TRUE: error when the fasta is missing; FALSE returns NA_character_
#' @return path of the fasta (character), or NA_character_
#' @export
rrna_qc_reference <- function(organism, version = "v1", ref_dir = ORFik::config()["ref"], must_exist = TRUE) {
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism), nzchar(organism),
            is.character(version), length(version) == 1, grepl("^v[0-9]+$", version))
  org <- gsub(" +", "_", tolower(trimws(organism)))
  name <- paste0(org, "_rRNA_qc_", version)
  fa <- file.path(path.expand(unname(ref_dir)), org, "rrna_qc", version, paste0(name, ".fa"))
  if (file.exists(fa)) return(fa)
  if (must_exist) stop("No rRNA QC reference ", version, " for ", org, " (expected ", fa, ")")
  NA_character_
}
