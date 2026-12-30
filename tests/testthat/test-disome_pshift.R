# Disome P-shifting (R/disome_pshift.R): synthetic genome reads on both strands, spliced, soft-clipped, score-weighted.

# 6 genes on chr1: exons, strands alternating; CDS starts 60 nt into the mRNA, 200-nt 3' UTR, one intron inside the CDS.
sim_annotation <- function(codons = rep(400L, 6)) {
  ex <- list(); cd <- list(); at <- 1000L
  for (i in seq_along(codons)) {
    len <- 60L + 3L * codons[i] + 200L; cut <- 500L; intron <- 300L
    s <- c(at, at + cut + intron); e <- c(at + cut - 1L, at + len + intron - 1L)
    plus <- i %% 2 == 1
    g <- GenomicRanges::GRanges("chr1", IRanges::IRanges(s, e), if (plus) "+" else "-")
    if (!plus) g <- rev(g)
    ex[[i]] <- g; at <- at + len + intron + 1000L
  }
  names(ex) <- paste0("tx", seq_along(codons)); mrna <- GenomicRanges::GRangesList(ex)
  cds <- GenomicRanges::GRangesList(lapply(setNames(seq_along(codons), names(ex)), function(i)
    BiocGenerics::unlist(ORFik::pmapFromTranscriptF(IRanges::IRanges(61L, 60L + 3L * codons[i]), mrna[i], removeEmpty = TRUE), use.names = FALSE)))
  cds <- GenomicRanges::GRangesList(lapply(cds, function(g) { names(g) <- NULL; GenomicRanges::mcols(g) <- NULL; g }))
  list(mrna = mrna, cds = cds, codons = codons, size = at + 1000L)
}

# genome fasta with TAA at every stop codon
sim_fasta <- function(ann) {
  s <- Biostrings::DNAString(paste(rep("C", ann$size), collapse = ""))
  for (g in as.list(ann$cds)) {
    plus <- as.character(GenomicRanges::strand(g))[1] == "+"
    at <- if (plus) max(BiocGenerics::end(g)) - 2L else min(BiocGenerics::start(g))
    s <- Biostrings::replaceAt(s, IRanges::IRanges(at, width = 3), if (plus) "TAA" else "TTA")
  }
  f <- tempfile(fileext = ".fa"); Biostrings::writeXStringSet(Biostrings::DNAStringSet(list(chr1 = s)), f)
  Rsamtools::indexFa(f); Rsamtools::FaFile(f)
}

# reads given by CDS nt of the 5' end and length -> aligned genome reads; clip adds soft-clipped bases at both ends
sim_reads <- function(ann, tx, nt5, len, score = 1L, clip = 0L) {
  start <- 60L + nt5
  r <- ORFik::pmapFromTranscriptF(IRanges::IRanges(start, width = len), ann$mrna[tx], removeEmpty = TRUE)
  d <- data.table(i = rep(seq_along(r), lengths(r)), s = BiocGenerics::start(BiocGenerics::unlist(r)),
                  e = BiocGenerics::end(BiocGenerics::unlist(r)), st = as.character(BiocGenerics::strand(BiocGenerics::unlist(r))))
  setorder(d, i, s)
  d <- d[, .(start = s[1], strand = st[1],
             cigar = if (.N == 1) paste0(e - s + 1L, "M") else paste0(e[1] - s[1] + 1L, "M", s[2] - e[1] - 1L, "N", e[2] - s[2] + 1L, "M")), by = i]
  if (clip > 0) d[, cigar := paste0(clip, "S", cigar, clip, "S")]
  data.table(seqnames = factor("chr1"), start = d$start, cigar = factor(d$cigar),
             strand = factor(d$strand, levels = c("+", "-", "*")), score = as.integer(rep_len(score, nrow(d))))
}

# A library: interior reads (70% in frame) and stop reads (leading P on the last sense codon) per length
sim_library <- function(ann, truth, n_int = 3000, n_stop = 300, clip = 0L) {
  rbindlist(lapply(seq_len(nrow(truth)), function(k) {
    L <- truth$length[k]; tx <- sample(seq_along(ann$codons), n_int, TRUE)
    lead <- 3L * (sample(60:380, n_int, TRUE) - 1L) + 1L + sample(0:2, n_int, TRUE, prob = c(.7, .15, .15))
    a <- sim_reads(ann, tx, lead + truth$leading[k] - L + 1L, L, 1L, clip)
    if (n_stop == 0) return(a)
    tx <- sample(seq_along(ann$codons), n_stop, TRUE)
    rbind(a, sim_reads(ann, tx, 3L * (ann$codons[tx] - 2L) + 1L + truth$leading[k] - L + 1L, L, 1L, clip))
  }))[, .(score = sum(score)), by = .(seqnames, start, cigar, strand)]
}
write_lib <- function(x, f = tempfile(fileext = ".ofst")) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); fst::write_fst(x, f); f
}
sim_axis <- function(ann) disome_calibration_axis(ann$cds, ann$mrna, names(ann$cds), sim_fasta(ann))
truth <- data.table(length = c(58L, 60L, 62L), leading = c(15L, 17L, 18L))
ann <- sim_annotation(); axis <- sim_axis(ann)
genome_site <- function(tx, nt) BiocGenerics::start(BiocGenerics::unlist(ORFik::pmapFromTranscriptF(IRanges::IRanges(60L + nt, width = 1L), ann$mrna[tx], removeEmpty = TRUE)))

test_that("calibration transcripts: longest in-frame CDS per gene ending in a stop, mitochondria left out", {
  expect_identical(axis$tx, names(ann$cds)); expect_true(all(axis$codons == 400L)); expect_true(all(axis$cds_offset == 210L))
  two <- disome_calibration_axis(ann$cds, ann$mrna, rep(c("a", "b"), 3), sim_fasta(sim_annotation()))
  expect_identical(length(two$tx), 2L)
  expect_error(disome_calibration_axis(ann$cds, ann$mrna, names(ann$cds), {f <- tempfile(); Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c(chr1 = paste(rep("C", ann$size), collapse = ""))), f); Rsamtools::indexFa(f); Rsamtools::FaFile(f)}), "stop codon")
})

test_that("known offsets are recovered from genome reads on both strands, spliced and soft-clipped", {
  set.seed(1)
  for (clip in c(0L, 3L)) {
    f <- write_lib(sim_library(ann, truth, clip = clip))
    cal <- disome_calibrate_study(c(r1 = f), axis, disome_pshift_params())
    o <- cal$offsets[length %in% truth$length]
    expect_equal(o$leading_offset, truth$leading); expect_true(all(o$source == "own"))
    expect_equal(o$offsets_start, -(truth$length - 1L - truth$leading))
    expect_identical(cal$status$status, "anchored"); expect_identical(cal$status$peak_codon, -1L)
    expect_gt(cal$libraries$frame0_share, 0.65)
  }
})

test_that("leading and trailing P sites land on the right genome base: strands, introns, clips, indels, scores", {
  off <- data.table(length = 57:63, leading_offset = 17L, trailing_offset = 12L)
  shift <- function(x, site) { x <- copy(x); x[, cigar := as.character(cigar)]
    x[, size := as.integer(ORFik:::cigarWidthAlongReferenceSpace_compat(cigar, N.regions.removed = TRUE))]; disome_shift_reads(x, off, site) }
  # mRNA cut between nt 500 and 501 = CDS nt 440/441; reads crossing it before, at and after the P site, tx 1 (+) and 2 (-)
  for (nt5 in c(100L, 385L, 395L, 420L, 438L)) for (tx in 1:2) for (clip in c(0L, 4L)) {
    x <- sim_reads(ann, tx, nt5, 60L, score = 7L, clip = clip)
    a <- shift(x, "leading"); b <- shift(x, "trailing")
    expect_identical(a$start, genome_site(tx, nt5 + 59L - 17L)); expect_identical(b$start, genome_site(tx, nt5 + 12L))
    expect_identical(a$strand, if (tx == 1) "+" else "-"); expect_equal(a$score, 7); expect_identical(a$size, 60L)
  }
  # an indel upstream of the P site does not move the leading site away from the 3' end
  indel <- data.table(seqnames = "chr1", start = 1001L, cigar = c("30M2D30M", "30M1I29M", "30M2D30M"), strand = c("+", "+", "-"), score = 1L)
  expect_setequal(shift(indel, "leading")$start, c(1062L - 17L, 1059L - 17L, 1001L + 17L))
  # same site and length: scores are summed, unknown lengths dropped
  dup <- rbind(sim_reads(ann, 1, 100L, 60L, 3L), sim_reads(ann, 1, 100L, 60L, 5L, clip = 2L), sim_reads(ann, 1, 100L, 70L, 9L))
  expect_equal(shift(dup, "leading")[, .(size, score)], data.table(size = 60L, score = 8))
})

test_that("scores weight the calibration", {
  set.seed(2)
  good <- sim_library(ann, truth[length == 60]); good[, score := score * 50L]
  noise <- sim_library(ann, data.table(length = 60L, leading = 16L))
  cal <- disome_calibrate_study(c(r1 = write_lib(rbind(good, noise))), axis, disome_pshift_params())
  expect_equal(cal$offsets[length == 60]$leading_offset, 17L)
})

test_that("chunked reading gives the same result; character cigars and a missing score column are accepted", {
  set.seed(3); x <- sim_library(ann, truth); f <- write_lib(x)
  off <- data.table(length = truth$length, leading_offset = truth$leading, trailing_offset = 12L)
  out <- replicate(3, tempfile(fileext = ".ofst"))
  n1 <- disome_shift_file(f, out[1], off, "leading", disome_pshift_params())
  disome_shift_file(f, out[2], off, "leading", disome_pshift_params(chunk_rows = 137))
  y <- copy(x)[, cigar := as.character(cigar)]
  disome_shift_file(write_lib(y), out[3], off, "leading", disome_pshift_params())
  a <- fst::read_fst(out[1])
  expect_identical(a, fst::read_fst(out[2])); expect_identical(a, fst::read_fst(out[3]))
  expect_identical(names(a), c("seqnames", "start", "width", "strand", "size", "score")); expect_true(all(a$width == 1L))
  expect_equal(sum(a$score), sum(x$score)); expect_equal(n1$reads_shifted, sum(x$score))
  z <- disome_stream_ofst(write_lib(x[, !"score"]), 50:75, identity)
  expect_equal(z$total, nrow(x))
})

test_that("offset sources: own, pooled, pooled_weak, none", {
  set.seed(4)
  deep <- write_lib(sim_library(ann, truth)); shallow <- write_lib(sim_library(ann, truth, n_int = 60, n_stop = 3))
  cal <- disome_calibrate_study(c(deep = deep, shallow = shallow), axis, disome_pshift_params())
  s <- cal$offsets[Run == "shallow" & length %in% truth$length]
  expect_true(all(s$source == "pooled")); expect_equal(s$leading_offset, truth$leading)
  expect_true(all(cal$offsets[!(length %in% truth$length)]$source == "none"))
  expect_true(all(is.na(cal$offsets[source == "none"]$leading_offset)))
  flat <- disome_calibrate_study(c(r = write_lib(sim_library(ann, truth, n_stop = 0))), axis, disome_pshift_params())
  expect_true(all(flat$offsets[length %in% truth$length]$source == "pooled_weak"))
  expect_identical(flat$status$status, "no_stop_peak")
})

test_that("libraries without disome-length reads are refused with a clear message", {
  set.seed(5)
  mono <- write_lib(sim_reads(ann, sample(1:6, 2000, TRUE), sample(100:900, 2000, TRUE), 30L))
  expect_error(disome_calibrate_study(c(m = mono), axis, disome_pshift_params()), "not disome footprints, the study cannot be P-shifted")
  expect_message(cal <- disome_calibrate_study(c(d = write_lib(sim_library(ann, truth)), m = mono), axis, disome_pshift_params()), "REFUSED.*: m")
  expect_identical(unique(cal$offsets$Run), "d"); expect_identical(cal$libraries[(refused)]$Run, "m")
})

test_that("study status and parameters", {
  prof <- function(at, h) data.table(codon = -40:10, ratio = ifelse(-40:10 == at, h, 1))
  expect_identical(disome_study_status(prof(-1L, 5))$status, "anchored")
  expect_identical(disome_study_status(prof(-1L, 1.6))$status, "weak")
  expect_identical(disome_study_status(prof(-12L, 5))$status, "no_stop_peak")
  expect_identical(disome_study_status(data.table(codon = -40:10, ratio = NA_real_))$status, "no_stop_peak")
  expect_identical(disome_pshift_params()$variants, c("leading", "trailing"))
  expect_identical(disome_pshift_params(list(variants = "trailing"))$variants, c("leading", "trailing"))
  expect_identical(disome_pshift_params()$trailing_offset, 13L); expect_null(disome_pshift_params()$nuclease)
  expect_error(disome_pshift_params(nuclease = "RNase I"), "named by Run"); expect_identical(disome_pshift_params(variants = "leading")$variants, "leading"); expect_error(disome_pshift_params(trailing_offset = 12:13), "one number")
  expect_error(disome_pshift_params(variants = "both"), "variants must be among")
  expect_error(disome_pshift_params(bad = 1), "Unknown"); expect_error(disome_pshift_params(lengths = 20:70), "within")
})

# ---- pipeline step ----
sim_study <- function(libs, unique = FALSE, exp = "GSE1-homo_sapiens_disome") {
  root <- tempfile("disome_study_"); al <- file.path(root, "aligned"); dir.create(al, recursive = TRUE)
  for (r in names(libs)) { file.create(file.path(al, paste0(r, ".bam"))); write_lib(libs[[r]], file.path(al, "ofst", paste0(r, ".ofst")))
    if (unique) write_lib(libs[[r]][seq(1, .N, 2)], file.path(al, "unique_mappers", "ofst", paste0(r, ".ofst"))) }
  tmpl <- ORFik::ORFik.template.experiment(); df <- tmpl[rep(which(tmpl$libtype == "RFP")[1], length(libs)), ]
  df@listData$filepath <- file.path(al, paste0(names(libs), ".bam")); df@listData$libtype <- rep("disome", length(libs))
  df@listData$rep <- seq_along(libs); df@listData$Run <- names(libs); df@experiment <- exp
  df
}
sim_config <- function(unique = FALSE, params = list(variants = "leading")) {
  project <- tempfile("mNGSp_disome_")
  flags <- pipeline_flags(project, "online", "disome", disome_pshift = TRUE)
  cfg <- fake_config(project = project, preset = "disome", mode = "online")
  cfg$flag <- flags; cfg$all_mappers <- TRUE; cfg$split_unique_mappers <- unique; cfg$disome_pshift_params <- params
  cfg$threads <- list(default = 1, pcounts = 1); cfg$dynamic_thread_count <- FALSE
  for (s in setdiff(names(flags), c("disome_pshifted", "disome_merged_lib", "disome_pcounts"))) set_flag(cfg, s, "GSE1-homo_sapiens_disome")
  cfg
}
run_step <- function(df, cfg) {
  si <- GenomeInfoDb::Seqinfo("chr1", ann$size); convert_disome_formats_impl <- convert_disome_formats
  testthat::with_mocked_bindings(suppressMessages(pipeline_disome_pshift(list(df), cfg)),
    disome_calibration_axis_df = function(df, flank) axis, disome_run_param = function(...) BiocParallel::SerialParam(),
    convert_disome_formats = function(view, out) { convert_disome_formats_impl(view, out, si) })
}

test_that("the step writes a complete library folder, leaves whole-read files alone and uses all-mapper offsets for unique reads", {
  set.seed(6)
  df <- sim_study(list(SRR1 = sim_library(ann, truth), SRR2 = sim_library(ann, truth)), unique = TRUE)
  cfg <- sim_config(unique = TRUE); al <- dirname(df$filepath[1])
  before <- tools::md5sum(list.files(al, recursive = TRUE, full.names = TRUE))
  run_step(df, cfg)
  expect_true(step_is_done(cfg, "disome_pshifted", name(df)))
  expect_identical(tools::md5sum(names(before)), before)
  expect_identical(setdiff(list.files(al), c("SRR1.bam", "SRR2.bam", "ofst", "unique_mappers")), "disome_leading")
  expect_false(any(grepl("_pshifted", ORFik::filepath(df, "pshifted"))))       # the original experiment still reads whole reads
  v <- disome_variant(df)
  for (um in c(FALSE, TRUE)) { uniqueMappers(v) <- um
    for (type in c("pshifted", "cov", "covl", "bigwig")) expect_true(all(file.exists(unlist(ORFik::filepath(v, type)))), info = type)
    expect_true(all(grepl("_pshifted", unlist(ORFik::filepath(v, "cov")))))
    expect_identical(pcounts_lib_type(v), "cov")                               # one position per read: counted as coverage
    reads <- sum(fst::read_fst(ORFik::filepath(v[1, ], "pshifted"))$score)
    cov <- ORFik::fimport(ORFik::filepath(v[1, ], "cov"))
    expect_equal(sum(sum(ORFik::f(cov))) + sum(sum(ORFik::r(cov))), reads)
    raw <- ORFik::filepath({d <- df[1, ]; uniqueMappers(d) <- um; d}, "ofst"); expect_equal(sum(fst::read_fst(raw)$score), reads)
  }
  off <- fread(file.path(al, "disome_leading", "disome_offsets.csv"))
  expect_equal(off[Run == "SRR1" & source == "own"]$leading_offset, truth$leading)
  expect_false(dir.exists(file.path(al, "disome_trailing")))
})

test_that("a rerun redoes only libraries whose offsets changed; the trailing site is separate and opt-in", {
  set.seed(7); df <- sim_study(list(SRR1 = sim_library(ann, truth))); cfg <- sim_config(); run_step(df, cfg)
  f <- ORFik::filepath(disome_variant(df), "pshifted"); Sys.setFileTime(f, as.POSIXct("2020-01-01"))
  remove_flag(cfg, "disome_pshifted", name(df)); run_step(df, cfg)
  expect_equal(as.Date(file.mtime(f)), as.Date("2020-01-01"))
  cfg$disome_pshift_params <- list(variants = c("trailing", "trailing_5end"), nuclease = c(SRR1 = "RNase I")); remove_flag(cfg, "disome_pshifted", name(df)); run_step(df, cfg)
  g <- ORFik::filepath(disome_variant(df, "trailing"), "pshifted")
  expect_true(file.exists(g)); expect_true(file.mtime(f) > as.POSIXct("2021-01-01"))
  expect_equal(sum(fst::read_fst(f)$score), sum(fst::read_fst(g)$score))        # each track holds every read once
  e <- setDT(fst::read_fst(ORFik::filepath(disome_variant(df, "trailing_5end"), "pshifted")))
  g <- setDT(fst::read_fst(ORFik::filepath(df, "ofst"))); g[, end := start + ORFik:::cigarWidthAlongReferenceSpace_compat(as.character(cigar)) - 1L]
  g <- g[, .(score = sum(score)), by = .(start = fifelse(strand == "+", start, end), strand = as.character(strand))]
  e <- e[, .(score = sum(score)), by = .(start, strand = as.character(strand))]
  expect_equal(e[order(strand, start)], g[order(strand, start)])               # exactly the read 5' ends
})

test_that("trailing P site: from the 5' end only for RNase I libraries with a clean stop peak, the 5' end for all others", {
  set.seed(10); clean <- sim_library(ann, truth); flat <- sim_library(ann, truth, n_stop = 0)
  df <- sim_study(list(A = clean, B = clean, C = clean, D = flat))
  cfg <- sim_config(params = list(variants = "trailing", nuclease = c(A = "RNaseI", B = "MNase", D = "RNase I"))); run_step(df, cfg)
  lib <- fread(file.path(dirname(df$filepath[1]), "disome_leading", "disome_libraries.csv"))[order(Run)]
  expect_identical(lib$trailing_psite, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(lib$trailing_source, c("5' end + 11-13 nt by CDS frame", "read 5' end only: not RNase I", "read 5' end only: nuclease not given",
                                          "read 5' end only: no clean stop peak"))
  made <- function(v) sub("_pshifted.ofst", "", list.files(file.path(libFolder(disome_variant(df, v)), "pshifted"), "ofst$"))
  expect_identical(made("leading"), c("A", "B", "C", "D")); expect_identical(made("trailing"), "A"); expect_identical(made("trailing_5end"), c("B", "C", "D"))
  off <- fread(file.path(libFolder(disome_variant(df)), "disome_offsets.csv"))
  # by the frame of the simulated reads: 58 and 60 nt start in class 0 (12 nt), 62 nt in class 2 (13 nt)
  expect_identical(off[Run == "A" & length %in% truth$length]$trailing_offset, c(12L, 12L, 13L)); expect_true(all(is.na(off[Run != "A"]$trailing_offset)))
  expect_true(all(off[length %in% truth$length]$trailing_offset_source == "library")); expect_true(all(off[length %in% truth$length]$trailing_nt1 > 0.6))
  expect_true(all(lib$trailing_frame0_share > 0.6)); expect_false(any(lib$trailing_smeared))   # stored for every library
  # 13 nt downstream of the read 5' end on both strands, any length (reads away from the intron)
  off13 <- data.table(length = c(56L, 60L, 69L), leading_offset = 17L, trailing_offset = 13L)
  for (tx in 1:2) for (L in off13$length) expect_identical(disome_shift_reads(sim_reads(ann, tx, 901L, L)[, `:=`(cigar = as.character(cigar), size = L)], off13, "trailing")$start, genome_site(tx, 914L))
  expect_message(m <- disome_merge_inputs(list(df), variant = "trailing"), "no trailing P site.*B, C, D"); expect_identical(m$Run, "A")
  expect_error(suppressMessages(disome_merge_inputs(list(df[2:3, ]), variant = "trailing")), "no library has the variant")
  # a library that loses its trailing P site also loses the old files
  cfg$disome_pshift_params$nuclease <- c(A = "MNase"); remove_flag(cfg, "disome_pshifted", name(df)); run_step(df, cfg)
  expect_identical(made("trailing"), character()); expect_identical(made("trailing_5end"), c("A", "B", "C", "D"))
  expect_length(list.files(libFolder(disome_variant(df, "trailing")), recursive = TRUE), 0)
})

test_that("a refused study gets no flag and no files; other library types are rejected", {
  mono <- sim_reads(ann, rep(1:6, 100), rep(100:699, 1), 30L); df <- sim_study(list(SRR1 = mono)); cfg <- sim_config()
  expect_error(run_step(df, cfg), "GSE1-homo_sapiens_disome: disome P-shifting refused: no library has disome-length reads")
  expect_false(step_is_done(cfg, "disome_pshifted", name(df))); expect_false(dir.exists(file.path(dirname(df$filepath), "disome_leading")))
  df@listData$libtype <- "RFP"; expect_error(run_step(df, cfg), "needs libtype 'disome'")
})

test_that("studies without a stop peak are flagged and stay out of merges unless asked for", {
  set.seed(8)
  a <- sim_study(list(SRR1 = sim_library(ann, truth))); b <- sim_study(list(SRR2 = sim_library(ann, truth, n_stop = 0)))
  run_step(a, sim_config()); expect_warning(run_step(b, sim_config()), "not anchored at the stop codon")
  expect_message(m <- disome_merge_inputs(list(a, b)), "Left out.*no_stop_peak")
  expect_identical(m$included, c(TRUE, FALSE)); expect_true(is.na(m$path[2])); expect_true(file.exists(m$path[1]))
  expect_true(all(disome_merge_inputs(list(a, b), status = c("anchored", "no_stop_peak"))$included))
  expect_error(disome_merge_inputs(list(sim_study(list(SRR3 = sim_library(ann, truth))))), "not P-shifted")
  expect_error(disome_merge_inputs(list(a), status = "any"), "status must be")
})

test_that("variants are selected by name in studies, collections and merged tracks", {
  set.seed(9); cfg <- sim_config(params = list(variants = "trailing_5end"))
  a <- sim_study(list(SRR1 = sim_library(ann, truth))); b <- sim_study(list(SRR2 = sim_library(ann, truth)))
  run_step(a, cfg); remove_flag(cfg, "disome_pshifted", name(b)); run_step(b, cfg)
  col <- a[c(1, 1), ]; col@listData$filepath <- c(a$filepath, b$filepath); col@listData$Run <- c("SRR1", "SRR2")   # collection over two folders
  for (vr in c("leading", "trailing_5end")) {
    p <- ORFik::filepath(disome_variant(col, vr, check = TRUE), "pshifted", base_folders = libFolder(disome_variant(col, vr), mode = "all"))
    expect_true(all(file.exists(p))); expect_true(all(grepl(paste0("/disome_", vr, "/pshifted/"), p))); expect_identical(length(unique(dirname(p))), 2L)
  }
  expect_identical(disome_variant(disome_variant(col, "trailing_5end"), "leading")$filepath, disome_variant(col)$filepath)
  expect_identical(disome_variant(disome_variant(col), "whole")$filepath, col$filepath)
  expect_error(disome_variant(col, "trailing", check = TRUE), "'trailing' is missing for 2 of 2"); expect_error(disome_variant(col, "both"), "should be one of")
  m <- file.path(tempfile("all_merged_")); inp <- disome_merge_inputs(list(a, b))
  suppressMessages(ORFik::mergeLibs(col, file.path(m, "disome_leading"), "all", "default", FALSE, paths = inp$path, lib_names_full = c("l1", "l2")))
  mer <- a; mer@listData$filepath <- file.path(m, "all.ofst"); mv <- disome_variant(mer)
  suppressMessages(convert_disome_formats(mv, ORFik::filepath(mv, "default"), GenomeInfoDb::Seqinfo("chr1", ann$size)))
  expect_identical(ORFik::filepath(mv, "default"), file.path(m, "disome_leading", "all.ofst")); expect_true(file.exists(ORFik::filepath(mv, "cov")))
  expect_equal(sum(fst::read_fst(ORFik::filepath(mv, "default"))$score), sum(vapply(inp$path, function(f) sum(fst::read_fst(f)$score), 0)))
})

test_that("default behaviour is unchanged: flags and gating of all presets, finished disome studies", {
  frozen <- list(disome = c("start", "fetch", "trim", "collapsed", "aligned", "cleanbam", "exp", "ofst", "merged_lib", "covrle", "bigwig", "pcounts"))
  frozen$SSU <- whole <- frozen$disome
  frozen[["Ribo-seq"]] <- append(whole, c("pshifted", "valid_pshift"), 8)
  frozen[["RNA-seq"]] <- append(setdiff(whole, c("trim", "collapsed")), "cigar_collapse", 6)
  frozen[["PAS-seq"]] <- append(whole, "pas_sites", 8)
  frozen$disome <- c(whole, "disome_pshifted", "disome_merged_lib", "disome_pcounts")
  for (p in names(frozen)) {
    expect_identical(unname(libtype_flags(p)), frozen[[p]], info = p)
    if (p != "disome") expect_error(libtype_flags(p, disome_pshift = TRUE), "only valid for preset 'disome'")
  }
  on <- libtype_flags("disome"); expect_identical(unname(libtype_flags("disome", disome_pshift = FALSE)), whole)
  expect_identical(on[seq_along(whole)], libtype_flags("disome", disome_pshift = FALSE))
  expect_identical(tail(on, 3), c(pipe_disome_pshift = "disome_pshifted", pipe_disome_branches = "disome_merged_lib", pipe_disome_branches = "disome_pcounts"))
  expect_true(all(vapply(unique(names(on)), function(f) is.function(get0(f, asNamespace("massiveNGSpipe"))), NA)))
  # finished study: only the new steps are pending, one after the other; switched off there is nothing to do
  cfg <- sim_config(); e <- "GSE1-homo_sapiens_disome"
  expect_identical(names(which(vapply(setdiff(names(cfg$flag), "fetch"), function(s) step_is_next_not_done(cfg, s, e), NA))), "disome_pshifted")
  off <- cfg; off$flag <- pipeline_flags(cfg$project, "online", "disome", disome_pshift = FALSE)
  expect_false(any(vapply(setdiff(names(off$flag), "fetch"), function(s) step_is_next_not_done(off, s, e), NA)))
  # unfinished study: the new step waits for every existing one and blocks none
  remove_flag(cfg, "covrle", e); expect_true(step_is_next_not_done(cfg, "covrle", e)); expect_false(step_is_next_not_done(cfg, "disome_pshifted", e))
})

test_that("after the shift the study continues as two branches: separate pools, counts on the leading P sites only", {
  set.seed(11)
  df <- sim_study(list(A = sim_library(ann, truth), B = sim_library(ann, truth), C = sim_library(ann, truth)), unique = TRUE)
  cfg <- sim_config(unique = TRUE, params = list(nuclease = c(A = "RNase I", B = "RNase I", C = "MNase"))); run_step(df, cfg)
  al <- dirname(df$filepath[1]); e <- name(df)
  expect_true(step_is_next_not_done(cfg, "disome_merged_lib", e)); expect_false(step_is_next_not_done(cfg, "disome_pcounts", e))
  expect_identical(as.character(ORFik::runIDs(disome_branch(df))), c("A", "B", "C")); expect_identical(as.character(ORFik::runIDs(disome_branch(df, "trailing"))), c("A", "B"))
  expect_identical(as.character(ORFik::runIDs(disome_branch(df, "trailing_5end"))), "C")
  suppressMessages(pipeline_disome_merge_study(list(df), cfg)); expect_true(step_is_done(cfg, "disome_merged_lib", e))
  score <- function(...) sum(fst::read_fst(file.path(al, ...))$score)
  for (um in c(".", "unique_mappers")) for (b in list(list("disome_leading", c("A", "B", "C")), list("disome_trailing", c("A", "B"))))
    expect_equal(score(b[[1]], um, "pshifted_merged", "disome.ofst"), sum(vapply(b[[2]], function(r) score(b[[1]], um, "pshifted", paste0(r, "_pshifted.ofst")), 0)))
  # one position per read in both pools, at different places
  a <- fst::read_fst(file.path(al, "disome_leading", "pshifted_merged", "disome.ofst")); b <- fst::read_fst(file.path(al, "disome_trailing", "pshifted_merged", "disome.ofst"))
  expect_true(all(a$width == 1L) && all(b$width == 1L)); expect_false(identical(a$start, b$start))
  counted <- list()
  testthat::with_mocked_bindings(suppressMessages(pipeline_disome_counts(list(df), cfg)), count_regions_by_library = function(df, ..., lib.type) {
    counted[[length(counted) + 1L]] <<- list(cov = ORFik::filepath(df, "cov"), type = lib.type, out = ORFik::libFolder(df)) })
  expect_length(counted, 2); expect_true(all(vapply(counted, function(x) x$type == "cov" && all(grepl("/disome_leading(/|$)", c(x$cov, x$out))), NA)))
  expect_true(step_is_done(cfg, "disome_pcounts", e)); expect_false(dir.exists(file.path(al, "QC_STATS")))
  st <- disome_status_table(list(df, sim_study(list(Z = sim_library(ann, truth)), exp = "GSE2-homo_sapiens_disome")))
  expect_identical(st$status, c("anchored", "not shifted")); expect_equal(st$with_trailing_psite[1], 2)
  # no library with a trailing P site any more: its pool goes, the leading pool stays
  cfg$disome_pshift_params <- list(nuclease = c(A = "MNase")); for (s in c("disome_pshifted", "disome_merged_lib")) remove_flag(cfg, s, e)
  run_step(df, cfg); expect_message(pipeline_disome_merge_study(list(df), cfg), "no trailing pool")
  expect_false(file.exists(file.path(al, "disome_trailing", "pshifted_merged"))); expect_true(file.exists(file.path(al, "disome_leading", "pshifted_merged", "disome.ofst")))
  expect_null(disome_branch(df, "trailing"))
})

test_that("organism merge: one track per branch, anchored studies only, nothing is overwritten", {
  set.seed(12); nuc <- list(nuclease = c(A = "RNase I", B = "RNase I"))
  a <- sim_study(list(A = sim_library(ann, truth)), exp = "GSE1-homo_sapiens_disome"); b <- sim_study(list(B = sim_library(ann, truth, n_stop = 0)), exp = "GSE2-homo_sapiens_disome")
  cfg <- sim_config(params = nuc); for (s in setdiff(names(cfg$flag), grep("^disome_", names(cfg$flag), value = TRUE))) set_flag(cfg, s, name(b))
  run_step(a, cfg); expect_warning(run_step(b, cfg), "not anchored")
  studies <- list("GSE1-homo_sapiens_disome" = a, "GSE2-homo_sapiens_disome" = b); out <- tempfile("merged_"); si <- GenomeInfoDb::Seqinfo("chr1", ann$size)
  impl <- convert_disome_formats; inputs <- disome_merge_inputs
  merge <- function(...) testthat::with_mocked_bindings(suppressMessages(pipeline_merge_disome_org(cfg, NULL, c("Homo sapiens" = names(studies)[1], "Homo sapiens" = names(studies)[2]), out_dir_base = out, ...)),
    disome_merge_inputs = function(experiments, ...) inputs(studies[experiments], ...), convert_disome_formats = function(view, ofst) impl(view, ofst, si), organism_merged_exp_name = function(o) "all_merged-Homo_sapiens")
  testthat::local_mocked_bindings(read.experiment = function(e, ...) studies[[e]], .package = "ORFik")
  r <- merge(suffix = "_x")
  expect_identical(r$branch, c("leading", "trailing")); expect_equal(r$libraries, c(1, 1)); expect_true(all(grepl("all_merged-Homo_sapiens_disome_x/disome_(leading|trailing)$", r$folder)))
  expect_false(any(fread(file.path(r$folder[2], "merge_input_files.csv"))$trailing_smeared))
  for (d in r$folder) { expect_true(file.exists(file.path(d, "all.ofst"))); expect_length(list.files(file.path(d, "bigwig")), 2); expect_identical(fread(file.path(d, "merge_input_files.csv"))$Run, "A") }
  expect_error(merge(suffix = "_x"), "use a new suffix")
  expect_equal(merge(suffix = "_all", status = c("anchored", "no_stop_peak"))[branch == "leading"]$libraries, 2)
})

test_that("the nuclease comes from the parameter, a csv or the project table", {
  cfg <- list(project = tempfile("proj_")); dir.create(cfg$project)
  expect_null(disome_nuclease_lookup(disome_pshift_params(), cfg))
  f <- file.path(cfg$project, "disome_nuclease.csv"); fwrite(data.table(Run = c("A", "B", "C"), nuclease = c("RNase I", "", "P1")), f)
  expect_identical(disome_nuclease_lookup(disome_pshift_params(), cfg), c(A = "RNase I", C = "P1"))
  expect_identical(disome_nuclease_lookup(disome_pshift_params(nuclease = f), list(project = "x")), c(A = "RNase I", C = "P1"))
  expect_identical(disome_nuclease_lookup(disome_pshift_params(nuclease = c(Q = "MNase")), cfg), c(Q = "MNase"))
  fwrite(data.table(Run = c("A", "A"), nuclease = c("RNase I", "P1")), f); expect_error(disome_nuclease_lookup(disome_pshift_params(), cfg), "two enzymes")
})

test_that("pipe_disome_pshift records a refusal as an error and goes on", {
  cfg <- sim_config(); seen <- character()
  testthat::with_mocked_bindings(suppressMessages(pipe_disome_pshift(list(), cfg)),
    get_experiment_names = function(...) list("GSE1-homo_sapiens_disome"), exp_accessions = function(...) c("GSE1-homo_sapiens_disome" = "GSE1"),
    exp_or_study_failed = function(...) FALSE, stop_requested = function(...) FALSE, read.experiment = function(...) NULL,
    pipeline_disome_pshift = function(...) stop("refused"),
    report_failed_pipe = function(try, config, step, exp) { seen <<- c(step, exp, inherits(try, "try-error")); FALSE })
  expect_identical(seen, c("disome_pshift", "GSE1-homo_sapiens_disome", "TRUE"))
})

test_that("a collection can take one disome branch: own name, refused libraries out, counts for leading only", {
  set.seed(13); root <- tempfile("coll_"); dir.create(root)
  studies <- list("GSE1-homo_sapiens_disome" = sim_study(list(SRR1 = sim_library(ann, truth), SRR2 = sim_library(ann, truth))),
                  "GSE2-homo_sapiens_disome" = sim_study(list(SRR3 = sim_library(ann, truth), SRR4 = sim_reads(ann, sample(1:6, 2000, TRUE), sample(100:900, 2000, TRUE), 30L)), exp = "GSE2-homo_sapiens_disome"))
  cfg <- sim_config(params = list(nuclease = c(SRR1 = "RNase I"))); for (s in setdiff(names(cfg$flag), grep("^disome_", names(cfg$flag), value = TRUE))) set_flag(cfg, s, names(studies)[2])
  for (s in studies) run_step(s, cfg)
  cfg$config <- c(bam = root); cfg$mode <- "online"; real <- ORFik::read.experiment
  testthat::local_mocked_bindings(config = function(...) c(exp = root, bam = root, ref = root, fastq = root), .package = "ORFik")
  testthat::local_mocked_bindings(read.experiment = function(file, ...) if (is.character(file) && file %in% names(studies)) studies[[file]] else real(file, in.dir = root, ...))
  go <- function(...) suppressMessages(pipeline_collection_org(cfg, list(), c("Homo sapiens" = names(studies)[1], "Homo sapiens" = names(studies)[2]), path_suffix = "_x", BPPARAM = BiocParallel::SerialParam(), ...))
  go(disome_branch = "leading", count_tables = FALSE); go(disome_branch = "trailing")
  get <- function(b) real(paste0("all_samples-Homo_sapiens_disome_", b, "_x"), in.dir = root, validate = FALSE, output.env = new.env())
  expect_identical(as.character(ORFik::runIDs(get("leading"))), c("SRR1", "SRR2", "SRR3")); expect_identical(as.character(ORFik::runIDs(get("trailing"))), "SRR1")
  expect_true(all(file.exists(ORFik::filepath(get("leading"), "pshifted", base_folders = libFolder(get("leading"), mode = "all")))))
  expect_true(all(grepl("/disome_leading$", dirname(get("leading")$filepath)))); expect_length(list.files(root, "countTable", recursive = TRUE), 0)
  expect_error(go(disome_branch = "whole"), "should be one of")
})

test_that("missing unique-mapper ofst files are made from the BAM: only NH = 1 reads, same as ORFik's converter", {
  dir <- file.path(tempfile("bam_"), "aligned"); dir.create(dir, recursive = TRUE); sam <- tempfile(fileext = ".sam")
  writeLines(c("@SQ\tSN:chr1\tLN:5000", sprintf("read%d_x%d\t%d\tchr1\t%d\t255\t60M\t*\t0\t0\t%s\t*\tNH:i:%d", 1:6, 6:1, c(0, 16, 0, 0, 16, 0), seq(100, 600, 100), strrep("A", 60), c(1, 1, 3, 1, 2, 1))), sam)
  Rsamtools::asBam(sam, file.path(dir, "A"))
  df <- ORFik::ORFik.template.experiment()[1, ]; df@listData$filepath <- file.path(dir, "A.bam"); df@listData$Run <- "A"
  suppressMessages(disome_ensure_unique_ofst(df)); f <- file.path(dir, "unique_mappers", "ofst", "A.ofst")
  ref <- ORFik::convert_bam_to_ofst_modes(df, modes = "unique", out_dirs = c(unique = tempfile("ref_")))
  expect_identical(fst::read_fst(f), fst::read_fst(ref)); expect_equal(fst::read_fst(f)$start, c(100, 200, 400, 600))
  m <- file.mtime(f); expect_silent(disome_ensure_unique_ofst(df)); expect_identical(file.mtime(f), m)
  unlink(c(f, df$filepath)); expect_error(disome_ensure_unique_ofst(df), "no BAM to make it from: A")
})

test_that("a mixed experiment shifts only its disome libraries; an older study without a later-added flag is still due", {
  set.seed(14); df <- sim_study(list(A = sim_library(ann, truth), B = sim_library(ann, truth), C = sim_library(ann, truth)))
  df@listData$libtype <- c("disome", "RFP", "trisome"); cfg <- sim_config(params = list(nuclease = c(A = "RNase I", B = "RNase I")))
  for (s in setdiff(names(cfg$flag), grep("^disome_", names(cfg$flag), value = TRUE))) set_flag(cfg, s, name(df))
  remove_flag(cfg, "collapsed", name(df)); expect_false(step_is_next_not_done(cfg, "disome_pshifted", name(df)))
  expect_true(disome_step_due(cfg, "disome_pshifted", name(df))); expect_false(disome_step_due(cfg, "disome_merged_lib", name(df)))
  run_step(df, cfg)
  al <- dirname(df$filepath[1]); expect_identical(list.files(file.path(al, "disome_leading", "pshifted"), "ofst$"), "A_pshifted.ofst")
  expect_identical(as.character(ORFik::runIDs(disome_branch(df))), "A"); expect_equal(disome_status_table(list(df))$libraries, 1)
  expect_false(disome_step_due(cfg, "disome_pshifted", name(df))); expect_true(disome_step_due(cfg, "disome_merged_lib", name(df)))
  remove_flag(cfg, "pcounts", name(df)); expect_false(disome_step_due(cfg, "disome_merged_lib", name(df)))
})

test_that("trailing offsets: the CDS frame picks 11, 12 or 13 nt, with the study and then 13 nt as fallback, and marks smeared libraries", {
  codons <- rep(400L, 20); body <- function(len, share, n = 3000) {   # share of 5' ends in class 0, 1, 2 (0-based position modulo 3)
    data.table(tx = sample(20L, n, TRUE), nt5 = 3L * sample(30:300, n, TRUE) + 1L + sample(0:2, n, TRUE, prob = share), len = as.integer(len), n = 1) }
  set.seed(15)
  a <- rbind(body(58, c(.9, .05, .05)), body(59, c(.05, .05, .9)), body(60, c(.05, .9, .05)), body(61, c(.9, .05, .05), n = 100), body(63, c(1, 1, 1) / 3, n = 30))
  b <- rbind(body(58, c(.4, .3, .3), n = 20000), body(61, c(.05, .05, .9)))
  # one stall site with half of the reads of a length does not set the offset
  stall <- data.table(tx = 7L, nt5 = 3L * 200L + 2L, len = 58L, n = 9000)
  many <- rep(400L, 200); a200 <- copy(a)[, tx := sample(200L, .N, TRUE)]
  s <- disome_trailing_offsets(list(A = rbind(a200, stall)), many)$offsets[length == 58]
  expect_identical(s$trailing_offset, 12L); expect_gt(s$trailing_nt1, .8); expect_equal(s$trailing_reads, 12000)
  expect_identical(disome_trailing_offsets(list(A = rbind(a200, stall)), many, disome_pshift_params(frame_gene_cap = 1))$offsets[length == 58]$trailing_offset, 11L)
  edge <- data.table(tx = 1L, nt5 = 2L, len = 58L, n = 1e6)   # near the start codon: not CDS body
  r <- disome_trailing_offsets(list(A = rbind(a, edge), B = b, E = data.table()), codons); o <- r$offsets
  expect_identical(o[Run == "A" & length %in% 58:63]$trailing_offset, c(12L, 13L, 11L, 13L, 13L, 13L))
  expect_identical(o[Run == "A" & length %in% 58:63]$trailing_offset_source, c("library", "library", "library", "study", "default", "default"))
  expect_equal(o[Run == "A" & length == 60]$trailing_nt1, .9, tolerance = .03); expect_equal(o[Run == "A" & length == 58]$trailing_reads, 3000)
  expect_true(all(o[trailing_offset_source == "library"]$trailing_nt1 > o[trailing_offset_source == "library", pmax(trailing_nt2, trailing_nt3)]))
  expect_identical(r$libraries$trailing_smeared, c(FALSE, TRUE, NA)); expect_equal(r$libraries$trailing_frame0_share[2], (.4 * 20 + .9 * 3) / 23, tolerance = .02)
  expect_identical(disome_trailing_offsets(list(A = a), codons, disome_pshift_params(smear_frame0_share = .99))$libraries$trailing_smeared, TRUE)
  # the main group keeps the codon of 5' end + 13 nt
  for (cl in 0:2) { nt <- 100L + (0:2)[(99L + 0:2) %% 3L == cl]; n <- nt + c(12L, 11L, 13L)[cl + 1L]; expect_identical((n - 1L) %% 3L, 0L); expect_identical((n - 1L) %/% 3L, (nt + 12L) %/% 3L) }
})
