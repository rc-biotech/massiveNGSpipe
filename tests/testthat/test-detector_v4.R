# Detector v4 (2026-12-05): fixes from the coverageSim failure analysis of v3 (insert_detection_v4_20261205/sim).

v4_rnd <- function(n, k) {
  if (n == 0) return(character())
  s <- paste(sample(c("A", "C", "G", "T"), n * k, replace = TRUE), collapse = "")
  substring(s, seq(1, n * k, k), seq(k, n * k, k))
}
v4_footprints <- function(n_mol, n_reads, lengths = 28:32) {
  fp <- vapply(sample(lengths, n_mol, replace = TRUE), function(l) v4_rnd(1, l), "")
  sample(fp, n_reads, replace = TRUE)
}
v4_call <- function(seqs, side, ...) {
  x <- suppressMessages(end_barcode_call(seqs, side, ...))
  c(fixed = x[["fixed"]], umi = x[["umi"]])
}

test_that("F1 v4: an untemplated +1 5' base on 40-60 % of the reads is not cut for all reads", {
  set.seed(41)
  for (share in c(0.4, 0.6)) {
    copies <- v4_footprints(4000, 40000)
    add <- runif(length(copies)) < share
    s <- paste0(ifelse(add, sample(c("G", "C", "A", "T"), length(copies), TRUE, prob = c(.5, .2, .2, .1)), ""),
                copies, "CTGTAGGCACCATCAAT")
    expect_equal(sum(v4_call(s, "5p")), 0L, info = paste("share", share))
  }
  # real fixed 2 nt random RT bases (McGlincy 2N) are still cut, also with a +1 base on 10 % of the reads
  copies <- v4_footprints(4000, 40000)
  s <- paste0(ifelse(runif(40000) < 0.1, "T", ""), v4_rnd(40000, 2), copies)
  expect_equal(sum(v4_call(s, "5p")), 2L)
})

test_that("F4 v4: pre-trimmed reads keep a 3' 5N + barcode block with 0-2 nt adapter leftover: block is cut", {
  set.seed(44)
  copies <- v4_footprints(4000, 40000)
  left <- sample(c("", "A", "AG"), 40000, TRUE, prob = c(.6, .25, .15))
  s <- paste0(copies, v4_rnd(40000, 5), "ATCGT", left)
  expect_gte(sum(v4_call(s, "3p")), 10L)
  # clean pre-trimmed control (same molecules, no block): no cut
  expect_equal(sum(v4_call(copies, "3p")), 0L)
  expect_equal(sum(v4_call(copies, "5p")), 0L)
})

v4_write_fastq <- function(reads, file) {
  writeLines(as.vector(rbind(paste0("@r", seq_along(reads)), reads, "+", strrep("I", nchar(reads)))), file)
  file
}

test_that("F2 v4: mixed adapters in one library: each read is cut at the adapter it carries", {
  set.seed(42)
  dir <- withr::local_tempdir()
  n <- 6000
  ins <- v4_footprints(2000, n, 26:34)
  truseq <- "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"
  small <- "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"
  ad <- ifelse(seq_len(n) %% 2 == 0, truseq, small)
  reads <- substr(paste0(ins, ad), 1, 75)
  fq <- v4_write_fastq(reads, file.path(dir, "mix.fastq"))
  m <- suppressMessages(mixed_adapter_scan(fq, "TGGAATTCTCGG"))
  expect_equal(m, c("TGGAATTCTCGG", "AGATCGGAAGAG"))
  guard <- insert_detector_guard(data.table::data.table(adapter = "TGGAATTCTCGG", barcode5p_size = 0L,
                                                        barcode3p_size = 0L, adapter_mixed = paste(m, collapse = ",")))
  expect_equal(guard$adapter, "TGGAATTCTCGG,AGATCGGAAGAG")
  find_read_inserts(fq, file.path(dir, "calls.tsv"), file.path(dir, "layout.tsv"), guarded = guard)
  calls <- read.delim(file.path(dir, "calls.tsv"))
  expect_gte(mean(calls$start == 0 & calls$end == nchar(ins)), 0.99)
  # without adapter_mixed the guard keeps the single adapter (unchanged behaviour)
  expect_equal(insert_detector_guard(data.table::data.table(adapter = "TGGAATTCTCGG", barcode5p_size = 0L,
                                                            barcode3p_size = 0L))$adapter, "TGGAATTCTCGG")
  # one construct (Ingolia linker followed by the TruSeq adapter): not mixed
  one <- substr(paste0(ins, "CTGTAGGCACCATCAAT", truseq), 1, 75)
  expect_null(suppressMessages(mixed_adapter_scan(v4_write_fastq(one, file.path(dir, "one.fastq")), "CTGTAGGCACCA")))
})

test_that("F3 v4: short reads with only 1-7 nt of a known adapter: adapter found, >= 5 nt cut, dimers dropped", {
  set.seed(43)
  dir <- withr::local_tempdir()
  n <- 6000
  ad <- "TCGTATGCCGTCTTCTGCTTG"
  ins <- v4_footprints(3000, n, 33:39)
  reads <- substr(paste0(ins, ad), 1, 40)
  dimer <- seq_len(n) %% 50 == 0
  reads[dimer] <- substr(paste0(ad, strrep("A", 40)), 1, 40)
  fq <- v4_write_fastq(reads, file.path(dir, "short.fastq"))
  pa <- suppressMessages(partial_adapter_scan(fq))
  expect_equal(unname(pa), "TCGTATGCCGTC")
  guard <- insert_detector_guard(data.table::data.table(adapter = "passed", barcode5p_size = 0L, barcode3p_size = 0L,
                                                        adapter_partial = unname(pa)))
  expect_equal(guard$adapter, "TCGTATGCCGTC")
  find_read_inserts(fq, file.path(dir, "calls.tsv"), file.path(dir, "layout.tsv"), guarded = guard)
  calls <- read.delim(file.path(dir, "calls.tsv"))
  left <- 40 - nchar(ins)                               # adapter bases in the read
  cut <- !dimer & left >= 5
  expect_gte(mean(calls$end[cut] == nchar(ins)[cut]), 0.99)
  expect_true(all(calls$keep[dimer] == 0))
  # clean 40 nt reads of long inserts (no adapter in the read): nothing found
  clean <- substr(v4_footprints(3000, n, 41:45), 1, 40)
  expect_null(suppressMessages(partial_adapter_scan(v4_write_fastq(clean, file.path(dir, "clean.fastq")))))
})

test_that("F6 v4: OTTR-like A/G + GATCGGAAGAG adapter replaces a detected downstream P7 piece; dimers dropped", {
  set.seed(46)
  dir <- withr::local_tempdir()
  n <- 6000
  ins <- v4_footprints(3000, n, 26:34)
  tail <- "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"
  reads <- paste0(ins, sample(c("A", "G"), n, TRUE), tail)
  dimer <- seq_len(n) %% 25 == 0
  reads[dimer] <- paste0("G", tail, strrep("A", 30))[seq_len(sum(dimer))]
  reads <- substr(reads, 1, 100)
  fq <- v4_write_fastq(reads, file.path(dir, "ottr.fastq"))
  m <- suppressMessages(mixed_adapter_scan(fq, "TCGTATGCCGTC"))
  expect_equal(m, "AGATCGGAAGAG")
  guard <- insert_detector_guard(data.table::data.table(adapter = "TCGTATGCCGTC", barcode5p_size = 0L,
                                                        barcode3p_size = 0L, adapter_mixed = m))
  expect_equal(guard$adapter, "AGATCGGAAGAG")
  find_read_inserts(fq, file.path(dir, "calls.tsv"), file.path(dir, "layout.tsv"), guarded = guard)
  calls <- read.delim(file.path(dir, "calls.tsv"))
  expect_true(all(calls$keep[dimer] == 0))
  expect_gte(mean(calls$end[!dimer] == nchar(ins)[!dimer]), 0.99)
  # the detected adapter at the insert boundary is kept (TruSeq reads: no replacement, not mixed)
  tru <- substr(paste0(ins, "A", tail), 1, 100)
  expect_null(suppressMessages(mixed_adapter_scan(v4_write_fastq(tru, file.path(dir, "tru.fastq")), "AGATCGGAAGAG")))
})
