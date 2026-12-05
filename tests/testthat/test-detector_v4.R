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
