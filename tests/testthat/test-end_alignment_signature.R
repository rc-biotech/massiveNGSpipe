# Alignment fingerprint (detector v3.1, 2026-12-01): technical end bases seen in a STAR Local pilot pass as soft clips,
# unannotated terminal mini-exons and chance extensions; a second vote in end_barcode_call(), off by default.

read_end_fixture <- function(run, side)
  readLines(testthat::test_path("fixtures", "barcode_regression", paste0(run, "_", side, ".txt.gz")))

sig_rnd <- function(n, k) {
  s <- paste(sample(c("A", "C", "G", "T"), n * k, replace = TRUE), collapse = "")
  substring(s, seq(1, n * k, k), seq(k, n * k, k))
}

# SAM with n reads of 38 nt; cigar5(i, minus) gives the CIGAR for read i (reference orientation)
write_test_sam <- function(file, cigars, flags, seqs = sig_rnd(length(cigars), 38)) {
  n <- length(cigars)
  body <- paste("r" %s% seq_len(n), flags, "22", 1e6 + 100 * seq_len(n), 255, cigars, "*", 0, 0, seqs, "*",
                "NH:i:1", sep = "\t")
  writeLines(c("@HD\tVN:1.4", "@SQ\tSN:22\tLN:50000000", body), file)
  file
}
`%s%` <- function(a, b) paste0(a, b)

tag_cigars <- function(n, k, minus, set = c("clip", "mini", "ext")) {
  # 5' tag of k nt: 60% clipped, 20% mini-exon at an unannotated junction, 20% extended by 1 chance match
  type <- sample(c("clip", "mini", "ext"), n, replace = TRUE, prob = c(0.6, 0.2, 0.2))
  ins <- 38 - k
  five <- ifelse(type == "clip", paste0(k, "S"), ifelse(type == "ext", paste0(k - 1, "S"), paste0(k, "M20000N")))
  body <- ifelse(type == "ext", paste0(ins + 1, "M"), paste0(ins, "M"))
  plus <- paste0(five, body)
  rev5 <- ifelse(type == "clip", paste0(k, "S"), ifelse(type == "ext", paste0(k - 1, "S"), paste0("20000N", k, "M")))
  ifelse(minus, paste0(body, rev5), plus)
}

test_that("end_alignment_signature: 8 nt 5' tag from clips + mini-exons, clean library gets no call", {
  set.seed(11)
  n <- 4000; minus <- rep(c(FALSE, TRUE), n / 2)
  f <- write_test_sam(tempfile(fileext = ".sam"), tag_cigars(n, 8, minus), ifelse(minus, 16L, 0L))
  sj <- data.frame(chr = "22", start = 1L, end = 2L)
  sig <- end_alignment_signature(f, sjdb = sj)
  c5 <- sig$calls[side == "5p"]; c3 <- sig$calls[side == "3p"]
  expect_true(c5$call); expect_identical(c5$k, 8L); expect_identical(c5$type, "random")
  expect_false(c3$call); expect_identical(c3$k, 0L)
  expect_equal(sig$hist[side == "5p" & e == 8]$combined, 0.8, tolerance = 0.03)
  expect_gt(sig$n[["mini_exon_5p"]], 0.15 * n)
  expect_equal(sig$n[["mini_exon_3p"]], 0)
  # clean reads: no call at either end
  g <- write_test_sam(tempfile(fileext = ".sam"), rep("38M", n), ifelse(minus, 16L, 0L))
  cl <- end_alignment_signature(g, sjdb = sj)$calls
  expect_false(any(cl$call)); expect_true(all(cl$k == 0L))
  # unmapped and secondary records are ignored for the histograms
  h <- write_test_sam(tempfile(fileext = ".sam"), c(rep("38M", n), rep("*", 500), rep("8S30M", 3000)),
                      c(rep(0L, n), rep(4L, 500), rep(256L, 3000)))
  expect_false(any(end_alignment_signature(h, sjdb = sj)$calls$call))
})

test_that("end_alignment_signature: annotated junctions are not mini-exons; fixed tags are typed fixed", {
  set.seed(12)
  n <- 4000
  # every read starts with a 7 nt block at a junction 1e6+100i+7 .. +20006 (first..last intron base)
  cig <- rep("7M20000N31M", n); pos <- 1e6 + 100 * seq_len(n)
  f <- write_test_sam(tempfile(fileext = ".sam"), cig, rep(0L, n))
  ann <- data.frame(chr = "22", start = pos + 7, end = pos + 7 + 20000 - 1)
  expect_identical(end_alignment_signature(f, sjdb = ann)$calls[side == "5p"]$call, FALSE)
  un <- end_alignment_signature(f, sjdb = ann[1:10, ])$calls[side == "5p"]
  expect_true(un$call); expect_identical(un$k, 7L)
  expect_warning(end_alignment_signature(f, sjdb = NULL), "unannotated")
  # fixed 6 nt barcode at the 3' end of + strand reads
  seqs <- paste0(sig_rnd(n, 32), "GTCAGT")
  g <- write_test_sam(tempfile(fileext = ".sam"), rep("32M6S", n), rep(0L, n), seqs)
  c3 <- end_alignment_signature(g, sjdb = ann)$calls[side == "3p"]
  expect_true(c3$call); expect_identical(c3$k, 6L); expect_identical(c3$type, "fixed")
})

test_that("end_alignment_signature: mismatch profile from MD, strand-aware", {
  n <- 3000
  seqs <- sig_rnd(n, 38)
  minus <- rep(c(FALSE, TRUE), n / 2)
  # mismatch at aligned base 2 of the left end for + reads: 5' position 2; for - reads the left end is the 3' end
  f <- tempfile(fileext = ".sam")
  body <- paste("r" %s% seq_len(n), ifelse(minus, 16L, 0L), "22", 1e6 + 100 * seq_len(n), 255, "38M", "*", 0, 0,
                seqs, "*", "NH:i:1", "MD:Z:1A36", sep = "\t")
  writeLines(c("@SQ\tSN:22\tLN:50000000", body), f)
  m <- end_alignment_signature(f, sjdb = data.frame("22", 1L, 2L))$mismatch
  expect_equal(m[side == "5p" & pos == 2]$rate, 0.5)
  expect_equal(m[side == "3p" & pos == 2]$rate, 0.5)
  expect_equal(m[side == "5p" & pos == 1]$rate, 0)
})

test_that("end_barcode_call: signature vote is off by default and only used where kappa cannot decide", {
  sig <- function(side, k, call = TRUE, conf = "high")
    data.table::data.table(side = side, k = k, type = "random", support = 0.6, excess = NA, confidence = conf,
                           n_mapped = 1e4, call = call, reason = "")
  set.seed(13)
  # distinct random reads: no read pairs share an anchor, nothing testable
  r <- paste0(sig_rnd(3000, 5), sig_rnd(3000, 33))
  base <- suppressMessages(end_barcode_call(r, "5p"))
  expect_identical(sum(base), 0L)
  expect_identical(suppressMessages(end_barcode_call(r, "5p", signature = NULL)), base)
  expect_identical(sum(suppressMessages(end_barcode_call(r, "5p", signature = sig("5p", 5L, call = FALSE)))), 0L)
  expect_identical(sum(suppressMessages(end_barcode_call(r, "5p", signature = sig("5p", 5L, conf = "none")))), 0L)
  expect_identical(sum(suppressMessages(end_barcode_call(r, "5p", signature = sig("3p", 5L)))), 0L)   # other side
  expect_message(v <- end_barcode_call(r, "5p", signature = sig("5p", 5L), sample = "t"), "alignment signature: 5 nt")
  expect_identical(unname(c(v[["fixed"]], v[["umi"]])), c(0L, 5L))
  # a full end_alignment_signature() result is accepted too
  expect_identical(sum(suppressMessages(end_barcode_call(r, "5p", signature = list(calls = sig("5p", 5L))))), 5L)
  # a supported boundary is never overridden (SRR28976196 5': 4 random nt)
  s <- read_end_fixture("SRR28976196", "5p")
  expect_identical(sum(suppressMessages(end_barcode_call(s, "5p", signature = sig("5p", 9L)))), 4L)
  # tails are never cut, whatever the signature says
  tail_reads <- paste0(sig_rnd(3000, 30), "AAAAAA")
  expect_identical(sum(suppressMessages(end_barcode_call(tail_reads, "3p", signature = sig("3p", 6L)))), 0L)
})
