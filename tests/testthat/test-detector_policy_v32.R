# Detector v3.2 (Håkon 2026-12-01): confidence policy by tag length. Tags < 5 nt are cut only when the templating
# (kappa) call and the alignment signature agree on k, a high share of reads carries the tag and the signature call is
# stable across read-length strata; tags >= 5 nt on reasonable evidence (a signature vote alone when kappa is
# untestable or unsupported). Max 18 nt. options(massiveNGSpipe.detector_policy = "v31") (default) is unchanged.

p32_rnd <- function(n, k) {
  if (n == 0) return(character())
  if (k == 0) return(rep("", n))
  s <- paste(sample(c("A", "C", "G", "T"), n * k, replace = TRUE), collapse = "")
  substring(s, seq(1, n * k, k), seq(k, n * k, k))
}
p32_var <- function(lengths) {
  s <- p32_rnd(1, sum(lengths)); ends <- cumsum(lengths)
  substring(s, ends - lengths + 1, ends)
}
# footprint-like reads: 3000 fragments in 30000 copies, ragged ends, a k nt random 5' tag
p32_reads <- function(k5, n = 30000) {
  fp <- p32_var(sample(28:34, 3000, replace = TRUE))
  ins <- sample(fp, n, replace = TRUE)
  paste0(p32_rnd(n, k5), ins)
}
seq_call <- function(fixed, umi, status, gap_end = NA_integer_)
  structure(c(fixed = as.integer(fixed), umi = as.integer(umi)), status = status, gap_end = gap_end,
            review = character(), note = character())
sig_row <- function(k, call = TRUE, window = 0.9, stable = TRUE, confidence = "high", side = "5p")
  data.table::data.table(side = side, k = as.integer(k), call = call, confidence = confidence, window = window,
                         stable = stable, reason = "test")
pol <- function(sc, sig, max_k = 18L) {
  x <- end_barcode_policy_v32(sc, sig, "5p", max_k, quiet = TRUE)
  sum(x)
}

test_that("detector_policy option: v31 default, v32 accepted, anything else rejected", {
  withr::with_options(list(massiveNGSpipe.detector_policy = NULL), expect_identical(detector_policy(), "v31"))
  withr::with_options(list(massiveNGSpipe.detector_policy = "v32"), expect_identical(detector_policy(), "v32"))
  withr::with_options(list(massiveNGSpipe.detector_policy = "v4"), expect_error(detector_policy(), "v31"))
  # the pilot alignment follows the policy unless set explicitly
  withr::with_options(list(massiveNGSpipe.detector_policy = NULL, massiveNGSpipe.alignment_signature = NULL),
                      expect_false(pilot_signature_wanted()))
  withr::with_options(list(massiveNGSpipe.detector_policy = "v32", massiveNGSpipe.alignment_signature = NULL),
                      expect_true(pilot_signature_wanted()))
  withr::with_options(list(massiveNGSpipe.detector_policy = "v32", massiveNGSpipe.alignment_signature = FALSE),
                      expect_false(pilot_signature_wanted()))
})

test_that("v3.2 short tags (< 5 nt): cut only when kappa and signature agree, most reads carry it, stable", {
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(3)), 3L)
  expect_identical(pol(seq_call(0, 3, "supported"), NULL), 0L)                          # no signature: never
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(2)), 0L)                    # k disagrees
  expect_identical(pol(seq_call(0, 2, "supported"), sig_row(3)), 0L)
  tol <- function(sc, sig) sum(end_barcode_policy_v32(sc, sig, "5p", 18L, quiet = TRUE, agree_tolerance = 1L))
  expect_identical(tol(seq_call(0, 2, "supported"), sig_row(3)), 2L)                     # opt-in: signature k + 1
  expect_identical(tol(seq_call(0, 2, "supported"), sig_row(4)), 0L)
  expect_identical(tol(seq_call(0, 2, "supported"), sig_row(1)), 0L)
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(3, window = 0.3)), 0L)      # few reads carry it
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(3, stable = FALSE)), 0L)   # unstable by length
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(3, stable = NA)), 0L)      # stability untested
  # one read length: opt-in only
  one_len <- cbind(sig_row(3, stable = NA), strata_tested = 1L)
  expect_identical(pol(seq_call(0, 3, "supported"), one_len), 0L)
  expect_identical(sum(end_barcode_policy_v32(seq_call(0, 3, "supported"), one_len, "5p", 18L, quiet = TRUE,
                                              unstratified_ok = TRUE)), 3L)
  expect_identical(sum(end_barcode_policy_v32(seq_call(0, 3, "supported"), cbind(sig_row(3, stable = FALSE),
                   strata_tested = 3L), "5p", 18L, quiet = TRUE, unstratified_ok = TRUE)), 0L)
  expect_identical(pol(seq_call(0, 3, "supported"), sig_row(3, call = FALSE)), 0L)
  expect_identical(pol(seq_call(0, 1, "supported"), sig_row(1)), 1L)
  # carry share corrected for chance extension: a 1 nt tag in 75% of the reads shows 56% at e = 1 (cut); 30%: not
  expect_identical(pol(seq_call(0, 1, "supported"), sig_row(1, window = 0.56)), 1L)
  expect_identical(pol(seq_call(0, 1, "supported"), sig_row(1, window = 0.23)), 0L)
  # kappa untestable: a short signature call alone is not enough; a short fixed run needs the signature
  expect_identical(pol(seq_call(0, 0, "unknown_length"), sig_row(3)), 0L)
  expect_identical(pol(seq_call(3, 0, "too_few_pairs"), sig_row(3)), 3L)
  expect_identical(pol(seq_call(3, 0, "too_few_pairs"), NULL), 0L)
  # a rejected single position is not overruled by the signature
  expect_identical(pol(seq_call(0, 0, "single_rejected"), sig_row(1)), 0L)
  x <- end_barcode_policy_v32(seq_call(0, 3, "supported"), NULL, "5p", 18L, quiet = TRUE)
  expect_match(attr(x, "review"), "no alignment signature", all = FALSE)
  expect_identical(attr(x, "policy"), "v32"); expect_identical(attr(x, "seq_k"), 3L)
})

test_that("v3.2 tags >= 5 nt: reasonable evidence, signature vote alone where kappa is untestable/unsupported", {
  expect_identical(pol(seq_call(0, 8, "supported"), NULL), 8L)
  expect_identical(pol(seq_call(0, 8, "supported"), sig_row(9)), 8L)                    # supported boundary kept
  expect_identical(pol(seq_call(0, 4, "supported", gap_end = 9L), sig_row(7, stable = FALSE)), 7L)  # gap extension
  for (st in c("unknown_length", "dominated", "unsupported", "too_few_pairs"))
    expect_identical(pol(seq_call(0, 0, st), sig_row(9, confidence = "medium", stable = NA)), 9L)
  expect_identical(pol(seq_call(6, 0, "too_few_pairs"), NULL), 6L)                      # fixed run of 6 nt
  expect_identical(pol(seq_call(0, 0, "unknown_length"), sig_row(9, confidence = "none")), 0L)
  # kappa finds the end templated, tails and adapters: never overruled
  expect_identical(pol(seq_call(0, 0, "none"), sig_row(9)), 0L)
  expect_identical(pol(seq_call(0, 0, "tail"), sig_row(9)), 0L)
  expect_identical(pol(seq_call(0, 0, "adapter"), sig_row(9)), 0L)
  # at most max_k (18) nt; signature calls beyond it are ignored
  expect_identical(pol(seq_call(0, 0, "unknown_length"), sig_row(20)), 0L)
  expect_identical(pol(seq_call(0, 0, "unknown_length"), sig_row(16)), 16L)
  # an 18 nt fixed run beats a signature call 1 nt short (max-length undershoot)
  expect_identical(pol(seq_call(18, 0, "too_few_pairs"), sig_row(17)), 18L)
  expect_identical(pol(seq_call(6, 0, "too_few_pairs"), sig_row(9)), 9L)
  x <- end_barcode_policy_v32(seq_call(2, 0, "unknown_length"), sig_row(9), "5p", 18L, quiet = TRUE)
  expect_identical(unname(c(x[["fixed"]], x[["umi"]])), c(2L, 7L))
})

test_that("end_barcode_call(policy = 'v32') on reads: short UMI needs the signature, long UMI does not; v31 unchanged", {
  set.seed(32)
  s4 <- p32_reads(4)
  v31 <- suppressMessages(end_barcode_call(s4, "5p"))
  expect_identical(sum(v31), 4L)
  expect_identical(attr(v31, "status"), "supported")
  expect_identical(sum(suppressMessages(end_barcode_call(s4, "5p", policy = "v32"))), 0L)
  expect_identical(sum(suppressMessages(end_barcode_call(s4, "5p", policy = "v32", signature = sig_row(4)))), 4L)
  expect_identical(sum(suppressMessages(end_barcode_call(s4, "5p", policy = "v32",
                                                         signature = sig_row(4, stable = FALSE)))), 0L)
  withr::with_options(list(massiveNGSpipe.detector_policy = "v32"),
                      expect_message(end_barcode_call(s4, "5p", sample = "t"), "v3.2 t 5p: 0 nt"))
  s8 <- p32_reads(8)
  expect_identical(sum(suppressMessages(end_barcode_call(s8, "5p", policy = "v32"))), 8L)
  # no tag, ragged 3' ends (distinct reads share the 5' end: testable, templated): the signature does not overrule kappa
  s0 <- p32_reads(0); s0 <- substr(s0, 1, sample(28:34, length(s0), TRUE))
  x0 <- suppressMessages(end_barcode_call(s0, "5p", policy = "v32", signature = sig_row(6)))
  expect_identical(attr(x0, "status"), "none")
  expect_identical(sum(x0), 0L)
  # no tag, identical copies only (no read pairs to test templating): the signature vote alone decides a >= 5 nt tag
  x1 <- suppressMessages(end_barcode_call(p32_reads(0), "5p", policy = "v32", signature = sig_row(6)))
  expect_identical(attr(x1, "status"), "too_few_pairs")
  expect_identical(sum(x1), 6L)
})

# SAM of reads with variable length, 5' tag of k nt (clip 75%, 1-nt chance extension 25%) in a share of the reads
p32_sam <- function(file, n, k, carry = 1, lens = 28:40) {
  L <- if (length(lens) == 1L) rep(lens, n) else sample(lens, n, replace = TRUE); tag <- runif(n) < carry
  ext <- runif(n) < 0.25
  clip <- ifelse(tag, ifelse(ext, k - 1L, k), 0L)
  cig <- ifelse(clip > 0, paste0(clip, "S", L - clip, "M"), paste0(L, "M"))
  seqs <- vapply(L, function(l) paste(sample(c("A", "C", "G", "T"), l, TRUE), collapse = ""), "")
  body <- paste0("r", seq_len(n), "\t0\t22\t", 1e6 + 100 * seq_len(n), "\t255\t", cig, "\t*\t0\t0\t", seqs, "\t*")
  writeLines(c("@HD\tVN:1.4", "@SQ\tSN:22\tLN:50000000", body), file)
  file
}

test_that("end_alignment_signature: window (reads carrying the tag) and read-length strata stability", {
  set.seed(33)
  sj <- data.frame(chr = "22", start = 1L, end = 2L)
  sig <- end_alignment_signature(p32_sam(tempfile(fileext = ".sam"), 6000, 3), sjdb = sj)
  c5 <- sig$calls[side == "5p"]
  expect_true(c5$call); expect_identical(c5$k, 3L)
  expect_gt(c5$window, 0.9)
  expect_identical(c5$strata_tested, 3L); expect_identical(c5$strata_agree, 3L); expect_true(c5$stable)
  expect_identical(nrow(sig$strata), 6L)
  expect_true(all(c("len_min", "len_max", "n", "k", "call") %in% names(sig$strata)))
  expect_equal(c5$strata_share, 1)
  # longest reads carry one more base (k + 1 in one stratum of three): still stable; k + 2: not stable
  f2 <- p32_sam(tempfile(fileext = ".sam"), 4000, 3, lens = 28:33)
  f3 <- p32_sam(tempfile(fileext = ".sam"), 2000, 4, lens = 38:40)
  f4 <- p32_sam(tempfile(fileext = ".sam"), 2000, 5, lens = 38:40)
  comb <- function(a, b, out) { x <- readLines(a); y <- readLines(b); y <- y[!startsWith(y, "@")]
    y <- sub("^r", "s", y); writeLines(c(x, y), out); out }
  s1 <- end_alignment_signature(comb(f2, f3, tempfile(fileext = ".sam")), sjdb = sj)$calls[side == "5p"]
  expect_identical(s1$k, 3L); expect_true(s1$stable); expect_lt(s1$strata_share, 1)
  s2 <- end_alignment_signature(comb(f2, f4, tempfile(fileext = ".sam")), sjdb = sj)$calls[side == "5p"]
  expect_false(isTRUE(s2$stable))
  # a 1 nt addition in 30% of the reads: no call (and nothing a v3.2 short cut could use)
  w <- end_alignment_signature(p32_sam(tempfile(fileext = ".sam"), 6000, 1, carry = 0.3), sjdb = sj)$calls[side == "5p"]
  expect_false(w$call)
  # one read length: no strata to compare, stability NA
  one <- end_alignment_signature(p32_sam(tempfile(fileext = ".sam"), 3000, 3, lens = 34), sjdb = sj)$calls[side == "5p"]
  expect_true(one$call); expect_true(is.na(one$stable))
  expect_identical(end_alignment_signature(p32_sam(tempfile(fileext = ".sam"), 3000, 3), sjdb = sj,
                                           strata = 0)$calls$strata_tested, c(0L, 0L))
})

test_that("pilot_alignment_signature: no index gives NULL; STAR run on a tiny genome gives the 5' tag", {
  expect_null(suppressMessages(pilot_alignment_signature("x.fq", tempfile(), tempfile())))
  expect_identical(pilot_star_genome_args(), c("--alignEndsType", "Local", "--outFilterMatchNmin", "20",
    "--outFilterMismatchNmax", "3", "--outFilterMultimapNmax", "10", "--alignIntronMax", "0"))
  star <- "/home/rstudio/bin/STAR-2.7.4a/bin/Linux_x86_64/STAR"
  skip_if_not(file.exists(star))
  skip_if_not_installed("Rsamtools")
  set.seed(34)
  d <- tempfile("pilot_"); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  g <- paste(sample(c("A", "C", "G", "T"), 2e5, TRUE), collapse = "")
  writeLines(c(">c1", substring(g, seq(1, 2e5, 80), pmin(seq(80, 2e5 + 79, 80), 2e5))), file.path(d, "g.fa"))
  idx <- file.path(d, "idx"); dir.create(idx)
  system2(star, c("--runMode", "genomeGenerate", "--genomeDir", idx, "--genomeFastaFiles", file.path(d, "g.fa"),
                  "--genomeSAindexNbases", 8, "--runThreadN", 1, "--outFileNamePrefix", paste0(d, "/")),
          stdout = FALSE, stderr = FALSE)
  file.create(file.path(idx, "sjdbList.out.tab"))
  n <- 3000; st <- sample(1:(2e5 - 50), n, TRUE); L <- sample(28:36, n, TRUE)
  reads <- paste0(p32_rnd(n, 6), substring(g, st, st + L - 1))
  writeLines(c(rbind(paste0("@r", seq_len(n)), reads, "+", strrep("I", nchar(reads)))), file.path(d, "r.fq"))
  sig <- suppressMessages(pilot_alignment_signature(file.path(d, "r.fq"), idx, file.path(d, "work"), threads = 1L,
                                                    star = star))
  expect_true(sig$calls[side == "5p"]$call)
  expect_identical(sig$calls[side == "5p"]$k, 6L)
  expect_false(sig$calls[side == "3p"]$call)
  expect_false(dir.exists(file.path(d, "work")))
})

test_that("insert_trim_settings: insert_guard detector (default since w66) or off", {
  expect_identical(insert_trim_settings()$insert_guard, "detector")
  expect_identical(insert_trim_settings(list(insert_guard = "off"))$insert_guard, "off")
  expect_identical(insert_trim_settings(list(insert_guard = "detector"))$insert_guard, "detector")
  expect_error(insert_trim_settings(list(insert_guard = "yes")), "insert_guard")
})
