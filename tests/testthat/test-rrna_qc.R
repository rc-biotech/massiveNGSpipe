# rRNA QC is opt-in and QC-only: tests use a tiny synthetic rRNA reference, genome and ofst.
e19 <- "ACCAGCTCCGGGACGGCTGGG"  # E19 28S fragment (PIDD1 all-mapper summit)
mk_rrna <- function(dir) {
  set.seed(1)
  rnd <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  r28 <- paste0(rnd(200), e19, rnd(200))
  fa <- file.path(dir, "rrna_qc.fa")
  writeLines(c(">X_28S", r28, ">X_mt16S", rnd(300)), fa)
  data.table::fwrite(data.table::data.table(seqname = c("X_28S", "X_mt16S"), class = c("28S", "mt_16S")),
                     file.path(dir, "classes.tsv"), sep = "\t")
  list(fa = fa, r28 = r28, rnd = rnd)
}

test_that("rrna_qc_multiplicity parses collapse.fastq names", {
  expect_equal(massiveNGSpipe:::rrna_qc_multiplicity(c("seq1_x1075", "seq2_x1", "plain")), c(1075, 1, 1))
})

test_that("rrna_qc_collapsed counts the E19 28S read as rRNA, weighted by multiplicity", {
  star <- getOption("massiveNGSpipe.star_binary", unname(Sys.which("STAR")))  # never trigger STAR.install() in tests
  skip_if_not(nzchar(star) && file.exists(star), "STAR not available")
  d <- tempfile("rrnaqc"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE); r <- mk_rrna(d)
  idx <- massiveNGSpipe:::rrna_qc_index(r$fa, file.path(d, "STAR_index"), star = star)
  reads <- file.path(d, "collapsed_trimmed_TEST.fasta")
  writeLines(c(">seq1_x1075", e19, ">seq2_x25", r$rnd(25)), reads)
  res <- rrna_qc_collapsed(reads, idx, file.path(d, "classes.tsv"), threads = 1, tmp_dir = file.path(d, "tmp"),
                           star = star)
  expect_equal(res$total_reads, 1100)
  expect_equal(res$rRNA_reads, 1075)
  expect_equal(res$frac_28S, 1075 / 1100)
  expect_equal(res$mt_rRNA_frac, 0)
})

test_that("rrna_like_summits flags a spliced multi-mapper 28S summit and not a unique summit", {
  skip_if_not_installed("Rsamtools")
  d <- tempfile("rrnaqc"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE); r <- mk_rrna(d)
  # genome: chrA holds 6 copies of the 28S fragment (rDNA-like) + an mRNA-like locus; chrB carries a unique summit
  set.seed(2)
  rnd <- r$rnd
  pieces <- c(); pos <- c(); cur <- 1L
  for (k in 1:6) { f <- rnd(100); pieces <- c(pieces, f, e19); pos <- c(pos, cur + 100L); cur <- cur + 121L }
  chrA <- paste(pieces, collapse = "")
  # spliced pseudo-alignment: 7 nt of the read, 50 nt gap, 14 nt
  spliced <- paste0(rnd(100), substr(e19, 1, 7), rnd(50), substr(e19, 8, 21), rnd(100))
  chrA <- paste0(chrA, spliced); sp_pos <- nchar(chrA) - nchar(spliced) + 101L
  chrB <- rnd(500)
  g <- file.path(d, "genome.fa"); writeLines(c(">chrA", chrA, ">chrB", chrB), g); Rsamtools::indexFa(g)
  ofst <- data.table::data.table(seqnames = factor(c(rep("chrA", 7), "chrB")),
                                 start = c(pos, sp_pos, 200L),
                                 cigar = factor(c(rep("21M", 6), "7M50N14M", "25M")),
                                 strand = factor(rep("+", 8)), score = c(rep(1075L, 7), 300L))
  uniq <- ofst[8]
  fa <- file.path(d, "all.ofst"); fu <- file.path(d, "uniq.ofst")
  fst::write_fst(ofst, fa); fst::write_fst(uniq, fu)
  res <- rrna_like_summits(fa, fu, r$fa, g, carrier = data.table::data.table(seqnames = "none", from = 1L, to = 1L))
  sp <- res[seqnames == "chrA" & pos5 == sp_pos]
  expect_equal(nrow(sp), 1L)
  expect_true(sp$rRNA_like_summit)
  expect_equal(sp$NH_proxy, 7L)
  expect_equal(sp$rrna_record, "X_28S")
  expect_false(any(res$seqnames == "chrB"))  # unique-dominated summit is not a candidate
})

test_that("pipeline_config() leaves rRNA QC off by default and validates the option", {
  expect_false(formals(pipeline_config)$rrna_qc)
  testthat::local_mocked_bindings(blas_set_num_threads = function(...) NULL, omp_set_num_threads = function(...) NULL,
                                  .package = "RhpcBLASctl")
  mk <- function(...) pipeline_config(project_dir = tempfile("mNGSp_test_"), mode = "local", preset = "empty",
                                      verbose = FALSE, google_url = NULL, ...)
  expect_false(mk()$rrna_qc)
  expect_true(mk(rrna_qc = TRUE)$rrna_qc)
  expect_error(mk(rrna_qc = NA))
  expect_error(mk(rrna_qc = "yes"))
})

test_that("rrna_qc_reference() resolves the versioned fasta and reports a missing one", {
  d <- tempfile("refs"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  fa <- file.path(d, "homo_sapiens", "rrna_qc", "v1", "homo_sapiens_rRNA_qc_v1.fa")
  dir.create(dirname(fa), recursive = TRUE); writeLines(c(">x", "ACGT"), fa)
  expect_identical(rrna_qc_reference("homo_sapiens", ref_dir = d), fa)
  expect_identical(rrna_qc_reference("Homo sapiens", ref_dir = d), fa)
  expect_error(rrna_qc_reference("mus_musculus", ref_dir = d), "No rRNA QC reference")
  expect_identical(rrna_qc_reference("mus_musculus", ref_dir = d, must_exist = FALSE), NA_character_)
  expect_error(rrna_qc_reference("homo_sapiens", version = "1", ref_dir = d))
})
