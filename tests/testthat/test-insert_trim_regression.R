# Real-library regression of the insert-finder trim + genome-match gate (2026-11-30).
# Needs 200k-read raw prefixes and compact references; runs only when MNGSP_INSERT_REGRESSION_DIR points to them
# (server copy: ~/livemount/shared_results/insert_trim_regression_20261130, with fastq/<Run>.fastq.gz and
# refs/<organism>/{star,ref.fa}; old-vs-new table in regression_old_vs_new.csv there).
library(data.table)

insert_regression_dir <- function() {
  d <- Sys.getenv("MNGSP_INSERT_REGRESSION_DIR")
  testthat::skip_if(!nzchar(d) || !dir.exists(d), "MNGSP_INSERT_REGRESSION_DIR not set")
  path.expand(d)
}

insert_regression_run <- function(d, run, organism, settings = insert_trim_settings(list())) {
  ref <- list(star = file.path(d, "refs", organism, "star"), fasta = file.path(d, "refs", organism, "ref.fa"))
  testthat::skip_if(!file.exists(file.path(ref$star, "SA")), paste("no compact reference for", organism))
  target <- withr::local_tempdir(tmpdir = file.path(d, "tmp"), .local_envir = parent.frame())
  trimmed <- file.path(target, "trim"); dir.create(trimmed)
  ss <- data.table(Run = run, LibraryLayout = "SINGLE", LIBRARYTYPE = "RFP", ScientificName = organism)
  withr::local_options(massiveNGSpipe.insert_trim = settings, massiveNGSpipe.insert_reference = ref)
  det <- barcode_detection_for_trim(ss, file.path(d, "fastq"), target, trimmed, "local")
  bdt <- barcode_trim_pass(det, ss, target, trimmed, file.path(d, "fastq", paste0(run, ".fastq.gz")))
  js <- jsonlite::fromJSON(file.path(trimmed, paste0("report_", run, ".json")))
  bdt[, kept := js$summary$after_filtering$total_reads / js$summary$before_filtering$total_reads]
  bdt
}

test_that("positive control (GEO 7-nt 5' barcode) keeps its cut and passes the genome gate", {
  d <- insert_regression_dir()
  x <- insert_regression_run(d, "SRR3029402", "saccharomyces_cerevisiae")
  expect_equal(x$trim_engine, "insert_finder_it07")
  expect_equal(x$barcode5p_size, 7L)
  expect_equal(x$genome_gate, "pass")
  expect_equal(x$classic_barcode5p_size, 7)
})

test_that("libraries whose earlier 5' cuts were genomic are not cut and keep their reads", {
  d <- insert_regression_dir()
  pretrimmed <- insert_regression_run(d, "SRR23176618", "homo_sapiens")
  expect_equal(c(pretrimmed$barcode5p_size, pretrimmed$barcode3p_size), c(0L, 0L))
  expect_gt(pretrimmed$kept, 0.99)                # classic: 79% (an abundant fragment taken as adapter)
  short <- insert_regression_run(d, "SRR057521", "homo_sapiens")   # 36-nt reads, mostly no adapter visible
  expect_equal(c(short$barcode5p_size, short$barcode3p_size), c(0L, 0L))
  expect_gt(short$kept, 0.99)                     # right_unknown reads kept to the read end
})

test_that("the gate keeps a non-genomic classic 3' cut; the insert finder cuts nothing there", {
  d <- insert_regression_dir()
  classic <- insert_regression_run(d, "SRR9651905", "mus_musculus", insert_trim_settings(list(insert_finder = "off")))
  expect_equal(c(classic$barcode5p_size, classic$barcode3p_size), c(0, 3))   # 3' removed bases match 20-28 %
  expect_equal(classic$genome_gate, "pass")
  new <- insert_regression_run(d, "SRR9651905", "mus_musculus")
  expect_equal(c(new$barcode5p_size, new$barcode3p_size), c(0L, 0L))
  expect_equal(new$adapter, "ATCTCGTATGCCGTCTTCTGCTTG")                    # the insert finder's own adapter
})
