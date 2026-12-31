pool_files <- function(dir) {
  put <- function(f, score) {
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    fst::write_fst(data.frame(seqnames = "chr1", start = seq_along(score), strand = "+", score = score), f); f
  }
  libs <- c(put(file.path(dir, "pshifted", "SRR1_pshifted.ofst"), c(1L, 2L)), put(file.path(dir, "pshifted", "SRR2_pshifted.ofst"), 4L))
  pool <- put(file.path(dir, "pshifted_merged", "RFP.ofst"), c(1L, 2L, 4L))
  csv <- file.path(dir, "study.csv"); writeLines("x", csv)
  t0 <- as.POSIXct("2026-01-01", tz = "UTC")
  Sys.setFileTime(libs, t0); Sys.setFileTime(csv, t0); Sys.setFileTime(pool, t0 + 60)
  list(libs = libs, pool = pool, csv = csv, t0 = t0)
}

test_that("a pool built after its libraries is fresh", {
  f <- pool_files(withr::local_tempdir())
  expect_equal(study_pool_check(f$pool, f$libs, f$csv)$status, "fresh")
  expect_equal(study_pool_check(f$pool, f$libs, f$csv, "always")$pool_sum, 7)
})

test_that("a re-shifted library makes the pool stale", {
  f <- pool_files(withr::local_tempdir())
  Sys.setFileTime(f$libs[2], f$t0 + 120)
  x <- study_pool_check(f$pool, f$libs, f$csv)
  expect_equal(x$status, "stale"); expect_match(x$reason, "1 library file\\(s\\) newer than the pool, e.g. SRR2")
})

test_that("a Run removed from the experiment makes the pool stale, a relabelled CSV does not", {
  f <- pool_files(withr::local_tempdir())
  Sys.setFileTime(f$csv, f$t0 + 120)
  expect_equal(study_pool_check(f$pool, f$libs, f$csv)$status, "fresh")
  x <- study_pool_check(f$pool, f$libs[1], f$csv)
  expect_equal(x$status, "stale"); expect_equal(c(x$pool_sum, x$library_sum), c(7, 3))
})

test_that("missing pool and missing library are reported", {
  f <- pool_files(withr::local_tempdir())
  unlink(f$libs[1]); expect_equal(study_pool_check(f$pool, f$libs, f$csv)$status, "error")
  unlink(f$pool); expect_equal(study_pool_check(f$pool, f$libs, f$csv)$reason, "pool missing")
})

test_that("study_pool_freshness reads the study experiment and both mapper branches", {
  root <- withr::local_tempdir(); study <- "PRJNA1-homo_sapiens"
  config <- collection_precheck_config("RFP", root)
  aligned <- file.path(config$config[["bam"]], study, "aligned"); exp_dir <- config$config[["exp"]]
  dir.create(exp_dir, recursive = TRUE)
  for (b in c(aligned, file.path(aligned, "unique_mappers"))) pool_files(b)
  row <- function(run) paste("RFP", "HEK293", 1, "WT", 1, file.path(aligned, paste0(run, ".bam")), run, sep = ",")
  csv <- file.path(exp_dir, paste0(study, ".csv"))
  write <- function(runs) writeLines(c(paste0('"name","', study, '","","","","",""'), '"gff","ref.db","","","organism","Homo sapiens",""',
    '"fasta","ref.fa","","","","",""', "libtype,stage,rep,condition,fraction,filepath,Run", vapply(runs, row, "")), csv)
  write(c("SRR1", "SRR2"))
  config$all_mappers <- config$split_unique_mappers <- TRUE
  x <- study_pool_freshness(study, config)
  expect_equal(x$mapper, c("all", "unique")); expect_equal(x$status, c("fresh", "fresh")); expect_equal(x$pool_sum, c(7, 7))
  write("SRR1")   # Run removed, pool not rebuilt
  expect_equal(study_pool_freshness(study, config)$status, c("stale", "stale"))
})
