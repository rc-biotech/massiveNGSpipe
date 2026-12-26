# Unit tests for R/download_sra.R -- the pure/tempdir()-friendly pieces
# only (existence/validity checks, filename reconciliation, size
# estimation). The real network/subprocess download chain
# (download_sra/download_raw_srr/download_sra_aws/ascp/ebi/sra_to_fastq)
# is out of scope: needs real network access or real sratoolkit/aws/ascp
# binaries, not a "quick unit test."

test_that("fastq_output_exists_and_valid: SINGLE layout, compressed", {
  d <- tempfile(); dir.create(d)
  expect_false(fastq_output_exists_and_valid("SRR001", d, FALSE, TRUE))
  writeLines("x", file.path(d, "SRR001.fastq.gz"))
  expect_true(fastq_output_exists_and_valid("SRR001", d, FALSE, TRUE))
})

test_that("fastq_output_exists_and_valid: PAIRED layout needs both files, non-empty", {
  d <- tempfile(); dir.create(d)
  writeLines("x", file.path(d, "SRR001_1.fastq.gz"))
  expect_false(fastq_output_exists_and_valid("SRR001", d, TRUE, TRUE)) # only _1 present
  writeLines("x", file.path(d, "SRR001_2.fastq.gz"))
  expect_true(fastq_output_exists_and_valid("SRR001", d, TRUE, TRUE))
})

test_that("fastq_output_exists_and_valid: a zero-byte file doesn't count as valid", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001.fastq.gz"))
  expect_identical(file.info(file.path(d, "SRR001.fastq.gz"))$size, 0)
  expect_false(fastq_output_exists_and_valid("SRR001", d, FALSE, TRUE))
})

test_that("fastq_output_exists_and_valid: compress=FALSE expects the uncompressed suffix", {
  d <- tempfile(); dir.create(d)
  writeLines("x", file.path(d, "SRR001.fastq"))
  expect_true(fastq_output_exists_and_valid("SRR001", d, FALSE, FALSE))
  expect_false(fastq_output_exists_and_valid("SRR001", d, FALSE, TRUE)) # wrong suffix
})

test_that("sra_or_direct_fastq_format defaults to TRUE (attempt fast path) when info is missing/ambiguous", {
  expect_true(sra_or_direct_fastq_format(NULL, "SRR001"))
  expect_true(sra_or_direct_fastq_format(data.table::data.table(Run = "SRR001"), "SRR001")) # no size_MB col
  dup <- data.table::data.table(Run = c("SRR001", "SRR001"), size_MB = c(50, 200))
  expect_true(sra_or_direct_fastq_format(dup, "SRR001")) # matches 2 rows, not exactly 1
})

test_that("sra_or_direct_fastq_format: uses the >100MB threshold (strict >) when info is unambiguous", {
  big <- data.table::data.table(Run = "SRR001", size_MB = 150)
  small <- data.table::data.table(Run = "SRR001", size_MB = 50)
  boundary <- data.table::data.table(Run = "SRR001", size_MB = 100)
  expect_true(sra_or_direct_fastq_format(big, "SRR001"))
  expect_false(sra_or_direct_fastq_format(small, "SRR001"))
  expect_false(sra_or_direct_fastq_format(boundary, "SRR001")) # strict >, not >=
})

test_that("sra_or_direct_fastq_format: NA size_MB falls back to TRUE", {
  na_size <- data.table::data.table(Run = "SRR001", size_MB = NA_real_)
  expect_true(sra_or_direct_fastq_format(na_size, "SRR001"))
})

test_that("delete_existing_preformat_files removes only the matching preformat files", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001"), file.path(d, "SRR002"), file.path(d, "SRR001.fastq.gz"))
  delete_existing_preformat_files(d, c("SRR001"))
  expect_false(file.exists(file.path(d, "SRR001")))
  expect_true(file.exists(file.path(d, "SRR002"))) # not in accessions, untouched
  expect_true(file.exists(file.path(d, "SRR001.fastq.gz"))) # different file, untouched
})

test_that("delete_existing_preformat_files: delete_srr_preformat=FALSE is a no-op", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001"))
  delete_existing_preformat_files(d, "SRR001", delete_srr_preformat = FALSE)
  expect_true(file.exists(file.path(d, "SRR001")))
})

test_that("delete_existing_preformat_files: none of the accessions present is a silent no-op", {
  d <- tempfile(); dir.create(d)
  expect_no_error(delete_existing_preformat_files(d, c("SRR999")))
})

test_that("validate_fastq_download: single fastq present, PAIRED_END=FALSE, matches expectation", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001.fastq"))
  result <- validate_fastq_download("SRR001.fastq", "SRR001", PAIRED_END = FALSE,
                                    is_compressed = FALSE, outdir = d)
  expect_identical(result, "SRR001.fastq")
})

test_that("validate_fastq_download: renames a lone <accession>_1.fastq to the plain name for SINGLE-end", {
  # Regression test: the old fastq-dump fallback (used when both the
  # AWS/SRA-toolkit path and the EBI fallback fail -- verified live for
  # SRR27790697, PRJNA1071171-homo_sapiens, in a network-restricted
  # environment) names its SINGLE-end output <accession>_1.fastq, not the
  # plain name every other path expects. Before this fix, a fully and
  # correctly downloaded file was deleted and the whole download treated
  # as failed purely over this naming difference.
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001_1.fastq"))
  result <- validate_fastq_download("SRR001_1.fastq", "SRR001", PAIRED_END = FALSE,
                                    is_compressed = FALSE, outdir = d)
  expect_identical(result, "SRR001.fastq")
  expect_true(file.exists(file.path(d, "SRR001.fastq")))
  expect_false(file.exists(file.path(d, "SRR001_1.fastq")))
})

test_that("validate_fastq_download: a lone <accession>_1.fastq still fails when PAIRED_END=TRUE (missing _2)", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001_1.fastq"))
  expect_error(
    validate_fastq_download("SRR001_1.fastq", "SRR001", PAIRED_END = TRUE,
                            is_compressed = FALSE, outdir = d),
    "invalid filenames"
  )
})

test_that("validate_fastq_download: single fastq present but PAIRED_END=TRUE fails", {
  d <- tempfile(); dir.create(d)
  expect_error(
    validate_fastq_download("SRR001.fastq", "SRR001", PAIRED_END = TRUE,
                            is_compressed = FALSE, outdir = d)
  )
})

test_that("validate_fastq_download: two fastqs present, PAIRED_END=TRUE, matches expectation", {
  d <- tempfile(); dir.create(d)
  files <- c("SRR001_1.fastq", "SRR001_2.fastq")
  result <- validate_fastq_download(files, "SRR001", PAIRED_END = TRUE,
                                    is_compressed = FALSE, outdir = d)
  expect_setequal(result, files)
})

test_that("validate_fastq_download: deletes a wrong-compression duplicate with a warning", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001.fastq"))
  expect_warning(
    result <- validate_fastq_download(c("SRR001.fastq.gz", "SRR001.fastq"), "SRR001",
                                      PAIRED_END = FALSE, is_compressed = TRUE, outdir = d),
    "Non compressed version"
  )
  expect_false(file.exists(file.path(d, "SRR001.fastq"))) # the uncompressed dup got deleted
  expect_identical(result, "SRR001.fastq.gz")
})

test_that("validate_fastq_download: deletes BOTH paired-end wrong-compression duplicates with a warning (not just the single-end bare name)", {
  # Confirmed live, PRJNA673613-drosophila_melanogaster/SRR12958771,
  # 2026-10-06: the duplicate-compression cleanup only ever checked the
  # bare accession name, never the paired-end _1/_2 suffixed names, so
  # a paired-end download left with stray duplicate compressed +
  # uncompressed copies of each read fell through to the final
  # "invalid filenames" branch and got deleted outright, discarding an
  # otherwise fully successful download.
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001_1.fastq"))
  file.create(file.path(d, "SRR001_2.fastq"))
  expect_warning(
    expect_warning(
      result <- validate_fastq_download(
        c("SRR001_1.fastq.gz", "SRR001_1.fastq", "SRR001_2.fastq.gz", "SRR001_2.fastq"),
        "SRR001", PAIRED_END = TRUE, is_compressed = TRUE, outdir = d),
      "Non compressed version"
    ),
    "Non compressed version"
  )
  expect_false(file.exists(file.path(d, "SRR001_1.fastq")))
  expect_false(file.exists(file.path(d, "SRR001_2.fastq")))
  expect_setequal(result, c("SRR001_1.fastq.gz", "SRR001_2.fastq.gz"))
})

test_that("validate_fastq_download: totally unrecognized filenames get deleted and it stops", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001_weird_name.fastq"))
  expect_error(
    validate_fastq_download("SRR001_weird_name.fastq", "SRR001", PAIRED_END = FALSE,
                            is_compressed = FALSE, outdir = d),
    "invalid filenames"
  )
  expect_false(file.exists(file.path(d, "SRR001_weird_name.fastq")))
})

test_that("cleanup_and_validate_fastq_download errors when nothing matches the accession", {
  d <- tempfile(); dir.create(d)
  expect_error(
    cleanup_and_validate_fastq_download("SRR001", d, PAIRED_END = FALSE, compress = FALSE),
    "no files with pattern"
  )
})

test_that("cleanup_and_validate_fastq_download errors when files match accession but not the suffix", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001.json"))
  expect_error(
    cleanup_and_validate_fastq_download("SRR001", d, PAIRED_END = FALSE, compress = FALSE),
    "no file with valid suffix"
  )
})

test_that("cleanup_and_validate_fastq_download: happy path for a single-end run", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, "SRR001.fastq"))
  result <- cleanup_and_validate_fastq_download("SRR001", d, PAIRED_END = FALSE, compress = FALSE)
  expect_identical(result, "SRR001.fastq")
})

test_that("estimate_fastq_tmp_gb: falls back to bases/spots when avgLength is NA", {
  row <- data.table::data.table(Run = "SRR001", LibraryLayout = "SINGLE",
                                spots = 1000, bases = 100000, avgLength = NA_real_)
  est <- estimate_fastq_tmp_gb(row)
  expect_identical(est$read_length, 100L) # 100000/1000
  expect_true(est$total_bytes > 0)
})

test_that("estimate_fastq_tmp_gb: PAIRED doubles the read count relative to spots", {
  se <- data.table::data.table(Run = "SRR001", LibraryLayout = "SINGLE",
                               spots = 1000, bases = 100000, avgLength = 100)
  pe <- data.table::data.table(Run = "SRR001", LibraryLayout = "PAIRED",
                               spots = 1000, bases = 100000, avgLength = 100)
  expect_identical(estimate_fastq_tmp_gb(pe)$reads, 2 * estimate_fastq_tmp_gb(se)$reads)
})

test_that("estimate_fastq_tmp_gb: read_len override takes precedence over avgLength", {
  row <- data.table::data.table(Run = "SRR001", LibraryLayout = "SINGLE",
                                spots = 100, bases = 10000, avgLength = 100)
  est <- estimate_fastq_tmp_gb(row, read_len = 50)
  expect_identical(est$read_length, 50L)
})

test_that("SINGLE-labelled run extracted as two reads per spot keeps read 1 (PRJNA1029246, 2026-10-29)", {
  dir <- file.path(tempdir(), "two_reads_single"); unlink(dir, recursive = TRUE); dir.create(dir)
  writeLines(c("@r1", "ACGT", "+", "IIII"), file.path(dir, "SRRX_1.fastq"))
  writeLines(c("@r1", "TTTT", "+", "IIII"), file.path(dir, "SRRX_2.fastq"))
  res <- massiveNGSpipe:::validate_fastq_download(c("SRRX_1.fastq", "SRRX_2.fastq"), "SRRX", PAIRED_END = FALSE, outdir = dir)
  expect_equal(res, "SRRX.fastq")
  expect_true(file.exists(file.path(dir, "SRRX.fastq")))
  expect_false(file.exists(file.path(dir, "SRRX_2.fastq")))
  expect_equal(readLines(file.path(dir, "SRRX.fastq"))[2], "ACGT")
})

test_that("find_ascp_srr_url: a failing ENA API gives no url instead of an error", {
  local_mocked_bindings(find_url_ebi = function(...) stop("cannot open URL 'https://www.ebi.ac.uk/ena/portal/api/filereport'"),
                        .package = "ORFik")
  expect_identical(suppressMessages(find_ascp_srr_url("SRR31521213")), character())
})

test_that("download_raw_srr: ENA lookup failure or empty sra_ftp falls back to the EBI/NCBI fastq route", {
  for (lookup in list(function(...) stop("cannot open URL"), function(...) character())) {
    local_mocked_bindings(find_url_ebi = lookup, .package = "ORFik")
    fallback <- NULL
    local_mocked_bindings(
      download_sra_aws = function(run_accession, outdir, ...) FALSE,
      install_ascp = function(...) "ascp-not-called",
      download_sra_ebi = function(accession, outdir, compress) fallback <<- accession,
      cleanup_and_validate_fastq_download = function(accession, ...) paste0(accession, ".fastq.gz"))
    res <- suppressMessages(download_raw_srr("SRR31521213", tempdir(), PAIRED_END = FALSE,
                                             sratoolkit_path = tempdir(), attempt_fast_sra_format = TRUE))
    expect_identical(fallback, "SRR31521213")
    expect_identical(res, "SRR31521213.fastq.gz")
  }
})

test_that("download_sra_prefetch: writes <outdir>/<run> via prefetch, FALSE and no leftovers on failure", {
  bin <- tempfile(); dir.create(bin); out <- tempfile(); dir.create(out)
  writeLines(c("#!/bin/sh", "# args: --max-size N --output-file PATH RUN",
               "if [ \"$5\" = SRRBAD ]; then touch \"$4.tmp\"; exit 3; fi", "echo sra > \"$4\""),
             file.path(bin, "prefetch"))
  Sys.chmod(file.path(bin, "prefetch"), "755")
  expect_true(suppressMessages(download_sra_prefetch("SRR31521213", out, bin)))
  expect_true(file.exists(file.path(out, "SRR31521213")))
  expect_false(suppressMessages(download_sra_prefetch("SRRBAD", out, bin)))
  expect_false(any(startsWith(list.files(out), "SRRBAD")))
  expect_false(download_sra_prefetch("SRR1", out, tempfile())) # no prefetch binary
})

test_that("download_raw_srr: not on AWS, ENA lookup fails -> NCBI prefetch + sra_to_fastq, no EBI route", {
  local_mocked_bindings(find_url_ebi = function(...) stop("cannot open URL"), .package = "ORFik")
  route <- character()
  local_mocked_bindings(
    download_sra_aws = function(run_accession, outdir, ...) FALSE,
    install_ascp = function(...) "ascp-not-called",
    download_sra_prefetch = function(run_accession, outdir, sratoolkit_path) { route <<- c(route, "prefetch"); TRUE },
    sra_to_fastq = function(accession, ...) { route <<- c(route, "sra_to_fastq"); TRUE },
    download_sra_ebi = function(accession, outdir, compress) route <<- c(route, "ebi"),
    cleanup_and_validate_fastq_download = function(accession, ...) paste0(accession, ".fastq.gz"))
  suppressMessages(download_raw_srr("SRR31521213", tempdir(), PAIRED_END = FALSE,
                                    sratoolkit_path = tempdir(), attempt_fast_sra_format = TRUE))
  expect_identical(route, c("prefetch", "sra_to_fastq"))
})

# ---- route robustness (Valen batch 8, 2026-12-16): small runs get the .sra route before fastq-dump, and a failing
# aws / ascp returns FALSE (next route) instead of stopping the study fetch ----

newdir <- function() { d <- tempfile(); dir.create(d); d }

fake_bin <- function(name, script) {
  bin <- tempfile(); dir.create(bin)
  writeLines(c("#!/bin/sh", script), file.path(bin, name)); Sys.chmod(file.path(bin, name), "755")
  file.path(bin, name)
}

small_run_mocks <- function(env, ebi = function(...) stop("simulated EBI failure"), urls = "ftp.sra.ebi.ac.uk/x.fastq.gz",
                            aws = FALSE, prefetch = FALSE, sra_ok = TRUE) {
  route <- character()
  testthat::local_mocked_bindings(
    find_url_ebi = function(...) urls,
    download.SRA = function(info, outdir, ..., use.ebi.ftp = TRUE) {
      if (isFALSE(use.ebi.ftp)) { route <<- c(route, "fastq-dump"); return(character()) }
      route <<- c(route, "ebi"); ebi(info, outdir)
    }, .package = "ORFik", .env = env)
  testthat::local_mocked_bindings(
    download_sra_aws = function(run_accession, outdir, ...) { route <<- c(route, "aws"); aws },
    download_sra_ascp = function(run_accession, outdir, ...) { route <<- c(route, "ascp"); FALSE },
    download_sra_prefetch = function(run_accession, outdir, sratoolkit_path) { route <<- c(route, "prefetch"); prefetch },
    sra_to_fastq = function(accession, ...) { route <<- c(route, "sra_to_fastq"); if (!sra_ok) stop("fasterq-dump failed"); TRUE },
    cleanup_and_validate_fastq_download = function(accession, ...) paste0(accession, ".fastq.gz"),
    .env = env)
  function() route
}

test_that("download_raw_srr small run: EBI fails -> AWS .sra route, no ascp, no fastq-dump", {
  route <- small_run_mocks(environment(), aws = TRUE)
  suppressMessages(download_raw_srr("SRR1", newdir(), PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = FALSE))
  expect_identical(route(), c("ebi", "aws", "sra_to_fastq"))
})

test_that("download_raw_srr small run: no ENA urls -> EBI skipped, not on AWS -> NCBI prefetch", {
  route <- small_run_mocks(environment(), urls = character(), prefetch = TRUE)
  suppressMessages(download_raw_srr("SRR1", newdir(), PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = FALSE))
  expect_identical(route(), c("aws", "prefetch", "sra_to_fastq"))
})

test_that("download_raw_srr small run: EBI, AWS and prefetch all fail -> fastq-dump last; partial files removed", {
  d <- tempfile(); dir.create(d)
  route <- small_run_mocks(environment(), ebi = function(info, outdir) {
    writeLines("x", file.path(outdir, "SRR1.fastq.gz")); stop("550 file unavailable") })
  suppressMessages(download_raw_srr("SRR1", d, PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = FALSE))
  expect_identical(route(), c("ebi", "aws", "prefetch", "fastq-dump"))
  expect_false(file.exists(file.path(d, "SRR1.fastq.gz")))
})

test_that("download_raw_srr small run: .sra downloaded but extraction fails -> partial fastq removed, fastq-dump", {
  d <- tempfile(); dir.create(d)
  route <- small_run_mocks(environment(), aws = TRUE, sra_ok = FALSE)
  testthat::local_mocked_bindings(sra_to_fastq = function(accession, outdir, ...) {
    writeLines("x", file.path(outdir, "SRR1.fastq")); stop("fasterq-dump failed") })
  suppressMessages(download_raw_srr("SRR1", d, PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = FALSE))
  expect_identical(route(), c("ebi", "aws", "fastq-dump"))
  expect_false(file.exists(file.path(d, "SRR1.fastq")))
})

test_that("download_raw_srr small run: EBI succeeds -> no other route", {
  route <- small_run_mocks(environment(), ebi = function(info, outdir) {
    f <- file.path(outdir, paste0(info, ".fastq.gz")); writeLines("x", f); f })
  suppressMessages(download_raw_srr("SRR1", newdir(), PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = FALSE))
  expect_identical(route(), "ebi")
})

test_that("download_raw_srr large run: route order unchanged (AWS, ascp, prefetch, then EBI)", {
  route <- small_run_mocks(environment(), ebi = function(info, outdir) {
    f <- file.path(outdir, paste0(info, ".fastq.gz")); writeLines("x", f); f })
  suppressMessages(download_raw_srr("SRR1", newdir(), PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                    attempt_fast_sra_format = TRUE))
  expect_identical(route(), c("aws", "ascp", "prefetch", "ebi"))
})

test_that("download_sra_aws: sync failure or missing binary returns FALSE, no leftover .sra", {
  out <- tempfile(); dir.create(out)
  aws <- fake_bin("aws", c('if [ "$3" = ls ]; then exit 0; fi', 'echo partial > "$6/SRR1"', "exit 2"))
  expect_false(suppressMessages(download_sra_aws("SRR1", out, aws_bin = aws)))
  expect_false(file.exists(file.path(out, "SRR1")))
  expect_false(suppressWarnings(suppressMessages(download_sra_aws("SRR1", out, aws_bin = file.path(tempfile(), "aws")))))
  ok <- fake_bin("aws", c('if [ "$3" = ls ]; then exit 0; fi', 'echo sra > "$6/SRR1"'))
  expect_true(download_sra_aws("SRR1", out, aws_bin = ok))
})

test_that("download_sra_ascp: non-zero exit returns FALSE and removes the partial file", {
  out <- tempfile(); dir.create(out)
  ascp <- fake_bin("ascp", c('for a; do last="$a"; done', 'echo partial > "$last"', "exit 1"))
  expect_false(suppressMessages(download_sra_ascp("SRR1", out, ascp_bin = ascp,
                                                  ebi_server_run_path = "era-fasp@fasp.sra.ebi.ac.uk:/x/SRR1")))
  expect_false(file.exists(file.path(out, "SRR1")))
  expect_false(suppressWarnings(suppressMessages(download_sra_ascp("SRR1", out, ascp_bin = file.path(tempfile(), "ascp"),
                                                  ebi_server_run_path = "era-fasp@fasp.sra.ebi.ac.uk:/x/SRR1"))))
})

test_that("download_raw_srr: aws sync failure no longer stops the fetch (next route runs)", {
  aws <- fake_bin("aws", c('if [ "$3" = ls ]; then exit 0; fi', "exit 2"))
  route <- character()
  local_mocked_bindings(
    install_aws = function(...) aws,
    download_sra_ascp = function(run_accession, outdir, ...) { route <<- c(route, "ascp"); FALSE },
    download_sra_prefetch = function(run_accession, outdir, sratoolkit_path) { route <<- c(route, "prefetch"); TRUE },
    sra_to_fastq = function(accession, ...) { route <<- c(route, "sra_to_fastq"); TRUE },
    cleanup_and_validate_fastq_download = function(accession, ...) paste0(accession, ".fastq.gz"))
  res <- suppressMessages(download_raw_srr("SRR1", newdir(), PAIRED_END = FALSE, sratoolkit_path = tempdir(),
                                           attempt_fast_sra_format = TRUE))
  expect_identical(route, c("ascp", "prefetch", "sra_to_fastq"))
  expect_identical(res, "SRR1.fastq.gz")
})

test_that("sra_to_fastq compresses the extracted fastq at its real path (no doubled outdir)", {
  # Bug: the pigz call joined outdir with an already absolute path (fs::path_join(c(outdir, "/outdir/SRR001.fastq"))
  # gives "/outdir/outdir/SRR001.fastq"), so pigz failed and every compressed .sra extraction was discarded.
  for (paired in c(FALSE, TRUE)) {
    env <- new.env(parent = globalenv()); sys.source(testthat::test_path("../../R/download_sra.R"), env)
    d <- normalizePath(withr::local_tempdir()); writeLines("source", file.path(d, "SRR001"))
    bin <- withr::local_tempdir(); file.create(file.path(bin, "fasterq-dump"))
    env$tmp_claim_root <- function() tempdir(); env$fasterq_tmp_need_gb <- function(...) 1
    env$tmp_space_claim <- function(...) NULL; env$resource_threads <- function(...) 1L
    env$count_unpaired_fastq_reads <- function(...) 0
    pigz_args <- character()
    env$system2 <- function(command, args, ...) {
      if (command == "pigz") {
        f <- args[length(args)]; pigz_args <<- c(pigz_args, f)
        if (!file.exists(f)) return(1L)
        file.rename(f, paste0(f, ".gz")); return(0L)
      }
      out <- if (paired) paste0(args[1], c("_1", "_2"), ".fastq") else paste0(args[1], ".fastq")
      for (p in out) writeLines(c("@r", "AC", "+", "II"), p)
      0L
    }
    expect_true(suppressMessages(env$sra_to_fastq("SRR001", d, TRUE, bin, paired)))
    expected <- file.path(d, paste0("SRR001", if (paired) c("_1", "_2"), ".fastq"))
    expect_identical(pigz_args, expected)
    expect_true(all(file.exists(paste0(expected, ".gz"))))
  }
})

test_that("cleanup_and_validate_fastq_download removes uncompressed copies next to the compressed download", {
  # Bug: with compress = TRUE only *.fastq.gz reached validate_fastq_download(), so a stray uncompressed copy was left
  # and run_files_organizer() then failed at trim ("File format could not be detected").
  for (paired in c(FALSE, TRUE)) {
    d <- withr::local_tempdir()
    bases <- if (paired) c("SRR001_1", "SRR001_2") else "SRR001"
    file.create(file.path(d, c(paste0(bases, ".fastq.gz"), paste0(bases, ".fastq"), "SRR0011.fastq")))
    res <- suppressWarnings(cleanup_and_validate_fastq_download("SRR001", d, paired, compress = TRUE))
    expect_setequal(res, paste0(bases, ".fastq.gz"))
    expect_setequal(list.files(d), c(paste0(bases, ".fastq.gz"), "SRR0011.fastq"))
    runs <- data.table::data.table(Run = "SRR001", LibraryLayout = if (paired) "PAIRED" else "SINGLE")
    expect_length(unlist(suppressWarnings(run_files_organizer(runs, d))), length(bases))
  }
  # 'lite file' detection still sees only the compressed files
  d <- withr::local_tempdir(); file.create(file.path(d, c("SRR001.fastq.gz", "SRR001_1.fastq.gz", "SRR001.fastq")))
  expect_identical(suppressWarnings(suppressMessages(cleanup_and_validate_fastq_download("SRR001", d, FALSE, TRUE))), "SRR001.fastq.gz")
  expect_identical(list.files(d), "SRR001.fastq.gz")
  # a lone uncompressed file (no compressed counterpart) is not deleted
  d <- withr::local_tempdir(); file.create(file.path(d, "SRR001.fastq"))
  expect_error(cleanup_and_validate_fastq_download("SRR001", d, FALSE, compress = TRUE), "no file with valid suffix")
  expect_true(file.exists(file.path(d, "SRR001.fastq")))
})
