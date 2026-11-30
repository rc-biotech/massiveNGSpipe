test_that("paired FASTQ validation removes the bare file and logs its read count", {
  for (compress in c(FALSE, TRUE)) {
    for (compress_extra in c(FALSE, TRUE)) {
      # The extra file can be a leftover in the opposite compression format.
      d <- withr::local_tempdir()
      accession <- "SRR001"
      mates <- paste0(accession, c("_1.fastq", "_2.fastq"), if (compress) ".gz")
      extra <- paste0(accession, ".fastq", if (compress_extra) ".gz")
      read <- c("@r1", "ACGT", "+", "IIII")
      for (name in c(mates, extra)) {
        path <- file.path(d, name)
        con <- if (endsWith(name, ".gz")) gzfile(path, "wt") else file(path, "wt")
        writeLines(rep(read, if (name == extra) 3L else 1L), con)
        close(con)
      }
      writeLines(read, file.path(d, "SRR002.fastq"))
      expect_message(
        result <- cleanup_and_validate_fastq_download(accession, d, TRUE, compress),
        paste0("Removed extra FASTQ ", extra, " (3 reads)"),
        fixed = TRUE
      )
      expect_identical(result, mates)
      expect_setequal(list.files(d), c(mates, "SRR002.fastq"))
      expect_identical(
        cleanup_and_validate_fastq_download(accession, d, TRUE, compress), mates
      )
    }
  }
})

test_that("the bare FASTQ is kept for SINGLE and cannot substitute for a missing PAIRED mate", {
  d <- withr::local_tempdir()
  bare <- "SRR001.fastq"
  read <- c("@r1", "ACGT", "+", "IIII")
  writeLines(read, file.path(d, bare))
  expect_identical(cleanup_and_validate_fastq_download("SRR001", d, FALSE, FALSE), bare)
  expect_identical(readLines(file.path(d, bare)), read)

  writeLines(read, file.path(d, "SRR001_1.fastq"))
  expect_error(
    validate_fastq_download(c(bare, "SRR001_1.fastq"), "SRR001", TRUE, FALSE, d),
    "invalid filenames"
  )
})

test_that("SINGLE run re-extracted as two mates next to a stale bare read-1 file keeps the fresh read 1", {
  for (compress in c(FALSE, TRUE)) {
    d <- withr::local_tempdir()
    sfx <- paste0(".fastq", if (compress) ".gz")
    w <- function(name, seq) {
      path <- file.path(d, name)
      con <- if (compress) gzfile(path, "wt") else file(path, "wt")
      writeLines(c("@r", seq, "+", strrep("I", nchar(seq))), con); close(con)
    }
    w(paste0("SRR001", sfx), "AAAA")      # stale, from earlier attempt
    w(paste0("SRR001_1", sfx), "CCCC")    # fresh read 1
    w(paste0("SRR001_2", sfx), "GGGG")
    expect_message(
      res <- cleanup_and_validate_fastq_download("SRR001", d, FALSE, compress),
      "left by an earlier extraction"
    )
    expect_identical(res, paste0("SRR001", sfx))
    expect_identical(list.files(d), paste0("SRR001", sfx))
    con <- gzfile(file.path(d, res), "rt"); x <- readLines(con); close(con)
    expect_identical(x[2], "CCCC")
  }
})

test_that("a truncated leftover bare FASTQ next to both mates is still removed", {
  d <- withr::local_tempdir()
  rec <- c("@r1", "ACGT", "+", "IIII")
  writeLines(rec, file.path(d, "SRR001_1.fastq")); writeLines(rec, file.path(d, "SRR001_2.fastq"))
  writeLines(c(rec, "@r2", "AC"), file.path(d, "SRR001.fastq"))   # cut mid-record
  expect_message(res <- cleanup_and_validate_fastq_download("SRR001", d, TRUE, FALSE),
                 "truncated or unreadable", fixed = TRUE)
  expect_identical(res, c("SRR001_1.fastq", "SRR001_2.fastq"))
  expect_setequal(list.files(d), c("SRR001_1.fastq", "SRR001_2.fastq"))
})
