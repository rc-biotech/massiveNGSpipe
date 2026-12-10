sj_lines <- function(rows) paste(apply(rows, 1, paste, collapse = "\t"), collapse = "\n")

test_that("SJ.out.tab is read, typed and merged; region lookup uses the index", {
  d <- withr::local_tempdir()
  study <- file.path(d, "S1-homo_sapiens"); logs <- file.path(study, "aligned", "LOGS"); dir.create(logs, recursive = TRUE)
  # chr start end strand motif annotated unique multi overhang
  writeLines(sj_lines(rbind(c(1, 100, 200, 1, 1, 1, 5, 1, 20),   # annotated +
                             c(1, 100, 300, 1, 1, 0, 2, 0, 10),   # novel canonical, donor annotated
                             c(1, 5000, 9000, 2, 2, 0, 1, 0, 5),  # novel canonical -
                             c(2, 50, 80, 0, 0, 0, 1, 0, 3))),    # non-canonical, undefined strand
             file.path(logs, "collapsed_trimmed_R1_SJ.out.tab"))
  writeLines(sj_lines(rbind(c(1, 100, 200, 1, 1, 1, 3, 0, 25))), file.path(logs, "collapsed_trimmed_R2_SJ.out.tab"))
  sjdb <- data.table::data.table(seqnames = "1", start = c(100L, 250L), end = c(200L, 300L), strand = "+")
  x <- junction_add_type(junction_read_sj(file.path(logs, "collapsed_trimmed_R1_SJ.out.tab")), junction_annotated_sites(sjdb))
  expect_equal(as.character(x$type), c("annotated", "novel_canonical", "novel_canonical", "novel_noncanonical"))
  expect_equal(x$strand, c("+", "+", "-", "*"))
  expect_equal(x$donor_annotated, c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(x$acceptor_annotated, c(TRUE, TRUE, FALSE, FALSE))

  st <- junction_library_tables(study, c("R1", "R2", "R3"), sjdb = sjdb)
  expect_equal(st$status, c("written", "written", "no_sj"))
  expect_equal(junction_library_tables(study, "R1", sjdb = sjdb)$status, "up_to_date")
  out <- junction_study_merge(study, c("R1", "R2"))
  m <- fst::read_fst(file.path(out, "junctions.fst"), as.data.table = TRUE)
  j <- m[start == 100 & end == 200]
  expect_equal(c(j$unique_reads, j$multi_reads, j$max_overhang, j$n_libraries, j$n_libraries_unique), c(8, 1, 25, 2, 2))
  expect_equal(nrow(m), 4L)

  r <- junction_region(out, "1", 250, 260)                      # inside the intron of two junctions
  expect_equal(r$end, c(300L))
  expect_equal(nrow(junction_region(out, "1", 150, 160)), 2L)
  expect_equal(nrow(junction_region(out, "1", 150, 160, strand = "-")), 0L)
  expect_equal(nrow(junction_region(out, "1", 8000, 1e6)), 1L)
  expect_equal(nrow(junction_region(out, "3", 1, 10)), 0L)
  expect_equal(nrow(junction_region(out, "2", 81, 100)), 0L)
  expect_equal(nrow(junction_region(out, "2", 80, 100)), 1L)
})

test_that("junction index finds long introns that start in earlier bins", {
  d <- withr::local_tempdir()
  x <- data.table::data.table(seqnames = "1", start = c(10L, 150000L, 450000L), end = c(900000L, 150100L, 450100L),
    strand = "+", motif = 1L, annotated = TRUE, donor_annotated = TRUE, acceptor_annotated = TRUE,
    unique_reads = 1L, multi_reads = 0L, max_overhang = 10L)
  m <- junction_merge(list(x))
  junction_write_indexed(m, d)
  expect_equal(junction_region(d, "1", 600000, 600001)$start, 10L)
  expect_equal(junction_region(d, "1", 450050, 450060)$start, c(10L, 450000L))
})

test_that("SJ file choice follows the BAM when LOGS and LOGS_SINGLE both exist", {
  d <- withr::local_tempdir()
  for (l in c("LOGS", "LOGS_SINGLE")) dir.create(file.path(d, "aligned", l), recursive = TRUE)
  old <- file.path(d, "aligned", "LOGS_SINGLE", "collapsed_trimmed_R1_SJ.out.tab")
  new <- file.path(d, "aligned", "LOGS", "collapsed_trimmed_R1_SJ.out.tab")
  bam <- file.path(d, "aligned", "R1.bam")
  file.create(c(old, new, bam))
  Sys.setFileTime(old, Sys.time() - 3600 * 24 * 300); Sys.setFileTime(new, Sys.time() - 5); Sys.setFileTime(bam, Sys.time())
  expect_equal(junction_find_sj(d, "R1"), new)
  expect_true(is.na(junction_find_sj(d, "R9")))
})

test_that("n_studies is 1 within a study and summed across studies", {
  x <- data.table::data.table(seqnames = "1", start = 10L, end = 90L, strand = "+", motif = 1L, annotated = TRUE,
    donor_annotated = TRUE, acceptor_annotated = TRUE, unique_reads = 2L, multi_reads = 0L, max_overhang = 10L)
  s1 <- junction_merge(list(x, x)); expect_equal(c(s1$n_studies, s1$n_libraries), c(1L, 2L))
  s2 <- junction_merge(list(x))
  co <- junction_merge(list(s1, s2), sum_studies = TRUE)
  expect_equal(c(co$n_studies, co$n_libraries, co$unique_reads), c(2L, 3L, 6L))
})

test_that("paired-end SJ files (<Run>_1_SJ.out.tab) are found", {
  d <- withr::local_tempdir()
  dir.create(file.path(d, "aligned", "LOGS"), recursive = TRUE)
  f <- file.path(d, "aligned", "LOGS", "collapsed_trimmed_ERR6391420_1_SJ.out.tab")
  file.create(c(f, file.path(d, "aligned", "ERR6391420.bam")))
  expect_equal(junction_find_sj(d, "ERR6391420"), f)
  expect_true(is.na(junction_find_sj(d, "ERR639142")))
})
