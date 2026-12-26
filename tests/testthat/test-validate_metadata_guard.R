test_that("export_sucessful_metadata refuses to shrink FINAL drastically; libtypes default follows preset", {
  d <- tempfile("v"); dir.create(d)
  out <- file.path(d, "FINAL_LIST.csv"); nxt <- file.path(d, "next.csv")
  fwrite(data.table(Run = paste0("R", 1:10), LIBRARYTYPE = "RNA", KEEP = TRUE), out)
  files <- data.table(Run = paste0("R", 1:10), LIBRARYTYPE = "RNA", KEEP = TRUE)
  expect_error(suppressMessages(export_sucessful_metadata(files, "RFP", out, nxt)), "Refusing")
  expect_identical(nrow(fread(out)), 10L)                       # untouched
  expect_false(file.exists(nxt))
  suppressMessages(export_sucessful_metadata(files, "RNA", out, nxt))
  expect_identical(nrow(fread(out)), 10L)
  expect_identical(formals(pipeline_validate_metadata)$libtypes, quote(libtype_long_to_short(config$preset)))
  expect_identical(libtype_long_to_short(c("Ribo-seq", "RNA-seq", "disome")), c("RFP", "RNA", "disome"))
})

test_that("only_curated validation checks studies given by BioProject when study_accession is a GEO series", {
  d <- tempfile("v"); dir.create(d)
  cfg <- list(mode = "online", project = NULL, complete_metadata = file.path(d, "FINAL_LIST.csv"),
              backup_metadata = file.path(d, "backup.csv"), temp_metadata = file.path(d, "next.csv"), preset = "Ribo-seq")
  s <- data.table::data.table(Run = c("R1", "R2"), study_accession = "GSE1", BioProject = "PRJNA1",
                              ScientificName = "Homo sapiens", LIBRARYTYPE = "RFP", KEEP = TRUE, BATCH = "", REPLICATE = "",
                              TIMEPOINT = "", TISSUE = "", CELL_LINE = "", CONDITION = "", GENE = "", FRACTION = "",
                              INHIBITOR = "", AUTHOR = "a")
  v <- function(x, acc) suppressMessages(pipeline_validate_metadata(data.table::copy(x), cfg, accessions = acc, only_curated = TRUE))
  # two identical samples: invalid whichever accession names the study (BioProject used to pass with nothing checked)
  expect_false(v(s, "PRJNA1"))
  expect_false(v(s, "GSE1"))
  expect_false(file.exists(cfg$complete_metadata))
  expect_true(v(data.table::copy(s)[, REPLICATE := c("1", "2")], "PRJNA1"))
  expect_identical(nrow(data.table::fread(cfg$complete_metadata)), 2L)
})
