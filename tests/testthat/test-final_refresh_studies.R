# final_refresh_studies must never silently drop a study's FINAL rows (2026-12-16: an RNA refresh with the default
# Ribo-seq preset staged 0 rows and spliced them in, dropping 28 FINAL rows)
mk_final <- function(dir) {
  x <- data.table::data.table(Run = c("R1", "R2", "R3"), BioProject = c("P1", "P1", "P2"),
                              study_accession = c("P1", "P1", "P2"), LIBRARYTYPE = "RNA", CELL_LINE = c("", "", "x"))
  f <- file.path(dir, "FINAL_LIST.csv"); data.table::fwrite(x, f); f
}
fake_validate <- function(staged) function(s, config, accessions, only_curated, output_file, ...) {
  data.table::fwrite(staged, output_file); TRUE
}
run_refresh <- function(staged, ...) {
  d <- tempfile(); dir.create(d); f <- mk_final(d)
  cfg <- list(complete_metadata = f, google_url = "none", preset = "Ribo-seq")
  testthat::local_mocked_bindings(read_sheet_safe = function(...) data.table::data.table(),
                                  pipeline_validate_metadata = fake_validate(staged), .package = "massiveNGSpipe")
  res <- try(final_refresh_studies(cfg, "P1", backup_dir = file.path(d, "bk"), ...), silent = TRUE)
  list(res = res, after = data.table::fread(f, colClasses = "character"))
}

test_that("empty staging for a study with FINAL rows stops and leaves FINAL unchanged", {
  r <- run_refresh(data.table::data.table(Run = character(), BioProject = character()))
  expect_s3_class(r$res, "try-error")
  expect_match(as.character(r$res), "staged 0 rows.*preset 'Ribo-seq'")
  expect_equal(nrow(r$after), 3L)
  # an explicit expected_runs does not bypass it either
  r <- run_refresh(data.table::data.table(Run = character(), BioProject = character()), expected_runs = character())
  expect_s3_class(r$res, "try-error"); expect_equal(nrow(r$after), 3L)
})

test_that("removing runs needs expected_runs or allow_removal; label changes and additions pass", {
  st <- data.table::data.table(Run = "R1", BioProject = "P1", study_accession = "P1", LIBRARYTYPE = "RNA", CELL_LINE = "W303")
  r <- run_refresh(st)
  expect_s3_class(r$res, "try-error"); expect_match(as.character(r$res), "would remove 1 FINAL runs")
  expect_equal(nrow(r$after), 3L)
  r <- run_refresh(st, allow_removal = TRUE)
  expect_false(inherits(r$res, "try-error")); expect_equal(sort(r$after$Run), c("R1", "R3"))
  st2 <- data.table::data.table(Run = c("R1", "R2", "R4"), BioProject = "P1", study_accession = "P1",
                                LIBRARYTYPE = "RNA", CELL_LINE = "W303")
  r <- run_refresh(st2)
  expect_false(inherits(r$res, "try-error"))
  expect_equal(nrow(r$after), 4L)
  expect_equal(r$after[Run == "R3"]$CELL_LINE, "x")
  expect_true(all(r$after[BioProject == "P1"]$CELL_LINE == "W303"))
})
