# curate_metadata() return value (R/pipeline_metadata.R); mngsp curate prints the FINAL summary only when it is TRUE

test_that("curate_metadata returns the validation result, also with fix_loop = FALSE", {
  d <- tempfile("c"); dir.create(d)
  tmp <- file.path(d, "next.csv"); data.table::fwrite(data.table::data.table(Run = "R1"), tmp)
  cfg <- list(temp_metadata = tmp, google_url = NULL, preset = "Ribo-seq", mode = "online")
  run <- function(valid, ...) {
    testthat::local_mocked_bindings(pipeline_validate_metadata = function(...) valid, .package = "massiveNGSpipe")
    suppressMessages(curate_metadata(NULL, cfg, google_url = NULL, libtypes = "RFP", open_editor = FALSE,
                                     update_google_sheet = FALSE, BPPARAM = BiocParallel::SerialParam(), ...))
  }
  expect_true(run(TRUE, fix_loop = FALSE))           # was FALSE (fix_loop) even when valid
  expect_false(run(FALSE, fix_loop = FALSE))
  # no validation: unchanged, the value of fix_loop
  expect_true(run(FALSE, fix_loop = TRUE, validate_correctness = FALSE))
})
