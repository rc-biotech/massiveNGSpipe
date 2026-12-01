# guarded_child_call(): optional plots/reports run in a child with a time and memory limit, so a spinning plot cannot
# block a pipeline stage (Valen 2026-12-01: in-process failed-shift QCreport held the P-shift stage > 2.5 h).

test_that("guarded_child_call() stops a child that exceeds the time limit and returns quickly", {
  skip_on_cran()
  t0 <- Sys.time()
  res <- guarded_child_call("Sys.sleep", list(time = 600), timeout_min = 0.05, poll = 0.5)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  expect_false(res$ok)
  expect_match(res$why, "time limit")
  expect_lt(elapsed, 60)
})

test_that("guarded_child_call() returns the value of a child that finishes in time", {
  skip_on_cran()
  res <- guarded_child_call("sum", list(1, 2, 3), timeout_min = 10, poll = 0.5)
  expect_true(res$ok)
  expect_identical(res$value, 6)
})

test_that("guarded_child_call() reports an error raised in the child", {
  skip_on_cran()
  res <- guarded_child_call("stop", list("boom in child"), timeout_min = 10, poll = 0.5)
  expect_false(res$ok)
  expect_match(res$why, "boom in child")
})

test_that("shift_qc_plot_guarded() skips the plot with a warning and removes a stale picture when the child is cut off", {
  dir <- tempfile("guarded"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  out <- file.path(dir, "pshifts_barplots.png")
  writeLines("stale", out); writeLines("stale", paste0(out, ".fst"))
  testthat::local_mocked_bindings(
    shift_qc_output_dir = function(df) dir,
    name = function(x) "fake_study",
    guarded_child_call = function(fn_name, args, max_gb, timeout_min, poll) {
      expect_identical(fn_name, "shift_qc_build_combined_plot")
      expect_equal(timeout_min, 30)
      list(ok = FALSE, why = "child process exceeded the time limit of 30 min", value = NULL)
    })
  expect_warning(ok <- shift_qc_plot_guarded(list(), 1:2), "skipped: .*time limit")
  expect_false(ok)
  expect_false(file.exists(out)); expect_false(file.exists(paste0(out, ".fst")))
})

test_that("bad_pshifting_report() continues and marks the report done when its plots are cut off", {
  dir <- tempfile("guarded"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    bam_dir_from_df = function(df) dir,
    check_adapter_barcode_quality = function(...) invisible(NULL),
    classify_bad_shift_cause = function(...) "unknown",
    QCfolder = function(df) dir,
    `envExp<-` = function(x, value) x,
    name = function(x) "fake_study",
    guarded_child_call = function(fn_name, args, max_gb, timeout_min, poll) {
      expect_identical(fn_name, "bad_pshifting_report_plots")
      expect_equal(timeout_min, 60)
      list(ok = FALSE, why = "child process exceeded the time limit of 60 min", value = NULL)
    })
  expect_warning(bad_pshifting_report(list()), "skipped: .*time limit")
  flag <- file.path(dir, "bad_shift_report_done.rds")
  expect_true(file.exists(flag))
  expect_match(readRDS(flag), "^skipped: ")
  # a rerun does not start the report again
  testthat::local_mocked_bindings(guarded_child_call = function(...) stop("must not run again"))
  expect_silent(suppressMessages(bad_pshifting_report(list())))
})
