test_that("reshift_app_exp_names(study_subset) keeps only the requested studies", {
  seen <- NULL
  testthat::local_mocked_bindings(progress_report = function(pipelines, ...) {
    seen <<- names(pipelines); stop("stop after subsetting")
  })
  pl <- list(S1 = list(), S2 = list(), S3 = list())
  expect_error(reshift_app_exp_names(config = list(), pipelines = pl, study_subset = c("S3", "S1")), "stop after subsetting")
  expect_identical(seen, c("S3", "S1"))
  expect_error(reshift_app_exp_names(config = list(), pipelines = pl, study_subset = "S9"), "subset of the names")
})
