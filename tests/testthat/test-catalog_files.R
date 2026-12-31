test_that("the freeze tables replace the live ones only when asked, and never partly", {
  project <- file.path(withr::local_tempdir(), "NGS_pipeline"); dir <- withr::local_tempdir()
  config <- list(project = project)
  withr::local_envvar(MNGSP_CATALOG_DIR = "")
  expect_identical(massiveNGSpipe:::done_samples_metadata_path(config), file.path(project, "metadata_done_samples.csv"))
  withr::local_options(massiveNGSpipe.catalog_dir = dir)
  expect_error(massiveNGSpipe:::done_samples_metadata_path(config), "has no metadata_done_samples.csv")
  file.create(file.path(dir, c("metadata_done_samples.csv", "FINAL_LIST.csv")))
  expect_identical(massiveNGSpipe:::done_samples_metadata_path(config), file.path(dir, "metadata_done_samples.csv"))
  expect_identical(massiveNGSpipe:::collection_precheck_config("RFP", dirname(project))$complete_metadata, file.path(dir, "FINAL_LIST.csv"))
  expect_identical(massiveNGSpipe:::collection_precheck_config("RNA", dirname(project))$complete_metadata,
                   file.path(dirname(project), "NGS_pipeline_RNA", "FINAL_LIST.csv"))
})
