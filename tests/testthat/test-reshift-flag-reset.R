test_that("a subset P-shift invalidates only rewritten runs and their study flags", {
  config <- fake_config(preset = "Ribo-seq", extra = list(
    all_mappers = TRUE, split_unique_mappers = FALSE,
    accepted_lengths_rpf = 28L, reuse_shifts_if_existing = FALSE
  ))
  stub <- fake_experiment_stub(run_ids = c("SRR001", "SRR002"))
  experiment <- name(stub)
  steps <- names(config$flag)
  fake_mark_all_done(config, setdiff(steps, "pshifted"), experiment)
  fake_mark_all_done(config, steps, "another-study")
  downstream <- c("valid_pshift", "merged_lib", "covrle", "bigwig", "pcounts")
  sample_steps <- c("covrle", "covrle_unique", "bigwig", "bigwig_unique")
  for (step in c("ofst", sample_steps)) {
    for (run in runIDs(stub)) set_sample_flag(config, step, experiment, run)
    set_sample_flag(config, step, "another-study", "SRR002")
  }
  product <- file.path(config$project, "SRR002.covRle")
  writeLines("old coverage", product)

  shifted <- character()
  testthat::local_mocked_bindings(
    pshift_sample_valid = function(df) runIDs(df) == "SRR001",
    pshift_recipe_valid = function(...) TRUE,
    ofst_filepath = function(df) file.path(config$project, paste0(runIDs(df), ".ofst")),
    pshifted_filepath = function(df) file.path(config$project, "pshifted", paste0(runIDs(df), ".ofst")),
    pshift_reusable_offsets = function(...) NULL,
    shiftFootprintsByExperimentSafe = function(df, ...) shifted <<- runIDs(df),
    pshift_record_applied_offsets = function(...) NULL,
    save_pshifted_length_distributions = function(...) NULL
  )

  pipeline_pshift(list(stub), config, BPPARAM = BiocParallel::SerialParam())

  expect_identical(shifted, "SRR002")
  expect_true(all(all_substeps_done(config, setdiff(steps, downstream), experiment)))
  expect_false(any(all_substeps_done(config, downstream, experiment)))
  expect_true(all(all_substeps_done(config, steps, "another-study")))
  for (step in sample_steps) {
    expect_identical(samples_done(config, step, experiment), "SRR001")
    expect_identical(samples_done(config, step, "another-study"), "SRR002")
  }
  expect_setequal(samples_done(config, "ofst", experiment), runIDs(stub))
  expect_identical(readLines(product), "old coverage")
})
