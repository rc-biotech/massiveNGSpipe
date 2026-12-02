# pipeline_config(wait_for_upstream_stages, skip_failed_organisms) and the save_report() sample guard (2026-12-02).
# Both options default to FALSE (previous behaviour); each is tested on and off.

test_that("pipeline_config exposes both options, default FALSE, taken from options()", {
  f <- formals(pipeline_config)
  withr::local_options(massiveNGSpipe.wait_for_upstream_stages = NULL, massiveNGSpipe.skip_failed_organisms = NULL)
  expect_false(eval(f$wait_for_upstream_stages))
  expect_false(eval(f$skip_failed_organisms))
  withr::local_options(massiveNGSpipe.wait_for_upstream_stages = TRUE, massiveNGSpipe.skip_failed_organisms = TRUE)
  expect_true(eval(f$wait_for_upstream_stages))
  expect_true(eval(f$skip_failed_organisms))
})

test_that("upstream_stages_running lists earlier stages without an exit marker", {
  config <- fake_config(session_dir = tempfile("session_"))
  st <- names(config$flag_steps)
  expect_identical(upstream_stages_running(config, st[1]), character())
  expect_identical(upstream_stages_running(config, NULL), character())
  expect_identical(upstream_stages_running(config, st[3]), st[1:2])
  mark_stage_exited(config, st[1], stopped = FALSE)
  expect_identical(upstream_stages_running(config, st[3]), st[2])
})

# Stage "pipe_cigar_collapse" is done at start while the upstream stages are still running. The first time the
# downstream loop asks which upstream stages are running, the upstream "pipe_exp_ofst" resets the cigar_collapse flag
# (as rna_strand_invalidate() does); the second time, every upstream stage has exited.
run_downstream_with_reset <- function(wait_option) {
  config <- fake_config(session_dir = tempfile("session_"))
  config$wait_for_upstream_stages <- wait_option
  pipelines <- fake_pipelines()
  exp <- pipelines_names(pipelines)
  steps <- config$flag_steps$pipe_cigar_collapse
  for (s in steps) set_flag(config, s, exp)
  st <- names(config$flag_steps); up <- st[seq_len(match("pipe_cigar_collapse", st) - 1)]
  calls <- 0; asked <- 0
  stub <- function(pipelines, config) { calls <<- calls + 1; for (s in steps) set_flag(config, s, exp) }
  testthat::local_mocked_bindings(upstream_stages_running = function(config, stage_name) {
    asked <<- asked + 1
    if (asked == 1) { for (s in steps) remove_flag(config, s, exp); return(up) }
    character()
  })
  suppressMessages(parallel_wrap(stub, pipelines, config, steps, wait = 0, stage_name = "pipe_cigar_collapse"))
  list(calls = calls, done = all(all_substeps_done_all(config, steps, exp)), asked = asked)
}

test_that("wait_for_upstream_stages = FALSE: a done stage exits at once and misses a later upstream reset", {
  r <- run_downstream_with_reset(FALSE)
  expect_equal(r$asked, 0)
  expect_equal(r$calls, 0)
  expect_true(r$done)  # exited before the reset happened (the reset would then stay unbuilt)
})

test_that("wait_for_upstream_stages = TRUE: a done stage waits for upstream stages and reruns after a reset", {
  r <- run_downstream_with_reset(TRUE)
  expect_gte(r$asked, 2)
  expect_equal(r$calls, 1)
  expect_true(r$done)
})

test_that("wait_for_upstream_stages = TRUE: keeps polling while an upstream stage runs, exits after it exits", {
  config <- fake_config(session_dir = tempfile("session_"))
  config$wait_for_upstream_stages <- TRUE
  pipelines <- fake_pipelines(); exp <- pipelines_names(pipelines)
  steps <- config$flag_steps$pipe_cigar_collapse
  for (s in steps) set_flag(config, s, exp)
  up <- upstream_stages_running(config, "pipe_cigar_collapse")
  for (u in up[-length(up)]) mark_stage_exited(config, u, stopped = FALSE)
  polls <- 0
  testthat::local_mocked_bindings(stage_heartbeat_write = function(config, stage_name, phase, ...) {
    if (phase == "idle") { polls <<- polls + 1; if (polls == 3) mark_stage_exited(config, up[length(up)], stopped = FALSE) }
    invisible(NULL)
  })
  expect_message(parallel_wrap(function(...) stop("should not run"), pipelines, config, steps, wait = 0,
                               stage_name = "pipe_cigar_collapse"), "Done for step pipeline")
  expect_equal(polls, 3)
  expect_false(readRDS(file.path(config$session_dir, "stage_stopped", "pipe_cigar_collapse.rds")))
})

test_that("wait_for_upstream_stages = TRUE: run_pipeline (serial) still finishes", {
  project <- tempfile("proj_")
  pipelines <- fake_pipelines()
  config <- fake_config(project = project)
  config$thread_type <- BiocParallel::SerialParam
  config$parallel_conf <- list(log = FALSE, logdir = NA_character_, jobname = "test", stop.on.error = TRUE)
  config$threads$main <- 1
  config$pipeline_steps <- stats::setNames(rep(list(function(pipelines, config) NULL), length(config$flag_steps)),
                                           names(config$flag_steps))
  config$wait_for_upstream_stages <- TRUE
  for (s in names(config$flag)) set_flag(config, s, pipelines_names(pipelines))
  invisible(capture.output(suppressMessages(run_pipeline(pipelines, config, wait = 0))))
  newest <- sort(list.dirs(file.path(project, "session_logs"), recursive = FALSE), decreasing = TRUE)[1]
  expect_match(readLines(file.path(newest, "checklist.txt"))[1], "\\(done after [0-9.]+ hours\\)$")
})

# Two-organism study; organism B failed at align (error record keyed by its experiment), organism A is aligned.
two_organism_case <- function(skip_option, record = TRUE) {
  config <- fake_config(preset = "Ribo-seq")
  config$error_dir <- tempfile("err_"); dir.create(config$error_dir)
  config$skip_failed_organisms <- skip_option
  prior <- names(config$flag); prior <- prior[seq_len(which(prior == "exp") - 1)]
  fake_mark_all_done(config, prior, "PRJ1-org_a")
  fake_mark_all_done(config, prior[seq_len(which(prior == "aligned") - 1)], "PRJ1-org_b")
  if (record) saveRDS("align error", file.path(config$error_dir, "PRJ1-org_b.rds"))
  study <- data.table::data.table(Run = c("SRR1", "SRR2"), ScientificName = c("Org a", "Org b"), LibraryLayout = "SINGLE",
                                  LIBRARYTYPE = "RFP", REPLICATE = 1L, CONDITION = "WT", GENE = NA_character_,
                                  FRACTION = "", TIMEPOINT = "", BATCH = "", INHIBITOR = "chx", CELL_LINE = "NONE",
                                  TISSUE = "NONE", AUTHOR = "")
  pipeline <- list(accession = "PRJ1", study = study, organisms = list(
    `Org a` = list(conf = c(exp = "PRJ1-org_a", bam = tempfile("bam_")), annotation = c(gtf = "a.gtf", genome = "a.fa")),
    `Org b` = list(conf = c(exp = "PRJ1-org_b", bam = tempfile("bam_")), annotation = c(gtf = "b.gtf", genome = "b.fa"))))
  created <- character()
  testthat::local_mocked_bindings(match_bam_to_metadata = function(...) "x.bam", apply_mate_override_layout = function(study, ...) study)
  testthat::local_mocked_bindings(create.experiment = function(..., exper) { created <<- c(created, exper); invisible(NULL) },
                                  read.experiment = function(x, ...) paste0("df:", x), .package = "ORFik")
  res <- suppressMessages(pipeline_create_experiment(pipeline, config))
  list(res = res, created = created, config = config)
}

test_that("skip_failed_organisms = FALSE: one failed organism blocks the whole study (NULL, as before)", {
  r <- two_organism_case(FALSE)
  expect_null(r$res)
})

test_that("skip_failed_organisms = TRUE: the failed organism is left out, logged, and the other continues", {
  r <- two_organism_case(TRUE)
  expect_identical(unlist(r$res), "df:PRJ1-org_a")
  expect_identical(unname(r$created), "PRJ1-org_a")
  ev <- pipeline_error_events(r$config)
  expect_true("organism_skipped_upstream" %in% ev$event)
  # the stage loop can now give up on the remaining (failed) experiment instead of looping forever
  pending <- c("PRJ1-org_b")
  expect_true(all_pending_failed(r$config, pending))
})

test_that("skip_failed_organisms = TRUE: an organism that is only not finished yet is still waited for", {
  r <- two_organism_case(TRUE, record = FALSE)
  expect_null(r$res)
})

test_that("save_report() does not crash when no alignment stats exist (no 'sample' column)", {
  trim_dir <- tempfile("trim_"); dir.create(trim_dir)
  report_dir <- tempfile("report_"); dir.create(report_dir)
  data.table::fwrite(data.table::data.table(Run = "SRR001"), file.path(report_dir, "FINAL_LIST.csv"))
  testthat::local_mocked_bindings(trimming.table = function(trim_folder, ...) data.table::data.table(
    raw_library = "SRR001", raw_reads = 1e6, trim_reads = 9e5, `% trimmed` = 10, raw_mean_length = 36,
    trim_mean_length = 28), .package = "ORFik")
  status_list <- list(alignment.stats.all = character(), trimmed.out.all = trim_dir, done = 1L, n_bioprojects = 1L,
                      report_dir = report_dir)
  expect_no_error(invisible(capture.output(suppressMessages(save_report(status_list)))))
  expect_true(file.exists(file.path(report_dir, "summary_statistics", "raw_trimmed_reads_stats.csv")))
})

test_that("save_report() still filters alignment stats by FINAL_LIST runs when a 'sample' column exists", {
  trim_dir <- tempfile("trim_"); dir.create(trim_dir)
  report_dir <- tempfile("report_"); dir.create(report_dir)
  data.table::fwrite(data.table::data.table(Run = "SRR001"), file.path(report_dir, "FINAL_LIST.csv"))
  aln <- tempfile(fileext = ".csv")
  data.table::fwrite(data.table::data.table(sample = c("trimmed_SRR001", "trimmed_SRR999"),
                                            `total mapped reads #` = c(10, 20), `total mapped reads %` = c(50, 60)), aln)
  testthat::local_mocked_bindings(trimming.table = function(trim_folder, ...) data.table::data.table(
    raw_library = c("SRR001", "SRR999"), raw_reads = 1e6, trim_reads = 9e5, `% trimmed` = 10, raw_mean_length = 36,
    trim_mean_length = 28), .package = "ORFik")
  status_list <- list(alignment.stats.all = aln, trimmed.out.all = trim_dir, done = 1L, n_bioprojects = 1L,
                      report_dir = report_dir)
  out <- capture.output(suppressMessages(save_report(status_list)))
  expect_identical(out[which(out == "Number of samples (total) ") + 1], "1 ")
})
