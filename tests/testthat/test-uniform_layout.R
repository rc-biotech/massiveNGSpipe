test_that("a mate override's exact fastp report supplies QC and one trimming row", {
  root <- withr::local_tempdir()
  d <- file.path(root, "trim")
  dir.create(d)
  run <- "SRR7825646"
  exact <- file.path(d, paste0("report_", run, ".json"))
  mate <- file.path(d, paste0("report_", run, "_1.json"))
  write_report <- function(path, reads) {
    jsonlite::write_json(list(summary = list(
      before_filtering = list(total_reads = reads, read1_mean_length = 50),
      after_filtering = list(total_reads = reads - 1, read1_mean_length = 28)
    )), path, auto_unbox = TRUE)
  }
  write_report(mate, 100)
  write_report(exact, 20)
  expect_identical(run_report_files(d, run, ".json"), exact)
  bam <- file.path(root, "aligned")
  dir.create(bam)
  sam <- file.path(root, "test.sam")
  writeLines(c("@HD\tVN:1.4\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000",
               "seq1_x5\t0\tchr1\t10\t255\t10M\t*\t0\t0\tACGTACGTAC\t*\tNH:i:1\tHI:i:1"), sam)
  path <- Rsamtools::asBam(sam, file.path(bam, run), indexDestination = FALSE)
  ORFik::create.experiment(bam, "override", saveDir = root, files = path, runIDs = run,
                           libtype = "RFP", stage = "test", rep = 1, condition = "WT", fraction = "test")
  qc <- sample_qc_table("override", exp_dir = root)
  expect_equal(qc$raw_reads, 20)
  expect_equal(qc$trimmed_reads, 19)
  writeLines(c("Run,mate", paste0(run, ",2")), mate_override_auto_path(d))
  runs <- data.table::data.table(Run = run, LibraryLayout = "PAIRED")
  save_expanded_alignment_metrics(bam, file.path(d, "SINGLE"), apply_mate_override_layout(runs, d))
  metrics <- data.table::fread(file.path(bam, "QC_STATS", "expanded_alignment_metrics.csv"),
                               integer64 = "double")
  expect_equal(metrics$total_input_seqs, 19)

  stats <- ORFik::trimming.table(d, raw_libraries = c(mate, exact))
  result <- resolve_trim_reports(stats, run)
  expect_identical(result$raw_library, run)
  expect_equal(result$raw_reads, 20)
  expect_equal(result$trim_reads, 19)
  expect_identical(resolve_trim_reports(stats, c(run, paste0(run, "_1")))$raw_library,
                   c(paste0(run, "_1"), run))

  report <- withr::local_tempdir()
  save_report(list(alignment.stats.all = character(), trimmed.out.all = d,
                   done = 0L, n_bioprojects = 1L, report_dir = report))
  saved <- data.table::fread(file.path(report, "summary_statistics", "raw_trimmed_reads_stats.csv"),
                             integer64 = "double")
  expect_identical(saved$raw_library, run)
  expect_equal(saved$trim_reads, 19)

  unlink(exact)
  expect_identical(run_report_files(d, run, ".json"), mate)
  expect_identical(resolve_trim_reports(ORFik::trimming.table(d), run)$raw_library, run)
  write_report(file.path(d, paste0("report_", run, "_2.json")), 200)
  expect_length(run_report_files(d, run, ".json"), 0L)
  expect_equal(nrow(resolve_trim_reports(ORFik::trimming.table(d), run)), 0L)
})

test_that("dirExp keeps the legacy collapsed path for either uniform layout", {
  config <- c(bam = withr::local_tempdir())
  for (layout in c("SINGLE", "PAIRED")) {
    trim <- file.path(config["bam"], "", layout, "trim")
    dir.create(file.path(trim, layout), recursive = TRUE)
    expect_identical(dirExp(layout, "collapsed", config), file.path(trim, "SINGLE"))
  }
  trim <- file.path(config["bam"], "", "mixed", "trim")
  for (layout in c("SINGLE", "PAIRED")) dir.create(file.path(trim, layout), recursive = TRUE)
  expect_identical(dirExp("mixed", "collapsed", config), trim)
})

test_that("uniform contaminant calls retain the declared layout and trim folder", {
  seen <- list()
  testthat::local_mocked_bindings(run_experiment_subprocess = function(func, args, ...) do.call(func, args))
  testthat::local_mocked_bindings(STAR.align.folder = function(input.dir, output.dir, paired.end, ...) {
    seen[[length(seen) + 1L]] <<- list(input.dir, paired.end)
    if (!paired.end) {
      dir.create(file.path(output.dir, "contaminants_depletion", "LOGS"), recursive = TRUE)
      file.create(file.path(output.dir, c("full_process.csv", "runCommand.log")))
    }
  }, .package = "ORFik")

  for (layout in c("SINGLE", "PAIRED")) for (collapsed in c(TRUE, FALSE)) {
    d <- withr::local_tempdir()
    trim <- file.path(d, "trim")
    dir.create(trim)
    if (collapsed && layout == "PAIRED")
      writeLines(c("Run,mate", "SRR1,2"), mate_override_auto_path(trim))
    runs <- data.table::data.table(Run = c("SRR1", "SRR2"), LibraryLayout = layout,
                                   ScientificName = "Homo sapiens")
    p <- fake_pipelines(bam_dir = d, runs = runs)[[1]]
    p$organisms[[1]]$conf <- c(p$organisms[[1]]$conf, fastq = file.path(d, "raw"))
    cfg <- fake_config(preset = if (collapsed) "Ribo-seq" else "RNA-seq", contam = TRUE)
    if (collapsed) fake_mark_all_done(cfg, c("trim", "collapsed"), p$organisms[[1]]$conf["exp"])
    seen <- list()
    pipeline_align_contaminants(p, cfg)
    expected <- if (collapsed) file.path(trim, layout) else trim
    expect_identical(seen, list(list(expected, layout == "PAIRED")))
    if (layout == "SINGLE") expect_true(file.exists(file.path(d, "full_process_SINGLE.csv")))
  }
})

test_that("invalid downloads remove the bare FASTQ before retry without touching sibling runs", {
  for (paired in c(FALSE, TRUE)) for (compressed in c(FALSE, TRUE)) {
    d <- withr::local_tempdir()
    suffix <- if (compressed) ".fastq.gz" else ".fastq"
    files <- paste0(c("SRR1", "SRR1_2", "SRR10"), suffix)
    file.create(file.path(d, files))
    expect_error(cleanup_and_validate_fastq_download("SRR1", d, paired, compressed), "invalid filenames")
    expect_identical(list.files(d), files[3])
    expect_error(cleanup_and_validate_fastq_download("SRR1", d, paired, compressed), "no files")
  }
})
