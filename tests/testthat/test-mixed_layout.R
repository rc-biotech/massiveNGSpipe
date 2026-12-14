mixed_runs <- function(type = "RFP") {
  data.table::data.table(Run = c("SRR1", "SRR10", "SRR11"),
    LibraryLayout = c("SINGLE", "PAIRED", "SINGLE"), ScientificName = "Homo sapiens",
    LIBRARYTYPE = type, REPLICATE = 1:3, CONDITION = "WT", CELL_LINE = "", TISSUE = "",
    FRACTION = "", TIMEPOINT = "", BATCH = "", INHIBITOR = "chx", AUTHOR = "")
}

mixed_fastqs <- function(d) {
  paths <- file.path(d, paste0(c("SRR1", "SRR10_1", "SRR10_2", "SRR11"), ".fastq"))
  for (p in paths) writeLines(c("@r", "ACGTACGT", "+", "IIIIIIII"), p)
  paths
}

test_that("download validation and input matching isolate prefix-sharing runs", {
  d <- withr::local_tempdir()
  paths <- mixed_fastqs(d)
  runs <- mixed_runs()
  expect_identical(cleanup_and_validate_fastq_download("SRR1", d, FALSE, FALSE), "SRR1.fastq")
  expect_identical(cleanup_and_validate_fastq_download("SRR10", d, TRUE, FALSE), basename(paths[2:3]))
  expect_true(all(file.exists(paths)))
  expect_identical(run_files_organizer(runs, d), list(paths[1], paths[2:3], paths[4]))
  unlink(paths[3])
  expect_error(run_files_organizer(runs, d), "SRR10.*R2")
  expect_false(fastq_output_exists_and_valid("SRR10", d, TRUE, FALSE))
  expect_true(fastq_output_exists_and_valid("SRR1", d, FALSE, FALSE))
})

test_that("local file metadata retains SE rows and joins mates by Run even when R2 is first", {
  d <- withr::local_tempdir()
  paths <- mixed_fastqs(d)[c(3, 1, 2, 4)]
  dt <- local_study_csv(d, "mixed", paths, "Homo sapiens", "WT_RFP_rep1",
                        paired = c(TRUE, FALSE, TRUE, FALSE), avgLength = c(99, 21, 22, 23))
  expect_identical(nrow(dt), 3L)
  expect_identical(dt$Run, mixed_runs()$Run)
  expect_identical(dt$LibraryLayout, mixed_runs()$LibraryLayout)
  expect_identical(dt$avgLength, 21:23 + 0)
})

test_that("standalone barcode detection retains SE runs and partial overrides are run-specific", {
  d <- withr::local_tempdir()
  p <- fake_pipelines(bam_dir = d, runs = mixed_runs())[[1]]
  testthat::local_mocked_bindings(
    barcode_detector_single = function(study_sample, ...) data.table::data.table(id = study_sample$Run),
    adapter_scan_reads = function(file) "ACGTACGT")
  expect_identical(barcode_detector_pipeline(p, FALSE)$id, c("SRR1", "SRR11"))
  writeLines(c("Run,adapter", "SRR10,GGGGGGGG"), file.path(d, "adapters_manual.csv"))
  expect_identical(detect_adapter(file.path(d, "SRR10_1.fastq"), d), "GGGGGGGG")
  expect_identical(detect_adapter(file.path(d, "SRR1.fastq"), d), "ACGTACGT")
})

test_that("one trim stage sends file2 only for the paired run", {
  d <- withr::local_tempdir()
  paths <- mixed_fastqs(d)
  runs <- mixed_runs("RNA")
  ctx <- list(runs = runs, all_files = run_files_organizer(runs, d),
              trimmed_dir = file.path(d, "trim"), target_dir = d, experiment = "mix", config = fake_config())
  seen <- list()
  testthat::local_mocked_bindings(
    resolve_adapter_for_trim = function(...) list(adapter = "auto", polyN_adapter = FALSE),
    adapter_trim_pass = function(resolved, file, process_dir, file2) {
      seen[[length(seen) + 1L]] <<- c(file, file2)
    })
  trim_samples_run(ctx, method = "serial", workers = 1L)
  expect_identical(seen, list(paths[1], paths[2:3], paths[4]))
})

test_that("fastp R1 stems collapse to one input per run, including a footprint override", {
  d <- withr::local_tempdir()
  runs <- mixed_runs()
  td <- file.path(d, "trim")
  dir.create(td)
  inputs <- file.path(td, c("trimmed_SRR1.fastq", "trimmed_SRR10_1.fastq",
                            "trimmed2_SRR10_1.fastq", "trimmed_SRR11.fastq"))
  file.create(inputs)
  expect_identical(run_files_organizer(runs, td), list(inputs[1], inputs[2:3], inputs[4]))
  p <- fake_pipelines(bam_dir = d, runs = runs)[[1]]
  cfg <- fake_config(preset = "Ribo-seq")
  fake_mark_all_done(cfg, "trim", p$organisms[[1]]$conf["exp"])
  withr::local_options(massiveNGSpipe.fast_trim = TRUE)
  testthat::local_mocked_bindings(
    run_experiment_subprocess = function(func, args, ...) do.call(func, args),
    fast_collapse_enabled = function(...) TRUE,
    fast_collapse_fastq = function(file, outdir, ...) {
      file.create(file.path(outdir, paste0("collapsed_", trimcollapse_id(file), ".fasta.gz")))
    })
  pipeline_collapse(p, cfg)
  dirs <- file.path(td, c("SINGLE", "PAIRED"))
  files <- run_files_organizer(runs, dirs)
  expect_identical(lengths(files), rep(1L, 3))
  expect_identical(collapsed_run_fastas(dirs, runs$Run), unlist(files))
  expect_identical(basename(unlist(files))[2], "collapsed_trimmed_SRR10_1.fasta.gz")
  writeLines(c("Run,mate", "SRR10,2"), mate_override_auto_path(td))
  effective <- apply_mate_override_layout(runs, td)
  expect_identical(effective$LibraryLayout, rep("SINGLE", 3))
  expect_identical(runs$LibraryLayout, mixed_runs()$LibraryLayout)
})

test_that("mixed RNA selects and trims the correct mate, cleans R2, then creates one experiment", {
  d <- withr::local_tempdir()
  raw <- file.path(d, "raw")
  dir.create(raw)
  paths <- mixed_fastqs(raw)
  runs <- mixed_runs("RNA")
  p <- fake_pipelines(bam_dir = d, runs = runs)[[1]]
  p$organisms[[1]]$conf <- c(p$organisms[[1]]$conf, fastq = raw)
  p$organisms[[1]]$annotation <- c(gtf = "test.gtf", genome = "test.fa")
  cfg <- fake_config(preset = "RNA-seq", mode = "online")
  fake_mark_all_done(cfg, c("start", "fetch"), p$organisms[[1]]$conf["exp"])
  saveRDS(1L, file.path(d, "strandMode.rds"))
  saveRDS(NA_character_, file.path(d, "inline_trim_adapter.rds"))
  bam <- file.path(d, "aligned")
  dir.create(bam)
  aligned <- list()
  created <- list()
  testthat::local_mocked_bindings(
    STAR.install = function(...) "STAR", install.fastp = function(...) "fastp",
    STAR.align.single = function(file1, file2, ..., steps, adapter.sequence) {
      expect_null(file2)
      aligned[[basename(file1)]] <<- steps
      writeLines("bam", file.path(bam, paste0(trimcollapse_id(file1), "_Aligned.sortedByCoord.out.bam")))
    },
    create.experiment = function(..., files, runIDs, pairedEndBam) {
      created[[length(created) + 1L]] <<- list(basename(files), runIDs, pairedEndBam)
    },
    read.experiment = function(...) "experiment", .package = "ORFik")
  testthat::local_mocked_bindings(
    short_insert_adapter = function(file) {
      expect_identical(file, paths[2])
      "AGATCGGA"
    },
    detect_strand_mode = function(R1, R2, ..., short_insert) {
      expect_identical(c(R1, R2), paths[2:3])
      expect_true(short_insert)
      2L
    },
    rna_inline_adapter = function(file, run, ...) if (file == paths[3]) "ACTGACTG" else NA_character_,
    run_experiment_subprocess = function(func, args, ...) do.call(func, args),
    estimate_bam_sort_ram = function(...) 1,
    bam_sort_ram_decision = function(...) list(decision = "proceed"),
    alignment_final_checks = function(...) NULL)
  pipeline_align(p, cfg)
  expect_identical(names(aligned), basename(paths[c(1, 3, 4)]))
  expect_identical(unname(unlist(aligned)), c("ge", "tr-ge", "ge"))
  pipeline_cleanup(p, cfg)
  pipeline_create_experiment(p, cfg)
  expect_identical(created, list(list(paste0(runs$Run, ".bam"), runs$Run, rep(FALSE, 3))))
  expect_identical(runs$LibraryLayout, mixed_runs()$LibraryLayout)
})

test_that("resumed mixed PE runs probe independently while uniform PE retains its cache", {
  d <- withr::local_tempdir()
  saveRDS(2L, file.path(d, "strandMode.rds"))
  pairs <- list(c("a1", "a2"), c("b1", "b2"))
  testthat::local_mocked_bindings(
    detect_strand_mode = function(R1, ...) if (R1 == "a1") 1L else 2L)
  expect_identical(alignment_mates(pairs, TRUE, FALSE, d, d, "STAR"), 1:2)
  expect_identical(alignment_mates(pairs[1], TRUE, FALSE, d, d, "STAR"), 1L)
  expect_identical(alignment_mates(pairs, FALSE, FALSE, d, d, "STAR"), c(2L, 2L))
})

test_that("QC resolves mate suffixes without truncating local run names", {
  ids <- c("local_A", "local_B", "local_C_1")
  expect_identical(output_run_id(c("local_A", "collapsed_trimmed_local_B_R2_001", "local_C_1"), ids), ids)
  d <- withr::local_tempdir()
  file.create(file.path(d, c("report_SRR10_2.json", "report_SRR11.json")))
  expect_length(run_report_files(d, "SRR1", ".json"), 0L)
  expect_identical(basename(run_report_files(d, "SRR10", ".json")), "report_SRR10_2.json")
})

test_that("optional contaminant pass sees each mixed input exactly once", {
  d <- withr::local_tempdir()
  raw <- file.path(d, "raw")
  dir.create(raw)
  paths <- mixed_fastqs(raw)
  p <- fake_pipelines(bam_dir = d, runs = mixed_runs("RNA"))[[1]]
  p$organisms[[1]]$conf <- c(p$organisms[[1]]$conf, fastq = raw)
  cfg <- fake_config(preset = "RNA-seq", mode = "online", contam = TRUE)
  fake_mark_all_done(cfg, c("start", "fetch"), p$organisms[[1]]$conf["exp"])
  seen <- list()
  testthat::local_mocked_bindings(run_experiment_subprocess = function(func, args, ...) do.call(func, args))
  testthat::local_mocked_bindings(STAR.align.single = function(file1, file2, ...) {
    seen[[length(seen) + 1L]] <<- c(file1, file2)
  }, .package = "ORFik")
  pipeline_align_contaminants(p, cfg)
  expect_identical(seen, list(paths[1], paths[2:3], paths[4]))
})

test_that("expanded QC counts collapsed R1 once alongside both single-end libraries", {
  d <- withr::local_tempdir()
  bam <- file.path(d, "aligned")
  td <- file.path(d, "trim")
  dir.create(bam)
  for (layout in c("SINGLE", "PAIRED")) dir.create(file.path(td, layout), recursive = TRUE)
  runs <- mixed_runs()
  sam <- file.path(d, "test.sam")
  writeLines(c("@HD\tVN:1.4\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000",
               "seq1_x5\t0\tchr1\t10\t255\t10M\t*\t0\t0\tACGTACGTAC\t*\tNH:i:1\tHI:i:1"), sam)
  for (r in runs$Run) Rsamtools::asBam(sam, file.path(bam, r), indexDestination = FALSE)
  for (r in c("SRR1", "SRR11"))
    writeLines(c(">seq1_x5", "ACGTACGTAC"), file.path(td, "SINGLE", paste0("collapsed_trimmed_", r, ".fasta")))
  writeLines('{"summary":{"after_filtering":{"total_reads":10}},"read2_after_filtering":{"total_reads":5}}',
             file.path(td, "report_SRR10_1.json"))
  save_expanded_alignment_metrics(bam, file.path(td, "SINGLE"), runs, include_read1 = TRUE)
  qc <- data.table::fread(file.path(bam, "QC_STATS", "expanded_alignment_metrics.csv"), integer64 = "double")
  expect_setequal(qc$Run, runs$Run)
  expect_equal(qc$total_input_seqs, rep(5, 3))
  expect_equal(qc$total_aligned_reads, rep(5, 3))
})
