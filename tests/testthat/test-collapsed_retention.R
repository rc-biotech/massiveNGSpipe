# Collapsed FASTA retention (Håkon 2026-12-08): with delete_collapsed_files = FALSE the collapsed inputs
# (trim/SINGLE/collapsed_trimmed_<Run>.fasta.gz) must survive alignment whatever delete_raw_files /
# delete_trimmed_files say (the online launchers set both TRUE). Bug report 2026-12-08 (GSE318709-sus_scrofa)
# turned out to be the files sitting in trim/SINGLE/, not trim/; these tests pin the retention down.

test_that("alignment_final_checks keeps collapsed inputs when only raw/trimmed deletion is on", {
  for (suffix in c("", "/", "//")) {
    d <- tempfile("bam_")
    single <- file.path(d, "trim", "SINGLE")
    dir.create(single, recursive = TRUE); dir.create(file.path(d, "aligned"))
    runs <- data.table::data.table(Run = c("SRR1", "SRR2"))
    col <- file.path(single, paste0("collapsed_trimmed_", runs$Run, ".fasta.gz"))
    trimmed <- file.path(d, "trim", paste0("trimmed_", runs$Run, ".fastq"))
    for (f in c(col, trimmed)) writeLines("x", f)
    for (r in runs$Run) writeLines("bam", file.path(d, "aligned", paste0(r, ".bam")))
    config <- fake_config(preset = "Ribo-seq", extra = list(
      delete_raw_files = TRUE, delete_trimmed_files = TRUE, delete_collapsed_files = FALSE))
    testthat::local_mocked_bindings(system2 = function(...) 0L, .package = "base")
    testthat::local_mocked_bindings(STAR.allsteps.multiQC = function(...) NULL)
    testthat::local_mocked_bindings(check_alignment_rate = function(...) NULL)
    alignment_final_checks(single, paste0(d, suffix), runs,
                           as.list(col), config, "ge")
    expect_true(all(file.exists(col)), label = paste0("collapsed kept, output_dir suffix '", suffix, "'"))
    expect_true(all(file.exists(trimmed)))
    # Control: the same call deletes exactly the used collapsed inputs when asked to
    config$delete_collapsed_files <- TRUE
    alignment_final_checks(single, paste0(d, suffix), runs, as.list(col), config, "ge")
    expect_false(any(file.exists(col)))
    expect_true(all(file.exists(trimmed)))
  }
})

test_that("trimmed-file resolution for delete_trimmed_files never picks up collapsed files in trim/SINGLE", {
  d <- tempfile("trim_")
  dir.create(file.path(d, "SINGLE"), recursive = TRUE)
  runs <- data.table::data.table(Run = c("SRR1", "SRR2"), LibraryLayout = "SINGLE")
  trimmed <- file.path(d, paste0("trimmed_", runs$Run, ".fastq"))
  col <- file.path(d, "SINGLE", paste0("collapsed_trimmed_", runs$Run, ".fasta.gz"))
  for (f in c(trimmed, col)) writeLines("x", f)
  # pipeline_collapse() deletes exactly these files when delete_trimmed_files = TRUE
  files <- unlist(run_files_organizer(runs, d), use.names = FALSE)
  expect_setequal(normalizePath(files), normalizePath(trimmed))
  expect_false(any(grepl("collapsed_", files)))
})
