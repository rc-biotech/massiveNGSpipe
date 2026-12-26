test_that("periodicity_check_flag() returns good and writes good.rds when periodicity is fine", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  zero_frame <- data.table::data.table(percent_length = c(40, 60))

  status <- periodicity_check_flag(zero_frame, qc_dir, has_cds_data = TRUE)

  expect_identical(status, "good")
  expect_true(file.exists(file.path(qc_dir, "good.rds")))
  expect_false(file.exists(file.path(qc_dir, "warning.rds")))
  expect_false(file.exists(file.path(qc_dir, "no_data.rds")))
})

test_that("periodicity_check_flag() returns warning when a read length is under 25% CDS coverage", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  zero_frame <- data.table::data.table(percent_length = c(10, 60))

  expect_warning(periodicity_check_flag(zero_frame, qc_dir, has_cds_data = TRUE))
  status <- suppressWarnings(periodicity_check_flag(zero_frame, qc_dir, has_cds_data = TRUE))

  expect_identical(status, "warning")
  expect_true(file.exists(file.path(qc_dir, "warning.rds")))
  expect_false(file.exists(file.path(qc_dir, "good.rds")))
  expect_false(file.exists(file.path(qc_dir, "no_data.rds")))
})

test_that("periodicity_check_flag() returns no_data (not good) when there is zero CDS frame data", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  # Empty zero_frame with has_cds_data = FALSE is the "nothing aligned to
  # real ORFs" case -- this must NOT be reported as a clean "good" pass,
  # which is exactly the bug this fixes (nrow(zero_frame) == 0 used to
  # mean both "perfect periodicity" and "no data" identically).
  zero_frame <- data.table::data.table(percent_length = numeric())

  expect_warning(periodicity_check_flag(zero_frame, qc_dir, has_cds_data = FALSE))
  status <- suppressWarnings(periodicity_check_flag(zero_frame, qc_dir, has_cds_data = FALSE))

  expect_identical(status, "no_data")
  expect_true(file.exists(file.path(qc_dir, "no_data.rds")))
  expect_false(file.exists(file.path(qc_dir, "good.rds")))
  expect_false(file.exists(file.path(qc_dir, "warning.rds")))
})

test_that("periodicity_check_flag() with an empty zero_frame and real CDS data is a genuine good", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  # Empty zero_frame with has_cds_data = TRUE means every read length
  # cleared the 25% bar -- a real "good", distinct from the no_data case.
  zero_frame <- data.table::data.table(percent_length = numeric())

  status <- periodicity_check_flag(zero_frame, qc_dir, has_cds_data = TRUE)

  expect_identical(status, "good")
  expect_true(file.exists(file.path(qc_dir, "good.rds")))
})

test_that("periodicity_check_flag()'s default has_cds_data reproduces the pre-fix behavior", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  zero_frame <- data.table::data.table(percent_length = numeric())

  # No has_cds_data passed: falls back to nrow(zero_frame) > 0, matching
  # the old (buggy) boolean, for any caller other than shift_qc() itself.
  expect_warning(periodicity_check_flag(zero_frame, qc_dir))
  status <- suppressWarnings(periodicity_check_flag(zero_frame, qc_dir))

  expect_identical(status, "no_data")
})

test_that("periodicity_check_flag() re-run switches status and cleans up the old flag file", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)

  periodicity_check_flag(data.table::data.table(percent_length = c(90)), qc_dir, has_cds_data = TRUE)
  expect_true(file.exists(file.path(qc_dir, "good.rds")))

  expect_warning(periodicity_check_flag(data.table::data.table(percent_length = c(5)), qc_dir, has_cds_data = TRUE))
  expect_true(file.exists(file.path(qc_dir, "warning.rds")))
  expect_false(file.exists(file.path(qc_dir, "good.rds")))
})

test_that("periodicity_check_flag() records periodicity_status into qc_diagnostics.rds", {
  qc_dir <- tempfile("qc_")
  dir.create(qc_dir, recursive = TRUE)
  periodicity_check_flag(data.table::data.table(percent_length = c(90)), qc_dir, has_cds_data = TRUE)

  diag <- read_qc_diagnostics(file.path(qc_dir, "qc_diagnostics.rds"))
  expect_identical(diag$periodicity_status, "good")
})

# regionPerReadLengthPerLib() itself (R/shifting_helpers.R) has the same
# fill=TRUE fix applied as shift_qc_cache.R's own aggregation (2026-10-08,
# same root cause: a library with zero rows never goes through the
# `if (nrow(total) > 0)` column-augmentation, so rbindlist() without
# fill=TRUE would error on the resulting column-count mismatch). No
# dedicated test here: its bare (Depends-resolved, not `BiocParallel::`-
# qualified) `bplapply()` call isn't interceptable via
# testthat::local_mocked_bindings(.package = "BiocParallel") the way an
# explicitly-qualified call is (confirmed by direct attempt -- the real
# dispatch ran regardless of the mock), and a real end-to-end test would
# need ORFik::regionPerReadLength() to actually run against real
# GAlignments/GRanges input. The fix itself is still correct by direct
# inspection -- same one-line change, same proven mechanism.

test_that("shifts_load_safe() renames a reordered table with old paths to the right libraries", {
  # Tables merged from subset passes are not in experiment order (pshift_needed_subset()); 3-cycle permutation
  tab <- list("/old/ofst/B.ofst" = data.frame(fraction = 28L, offsets_start = -12L),
              "/old/ofst/C.ofst" = data.frame(fraction = 28L, offsets_start = -13L),
              "/old/ofst/A.ofst" = data.frame(fraction = 28L, offsets_start = -11L))
  files <- c("/new/ofst/A.ofst", "/new/ofst/B.ofst", "/new/ofst/C.ofst")
  testthat::local_mocked_bindings(shifts_load = function(df) tab, filepath = function(df, type) files,
                                  runIDs = function(df) c("A", "B", "C"))
  res <- shifts_load_safe(data.frame(x = 1:3), TRUE)
  expect_setequal(names(res), files)
  expect_identical(vapply(res[files], function(x) x$offsets_start, integer(1)), setNames(c(-11L, -12L, -13L), files))
})

test_that("shift_table_names_to_files() matches whole Run ids, not substrings", {
  tab <- c("/old/SRR9999990.ofst", "/old/SRR999999.ofst")
  files <- c("/new/SRR999999.ofst", "/new/SRR9999990.ofst")
  expect_identical(shift_table_names_to_files(tab, files, c("SRR999999", "SRR9999990")), rev(files))
  # pipeline prefixes and odd names still resolve; an unmatched entry keeps its name
  expect_identical(shift_table_names_to_files(c("/o/collapsed_trimmed_R1.ofst", "/o/RFP_x_R2.ofst", "/o/Z.ofst"),
                                              c("/n/R1.ofst", "/n/R2.ofst"), c("R1", "R2")),
                   c("/n/R1.ofst", "/n/R2.ofst", "/o/Z.ofst"))
})

# Real names: shifting_table.rds of the local study autophagy-saccharomyces_cerevisiae (read-only, 2026-12-26)
local_runs <- function() c("0min_1", "0min_2", "12hr_1", "12hr_2", "15min_1", "15min_2", "24hr_1", "24hr_2", "2hr_1", "2hr_2", "30min_1", "30min_2", "3hr_1", "3hr_2", "4hr_1", "4hr_2", "5min_1", "5min_2", "60min_1", "60min_2", "8hr_1", "8hr_2", "Control_1", "Control_2", "R_2hr_1", "R_2hr_2", "R_30min_1", "R_30min_2", "R_4hr_1", "R_4hr_2", "R_6hr_1", "R_6hr_2", "R_7hr_1", "R_7hr_2", "TRF4_KO_1", "TRF4_KO_2")
local_table_names <- function(root = "/x/aligned") file.path(root, "ofst", paste0("collapsed_", local_runs(), "_Aligned.sortedByCoord.out.ofst"))

test_that("shift_table_run_hits(): local-study names (collapsed_<Run>_Aligned...) and SRR prefixes resolve to whole Runs", {
  nm <- local_table_names()
  expect_identical(unname(shift_table_run_hits(nm, local_runs())), seq_along(nm))
  # 0min_1 is inside 30min_1/60min_1, 2hr_1 inside R_2hr_1: each still gets only its own entry
  expect_identical(basename(nm[shift_table_run_hits(nm, c("0min_1", "2hr_1"))]),
                   c("collapsed_0min_1_Aligned.sortedByCoord.out.ofst", "collapsed_2hr_1_Aligned.sortedByCoord.out.ofst"))
  srr <- c("/o/SRR9999990.ofst", "/o/SRR999999.ofst", "/o/collapsed_trimmed_SRR1999999.ofst")
  expect_identical(unname(shift_table_run_hits(srr, c("SRR999999", "SRR9999990", "SRR1999999", "SRR99"))), c(2L, 1L, 3L, NA))
  # token fallback: Run id surrounded by _ . - / ; ambiguous token matches give NA
  expect_identical(unname(shift_table_run_hits(c("/o/RFP_x_R2.ofst", "/o/a-R3-b.ofst", "/o/R3_x.ofst"), c("R2", "R3"))), c(1L, NA))
})

test_that("shift_table_names_to_files(): renames local-study names, warns for unmatched Runs", {
  nm <- rev(local_table_names("/old/aligned")); files <- local_table_names("/new/aligned")
  expect_identical(shift_table_names_to_files(nm, files, local_runs()), rev(files))
  expect_warning(out <- shift_table_names_to_files(nm, c(files, "/new/ofst/ZZ_9.ofst"), c(local_runs(), "ZZ_9")), "ZZ_9")
  expect_identical(out, rev(files))
})
