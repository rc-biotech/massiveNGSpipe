library(data.table)

test_that("qcf_frame_features measures periodicity and frame residue", {
  periodic <- data.table(length = rep(28L, 3), frame = 0:2, score = c(900, 50, 50))
  flat <- data.table(length = rep(28L, 3), frame = 0:2, score = c(340, 330, 330))
  offs <- data.frame(fraction = 28L, offsets_start = -12L)
  p <- massiveNGSpipe:::qcf_frame_features(periodic, offs)
  f <- massiveNGSpipe:::qcf_frame_features(flat, offs)
  expect_equal(p$period_w, 0.9)
  expect_false(p$residue_bad)
  expect_lt(f$period_w, 0.42)
  shifted <- data.table(length = rep(28L, 3), frame = 0:2, score = c(50, 900, 50))
  expect_true(massiveNGSpipe:::qcf_frame_features(shifted, offs)$residue_bad)
  expect_null(massiveNGSpipe:::qcf_frame_features(NULL))
})

test_that("qcf_flags flags weak periodicity, unique-share collapse and duplicates, review only", {
  n <- 6
  x <- data.table(Run = paste0("R", seq_len(n)), study = "S1",
                  cds_psites = 1e6, period_w = c(0.9, 0.88, 0.91, 0.89, 0.37, 0.36),
                  dom_len = 28L, dom_maxframe = 0.9, dom_best = 0L, residue_bad = FALSE, misframed_frac = 0,
                  offsets = "28:-12", offset_dom = -12L, mode_len = c(28L, 28L, 28L, 28L, 29L, 29L),
                  star_mapped_len = 28, complexity = 0.2, unique_share = c(0.3, 0.35, 0.32, 0.33, 0.03, 0.03),
                  mito_cds_frac = 0.001, top10_share = 0.1, cds_frac = 0.95, coverage_x = 5, utr3_cds_density = 0.02,
                  dup_nn_run = c("R2", "R1", "R4", "R3", "R6", "R5"), dup_nn_r = c(0.9999, 0.9999, 0.95, 0.95, 0.95, 0.95),
                  dup_nn_D = c(0.01, 0.01, 4, 4, 5, 5), dup_nn_genes = 500,
                  dup_ws_run = c("R2", "R1", "R4", "R3", "R6", "R5"), dup_ws_D = c(0.01, 0.01, 4, 4, 5, 5), dup_ws_genes = 500,
                  gene_counts_total = 1e6, INHIBITOR = "chx", FRACTION = "", Experiment = paste0("X", seq_len(n)),
                  BioSample = paste0("B", seq_len(n)))
  before <- copy(x)
  r <- massiveNGSpipe:::qcf_flags(x)
  fl <- r$flags
  expect_setequal(fl[flag == "period_weak"]$Run, c("R5", "R6"))
  expect_setequal(fl[flag == "unique_share_drop_vs_study"]$Run, c("R5", "R6"))
  expect_setequal(fl[flag == "duplicate_identical"]$Run, c("R1", "R2"))
  expect_true(all(r$x[Run %in% c("R5", "R6")]$severe))
  expect_false(any(r$x[Run %in% c("R3", "R4")]$n_flags > 0))
  expect_true(all(fl[flag == "period_weak"]$severe))
  expect_false(any(fl[flag == "unique_share_drop_vs_study"]$severe))
  # input untouched, no KEEP / offset columns produced
  expect_identical(x, before)
  expect_false(any(c("KEEP", "new_offset") %in% names(r$x)))
})

test_that("qcf_flags tolerates missing feature groups", {
  x <- data.table(Run = c("A", "B"), study = "S", cds_psites = NA_real_)
  r <- massiveNGSpipe:::qcf_flags(x)
  expect_equal(nrow(r$x), 2)
  expect_equal(r$x$n_flags, c(0L, 0L))
})

test_that("qcf_duplicates finds an identical re-upload and separates replicates", {
  set.seed(1)
  base <- rgamma(400, 2, 0.01)
  M <- cbind(a = rpois(400, base), c = rpois(400, base * rgamma(400, 5, 5)), d = rpois(400, base * rgamma(400, 5, 5)))
  M <- cbind(M, b = M[, "a"]); storage.mode(M) <- "double"; rownames(M) <- paste0("g", 1:400)
  d <- massiveNGSpipe:::qcf_duplicates(M, c(a = "S", b = "S", c = "S", d = "S"))
  expect_equal(d[Run == "a"]$dup_nn_run, "b")
  expect_lt(d[Run == "a"]$dup_nn_D, 0.2)
  expect_gt(d[Run == "c"]$dup_ws_D, 1.3)
})
