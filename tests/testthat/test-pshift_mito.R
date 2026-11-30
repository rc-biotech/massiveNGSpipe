# Mitochondria-aware P-shifting (R/pshift_mito.R)

test_that("is_mito_sample recognises mito FRACTION terms, also when ORFik joins columns", {
  df <- data.frame(fraction = c("mito", "Mitochondria__chl", "mitoribosomes", "MitoticArrest", "cyto", NA))
  expect_identical(is_mito_sample(df), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(is_mito_sample(data.frame(condition = "WT")), FALSE)
  # single "_" joins (FRACTION + timepoint/inhibitor) and auto-numbered FRACTION values
  df2 <- data.frame(fraction = c("mito_12h_chx_chloram", "mito_2d", "mito_auto_1", "mito__2_chl",
                                 "mitosis_enrichment", "MitoticCycling", "cyto_4h_chl", "auto_1"))
  expect_identical(is_mito_sample(df2), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  # token-based: any "_"-token is a mito term (tags before or after mito, e.g. gradient fraction), no partial words
  df3 <- data.frame(fraction = c("mito_f5", "f5_mito", "Mito_F9__chx", "MitoRPF_1", "cyto__mitoribosome", "mito-ip",
                                 "mitotic_arrest", "nonmito", "mitochondrion_located", ""))
  expect_identical(is_mito_sample(df3), c(rep(TRUE, 6), rep(FALSE, 4)))
})

test_that("offsets come from the preferred frame, within 11..13 nt", {
  ft <- data.table::data.table(len = c(29L, 33L, 34L, 30L, 31L), reads = c(5000, 5000, 5000, 500, 5000),
                               best_frame = c(0L, 2L, 1L, 0L, 0L), frame_frac = c(0.5, 0.55, 0.5, 0.6, 0.35))
  tab <- mito_offsets_from_frames(ft, min_reads = 1000, min_frame_frac = 0.42)
  # 30 nt: too few reads; 31 nt: no frame preference
  expect_identical(tab$fraction, c(29L, 33L, 34L))
  expect_identical(tab$offsets_start, c(-12L, -13L, -11L))
  # P-site lands on codon position 1: (frame + offset) %% 3 == 0
  expect_true(all((ft$best_frame[1:3] - tab$offsets_start) %% 3L == 0L))
  expect_identical(nrow(mito_offsets_from_frames(ft[0])), 0L)
})

test_that("mito_frame_table finds the frame of 5' ends on a mitochondrial CDS body", {
  cds <- GenomicRanges::GRangesList(tx1 = GenomicRanges::GRanges("MT", IRanges::IRanges(1001, 1600), "+"))
  # 30-nt reads with 5' ends at CDS positions p, (p - 1) %% 3 == 2 (frame 2), plus a few off-frame reads
  p <- seq(33, 500, by = 3)
  starts <- c(1000 + p, 1000 + p[1:20] + 1)
  reads <- GenomicRanges::GRanges("MT", IRanges::IRanges(starts, width = 30), "+")
  S4Vectors::mcols(reads)$score <- c(rep(20L, length(p)), rep(1L, 20))
  ft <- mito_frame_table(reads, cds, lengths = 30)
  expect_identical(ft$best_frame, 2L)
  expect_gt(ft$frame_frac, 0.9)
  expect_equal(ft$reads, 20 * length(p) + 20)
  expect_identical(mito_offsets_from_frames(ft, min_reads = 100)$offsets_start, -13L)
  # reads outside the CDS body / other lengths are ignored
  expect_identical(nrow(mito_frame_table(reads, cds, lengths = 28)), 0L)
})

test_that("mito_shift_tables keeps the log of runs not reshifted in this call", {
  d <- withr::local_tempdir()
  f <- file.path(d, "mito_shifts.csv")
  data.table::fwrite(data.table::data.table(Run = c("A", "B"), len = 30L, offset = -12L, method = "mt_cds_frame"), f)
  local_mocked_bindings(
    is_mito_sample = function(df) c(FALSE, TRUE), mito_cds = function(df) GenomicRanges::GRangesList(),
    ofst_filepath = function(df) "x.ofst", pshifted_filepath = function(df) file.path(d, "x_pshifted.ofst"),
    mito_frame_table = function(...) data.table::data.table(len = integer(), reads = numeric(), best_frame = integer(), frame_frac = numeric()))
  local_mocked_bindings(fimport = function(...) GenomicRanges::GRanges(), runIDs = function(df) "B", .package = "ORFik")
  mito_shift_tables(data.frame(fraction = c("cyto", "mito")))
  out <- data.table::fread(f)
  expect_identical(sort(unique(out$Run)), c("A", "B"))
  expect_true(all(out[Run == "B"]$method == "fallback_default"))
  expect_identical(out[Run == "A"]$method, "mt_cds_frame")
})
