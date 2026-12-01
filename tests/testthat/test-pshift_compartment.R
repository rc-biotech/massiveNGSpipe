# Per-compartment P-shifting (R/pshift_compartment.R)

test_that("organelle and nuclear reads are shifted with their own tables", {
  # raw OFST reads import as GAlignments (ORFik::shiftFootprints needs them)
  reads <- GenomicAlignments::GAlignments(c("1", "1", "MT", "MT", "1"), pos = c(100L, 200L, 100L, 200L, 300L),
                                          cigar = c("28M", "28M", "28M", "28M", "40M"),
                                          strand = GenomicRanges::strand(c("+", "-", "+", "-", "+")))
  S4Vectors::mcols(reads)$score <- c(2L, 3L, 4L, 5L, 1L)
  nuc <- data.frame(fraction = 28L, offsets_start = -12L)
  org <- data.frame(fraction = 28L, offsets_start = -11L)
  s <- shift_footprints_by_compartment(reads, nuc, org, organelle_seqlevels = "MT")
  key <- paste(as.character(GenomicRanges::seqnames(s)), GenomicRanges::start(s), as.character(GenomicRanges::strand(s)), s$score)
  # + strand: 5' end + |offset|; - strand: 3'-most coordinate (5' end) - |offset|; 40 nt has no offset: dropped
  expect_setequal(key, c("1 112 + 2", paste("1", 227 - 12, "- 3"), "MT 111 + 4", paste("MT", 227 - 11, "- 5")))
  expect_true(all(GenomicRanges::width(s) == 1L))
  expect_true(all(s$size == 28L))
  # same result as ORFik::shiftFootprints per compartment
  ref_n <- ORFik::shiftFootprints(reads[GenomicRanges::seqnames(reads) == "1"], nuc)
  expect_identical(GenomicRanges::start(s[GenomicRanges::seqnames(s) == "1"]), GenomicRanges::start(ref_n))
  # equal tables reproduce the one-table shift
  one <- ORFik::shiftFootprints(reads, nuc)
  both <- shift_footprints_by_compartment(reads, nuc, nuc, organelle_seqlevels = "MT")
  expect_identical(sort(paste(GenomicRanges::seqnames(one), GenomicRanges::start(one))),
                   sort(paste(GenomicRanges::seqnames(both), GenomicRanges::start(both))))
  # no organelle reads: nuclear only
  s2 <- shift_footprints_by_compartment(reads[GenomicRanges::seqnames(reads) == "1"], nuc, org, "MT")
  expect_identical(length(s2), 2L)
})

test_that("nuclear offsets follow the frame within anchor +- 1, anchors kept for weak lengths", {
  ft <- data.table::data.table(len = c(27L, 28L, 29L, 33L), reads = c(5000, 5000, 500, 5000),
                               best_frame = c(1L, 0L, 2L, 2L), frame_frac = c(0.6, 0.55, 0.6, 0.3))
  anchor <- data.frame(fraction = c(27L, 28L, 29L, 33L), offsets_start = c(-11L, -11L, -12L, -13L))
  tab <- compartment_offsets_from_frames(ft, anchor)
  expect_identical(tab$fraction, c(27L, 28L, 29L, 33L))
  # 27: frame 1 -> -11 (anchor confirmed); 28: frame 0 -> -12 (anchor -11 corrected); 29, 33: weak -> anchor
  expect_identical(tab$offsets_start, c(-11L, -12L, -12L, -13L))
  expect_identical(tab$method, c("frame", "frame", "anchor", "anchor"))
  # length without anchor and a callable frame: 12 +- 1
  tab2 <- compartment_offsets_from_frames(ft[len == 28L], anchor[0, ], add_lengths = TRUE)
  expect_identical(tab2$offsets_start, -12L)
  # default: no lengths beyond the anchor table
  expect_identical(nrow(compartment_offsets_from_frames(ft[len == 28L], anchor[0, ])), 0L)
})

test_that("staged compartment entries rewrite only their libraries' P-site files", {
  skip_if_not_installed("ORFik")
  dir <- withr::local_tempdir()
  raw_dir <- file.path(dir, "ofst"); dir.create(raw_dir)
  reads <- GenomicAlignments::GAlignments(c("1", "MT"), pos = c(100L, 100L), cigar = c("28M", "28M"),
                                          strand = GenomicRanges::strand(c("+", "+")))
  S4Vectors::mcols(reads)$score <- c(1L, 1L)
  raw <- file.path(raw_dir, c("A.ofst", "B.ofst"))
  for (f in raw) ORFik::export.ofst(reads, f)
  ps <- file.path(dir, "pshifted"); dir.create(ps)
  shifted_paths <- file.path(ps, c("A_pshifted.ofst", "B_pshifted.ofst"))
  org <- data.frame(fraction = 28L, offsets_start = -11L)
  saveRDS(setNames(list(org, org), raw), file.path(ps, "shifting_table.rds"))
  local_mocked_bindings(ofst_filepath = function(df) df$raw, pshifted_filepath = function(df) df$shifted)
  df <- data.frame(raw = raw, shifted = shifted_paths)
  expect_identical(pshift_apply_compartments(df), character())  # nothing staged: no-op
  pshift_stage_compartments(df[1, ], setNames(list(data.frame(fraction = 28L, offsets_start = -12L)), raw[1]),
                            organelle_seqlevels = "MT", reason = "test")
  expect_identical(pshift_apply_compartments(df), raw[1])
  expect_false(file.exists(shifted_paths[2]))
  s <- ORFik::fimport(shifted_paths[1])
  expect_identical(sort(paste(GenomicRanges::seqnames(s), GenomicRanges::start(s))), c("1 112", "MT 111"))
  pshift_unstage_compartments(df[1, ])
  expect_false(file.exists(file.path(ps, "compartment_shifts.rds")))
})
