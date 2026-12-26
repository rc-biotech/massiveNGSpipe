mk <- function(d, run, seqs = c(seq1_x10 = "ACGTTT", seq2_x3 = "GGGCAA")) {
  f <- file.path(d, "SINGLE", paste0("collapsed_trimmed_", run, ".fasta.gz")); dir.create(dirname(f), FALSE, TRUE)
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(seqs), f, compress = TRUE); f
}
marks <- function(d, runs, rev = "TRUE") fwrite(data.table(Run = runs, reverse = rev, source = "test", note = ""), file.path(d, "reads_reverse_manual.csv"))

test_that("orient_collapsed_fasta: opt-in, keeps headers/weights/lengths, idempotent, re-collapse flips again", {
  d <- tempfile("trim"); f <- mk(d, "R1")
  expect_identical(orient_collapsed_fasta(f, "R1", d), "not_marked")
  marks(d, c("R1", "R2"), c("TRUE", "FALSE")); expect_identical(reads_reverse_runs(d), "R1")
  expect_identical(orient_collapsed_fasta(f, "R1", d), "flipped")
  x <- Biostrings::readDNAStringSet(f)
  expect_identical(as.character(x), c(seq1_x10 = "AAACGT", seq2_x3 = "TTGCCC"))
  expect_identical(orient_collapsed_fasta(f, "R1", d), "already_flipped")
  f <- mk(d, "R1")                                                                   # re-collapse: native again
  expect_identical(orient_collapsed_fasta(f, "R1", d), "flipped")
  expect_identical(as.character(Biostrings::reverseComplement(Biostrings::readDNAStringSet(f))), c(seq1_x10 = "ACGTTT", seq2_x3 = "GGGCAA"))
  expect_error(orient_collapsed_fasta(f, "R1", d, paired = TRUE), "paired-end")
  expect_false(any(grepl("orient_tmp", list.files(file.path(d, "SINGLE"), all.files = TRUE))))
})

test_that("crash after replace but before the final record: retry repairs state, no double flip", {
  d <- tempfile("trim"); f <- mk(d, "R1"); marks(d, "R1")
  orient_collapsed_fasta(f, "R1", d)
  sp <- orientation_state_path(d, "R1"); st <- jsonlite::read_json(sp); st$state <- "prepared"
  jsonlite::write_json(st, sp, auto_unbox = TRUE)                                    # simulate crash before 'done'
  expect_identical(orient_collapsed_fasta(f, "R1", d), "already_flipped")
  expect_identical(jsonlite::read_json(sp)$state, "done")
  expect_identical(as.character(Biostrings::readDNAStringSet(f))[[1]], "AAACGT")
})

test_that("crash before replace (prepared, file still native): retry flips once", {
  d <- tempfile("trim"); f <- mk(d, "R1"); marks(d, "R1")
  write_json_atomic(list(Run = "R1", input_md5 = file_md5(f), output_md5 = "planned-but-not-written", state = "prepared"), orientation_state_path(d, "R1"))
  expect_identical(orient_collapsed_fasta(f, "R1", d), "flipped")
  expect_identical(as.character(Biostrings::readDNAStringSet(f))[[1]], "AAACGT")
})

test_that("failed rename leaves the original untouched and no temp file", {
  d <- tempfile("trim"); f <- mk(d, "R1"); marks(d, "R1")
  real_rename <- base::file.rename
  testthat::local_mocked_bindings(file.rename = function(from, to) if (grepl("orient_tmp", from)) FALSE else real_rename(from, to), .package = "base")
  expect_error(orient_collapsed_fasta(f, "R1", d), "cannot replace")
  expect_identical(as.character(Biostrings::readDNAStringSet(f))[[1]], "ACGTTT")
  expect_false(any(grepl("orient_tmp", list.files(file.path(d, "SINGLE"), all.files = TRUE))))
})

test_that("concurrent runs keep separate state", {
  d <- tempfile("trim"); fs <- vapply(paste0("R", 1:4), function(r) mk(d, r), character(1)); marks(d, paste0("R", 1:4))
  res <- parallel::mclapply(paste0("R", 1:4), function(r) orient_collapsed_fasta(fs[[r]], r, d), mc.cores = 4)
  expect_true(all(unlist(res) == "flipped"))
  s <- orientation_summary(d); expect_identical(sort(s$Run), paste0("R", 1:4)); expect_true(all(s$state == "done"))
  expect_true(all(unlist(parallel::mclapply(paste0("R", 1:4), function(r) orient_collapsed_fasta(fs[[r]], r, d), mc.cores = 4)) == "already_flipped"))
})

test_that("manual table: malformed bool and duplicated runs are rejected", {
  d <- tempfile("trim"); dir.create(d)
  fwrite(data.table(Run = "R1", reverse = "yes"), file.path(d, "reads_reverse_manual.csv")); expect_error(reads_reverse_runs(d), "TRUE or FALSE")
  fwrite(data.table(Run = c("R1", "R1"), reverse = c("TRUE", "FALSE")), file.path(d, "reads_reverse_manual.csv")); expect_error(reads_reverse_runs(d), "duplicated")
})

test_that("drop_run_shift_offsets(): only the marked runs lose offsets, not runs whose id contains theirs", {
  lib <- tempfile("lib"); dir.create(file.path(lib, "pshifted"), recursive = TRUE)
  dir.create(file.path(lib, "unique_mappers", "pshifted"), recursive = TRUE)
  off <- data.frame(fraction = 28L, offsets_start = -12L)
  ids <- c("SRR999999", "SRR9999990", "SRR1999999")
  for (d in c(file.path(lib, "pshifted"), file.path(lib, "unique_mappers", "pshifted")))
    saveRDS(setNames(rep(list(off), 3), file.path(lib, "ofst", paste0(ids, ".ofst"))), file.path(d, "shifting_table.rds"))
  changed <- drop_run_shift_offsets(lib, "SRR999999")
  expect_length(changed, 2)
  for (sh in changed) expect_identical(basename(names(readRDS(sh))), c("SRR9999990.ofst", "SRR1999999.ofst"))
  expect_length(list.files(lib, "bak_orientation", recursive = TRUE), 2)
  expect_warning(none <- drop_run_shift_offsets(lib, "SRR42"), "SRR42")
  expect_length(none, 0)
})

# Real names: shifting_table.rds of the local study autophagy-saccharomyces_cerevisiae (read-only, 2026-12-26)
local_runs <- function() c("0min_1", "0min_2", "12hr_1", "12hr_2", "15min_1", "15min_2", "24hr_1", "24hr_2", "2hr_1", "2hr_2", "30min_1", "30min_2", "3hr_1", "3hr_2", "4hr_1", "4hr_2", "5min_1", "5min_2", "60min_1", "60min_2", "8hr_1", "8hr_2", "Control_1", "Control_2", "R_2hr_1", "R_2hr_2", "R_30min_1", "R_30min_2", "R_4hr_1", "R_4hr_2", "R_6hr_1", "R_6hr_2", "R_7hr_1", "R_7hr_2", "TRF4_KO_1", "TRF4_KO_2")
local_table_names <- function(root = "/x/aligned") file.path(root, "ofst", paste0("collapsed_", local_runs(), "_Aligned.sortedByCoord.out.ofst"))

test_that("drop_run_shift_offsets(): local-study names drop exactly the marked Runs; unmatched Run warns", {
  lib <- tempfile("lib"); dir.create(file.path(lib, "pshifted"), recursive = TRUE)
  off <- data.frame(fraction = 28L, offsets_start = -12L)
  nm <- local_table_names(lib)
  saveRDS(setNames(rep(list(off), length(nm)), nm), file.path(lib, "pshifted", "shifting_table.rds"))
  changed <- drop_run_shift_offsets(lib, c("0min_1", "2hr_1"))
  left <- basename(names(readRDS(changed)))
  expect_length(left, length(nm) - 2)
  expect_false(any(c("collapsed_0min_1_Aligned.sortedByCoord.out.ofst", "collapsed_2hr_1_Aligned.sortedByCoord.out.ofst") %in% left))
  expect_true(all(c("collapsed_30min_1_Aligned.sortedByCoord.out.ofst", "collapsed_R_2hr_1_Aligned.sortedByCoord.out.ofst") %in% left))
  expect_warning(drop_run_shift_offsets(lib, c("0min_2", "NOPE_1")), "NOPE_1")
  expect_false("collapsed_0min_2_Aligned.sortedByCoord.out.ofst" %in% basename(names(readRDS(changed))))
})

test_that("drop_run_shift_offsets(): a Run with several keys (.ofst and .bam) loses all of them", {
  lib <- tempfile("lib"); dir.create(file.path(lib, "pshifted"), recursive = TRUE)
  off <- data.frame(fraction = 28L, offsets_start = -12L)
  keys <- c(file.path(lib, "ofst", c("SRR1.ofst", "SRR2.ofst")), file.path(lib, "bam", "SRR1.bam"))
  saveRDS(setNames(rep(list(off), 3), keys), file.path(lib, "pshifted", "shifting_table.rds"))
  expect_identical(unname(shift_table_run_hits(keys, "SRR1")), NA_integer_)
  expect_identical(unname(shift_table_run_entries(keys, "SRR1")[[1]]), c(1L, 3L))
  changed <- drop_run_shift_offsets(lib, "SRR1")
  expect_length(changed, 1)
  expect_identical(basename(names(readRDS(changed))), "SRR2.ofst")
})
