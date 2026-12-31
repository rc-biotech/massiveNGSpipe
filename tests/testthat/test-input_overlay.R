overlay_fixture <- function(root, study = "PRJNA1-homo_sapiens", runs = c("SRR1", "SRR2", "SRR3")) {
  config <- collection_precheck_config("RFP", root); config$all_mappers <- config$split_unique_mappers <- TRUE
  aligned <- file.path(config$config[["bam"]], study, "aligned"); exp_dir <- config$config[["exp"]]
  dir.create(exp_dir, recursive = TRUE)
  csv <- file.path(exp_dir, paste0(study, ".csv"))
  writeLines(c(paste0('"name","', study, '","","","","",""'), '"gff","a.db","","","organism","Homo sapiens",""',
               '"fasta","a.fa","","","","",""', 'libtype,stage,rep,condition,fraction,filepath,Run',
               paste("RFP", "HEK293", seq_along(runs), "WT", "", file.path(aligned, paste0(runs, ".bam")), runs, sep = ",")), csv)
  df <- ORFik::read.experiment(csv, in.dir = exp_dir, validate = FALSE, output.env = new.env())
  for (branch in c(aligned, file.path(aligned, "unique_mappers"))) {
    for (d in c("pshifted", "pshifted_merged", "QC_STATS")) dir.create(file.path(branch, d), recursive = TRUE)
    put <- function(f, s) fst::write_fst(data.frame(seqnames = factor("chr1"), start = seq_along(s), width = 1L,
                                                    strand = factor("+", c("+", "-", "*")), score = s), f)
    for (i in seq_along(runs)) put(file.path(branch, "pshifted", paste0(runs[i], "_pshifted.ofst")), rep(10L^(i - 1L), 2))
    put(file.path(branch, "pshifted_merged", "RFP.ofst"), rep(111L, 2))
    se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = matrix(seq_along(runs), 1, dimnames = list("tx1", ORFik::bamVarName(df)))),
      colData = S4Vectors::DataFrame(Run = runs, libtype = "RFP"))
    for (r in collection_count_regions()) qs2::qs_save(se, file.path(branch, "QC_STATS", paste0("countTable_", r, ".qs")))
  }
  list(config = config, study = study, csv = csv, aligned = aligned, root = root)
}

test_that("without an overlay nothing is redirected", {
  withr::local_options(massiveNGSpipe.input_overlay = NULL); withr::local_envvar(MNGSP_INPUT_OVERLAY = "")
  expect_null(input_overlay_dir()); expect_equal(nrow(overlay_excluded()), 0)
  expect_equal(overlay_pools(c("a", "b"), c("x", "y"), "all"), c("a", "b"))
  expect_equal(overlay_csv("x", "live.csv"), "live.csv"); expect_equal(overlay_keep_studies("x"), "x")
})

test_that("the overlay leaves out exactly the excluded Run and does not touch the study", {
  f <- overlay_fixture(withr::local_tempdir())
  before <- tools::md5sum(list.files(f$root, recursive = TRUE, full.names = TRUE))
  out <- file.path(withr::local_tempdir(), "overlay")
  chk <- input_overlay_build(data.table(experiment = f$study, Run = "SRR2"), f$config, out)
  expect_equal(chk$pool_sum, c(202, 202)); expect_equal(chk$excluded_sum, c(20, 20))
  expect_equal(tools::md5sum(list.files(f$root, recursive = TRUE, full.names = TRUE)), before)
  withr::local_options(massiveNGSpipe.input_overlay = out)
  df <- overlay_read_experiment(f$study, output.env = new.env())
  expect_equal(as.character(ORFik::runIDs(df)), c("SRR1", "SRR3")); expect_true(all(startsWith(df$filepath, f$aligned)))
  se <- suppressMessages(ORFik::countTable(df, "cds", type = "summarized"))
  expect_equal(unname(SummarizedExperiment::assay(se)[1, ]), c(1, 3)); expect_equal(se$Run, c("SRR1", "SRR3"))
  expect_true(check_counts_match_labels(se, ORFik::bamVarName(df), f$study))
  fresh <- study_pool_freshness(f$study, f$config, "always")
  expect_equal(fresh$status, c("fresh", "fresh"))
  expect_match(fresh$pool[2], "overlay/studies/.*unique_mappers/pshifted_merged/RFP.ofst")
})

test_that("a study with no Run left is dropped, an unknown Run or an existing folder stops", {
  f <- overlay_fixture(withr::local_tempdir()); base <- withr::local_tempdir()
  one <- function(run) data.table(experiment = f$study, Run = run)
  expect_error(input_overlay_build(one("SRR9"), f$config, file.path(base, "a")), "not in the experiment")
  expect_false(dir.exists(file.path(base, "a")))
  expect_error(input_overlay_build(one("SRR1"), f$config, base), "exists")
  expect_error(input_overlay_build(one("SRR1"), f$config, file.path(f$config$config[["exp"]], "o")), "must not be inside")
  input_overlay_build(one(c("SRR1", "SRR2", "SRR3")), f$config, file.path(base, "b"))
  withr::local_options(massiveNGSpipe.input_overlay = file.path(base, "b"))
  expect_message(x <- overlay_keep_studies(c(f$study, "other")), "left out"); expect_equal(x, "other")
})
