precheck_fixture <- function(root, study = "PRJNA1-homo_sapiens", run = "SRR1") {
  config <- collection_precheck_config("RFP", root)
  study_root <- file.path(config$config[["bam"]], study, "aligned")
  csv <- file.path(config$config[["exp"]], paste0(study, ".csv"))
  ref <- file.path(config$config[["ref"]], "homo_sapiens")
  for (dir in c(config$config[["exp"]], ref, config$flag)) dir.create(dir, recursive = TRUE)
  gff <- file.path(ref, "ref.db")
  fa <- file.path(ref, "ref.fa")
  writeLines("fixture", gff)
  writeLines("fixture", fa)
  bam <- file.path(study_root, paste0(run, ".bam"))
  writeLines(c(paste0('"name","', study, '","","","","",""'),
               paste0('"gff","', gff, '","","","organism","Homo sapiens",""'),
               paste0('"fasta","', fa, '","","","","",""'),
               'libtype,stage,rep,condition,fraction,filepath,Run',
               paste("RFP", "HEK293", 1, "WT", 1, bam, run, sep = ",")), csv)
  df <- ORFik::read.experiment(csv, in.dir = config$config[["exp"]], validate = FALSE, output.env = new.env())
  metadata <- data.table(study_accession = sub("-.*", "", study), ScientificName = "Homo sapiens",
                         Run = run, KEEP = TRUE, LIBRARYTYPE = "RFP", CONDITION = "WT")
  for (file in c(config$complete_metadata, done_samples_metadata_path(config),
                 file.path(config$project, "metadata_done_samples_extended.csv"))) fwrite(metadata, file)
  shifts <- file.path(config$config[["bam"]], "all_samples-all_species", "shifts_per_sample.csv")
  dir.create(dirname(shifts), recursive = TRUE)
  fwrite(data.table(Run = run, fraction = 29L, offsets_start = -12L), shifts)
  for (step in names(config$flag)) set_flag(config, step, study)
  for (branch in c(study_root, file.path(study_root, "unique_mappers"))) {
    for (out in c("pshifted", "ofst", "cov_RLE", "QC_STATS")) dir.create(file.path(branch, out), recursive = TRUE)
    shifted <- file.path(branch, "pshifted", paste0(run, "_pshifted.ofst"))
    fst::write_fst(data.frame(seqnames = "chr1", start = 1:3, width = 1L, strand = "+", score = 1L), shifted)
    saveRDS(setNames(list(data.frame(fraction = 29L, offsets_start = -12L)),
                     file.path(branch, "ofst", paste0(run, ".ofst"))), file.path(branch, "pshifted", "shifting_table.rds"))
    qs2::qs_save(IRanges::RleList(chr1 = S4Vectors::Rle(1L, 3L)), file.path(branch, "cov_RLE", paste0(run, "_pshifted.covqs")))
    counts <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = matrix(1L, 1L, 1L, dimnames = list("tx1", ORFik::bamVarName(df)))),
      colData = S4Vectors::DataFrame(Run = run, libtype = "RFP"))
    for (region in collection_count_regions())
      qs2::qs_save(counts, file.path(branch, "QC_STATS", paste0("countTable_", region, ".qs")))
  }
  list(config = config, study = study, run = run, csv = csv, branch = study_root,
       check = function(stop_on_fail = FALSE, report = NULL) collection_precheck(
         study, config = config, stop_on_fail = stop_on_fail, workers = 1L, report = report))
}

test_that("a complete study passes and reports both mapper branches", {
  f <- precheck_fixture(withr::local_tempdir())
  report <- file.path(f$config$project, "precheck.tsv")
  x <- f$check(TRUE, report)
  expect_true(all(x$status == "PASS"))
  expect_true(all(c("count_load:all:mrna", "count_load:unique:mrna") %in% x$check))
  expect_equal(nrow(fread(report)), nrow(x))
})

test_that("a missing stage flag stops after recording the affected Run", {
  f <- precheck_fixture(withr::local_tempdir())
  unlink(file.path(f$config$flag[["pcounts"]], paste0(f$study, ".rds")))
  report <- file.path(f$config$project, "precheck.tsv")
  expect_error(f$check(TRUE, report), class = "collection_precheck_failed")
  expect_equal(fread(report)[status == "FAIL", .(Run, check)],
               data.table(Run = f$run, check = "flag:pcounts"))
})

test_that("an empty count table and a missing covRle identify the mapper and path", {
  f <- precheck_fixture(withr::local_tempdir())
  empty <- file.path(f$branch, "unique_mappers", "QC_STATS", "countTable_cds.qs")
  writeLines(character(), empty)
  missing <- file.path(f$branch, "cov_RLE", paste0(f$run, "_pshifted.covqs"))
  unlink(missing)
  failures <- attr(f$check(), "exclusions")
  expect_setequal(failures$check, c("count_table:unique:cds", "covRle:all"))
  expect_setequal(failures$path, c(empty, missing))
  expect_true(all(failures$Run == f$run))
})

test_that("foreign paths in a study CSV and in a symlink fail", {
  f <- precheck_fixture(withr::local_tempdir())
  cov <- file.path(f$branch, "cov_RLE", paste0(f$run, "_pshifted.covqs"))
  foreign <- file.path(f$config$project, "foreign.covqs")
  expect_true(file.rename(cov, foreign))
  expect_true(file.symlink(foreign, cov))
  expect_equal(attr(f$check(), "exclusions")$check, "covRle:all")
  d <- readLines(f$csv)
  writeLines(sub(f$branch, "/valen/processed_data/another-study/aligned", d, fixed = TRUE), f$csv)
  expect_equal(attr(f$check(), "exclusions")$check, c("path:library", "path:results"))
})

test_that("the CSV Run set, interrupted shifting and a corrupt OFST are checked", {
  f <- precheck_fixture(withr::local_tempdir())
  marker <- pshift_pass_marker_path(file.path(f$branch, "pshifted"))
  saveRDS(TRUE, marker)
  shifted <- file.path(f$branch, "pshifted", paste0(f$run, "_pshifted.ofst"))
  writeLines("corrupt", shifted)
  final <- fread(f$config$complete_metadata)
  final[, Run := "SRR99"]
  fwrite(final, f$config$complete_metadata, append = TRUE)
  x <- f$check()[status == "FAIL"]
  expect_equal(x[check == "experiment_runs"]$Run, "SRR99")
  expect_true(all(c("pshift_in_progress:all", "pshifted_ofst:all") %in% x$check))
})

test_that("a snapshot precheck is limited to the requested organism", {
  f <- precheck_fixture(withr::local_tempdir())
  inputs <- data.table(experiment = c(f$study, "PRJNA2-mus_musculus"),
                       organism = c("Homo sapiens", "Mus musculus"))
  x <- collection_precheck(inputs, "Homo sapiens", config = f$config, workers = 1L, report = NULL)
  expect_identical(unique(x$study), f$study)
  expect_equal(nrow(attr(x, "selection")), 1L)
})

test_that("bigWigs are validated when the collection step requires them", {
  f <- precheck_fixture(withr::local_tempdir())
  out <- file.path(f$branch, "bigwig")
  dir.create(out)
  header <- as.raw(c(0x26, 0xfc, 0x8f, 0x88, rep(0, 60)))
  forward <- file.path(out, paste0(f$run, "_pshifted_forward.bigWig"))
  reverse <- sub("forward", "reverse", forward, fixed = TRUE)
  writeBin(header, forward)
  audit <- function(fail = TRUE) collection_precheck(f$study, config = f$config, mappers = "all",
                                                     workers = 1L, report = NULL, require_bigwig = TRUE,
                                                     stop_on_fail = fail)
  expect_equal(attr(audit(FALSE), "exclusions")$path, reverse)
  writeBin(header, reverse)
  expect_true(all(audit()$status == "PASS"))
})

test_that("the sampled count table detects stale sample labels", {
  f <- precheck_fixture(withr::local_tempdir())
  path <- file.path(f$branch, "QC_STATS", "countTable_mrna.qs")
  counts <- qs2::qs_read(path)
  colnames(counts) <- "old_sample_label"
  qs2::qs_save(counts, path)
  failed <- attr(f$check(), "exclusions")
  expect_equal(failed$check, "count_load:all:mrna")
  expect_match(failed$reason, "columns do not match the experiment labels")
})

test_that("trailer tables without rows are valid, CDS tables are not", {
  f <- precheck_fixture(withr::local_tempdir())
  empty <- function(region) for (branch in c(f$branch, file.path(f$branch, "unique_mappers"))) {
    p <- file.path(branch, "QC_STATS", paste0("countTable_", region, ".qs")); qs2::qs_save(qs2::qs_read(p)[0, ], p)
  }
  at <- function(region) { local_mocked_bindings(collection_count_regions = function() region); f$check() }
  empty("trailers"); expect_true(all(at("trailers")$status == "PASS"))
  empty("cds"); expect_true(any(at("cds")[grepl("^count_load", check)]$status == "FAIL"))
})
