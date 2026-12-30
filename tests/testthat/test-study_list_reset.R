# study_list_plan() and study_list_reset() act on the experiment of the project's own library type (2026-12-30: disome,
# RNA-seq and SSU projects pointed at the Ribo-seq experiment of the study). Temporary folders only.
presets <- c("Ribo-seq", "RNA-seq", "disome", "SSU")
base_id <- "GSE123-homo_sapiens"
ids <- paste0(base_id, c("", "_RNA-seq", "_disome", "_SSU"))

fixture <- function(i) {
  root <- withr::local_tempdir(.local_envir = parent.frame())
  withr::local_envvar(c(MNGSP_ERROR_HOOK = ""), .local_envir = parent.frame())
  cfg <- list(project = file.path(root, presets[i]), preset = presets[i],
              complete_metadata = file.path(root, "mock.csv"),
              error_dir = file.path(root, "errors"),
              config = c(bam = file.path(root, "processed_data"), exp = file.path(root, "csv"),
                         fastq = file.path(root, "raw"), ref = file.path(root, "ref")))
  cfg$flag <- c(trim = file.path(cfg$project, "flags", "trim"))
  writeLines(c("BioProject,study_accession,ScientificName,Run",
               paste0("PRJNA1,GSE123,Homo sapiens,SRR", 1:3)), cfg$complete_metadata)
  folders <- file.path(cfg$config["bam"], c("", presets[-1]), base_id)
  files <- cbind(data = file.path(folders, "result"),
                 csv = file.path(cfg$config["exp"], paste0(ids, ".csv")),
                 flag = file.path(cfg$flag, paste0(ids, ".rds")),
                 sample = file.path(cfg$project, "sample_flags", "trim", ids, "SRR1.rds"),
                 unique = file.path(cfg$project, "sample_flags", "trim_unique", ids, "SRR1.rds"),
                 error = file.path(cfg$error_dir, paste0(ids, ".rds")))
  for (d in unique(dirname(files))) dir.create(d, recursive = TRUE)
  stopifnot(all(file.create(files)))
  list(cfg = cfg, folders = folders, files = files, root = root)
}

for (i in seq_along(ids)) test_that(paste("plan and reset", presets[i]), {
  f <- fixture(i)
  target <- i
  plan <- study_list_plan("PRJNA1", f$cfg)$plan
  expect_identical(plan$experiment, ids[target])
  expect_identical(plan$runs, 3L)
  expect_true(plan$folder_exists)
  expect_identical(plan$flags_set, 1L)
  expect_false(dir.exists(f$cfg$config["fastq"]))
  suppressMessages(study_list_reset(f$cfg, plan$experiment))
  expect_identical(dir.exists(f$folders), seq_along(ids) != target)
  expect_false(any(file.exists(f$files[target, ])))
  expect_true(all(file.exists(f$files[-target, ])))
  expect_true(endsWith(list.files(file.path(f$cfg$error_dir, "resolved")), paste0(ids[target], ".rds")))
})

test_that("mismatched and unsafe batches leave all artifacts intact", {
  for (i in seq_along(ids)) {
    f <- fixture(i)
    for (bad in ids[-i])
      expect_error(study_list_reset(f$cfg, c(ids[i], bad)), "modality")
    for (bad in c("../bad", "*", ".", "", NA_character_))
      expect_error(study_list_reset(f$cfg, bad), "Unsafe")
    expect_true(all(file.exists(f$files)))
  }
})
test_that("missing targets stay absent and symlinks are refused", {
  f <- fixture(3)
  unlink(dirname(f$folders[3]), recursive = TRUE)
  p <- study_list_plan("PRJNA1", f$cfg)$plan
  expect_false(p$folder_exists)
  suppressMessages(study_list_reset(f$cfg, ids[3]))
  expect_false(dir.exists(dirname(f$folders[3])))
  expect_true(file.symlink(f$cfg$config["bam"], dirname(f$folders[3])))
  expect_error(study_list_reset(f$cfg, ids[3]), "modality")
  expect_true(all(file.exists(f$files[1, ])))
})
