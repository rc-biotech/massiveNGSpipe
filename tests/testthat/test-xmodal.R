x_path <- function(base, p) file.path(base, p, "next_round_manual.csv")
x_fixture <- function() {
  base <- tempfile()
  for (family in c("online", "local")) {
    for (p in x_projects(family)) {
      dir.create(file.path(base, p), recursive = TRUE)
      fwrite(data.table(Run = p, BioProject = "P", KEEP = FALSE, LIBRARYTYPE = "RNA",
                        COMMENT = "original"), x_path(base, p))
    }
  }
  base
}

test_that("physical membership includes FALSE rows in every direction within each family", {
  base <- x_fixture()
  for (family in c("online", "local")) {
    for (dest in x_projects(family)) {
      for (src in setdiff(x_projects(family), dest)) {
        input <- data.table(Run = c(src, dest, "new"), BioProject = "P")
        expect_message(out <- x_filter(input, dest, base, FALSE, refresh = FALSE),
                       paste0("source=", src, " target=", dest))
        expect_identical(out$Run, "new")
      }
    }
  }
  expect_equal(nrow(x_filter(data.table(Run = "local_pipeline_RNA"), "NGS_pipeline", base, FALSE)), 1L)
})

test_that("target blacklist distinguishes run and study and preserves existing annotations", {
  base <- x_fixture()
  p <- "NGS_pipeline"
  fwrite(data.table(id = c("P", "Q"), run_id = c("bad", ""), reason = c("wrong", "all")),
         file.path(base, p, "BLACKLIST.csv"))
  input <- data.table(Run = c("bad", "good", "other", "good"), BioProject = c("P","P","Q","P"))
  expect_message(out <- modality_append(p, input, base, FALSE), "wrong")
  expect_identical(out$Run, c(p, "good"))
  expect_identical(out$COMMENT[1], "original")
  expect_message(modality_write(p, rbindlist(list(out, data.table(Run = "NGS_pipeline_other")),
                                             fill = TRUE), base, FALSE), "already present")
  expect_identical(modality_read(p, base, FALSE)$Run, out$Run)
})

test_that("commit bypasses same-size same-time cache, missing and corrupt sources fail closed", {
  base <- x_fixture()
  src <- "NGS_pipeline_RNA"
  dest <- "NGS_pipeline"
  path <- x_path(base, src)
  old <- file.mtime(path)
  input <- data.table(Run = "NGS_pipeline_NEW")
  expect_equal(nrow(x_filter(input, dest, base, FALSE, refresh = FALSE)), 1L)
  writeLines(sub(src, input$Run, readLines(path)), path)
  Sys.setFileTime(path, old)
  expect_message(modality_append(dest, input, base, FALSE), "already present")
  expect_identical(modality_read(dest, base, FALSE)$Run, dest)
  fwrite(data.table(broken = 1), path)
  expect_error(modality_append(dest, input, base, FALSE), "invalid Run")
  unlink(path)
  expect_error(modality_append(dest, input, base, FALSE), "Missing metadata")
})

test_that("only planned transfers bypass the matching source, never blacklist or a third owner", {
  base <- x_fixture()
  src <- "NGS_pipeline"
  dest <- "NGS_pipeline_RNA"
  rows <- modality_read(src, base, FALSE)
  expect_message(modality_append(dest, rows, base, FALSE), "already present")
  apply_move <- function() suppressMessages(sync_modalities("online", base, runs = src,
                                                           dry_run = FALSE, use_google = FALSE))
  bl <- file.path(base, dest, "BLACKLIST.csv")
  fwrite(data.table(id = "P", run_id = src), bl)
  expect_false(apply_move()$applied)
  unlink(bl)
  other <- x_path(base, "NGS_pipeline_other")
  fwrite(rows, other)
  expect_false(apply_move()$applied)
  fwrite(rows[0], other)
  expect_true(apply_move()$applied)
  expect_equal(nrow(modality_read(src, base, FALSE)), 0L)
  expect_identical(modality_read(dest, base, FALSE)$Run, c(dest, src))
})

test_that("a competing commit invalidates a staged candidate", {
  base <- x_fixture()
  rows <- data.table(Run = "race", LIBRARYTYPE = "RNA")
  first <- "NGS_pipeline"
  second <- "NGS_pipeline_RNA"
  staged <- x_filter(rows, second, base, FALSE, refresh = FALSE)
  suppressMessages(modality_append(first, rows, base, FALSE))
  expect_message(modality_append(second, staged, base, FALSE), "source=NGS_pipeline ")
  expect_identical(modality_read(second, base, FALSE)$Run, second)
  fake <- data.table(Run = "race", from = first, to = second, action = "move", LIBRARYTYPE = "RNA")
  expect_error(modality_append(second, rows, base, FALSE, fake), "Unapproved transfer")
})

test_that("live reads override mirrors and API failures abort writes", {
  base <- x_fixture()
  p <- "NGS_pipeline"
  broken <- FALSE
  testthat::local_mocked_bindings(
    modality_url = function(project, base_dir) project,
    read_sheet_safe = function(google_url) {
      if (broken) stop("offline")
      data.table(Run = paste0(google_url, "-live"))
    })
  input <- data.table(Run = c("NGS_pipeline_RNA-live", "NGS_pipeline_RNA"))
  expect_message(out <- x_filter(input, p, base, TRUE), "already present")
  expect_identical(out$Run, "NGS_pipeline_RNA")
  broken <- TRUE
  expect_error(modality_append(p, input, base, TRUE), "offline")
})

test_that("discovery merges eligible Runs of an already represented study and species", {
  base <- x_fixture()
  p <- "NGS_pipeline"
  config <- list(project = file.path(base, p), temp_metadata = x_path(base, p))
  existing <- data.table(Run = p, BioProject = "P", study_accession = "P", ScientificName = "species")
  fwrite(existing, config$temp_metadata)
  candidates <- existing[rep(1L, 3)]
  candidates[, Run := c(p, "NGS_pipeline_RNA", "eligible")]
  testthat::local_mocked_bindings(
    pipeline_metadata = function(...) copy(candidates),
    pipeline_metadata_filter = function(x, ...) x,
    pipeline_metadata_annotate = identity,
    organism_names_check = function(x, ...) x)
  expect_message(add_new_data("P", config, open_editor = FALSE, organism_name_cleanup = FALSE),
                 "source=NGS_pipeline_RNA")
  expect_identical(modality_read(p, base, FALSE)$Run, c(p, "eligible"))
  fwrite(data.table(id = "GSE1"), file.path(config$project, "BLACKLIST.csv"))
  expect_error(add_new_data("GSE1", config), "blacklist")
})
