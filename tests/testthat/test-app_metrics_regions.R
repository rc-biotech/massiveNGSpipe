library(data.table)

# A collection folder with the three totals files; names and order as given
local_totals <- function(runs, cds, leaders, trailers, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env); dir.create(file.path(dir, "QC_STATS"))
  x <- list(cds = cds, leaders = leaders, trailers = trailers)
  for (r in names(x)) saveRDS(x[[r]], file.path(dir, "QC_STATS", paste0("totalCounts_", r, ".rds")))
  list(dir = dir, runs = runs, name = "all_samples-Test")
}
runs <- c("SRR3", "SRR1", "SRR2")
cds <- c(SRR3 = 300, SRR1 = 100, SRR2 = 200); leaders <- c(SRR3 = 30, SRR1 = 20, SRR2 = 10); trailers <- c(SRR3 = 3, SRR1 = 2, SRR2 = 1)

test_that("totals in collection order give the table of the lookup by position", {
  got <- app_metrics_regions(local_totals(runs, cds, leaders, trailers))
  ratio <- function(a, b) log2((unname(a) + 1) / (unname(b) + 1))
  expect_identical(got, data.table(Run = runs, cds_reads = unname(cds), log2_leader_cds = ratio(leaders, cds), log2_trailer_cds = ratio(trailers, cds)))
})

test_that("another order in one or all files gives the same table", {
  want <- app_metrics_regions(local_totals(runs, cds, leaders, trailers))
  expect_identical(app_metrics_regions(local_totals(runs, rev(cds), leaders, trailers)), want)
  expect_identical(app_metrics_regions(local_totals(runs, cds[c(2, 3, 1)], rev(leaders), trailers[c(3, 1, 2)])), want)
  expect_identical(app_metrics_regions(local_totals(runs, as.integer(rev(cds)) |> setNames(names(rev(cds))), leaders, trailers)), want)
})

test_that("missing, duplicated and absent names leave the region metrics out with the file named", {
  bad <- list(missing = cds[-1], other = setNames(cds, c("SRR3", "SRR1", "SRR9")), duplicated = setNames(cds, c("SRR3", "SRR1", "SRR1")), absent = unname(cds))
  for (b in bad) {
    expect_warning(x <- app_metrics_regions(local_totals(runs, b, leaders, trailers)), "every Run \\(cds\\)"); expect_null(x)
    expect_warning(x <- app_metrics_regions(local_totals(runs, cds, leaders, b)), "every Run \\(trailers\\)"); expect_null(x)
  }
  expect_warning(x <- app_metrics_regions(local_totals(c("SRR3", "SRR3", "SRR1"), cds, leaders, trailers)), "every Run"); expect_null(x)
})

test_that("a removed Run that is still in the totals does not shift the others", {
  x <- app_metrics_regions(local_totals(c("SRR3", "SRR2"), cds, leaders, trailers))
  expect_identical(x$cds_reads, c(300, 200))
})

test_that("the totals step writes names that are Run ids, in column order", {
  se <- SummarizedExperiment::SummarizedExperiment(matrix(1:6, 2, dimnames = list(c("a", "b"), c("RFP_r1", "RFP_r2", "RFP_r1"))), colData = S4Vectors::DataFrame(Run = runs))
  expect_identical(collection_total_counts(se), c(SRR3 = 3, SRR1 = 7, SRR2 = 11))
})
