test_that("merge_filter opts in only over-cap RNA masters", {
  root <- tempfile("mf-"); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  p <- file.path(root, "a.ofst")
  fst::write_fst(data.table::data.table(seqnames = "1", start = 1:10, strand = "+", cigar = "5M", score = 1L), p)
  mf <- list(filter_method = "fold", remove_softclips = TRUE, fold_engine = "units", scratch = file.path(root, "ssd"))
  expect_identical(suppressMessages(massiveNGSpipe:::merge_filter_args(NULL, "RNA", p, "all", root)), list())
  expect_identical(suppressMessages(massiveNGSpipe:::merge_filter_args(mf, "RFP", p, "all", root)), list())
  expect_identical(suppressMessages(massiveNGSpipe:::merge_filter_args(mf, "RNA", p, "all", root)), list())   # under cap
  x <- suppressMessages(massiveNGSpipe:::merge_filter_args(mf, "RNA", p, "all", root, cap = 5))
  expect_equal(x$filter_method, "fold"); expect_true(x$remove_softclips); expect_equal(x$fold_engine, "units")
  expect_equal(x$filter_tmpdir, file.path(root, "ssd", "all")); expect_equal(x$filter_fallback_dir, root)
  expect_true(dir.exists(x$filter_tmpdir))
  expect_error(massiveNGSpipe:::merge_filter_args(c(mf, list(bogus = 1)), "RNA", p, "all", root, cap = 5), "unknown")
})
