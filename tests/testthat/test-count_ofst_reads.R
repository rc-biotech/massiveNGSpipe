# RNA read counts from OFST files in row chunks (count_ofst_reads) and the RNA master count path (D00b, 2026-12-02):
# chunked sums must equal ORFik's whole-library countOverlapsW(weight = "score"); RNA masters count reads, RFP masters
# keep counting their P-site covRle.

template_rna <- function() { df <- ORFik::ORFik.template.experiment(); df[df$libtype == "RNA", ] }

test_that("count_ofst_reads(): chunked counts equal countOverlapsW on the whole library (values, type, names)", {
  df <- template_rna()
  src <- ORFik::filepath(df, "ofst")
  skip_if_not(all(file.exists(src)), "ORFik template ofst files not available")
  txdb <- ORFik::loadTxdb(df)
  ranges <- list(mrna = ORFik::loadRegion(txdb, "mrna"), cds = ORFik::loadRegion(txdb, "cds"),
                 leaders = ORFik::loadRegion(txdb, "leaders"), trailers = ORFik::loadRegion(txdb, "trailers"))
  style <- GenomeInfoDb::seqinfo(df)
  root <- withr::local_tempdir()
  for (f in src) {
    lib <- ORFik::fimport(f, chrStyle = style)
    w <- if ("score" %in% colnames(S4Vectors::mcols(lib))) "score" else NULL
    ref <- lapply(ranges, function(x) ORFik::countOverlapsW(x, lib, weight = w))
    expect_gt(sum(ref$mrna), 0)
    n <- fst::metadata_fst(f)$nrOfRows
    for (chunk in c(n + 1, ceiling(n / 3), 997)) {
      expect_identical(count_ofst_reads(f, ranges, chrStyle = style, chunk_rows = chunk), ref)
    }
    expect_identical(count_ofst_reads(f, ranges, chrStyle = style, chunk_rows = 1000,
                                      chunk_BPPARAM = BiocParallel::MulticoreParam(2)), ref)
    # unweighted file (score column dropped): integer read counts
    d <- fst::read_fst(f); d$score <- NULL
    f2 <- file.path(root, basename(f)); fst::write_fst(d, f2)
    lib2 <- ORFik::fimport(f2, chrStyle = style)
    ref2 <- lapply(ranges, function(x) ORFik::countOverlapsW(x, lib2))
    got2 <- count_ofst_reads(f2, ranges, chrStyle = style, chunk_rows = 1500)
    expect_identical(got2, ref2)
    expect_type(got2$mrna, "integer")
  }
})

test_that("count_regions_by_library(lib.type = 'ofst') with chunks equals ORFik::countTable_regions(lib.type = 'ofst')", {
  df <- template_rna()
  skip_if_not(all(file.exists(ORFik::filepath(df, "ofst"))), "ORFik template ofst files not available")
  root <- withr::local_tempdir()
  ref <- ORFik::countTable_regions(df, out.dir = NULL, lib.type = "ofst", BPPARAM = BiocParallel::SerialParam())
  withr::local_options(massiveNGSpipe.count_chunk_rows = 1234)
  got <- count_regions_by_library(df, out.dir = root, lib.type = "ofst")
  for (r in names(ref)) {
    expect_identical(SummarizedExperiment::assay(got[[r]]), SummarizedExperiment::assay(ref[[r]]))
    expect_identical(got[[r]], ref[[r]])
  }
  expect_true(all(file.exists(file.path(root, "QC_STATS", paste0("countTable_", names(ref), ".qs")))))
})

test_that("make_additional_formats_internal(): RNA masters count reads (ofst), RFP masters count the covRle", {
  calls <- list()
  local_mocked_bindings(
    derive_master_formats = function(df) FALSE, make_point_covrle = function(df) TRUE,
    convert_to_covRleList = function(df) invisible(NULL), master_bigwig = function(df, parallel) invisible(NULL),
    count_regions_by_library = function(df, lib.type, chunk_BPPARAM, ...) {
      calls[[length(calls) + 1]] <<- list(fun = "count_regions_by_library", lib.type = lib.type); invisible(NULL) },
    .package = "massiveNGSpipe")
  ns <- asNamespace("ORFik"); old <- get("countTable_regions", ns)
  unlockBinding("countTable_regions", ns)
  assign("countTable_regions", function(df, lib.type, ...) {
    calls[[length(calls) + 1]] <<- list(fun = "countTable_regions", lib.type = lib.type); invisible(NULL) }, ns)
  lockBinding("countTable_regions", ns)
  withr::defer({ unlockBinding("countTable_regions", ns); assign("countTable_regions", old, ns); lockBinding("countTable_regions", ns) })
  df <- ORFik::ORFik.template.experiment()
  suppressWarnings(make_additional_formats_internal(df[df$libtype == "RNA", ][1, ], parallel = FALSE))
  suppressWarnings(make_additional_formats_internal(df[df$libtype == "RFP", ][1, ], parallel = FALSE))
  got <- data.table::rbindlist(calls)
  expect_identical(got$fun, c("count_regions_by_library", "countTable_regions"))
  expect_identical(got$lib.type, c("ofst", "cov"))
})
