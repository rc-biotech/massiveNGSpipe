# RNA count tables must be read counts (score-weighted ofst), not sums of full-read base coverage (2026-12-02: the
# pcounts step counted RNA covRle, giving 70-280x the reads). RFP keeps counting its P-site covRle.
# Self-contained: ORFik's template experiment (4 RNA ofst libraries) with synthetic whole-chromosome regions.

rna_template <- function() {
  df <- ORFik::ORFik.template.experiment()
  df[df$libtype == "RNA", ]
}

replace_orfik_binding <- function(name, value, env = parent.frame()) {
  ns <- asNamespace("ORFik"); old <- get(name, ns)
  unlockBinding(name, ns); assign(name, value, ns); lockBinding(name, ns)
  withr::defer({ unlockBinding(name, ns); assign(name, old, ns); lockBinding(name, ns) }, envir = env)
  invisible(old)
}

# One region per chromosome and strand covering the whole chromosome: every stranded read overlaps exactly one region
whole_genome_regions <- function(df) {
  si <- GenomeInfoDb::seqinfo(df)
  len <- GenomeInfoDb::seqlengths(si); len <- len[!is.na(len)]
  gr <- c(GenomicRanges::GRanges(names(len), IRanges::IRanges(1, len), strand = "+"),
          GenomicRanges::GRanges(names(len), IRanges::IRanges(1, len), strand = "-"))
  grl <- GenomicRanges::split(gr, seq_along(gr)); names(grl) <- paste0("region_", seq_along(gr))
  grl
}

test_that("pcounts_lib_type(): RNA counts reads (ofst), RFP counts P-site coverage, count_unit.rds overrides", {
  df <- ORFik::ORFik.template.experiment()
  expect_identical(pcounts_lib_type(df[df$libtype == "RNA", ]), "ofst")
  expect_identical(pcounts_lib_type(df[df$libtype == "RFP", ]), "cov")
  rna <- df[df$libtype == "RNA", ]
  # override file in a temp library folder (never write into the ORFik install that holds the template)
  root <- withr::local_tempdir()
  expect_identical(pcounts_lib_type(rna, lib_folder = root), "ofst")
  dir.create(file.path(root, ".rna_strand"))
  saveRDS(list(lib_type = "cov"), file.path(root, ".rna_strand", "count_unit.rds"))
  expect_identical(pcounts_lib_type(rna, lib_folder = root), "cov")
})

test_that("pipeline_count_table_psites() dispatches RNA to ofst and RFP (unchanged) to cov, both mapper branches", {
  df <- ORFik::ORFik.template.experiment()
  calls <- list()
  local_mocked_bindings(
    step_is_next_not_done = function(...) TRUE, set_flag = function(...) invisible(TRUE),
    bpparam_from_config = function(...) BiocParallel::SerialParam(),
    count_regions_by_library = function(d, BPPARAM, count_cache, lib.type) {
      calls[[length(calls) + 1]] <<- list(libtype = unique(d$libtype), unique = ORFik::uniqueMappers(d), lib.type = lib.type)
      invisible(NULL)
    })
  config <- list(all_mappers = TRUE, split_unique_mappers = TRUE)
  # (remove.experiments() warns about libraries never loaded into the environment: irrelevant here)
  suppressWarnings(pipeline_count_table_psites(list(df[df$libtype == "RFP", ], df[df$libtype == "RNA", ]), config))
  got <- data.table::rbindlist(calls)
  expect_identical(got$libtype, c("RFP", "RFP", "RNA", "RNA"))
  expect_identical(got$unique, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(got$lib.type, c("cov", "cov", "ofst", "ofst"))
})

test_that("RNA count-table column sums equal the libraries' score-weighted read totals (all and unique branches)", {
  df <- rna_template()
  src <- ORFik::filepath(df, "ofst")
  skip_if_not(all(file.exists(src)), "ORFik template ofst files not available")
  root <- withr::local_tempdir()
  # unique branch: synthetic subset files (every second collapsed read) with their own totals
  uniq <- file.path(root, "unique", basename(src)); dir.create(dirname(uniq[1]))
  for (i in seq_along(src)) {
    x <- ORFik::fimport(src[i]); ORFik::export.ofst(x[seq(1, length(x), by = 2)], uniq[i])
  }
  orig_fp <- replace_orfik_binding("filepath", function(df, type, ...) {
    if (identical(type, "ofst")) return(if (ORFik::uniqueMappers(df)) uniq else src)
    stop("unexpected type ", type)
  })
  regions <- whole_genome_regions(df)
  replace_orfik_binding("loadRegionCustom", function(...) regions)
  for (um in c(FALSE, TRUE)) {
    d <- df; ORFik::uniqueMappers(d) <- um
    files <- if (um) uniq else src
    totals <- vapply(files, function(f) { x <- ORFik::fimport(f); sc <- S4Vectors::mcols(x)$score
      if (is.null(sc)) length(x) else sum(sc) }, numeric(1))
    out <- file.path(root, paste0("out_", um))
    res <- count_regions_by_library(d, out.dir = out, regions = "mrna", lib.type = "ofst",
                                    BPPARAM = BiocParallel::SerialParam())
    cs <- colSums(SummarizedExperiment::assay(res$mrna))
    expect_equal(unname(cs), unname(totals))
    written <- qs2::qs_read(file.path(out, "QC_STATS", "countTable_mrna.qs"))
    expect_identical(written, res$mrna)
    # the old unit (full-read base coverage of the same reads) is far larger: not what we count
    cov <- lapply(files, function(f) { x <- ORFik::fimport(f); w <- S4Vectors::mcols(x)$score
      sum(as.numeric(GenomicRanges::width(x)) * (if (is.null(w)) 1 else w)) })
    expect_true(all(unlist(cov) > 1.5 * totals))
  }
})

test_that("ofst counting by library is identical to ORFik::countTable_regions(lib.type = 'ofst') on real transcripts", {
  df <- rna_template()
  skip_if_not(all(file.exists(ORFik::filepath(df, "ofst"))), "ORFik template ofst files not available")
  a <- count_regions_by_library(df, out.dir = withr::local_tempdir(), lib.type = "ofst",
                                BPPARAM = BiocParallel::SerialParam())
  b <- ORFik::countTable_regions(df, out.dir = withr::local_tempdir(), lib.type = "ofst", forceRemake = TRUE,
                                 BPPARAM = BiocParallel::SerialParam())
  for (r in names(a)) expect_equal(SummarizedExperiment::assay(a[[r]]), SummarizedExperiment::assay(b[[r]]),
                                   ignore_attr = TRUE)
})
