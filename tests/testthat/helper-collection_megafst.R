# Unit tests for R/collection_megafst.R on small synthetic covRle libraries (no production data).
# Reference values come from the original page writer save_coverage_tiles().

fake_covrle_files <- function(dir, runs, lens = c(chrA = 5500L, chrB = 2300L), seed = 1) {
  set.seed(seed)
  vapply(runs, function(run) {
    mk <- function() IRanges::RleList(lapply(lens, function(L) {
      S4Vectors::Rle(as.numeric(stats::rpois(L, 0.3) * sample(c(0, 1, 3), L, replace = TRUE)))
    }), compress = FALSE)
    path <- file.path(dir, paste0(run, ".covqs"))
    qs2::qs_save(ORFik::covRle(mk(), mk()), path)
    path
  }, character(1))
}

fake_seqinfo <- function(lens = c(chrA = 5500L, chrB = 2300L)) GenomeInfoDb::Seqinfo(names(lens), lens)

read_pages <- function(dir) {
  idx <- fst::read_fst(file.path(dir, "coverage_index.fst"), as.data.table = TRUE)
  files <- file.path(dir, basename(c(idx$file_forward, idx$file_reverse)))
  stats::setNames(lapply(files, fst::read_fst, as.data.table = TRUE), basename(files))
}

legacy_pages <- function(cov, runs, si, dir, tile) {
  dir.create(dir, showWarnings = FALSE)
  covs <- lapply(cov, ORFik:::read_RDSQS)
  fp <- file.path(dir, c("fwd.qs", "rev.qs"))
  fl <- lapply(covs, ORFik::f); attr(fl, "strand") <- "+"; qs2::qs_save(fl, fp[1])
  rl <- lapply(covs, ORFik::r); attr(rl, "strand") <- "-"; qs2::qs_save(rl, fp[2])
  pt <- megafst_page_table(si, tile, dir); chrs <- unique(pt$chr)
  for (p in fp) save_coverage_tiles(p, chrs, GenomeInfoDb::seqlengths(si)[chrs], dir, tile, runs,
                                    verbose = FALSE, remake = TRUE, BPPARAM = NULL)
  fst::write_fst(pt, file.path(dir, "coverage_index.fst"))
  read_pages(dir)
}

