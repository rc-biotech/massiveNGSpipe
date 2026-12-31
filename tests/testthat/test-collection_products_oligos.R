# Collection product "depletion_oligos": caches, skips and equality with the direct function on a tiny synthetic collection.

oligo_star <- function() getOption("massiveNGSpipe.star_binary", c(unname(Sys.which("STAR")),
  path.expand("~/bin/STAR-2.7.4a/bin/Linux_x86_64/STAR"))[c(nzchar(Sys.which("STAR")), TRUE)][1])

oligo_fixture_library <- function(study_dir, run, seqs, counts, passed = 2 * sum(counts)) {
  tdir <- file.path(study_dir, "trim"); dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
  con <- gzfile(file.path(tdir, paste0("collapsed_trimmed_", run, ".fasta.gz")), "w")
  writeLines(paste0(">seq", seq_along(seqs), "_x", counts, "\n", seqs), con); close(con)
  jsonlite::write_json(list(summary = list(before_filtering = list(total_reads = passed + 100), after_filtering = list(total_reads = passed)),
                            filtering_result = list(adapter_dimer_reads = 10, too_short_reads = 90),
                            adapter_cutting = list(adapter_trimmed_reads = passed, read1_adapter_sequence = "CTGTAGGCACCATCAAT")),
                       file.path(tdir, paste0("report_", run, ".json")), auto_unbox = TRUE)
}

oligo_fixture <- function(env = parent.frame()) {
  star <- oligo_star()
  testthat::skip_if_not(file.exists(star), "STAR not available")
  root <- withr::local_tempdir(.local_envir = env)
  set.seed(4); rnd <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  rrna <- c("18S_a" = rnd(1800), "25S_a" = rnd(3300))
  ref <- file.path(root, "references", "testus_fungus"); dir.create(ref, recursive = TRUE)
  writeLines(paste0(">", names(rrna), "\n", rrna), file.path(ref, "rRNA.fasta"))
  piece <- function(i, from, w = 30) substring(rrna[[i]], from, from + w - 1)
  other <- c(rnd(28), rnd(31))
  runs <- paste0("SRR7000", 1:4); study <- c("S1-testus_fungus", "S1-testus_fungus", "S2-testus_fungus", "S2-testus_fungus")
  for (k in 1:4) oligo_fixture_library(file.path(root, study[k]), runs[k],
    c(piece(1, 100), piece(1, 101), piece(2, 500 + 10 * k), other[1], other[2], rnd(29)), c(500, 200, 100 * k, 90, 80, 3))
  data.table::fwrite(data.table::data.table(id = runs[1:2], barcode5p_size = 0, barcode3p_size = 0),
                     file.path(root, study[1], "trim", "adapter_barcode_table.csv"))
  dir <- file.path(root, "all_samples-Testus_fungus"); dir.create(dir)
  withr::local_options(massiveNGSpipe.oligo_ref_dir = file.path(root, "references"), massiveNGSpipe.star_binary = star,
                       massiveNGSpipe.oligo_workers = 1L, massiveNGSpipe.oligo_threads = 1L,
                       massiveNGSpipe.oligo_cache_dir = file.path(root, "cache"), .local_envir = env)
  ctx <- collection_product_context(dir = dir, runs = runs, study = study, organism = "Testus fungus")
  list(root = root, ctx = ctx, dir = dir, ref = ref, runs = runs, study = study, piece = piece, star = star, rrna = rrna)
}
oligo_run <- function(ctx, ...) suppressMessages(collection_products_update(ctx, products = "depletion_oligos", ...))
oligo_read <- function(dir) sapply(grep("csv$", massiveNGSpipe:::OLIGO_FILES, value = TRUE), function(f)
  data.table::fread(file.path(dir, "QC", f)), simplify = FALSE)
oligo_man <- function(dir) jsonlite::read_json(file.path(dir, "QC", "oligo_candidates_manifest.json"))
oligo_direct <- function(x, out, ctx = x$ctx) {
  o <- suppressMessages(massiveNGSpipe:::oligo_candidates_build(massiveNGSpipe:::oligo_ctx_libraries(ctx), ctx$name, ctx$organism,
    work_dir = file.path(out, "ref"), tmp_dir = file.path(out, "tmp"), threads = 1L, star = x$star))
  dir.create(file.path(out, "QC"), recursive = TRUE)
  massiveNGSpipe:::oligo_write_tables(o, stats::setNames(file.path(out, "QC", massiveNGSpipe:::OLIGO_FILES), names(massiveNGSpipe:::OLIGO_FILES)))
  oligo_read(out)
}

test_that("build equals the direct function, second run is a fresh skip that reads nothing", {
  x <- oligo_fixture()
  dry <- oligo_run(x$ctx, dry_run = TRUE)
  expect_equal(dry$status, "stale"); expect_true(is.finite(dry$seconds)); expect_false(dir.exists(file.path(x$dir, "QC")))
  res <- oligo_run(x$ctx)
  expect_equal(res$status, "built")
  expect_true(all(file.exists(file.path(x$dir, "QC", massiveNGSpipe:::OLIGO_FILES))))
  expect_equal(oligo_read(x$dir), oligo_direct(x, file.path(x$root, "direct")))
  p <- oligo_read(x$dir)$oligo_rrna_peaks
  expect_equal(p$class[1], "18S"); expect_equal(p$seed_start[1], 100L); expect_equal(p$n_libraries[1], 4L)
  m <- oligo_man(x$dir)
  expect_equal(m$libraries_read, 4L); expect_equal(m$rrna_reference_kind, "gtf_rRNA_fasta")
  expect_setequal(names(m$rrna_classes), c("18S", "25S/28S")); expect_length(m$rrna_missing, 0L)
  unlink(file.path(x$root, "cache"), recursive = TRUE)   # a fresh product does not need its cache
  before <- file.mtime(file.path(x$dir, "QC", "oligo_rrna_peaks.csv"))
  expect_equal(oligo_run(x$ctx)$status, "fresh")
  expect_equal(file.mtime(file.path(x$dir, "QC", "oligo_rrna_peaks.csv")), before)
  expect_false(dir.exists(file.path(x$root, "cache")))
})

test_that("a changed, a new and a removed library cost only themselves", {
  x <- oligo_fixture()
  oligo_run(x$ctx)
  # changed
  oligo_fixture_library(file.path(x$root, x$study[3]), x$runs[3], c(x$piece(1, 100), x$piece(2, 900)), c(400, 300))
  expect_match(oligo_run(x$ctx, dry_run = TRUE)$reason, "changed")
  expect_equal(oligo_run(x$ctx)$status, "built")
  m <- oligo_man(x$dir); expect_equal(m$libraries_read, 1L); expect_equal(m$sequences_aligned, 1L)
  expect_equal(oligo_read(x$dir), oligo_direct(x, file.path(x$root, "d1")))
  # new library in the collection
  oligo_fixture_library(file.path(x$root, "S3-testus_fungus"), "SRR70009", c(x$piece(1, 100), x$piece(2, 1500)), c(40, 30))
  ctx <- collection_product_context(dir = x$dir, runs = c(x$runs, "SRR70009"), study = c(x$study, "S3-testus_fungus"), organism = "Testus fungus")
  r <- oligo_run(ctx); expect_equal(r$status, "built"); expect_equal(r$reason, "libraries changed")
  expect_equal(oligo_man(x$dir)$libraries_read, 1L)
  expect_equal(oligo_read(x$dir), oligo_direct(x, file.path(x$root, "d2"), ctx))
  # removed library
  ctx <- collection_product_context(dir = x$dir, runs = x$runs[-1], study = x$study[-1], organism = "Testus fungus")
  expect_equal(oligo_run(ctx)$status, "built")
  expect_equal(oligo_man(x$dir)$libraries_read, 0L); expect_equal(oligo_man(x$dir)$sequences_aligned, 0L)
  expect_false(x$runs[1] %in% oligo_read(x$dir)$oligo_technical_by_library$Run)
  expect_equal(oligo_read(x$dir), oligo_direct(x, file.path(x$root, "d3"), ctx))
})

test_that("a collapsed file that appears later makes that library stale; a deleted one keeps the stored sequences", {
  x <- oligo_fixture()
  f <- file.path(x$root, x$study[4], "trim", paste0("collapsed_trimmed_", x$runs[4], ".fasta.gz"))
  file.rename(f, file.path(x$root, "away.gz"))
  oligo_run(x$ctx)
  expect_equal(oligo_man(x$dir)$libraries_with_collapsed, 3L)
  file.rename(file.path(x$root, "away.gz"), f)
  r <- oligo_run(x$ctx)
  expect_equal(r$status, "built"); expect_match(r$reason, "input set changed \\(\\+1")
  m <- oligo_man(x$dir); expect_equal(m$libraries_read, 1L); expect_equal(m$libraries_with_collapsed, 4L)
  full <- oligo_read(x$dir)
  file.remove(f)
  expect_equal(oligo_run(x$ctx)$status, "built")
  expect_equal(oligo_man(x$dir)$libraries_kept_after_file_removal, 1L)
  expect_equal(oligo_read(x$dir), full)
})

test_that("an excluded Run is neither read nor taken from the cache, and is named in the manifest", {
  x <- oligo_fixture(); oligo_run(x$ctx); full <- oligo_read(x$dir)
  f <- file.path(x$root, x$study[4], "trim", paste0("collapsed_trimmed_", x$runs[4], ".fasta.gz"))
  without <- collection_product_context(dir = x$dir, runs = x$runs[-4], study = x$study[-4], organism = "Testus fungus")
  expected <- oligo_direct(x, file.path(x$root, "d1"), without)
  withr::local_options(massiveNGSpipe.oligo_exclude_runs = c(x$runs[4], "SRR99999"))   # a Run of another collection is allowed
  expect_equal(oligo_run(x$ctx, dry_run = TRUE)$reason, "parameters changed")
  expect_equal(oligo_run(x$ctx)$status, "built")
  expect_equal(oligo_read(x$dir), expected)
  expect_false(any(vapply(oligo_read(x$dir), function(d) x$runs[4] %in% d$Run, NA)))
  m <- oligo_man(x$dir); expect_equal(m$runs_excluded, list(x$runs[4])); expect_equal(m$libraries, 3L)
  expect_equal(oligo_run(x$ctx)$status, "fresh")
  # its file is gone too: the stored sequences are still there, but are not used
  file.rename(f, file.path(x$root, "away.gz"))
  oligo_run(x$ctx, force = TRUE)
  expect_equal(oligo_read(x$dir), expected); expect_equal(oligo_man(x$dir)$libraries_kept_after_file_removal, 0L)
  # no longer excluded: back from the cache, nothing is read
  withr::local_options(massiveNGSpipe.oligo_exclude_runs = NULL)
  expect_equal(oligo_run(x$ctx)$status, "built")
  expect_equal(oligo_read(x$dir), full); m <- oligo_man(x$dir)
  expect_equal(m$libraries_kept_after_file_removal, 1L); expect_equal(m$libraries_read, 0L); expect_length(m$runs_excluded, 0L)
  # a comment or a study name would exclude nothing: an error, not silence
  for (bad in c("ALL (12 runs, first and last measured)", "PRJNA369543", NA)) {
    withr::local_options(massiveNGSpipe.oligo_exclude_runs = c(x$runs[1], bad))
    r <- tryCatch(oligo_run(x$ctx), error = function(e) data.frame(status = "failed", reason = conditionMessage(e)))
    expect_equal(r$status, "failed"); expect_match(r$reason, "not a Run accession")
  }
  withr::local_options(massiveNGSpipe.oligo_exclude_runs = x$runs)
  r <- oligo_run(x$ctx); expect_equal(r$status, "skipped"); expect_match(r$reason, "every library is excluded")
})

test_that("a collapsed file of another trim is found with the STAR log, counted once, and left out only when asked", {
  x <- oligo_fixture(); s <- file.path(x$root, x$study)
  at <- function(h) as.POSIXct("2026-01-01", tz = "UTC") + 3600 * h
  col <- file.path(s, "trim", paste0("collapsed_trimmed_", x$runs, ".fasta.gz")); rep <- file.path(s, "trim", paste0("report_", x$runs, ".json"))
  log <- function(k, n, h, dir = "LOGS", mate = "") { d <- file.path(s[k], "aligned", dir); dir.create(d, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(d, paste0("collapsed_trimmed_", x$runs[k], mate, "_Log.final.out")); writeLines(c("  Started job |", paste0("   Number of input reads |\t", n)), f); Sys.setFileTime(f, at(h)) }
  Sys.setFileTime(rep, at(1)); Sys.setFileTime(col, at(2))
  log(1, 999, 3)                                     # in order: not counted
  log(2, 6, 1.5)                                     # file newer than the alignment, but the same reads
  Sys.setFileTime(rep[3], at(4)); log(3, 6, 3); log(3, 500, 5, "LOGS_new", "_1")   # trimmed again and aligned again; the newest log counts
  log(4, 700, 1.5)                                   # newer than the alignment and not the same
  chk <- function(...) massiveNGSpipe:::oligo_collapsed_check(...)
  files <- function(k) massiveNGSpipe:::oligo_library_files(s[k], x$runs[c(k, k + 1)])
  expect_equal(chk(s[1], files(1))$state, c("by_date", "same"))
  r <- chk(s[3], files(3)); expect_equal(r$state, c("other_trim", "other_trim")); expect_equal(r$star_input, c(500, 700)); expect_equal(r$sequences, c(6, 6))
  expect_equal(chk(s[3], files(3), count_all = FALSE)$state, c("other_trim", "not_counted"))
  # report: named, still used
  expected <- oligo_direct(x, file.path(x$root, "d1"))
  expect_equal(oligo_run(x$ctx)$status, "built"); expect_equal(oligo_read(x$dir), expected)
  m <- oligo_man(x$dir); expect_equal(vapply(m$runs_old_collapsed, `[[`, "", "run"), x$runs[3]); expect_equal(m$collapsed_check$not_counted, 2L)
  # exclude: left out, as if they were not in the collection
  withr::local_options(massiveNGSpipe.oligo_old_collapsed = "exclude")
  expect_equal(oligo_run(x$ctx)$status, "built")
  expect_equal(oligo_read(x$dir), oligo_direct(x, file.path(x$root, "d2"), collection_product_context(dir = x$dir, runs = x$runs[1:2], study = x$study[1:2], organism = "Testus fungus")))
  m <- oligo_man(x$dir); expect_equal(vapply(m$runs_old_collapsed, `[[`, "", "run"), x$runs[3:4]); expect_equal(m$libraries, 2L)
  expect_equal(oligo_run(x$ctx)$status, "fresh")
  # counted once: the second call does not open a file
  count <- file.path(x$root, "cache", "collapsed_check", paste0(x$study[3], ".csv")); expect_true(file.exists(count))
  testthat::local_mocked_bindings(oligo_count_sequences = function(...) stop("counted again"), .package = "massiveNGSpipe")
  expect_equal(chk(s[3], files(3), count)$state, c("other_trim", "other_trim"))
  # aligned again with the present file: the new log makes the tables stale
  log(3, 6, 6, "LOGS_new", "_1"); expect_equal(oligo_run(x$ctx, dry_run = TRUE)$status, "stale"); oligo_run(x$ctx); expect_equal(oligo_man(x$dir)$libraries, 3L)
  withr::local_options(massiveNGSpipe.oligo_old_collapsed = "off")
  oligo_run(x$ctx); expect_length(oligo_man(x$dir)$runs_old_collapsed, 0L); expect_equal(oligo_read(x$dir), expected)
})

test_that("sequences of a file are counted, a damaged file gives no count", {
  d <- withr::local_tempdir(); g <- file.path(d, "a.gz"); con <- gzfile(g, "w"); writeLines(rep(c(">a", "ACGT"), 5000), con); close(con)
  n <- massiveNGSpipe:::oligo_count_sequences
  expect_equal(n(g), 5000); b <- readBin(g, "raw", 1e6); writeBin(b[seq_len(length(b) - 20)], file.path(d, "b.gz")); expect_true(is.na(n(file.path(d, "b.gz"))))
  writeLines(c(">a", "AC"), file.path(d, "c.fa")); expect_equal(n(file.path(d, "c.fa")), 1); expect_true(is.na(n(file.path(d, "none"))))
})

test_that("changed reference realigns without reading libraries; version and parameters rebuild", {
  x <- oligo_fixture()
  oligo_run(x$ctx)
  fa <- file.path(x$ref, "rRNA.fasta")
  writeLines(c(paste0(">18S_a\nAAAAA", x$rrna[[1]]), paste0(">25S_a\n", x$rrna[[2]])), fa)
  expect_equal(oligo_run(x$ctx)$status, "built")
  m <- oligo_man(x$dir); expect_equal(m$libraries_read, 0L); expect_gt(m$sequences_aligned, 0L)
  expect_equal(oligo_read(x$dir)$oligo_rrna_peaks$seed_start[1], 105L)
  # a better reference that appears later
  qc <- file.path(x$ref, "rrna_qc", "v1"); dir.create(qc, recursive = TRUE)
  file.copy(fa, file.path(qc, "testus_fungus_rRNA_qc_v1.fa"))
  data.table::fwrite(data.table::data.table(seqname = c("18S_a", "25S_a"), class = c("18S", "25S")), file.path(qc, "classes.tsv"), sep = "\t")
  expect_equal(oligo_run(x$ctx)$status, "built"); expect_equal(oligo_man(x$dir)$rrna_reference_kind, "rrna_qc")
  man <- file.path(x$dir, "QC", ".depletion_oligos.manifest.rds")
  old <- readRDS(man); old$version <- "0"; saveRDS(old, man)
  expect_match(oligo_run(x$ctx, dry_run = TRUE)$reason, "version 0")
  r <- oligo_run(x$ctx); expect_equal(r$status, "built"); expect_equal(oligo_man(x$dir)$libraries_read, 0L)
})

test_that("missing reference, no usable library and viruses are skipped with a reason, old tables are kept", {
  x <- oligo_fixture()
  status <- function() jsonlite::read_json(file.path(x$dir, "QC", "oligo_status.json"))
  fa <- file.path(x$ref, "rRNA.fasta"); keep <- readLines(fa)
  file.create(fa)                                               # empty, as for organisms without annotated rRNA
  r <- oligo_run(x$ctx); expect_equal(r$status, "skipped"); expect_match(r$reason, "no rRNA is annotated")
  expect_match(status()$reason, "no rRNA is annotated")
  writeLines(c(">5S_1", strrep("ACGTT", 24)), fa)
  expect_match(oligo_run(x$ctx)$reason, "no nuclear 18S or 25S/28S")
  writeLines(keep, fa)
  expect_equal(oligo_run(x$ctx)$status, "built"); expect_false(file.exists(file.path(x$dir, "QC", "oligo_status.json")))
  file.create(fa); expect_equal(oligo_run(x$ctx)$status, "skipped")
  expect_true(file.exists(file.path(x$dir, "QC", "oligo_rrna_peaks.csv")))
  writeLines(keep, fa)
  ctx <- x$ctx; ctx$organism <- "Testcoronavirus unum"
  expect_match(oligo_run(ctx)$reason, "host cells")
  # no usable library
  empty <- file.path(x$root, "all_samples-Testus_fungus_b"); dir.create(empty)
  ctx <- collection_product_context(dir = empty, runs = "SRR1", study = "S9-testus_fungus", organism = "Testus fungus")
  r <- oligo_run(ctx, dry_run = TRUE); expect_equal(r$status, "skipped"); expect_match(r$reason, "no library has a collapsed read file")
  # more collapsed reads than fastp passed (other trim): found by the builder once, then known without reading
  oligo_fixture_library(file.path(x$root, "S9-testus_fungus"), "SRR1", x$piece(1, 100), 50, passed = 10)
  expect_equal(oligo_run(ctx)$status, "skipped")
  r <- oligo_run(ctx, dry_run = TRUE); expect_equal(r$status, "skipped"); expect_match(r$reason, "matching fastp report")
  oligo_fixture_library(file.path(x$root, "S9-testus_fungus"), "SRR1", x$piece(1, 100), 50)
  expect_equal(oligo_run(ctx)$status, "built")
})

test_that("a failure in one organism does not stop the others", {
  x <- oligo_fixture()
  testthat::local_mocked_bindings(collection_products_update = function(collection, ...) {
    if (collection == "bad") stop("broken"); data.table::data.table(id = "depletion_oligos", status = "built") })
  res <- suppressWarnings(collection_products_make(all_exp = NULL, organisms = c("bad", "good"), products = "depletion_oligos"))
  expect_equal(res$status, c("failed", "built"))
})

test_that("a failing build is reported in the status file", {
  x <- oligo_fixture()
  withr::local_options(massiveNGSpipe.star_binary = "/bin/false")
  r <- suppressWarnings(oligo_run(x$ctx)); expect_equal(r$status, "failed")
  expect_equal(jsonlite::read_json(file.path(x$dir, "QC", "oligo_status.json"))$status, "failed")
})

test_that("small collections get the product only when registered for them", {
  seen <- list()
  testthat::local_mocked_bindings(collection_products_update = function(collection, products = NULL, ...) {
    seen[collection] <<- list(products); data.table::data.table(id = "x", status = "fresh") })
  e <- data.table::data.table(name = c("all_samples-Aa_bb", "all_samples-Cc_dd"), organism = c("Aa bb", "Cc dd"), samples = c(50, 3), libtypes = "RFP")
  collection_products_make(all_exp = e)
  expect_named(seen, e$name); expect_null(seen[[1]]); expect_equal(seen[[2]], "depletion_oligos")
  seen <- list(); collection_products_make(all_exp = e, products = "subset_index")
  expect_named(seen, e$name[1])
})

test_that("rRNA classes from names, products and lengths; annotation features are cut out of the genome", {
  cl <- massiveNGSpipe:::oligo_rrna_class
  expect_equal(cl(c("EBT1", "EBT2", "EBT3"), c(2904, 1542, 120), prokaryote = TRUE), c("23S (by length)", "16S (by length)", "5S (by length)"))
  expect_equal(cl(c("a", "b"), c(1500, 2900), c("16S Ribosomal RNA", "23S ribosomal RNA"), TRUE), c("16S", "23S"))
  expect_equal(cl(c("RDN37-1_rRNA", "ENST1", "ENST2", "ATCG00950.1", "x"), c(5354, 1869, 4730, 2810, 153)),
               c("pre-rRNA", "18S (by length)", "25S/28S (by length)", "mt", "5.8S (by length)"))
  d <- withr::local_tempdir(); set.seed(1)
  g <- paste(sample(c("A", "C", "G", "T"), 5000, TRUE), collapse = "")
  fa <- file.path(d, "g.fa"); writeLines(c(">chr1 x", g), fa); Rsamtools::indexFa(fa)
  withr::local_options(massiveNGSpipe.oligo_ref_dir = d); dir.create(file.path(d, "escherichia_test"))
  gff <- file.path(d, "escherichia_test", "a.gff")
  writeLines(c("##gff-version 3", "chr1\tRefSeq\trRNA\t101\t1600\t.\t-\t.\tID=rna-R1;gbkey=rRNA;product=16S ribosomal RNA",
               "chr1\tRefSeq\tCDS\t1\t90\t.\t+\t0\tID=c;product=rRNA methyltransferase"), gff)
  s <- massiveNGSpipe:::oligo_rrna_spec("Escherichia test", txdb = paste0(gff, ".db"), genome = fa)
  expect_equal(s$kind, "annotation_rRNA"); expect_equal(s$reason, ""); expect_equal(s$missing, "23S")
  expect_equal(as.character(massiveNGSpipe:::oligo_annotation_sequences(s$features, fa)[[1]]),
               as.character(Biostrings::reverseComplement(Biostrings::DNAString(substring(g, 101, 1600)))))
})

test_that("collection_swap_lost finds products that a rebuilt folder does not have", {
  d <- withr::local_tempdir(); old <- file.path(d, "all_samples-X"); new <- file.path(d, "all_samples-X_r5")
  put <- function(root, ...) for (f in c(...)) { p <- file.path(root, f); dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE); writeLines("x", p) }
  put(old, "QC/oligo_rrna_peaks.csv", "QC/.depletion_oligos.manifest.rds", "QC_STATS/totalCounts_cds.rds", "QC_STATS/totalCounts_cds.rds.bak_2026",
      "QC_STATS/frames.fst", "app_products/library_metrics_all_samples-X.fst", "app_products/b.fst", "app_products_backups/x", "old.ofst")
  put(new, "QC_STATS/totalCounts_cds.rds")
  expect_setequal(collection_swap_lost(old, new, old_name = "all_samples-X"),
                  c("QC", "QC/oligo_rrna_peaks.csv", "QC_STATS/frames.fst", "app_products", "app_products/library_metrics_all_samples-X.fst", "app_products/b.fst"))
  expect_equal(collection_swap_lost(old, new, carried = c("QC", "app_products", "QC_STATS/frames.fst"), old_name = "all_samples-X"), character())
  # the build has the folder but not every file: the folder is not carried
  put(new, "app_products/library_metrics_all_samples-X_r5.fst")
  expect_equal(collection_swap_lost(old, new, carried = c("QC", "app_products", "QC_STATS/frames.fst"), old_name = "all_samples-X"), "app_products/b.fst")
  expect_equal(collection_swap_lost(old, new, carried = c("QC", "app_products", "QC_STATS/frames.fst"), allow = "app_products", old_name = "all_samples-X"), character())
})
