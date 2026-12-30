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
