# Collection product registry and driver on a tiny synthetic collection (2 studies, 4 libraries).

products_test_collection <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  dir <- file.path(root, "all_samples-Homo_sapiens")
  ref <- file.path(root, "ref_human"); ref_mm <- file.path(root, "ref_mouse")
  exp_dir <- file.path(root, "experiments"); dwell <- file.path(root, "dwell")
  for (d in c(file.path(dir, c("meta_collection_tables", "QC_STATS", "collection_tables_indexed")),
              ref, ref_mm, exp_dir, dwell)) dir.create(d, recursive = TRUE)
  runs <- paste0("SRR9000", 1:4); study <- c("S1-homo_sapiens", "S1-homo_sapiens", "S2-homo_sapiens", "S2-homo_sapiens")
  set.seed(1)
  for (a in c("TIS", "TTS", "PP")) {
    m <- matrix(rpois(600 * 4, 5), 600, 4, dimnames = list(NULL, runs))
    m[301:303, ] <- m[301:303, ] + 50L            # anchor peak
    fst::write_fst(as.data.frame(m), file.path(dir, "meta_collection_tables", paste0("meta_collection_table_", a, ".fst")))
  }
  manifest <- data.frame(Run = runs, cov_path = "x", cov_mtime = 1, cov_size = 1)
  fst::write_fst(manifest, file.path(dir, "meta_collection_tables", "motif_manifest.fst"))
  fst::write_fst(manifest[1:3, ], file.path(dir, "collection_tables_indexed", "megafst_manifest.fst"))
  labels <- paste0("RFP_r", 1:4)
  saveRDS(setNames(c(1000, 2000, 3000, 4000), labels), file.path(dir, "QC_STATS", "totalCounts_cds.rds"))
  saveRDS(setNames(c(100, 200, 300, 400), labels), file.path(dir, "QC_STATS", "totalCounts_leaders.rds"))
  saveRDS(setNames(c(50, 50, 50, 50), labels), file.path(dir, "QC_STATS", "totalCounts_trailers.rds"))
  tx <- c("T1", "T2", "T3", "T4", "T5")
  counts <- matrix(c(10, 20, 30, 40, 5, 6, 7, 8, 1, 1, 1, 1, 100, 100, 100, 100, 0, 3, 0, 3), 5, 4, byrow = TRUE,
                   dimnames = list(tx, runs))
  qs2::qs_save(counts, file.path(dir, "QC_STATS", "countTable_cds.qs"))
  fst::write_fst(data.frame(ensembl_gene_id = paste0("G", 1:5), external_gene_name = c("RPL3", "RPS6", "ATF4", "GAPDH", "DDIT3"),
                            ensembl_tx_name = tx), file.path(ref, "gene_symbol_tx_table.fst"))
  fst::write_fst(data.frame(ensembl_gene_id = paste0("MG", 1:3), external_gene_name = c("Rpl3", "Atf4", "Xyz1"),
                            ensembl_tx_name = paste0("MT", 1:3)), file.path(ref_mm, "gene_symbol_tx_table.fst"))
  writeLines(c(sprintf('"name","all_samples-Mus_musculus","results","%s","","",""', file.path(root, "mm")),
               sprintf('"gff","%s","","","organism","Mus musculus",""', file.path(ref_mm, "mm.gtf.db")),
               '"libtype","stage","rep","condition","fraction","filepath","Run"'),
             file.path(exp_dir, "all_samples-Mus_musculus.csv"))
  qc <- data.frame(Run = c(runs, "OTHER1"), Frame_usage_0 = c(60, 55, 70, 40, 1), rRNA_Pct = 1:5)
  qc_file <- file.path(root, "qc.csv"); data.table::fwrite(qc, qc_file)
  for (r in runs[1:3]) data.table::fwrite(data.frame(Run = r, window = "EPA", feature = c("-1:CCA", "0:GGA", "-1:XXX"),
                                                     beta = c(0.1, -0.2, 9), se = 0.05), file.path(dwell, paste0("coef_", r, ".csv")))
  withr::local_options(massiveNGSpipe.dwell_sources = c("Homo sapiens" = dwell), .local_envir = env)
  ctx <- collection_product_context(dir = dir, runs = runs, study = study, organism = "Homo sapiens",
                                    qc_file = qc_file, reference_dir = ref, exp_dir = exp_dir)
  list(ctx = ctx, root = root, dir = dir, dwell = dwell, runs = runs)
}

bump_mtime <- function(path, secs = 10) Sys.setFileTime(path, file.mtime(path) + secs)
status_of <- function(res) setNames(res$status, res$id)
app_ids <- c("library_geneset_scores", "library_metrics", "metaloci_library_summary", "subset_index",
             "codon_dwell", "ortholog_table")

test_that("app products build, then a second run is a no-op", {
  x <- products_test_collection()
  expect_true(all(app_ids %in% collection_products("app")$id))
  expect_false("collection_frames" %in% collection_products("app")$id)   # wrapped existing step: own group
  res <- collection_products_update(x$ctx)
  expect_true(all(status_of(res)[app_ids] == "built"))
  # dependency order: gene-set scores before the metrics table that reads them
  expect_lt(match("library_geneset_scores", res$id), match("library_metrics", res$id))
  m <- fst::read_fst(file.path(x$dir, "app_products", "library_metrics_all_samples-Homo_sapiens.fst"), as.data.table = TRUE)
  expect_identical(m$Run, x$runs)
  expect_true(all(c("frame0", "rRNA_pct", "pause_PP", "pause_TTS", "motif_depth", "cds_reads",
                    "log2_leader_cds", "score_TOP", "score_ISR") %in% names(m)))
  expect_equal(m$log2_leader_cds, log2((c(100, 200, 300, 400) + 1) / (c(1000, 2000, 3000, 4000) + 1)))
  expect_equal(m$frame0, c(60, 55, 70, 40))
  expect_true(all(m$pause_PP > 0))   # synthetic anchor peak
  # library_geneset_scores v2 (pathway modules): 4 libraries are below the coupling filter, so the deprecated
  # aliases exist but are NA, and no module column reaches the public metrics table
  expect_true(all(is.na(m$score_TOP)) && all(is.na(m$score_ISR)))
  expect_false(any(grepl("^(abs|rel|ctr|fig6)_", names(m))))
  ml <- fst::read_fst(file.path(x$dir, "app_products", "metaloci_library_summary.fst"), as.data.table = TRUE)
  expect_equal(nrow(ml), 12L)
  expect_equal(ml[, frame0 + frame1 + frame2], rep(1, 12))
  si <- fst::read_fst(file.path(x$dir, "app_products", "subset_index.fst"), as.data.table = TRUE)
  expect_identical(si$in_megafst, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(si$study_libraries, rep(2L, 4))
  dw <- fst::read_fst(file.path(x$dir, "app_products", "codon_dwell.fst"), as.data.table = TRUE)
  expect_identical(names(dw), c("Run", "window", "offset", "codon", "beta", "se"))
  expect_identical(sort(unique(dw$Run)), x$runs[1:3])
  expect_false("XXX" %in% dw$codon)
  expect_true(file.exists(file.path(x$dir, "app_products", "cache", "codon_dwell", "S1-homo_sapiens.rds")))
  ot <- fst::read_fst(file.path(x$dir, "app_products", "ortholog_table.fst"), as.data.table = TRUE)
  expect_setequal(paste(ot$gene_1, ot$gene_2), c("G1 MG1", "G3 MG2"))
  expect_identical(unique(ot$organism_2), "Mus musculus")

  before <- file.mtime(list.files(file.path(x$dir, "app_products"), full.names = TRUE))
  res2 <- collection_products_update(x$ctx)
  expect_true(all(status_of(res2)[app_ids] == "fresh"))
  expect_identical(file.mtime(list.files(file.path(x$dir, "app_products"), full.names = TRUE)), before)
})

test_that("touching one input rebuilds only its products; dry run reports without writing", {
  x <- products_test_collection()
  collection_products_update(x$ctx)
  out <- file.path(x$dir, "app_products", "library_metrics_all_samples-Homo_sapiens.fst")
  t_metrics <- file.mtime(out)
  bump_mtime(file.path(x$dir, "QC_STATS", "totalCounts_cds.rds"))
  bump_mtime(file.path(x$dir, "QC_STATS", "countTable_cds.qs"))
  dry <- collection_products_update(x$ctx, dry_run = TRUE)
  s <- status_of(dry)
  expect_identical(unname(s[c("library_geneset_scores", "library_metrics", "subset_index")]), rep("stale", 3))
  expect_identical(unname(s[c("metaloci_library_summary", "codon_dwell", "ortholog_table")]), rep("fresh", 3))
  expect_identical(file.mtime(out), t_metrics)   # dry run wrote nothing
  # only the gene-set input changed: the metrics table is reported stale through its dependency
  collection_products_update(x$ctx)
  bump_mtime(file.path(x$dir, "QC_STATS", "countTable_cds.qs"))
  s <- status_of(collection_products_update(x$ctx, dry_run = TRUE))
  expect_identical(unname(s[c("library_geneset_scores", "library_metrics")]), c("stale", "stale (upstream)"))
  s <- status_of(collection_products_update(x$ctx))
  expect_identical(unname(s[c("library_geneset_scores", "library_metrics", "subset_index")]), c("built", "built", "fresh"))
  # a changed library set rebuilds everything that is enabled
  ctx3 <- x$ctx; ctx3$runs <- ctx3$runs[1:3]; ctx3$study <- ctx3$study[1:3]
  s <- status_of(collection_products_update(ctx3, products = "subset_index", dry_run = TRUE))
  expect_identical(unname(s), "stale")
})

test_that("per-study cache: only the touched study is recomputed", {
  x <- products_test_collection()
  collection_products_update(x$ctx, products = "codon_dwell")
  cache <- file.path(x$dir, "app_products", "cache", "codon_dwell", c("S1-homo_sapiens.rds", "S2-homo_sapiens.rds"))
  t0 <- file.mtime(cache)
  Sys.sleep(1.1)
  bump_mtime(file.path(x$dwell, "coef_SRR90003.csv"))
  expect_identical(status_of(collection_products_update(x$ctx, products = "codon_dwell")), c(codon_dwell = "built"))
  t1 <- file.mtime(cache)
  expect_identical(t1[1], t0[1])
  expect_gt(as.numeric(t1[2]), as.numeric(t0[2]))
  # a Run file appearing later makes the product stale
  data.table::fwrite(data.frame(Run = "SRR90004", window = "EPA", feature = "-1:CCA", beta = 0, se = 1),
                     file.path(x$dwell, "coef_SRR90004.csv"))
  expect_identical(status_of(collection_products_update(x$ctx, products = "codon_dwell", dry_run = TRUE)),
                   c(codon_dwell = "stale"))
})

test_that("version bump, failure, lock, disabled and runtime-registered products", {
  x <- products_test_collection()
  collection_products_update(x$ctx)
  # version bump of one product
  p <- collection_products_env$registry$metaloci_library_summary
  withr::defer(do.call(collection_product_register, c(p[c("id", "builder", "outputs", "inputs", "version", "params",
                                                           "enabled", "cache_dir", "depends", "group", "description")],
                                                      overwrite = TRUE)))
  do.call(collection_product_register, c(p[c("id", "builder", "outputs", "inputs", "params", "enabled", "cache_dir",
                                             "depends", "group", "description")], version = "99", overwrite = TRUE))
  res <- collection_products_update(x$ctx)
  expect_identical(res[id == "metaloci_library_summary"]$reason, "version 1 -> 99")
  expect_identical(sum(res$status == "built"), 1L)
  expect_error(collection_product_register("subset_index", builder = identity, outputs = identity), "already registered")

  # disabled optional product (provider absent): not built, reported as disabled
  withr::defer(collection_product_unregister("track_ext1"))
  collection_product_register("track_ext1", group = "test_private",
    enabled = function(ctx) requireNamespace("a.package.that.is.not.installed", quietly = TRUE),
    outputs = function(ctx) "x.fst", builder = function(ctx, outputs) stop("must not run"))
  expect_identical(status_of(collection_products_update(x$ctx, group = "test_private")), c(track_ext1 = "disabled"))

  # mock provider present: a directory product outside the collection, rebuilt when its inputs change
  ext_out <- file.path(x$root, "private_out", "pools_v1")
  src <- file.path(x$root, "private_src.txt"); writeLines("1", src)
  calls <- 0L
  collection_product_register("track_ext1", group = "test_private", overwrite = TRUE,
    inputs = function(ctx) src, outputs = function(ctx) ext_out,
    builder = function(ctx, outputs) {
      calls <<- calls + 1L
      dir.create(file.path(outputs[[1]], "all"), recursive = TRUE)
      writeLines(c(readLines(src), ctx$runs), file.path(outputs[[1]], "all", "members.txt"))
    })
  expect_identical(status_of(collection_products_update(x$ctx, group = "test_private")), c(track_ext1 = "built"))
  expect_identical(status_of(collection_products_update(x$ctx, group = "test_private")), c(track_ext1 = "fresh"))
  writeLines("2", src); bump_mtime(src)
  expect_identical(status_of(collection_products_update(x$ctx, group = "test_private")), c(track_ext1 = "built"))
  expect_identical(readLines(file.path(ext_out, "all", "members.txt"))[1], "2")
  expect_identical(calls, 2L)
  expect_false(any(grepl("\\.old-|\\.tmp-", list.files(dirname(ext_out), all.files = TRUE))))

  # a failing builder leaves the old output and manifest, and does not stop other products
  collection_product_register("track_ext1", group = "test_private", overwrite = TRUE, version = 2L,
    inputs = function(ctx) src, outputs = function(ctx) ext_out, builder = function(ctx, outputs) stop("boom"))
  res <- suppressWarnings(collection_products_update(x$ctx, products = c("track_ext1", "subset_index")))
  expect_identical(status_of(res)[["track_ext1"]], "failed")
  expect_identical(status_of(res)[["subset_index"]], "fresh")
  expect_identical(readLines(file.path(ext_out, "all", "members.txt"))[1], "2")
  expect_identical(status_of(collection_products_update(x$ctx, group = "test_private", dry_run = TRUE)),
                   c(track_ext1 = "stale"))

  # a product locked by another build is skipped
  bump_mtime(file.path(x$dir, "QC_STATS", "totalCounts_cds.rds"))
  ready <- file.path(x$root, "lock_ready")
  bg <- callr::r_bg(function(p, ready) { l <- filelock::lock(p); writeLines("1", ready); Sys.sleep(60) },
                    list(file.path(x$dir, "app_products", ".subset_index.lock"), ready))
  withr::defer(if (bg$is_alive()) bg$kill())
  for (i in 1:100) if (!file.exists(ready)) Sys.sleep(0.1)
  expect_true(file.exists(ready))
  res <- collection_products_update(x$ctx, products = "subset_index")
  bg$kill()
  expect_identical(status_of(res), c(subset_index = "locked"))
  expect_identical(status_of(collection_products_update(x$ctx, products = "subset_index")), c(subset_index = "built"))
})

test_that("missing inputs disable products instead of failing", {
  x <- products_test_collection()
  unlink(file.path(x$dir, "meta_collection_tables"), recursive = TRUE)
  withr::local_options(massiveNGSpipe.dwell_sources = NULL)
  ctx <- x$ctx; ctx$reference_dir <- NULL
  s <- status_of(collection_products_update(ctx))
  expect_identical(unname(s[c("metaloci_library_summary", "codon_dwell", "ortholog_table", "library_geneset_scores")]),
                   rep("disabled", 4))
  expect_identical(unname(s[c("library_metrics", "subset_index")]), c("built", "built"))
  m <- fst::read_fst(file.path(x$dir, "app_products", "library_metrics_all_samples-Homo_sapiens.fst"))
  expect_false("pause_PP" %in% names(m))
})

test_that("out_dir stages products without writing into the collection directory", {
  x <- products_test_collection()
  stage <- file.path(x$root, "stage")
  ctx <- x$ctx; ctx$out_dir <- stage
  before <- list.files(x$dir, recursive = TRUE, all.files = TRUE)
  s <- status_of(collection_products_update(ctx))
  expect_true(all(s[app_ids] == "built"))
  expect_identical(list.files(x$dir, recursive = TRUE, all.files = TRUE), before)
  expect_true(file.exists(file.path(stage, "app_products", "library_metrics_all_samples-Homo_sapiens.fst")))
  expect_true("score_TOP" %in% names(fst::read_fst(file.path(stage, "app_products", "library_metrics_all_samples-Homo_sapiens.fst"))))
})

test_that("adopt writes a manifest for outputs built before the registry", {
  x <- products_test_collection()
  collection_products_update(x$ctx, products = "subset_index")
  out <- file.path(x$dir, "app_products", "subset_index.fst")
  unlink(file.path(x$dir, "app_products", ".subset_index.manifest.rds"))
  t0 <- file.mtime(out)
  expect_identical(status_of(collection_products_update(x$ctx, products = "subset_index", dry_run = TRUE)),
                   c(subset_index = "stale"))
  expect_identical(status_of(collection_products_update(x$ctx, products = "subset_index", adopt = TRUE)),
                   c(subset_index = "adopted"))
  expect_identical(file.mtime(out), t0)
  expect_identical(status_of(collection_products_update(x$ctx, products = "subset_index")), c(subset_index = "fresh"))
})

test_that("content fingerprints: golden values shared with RiboCrypt", {
  f <- withr::local_tempfile(fileext = ".csv")
  data.table::fwrite(data.table::data.table(Run = c("SRR2", "SRR1", "SRR3"), KEEP = c("TRUE", "TRUE", "FALSE"),
                                            CONDITION = c("KO", "WT", NA), EXTRA = 1:3), f)
  # Same values in RiboCrypt tests/testthat/test_precompute_content.R
  expect_identical(collection_product_content_digest(f, "Run", c("SRR1", "SRR2"), c("KEEP", "CONDITION")), "3422117e98f8d70c")
  expect_identical(collection_product_content_digest(f, "Run", c("SRR3", "SRR1"), c("KEEP", "CONDITION", "MISSINGCOL")), "cedbb975ea87be21")
  expect_true(is.na(collection_product_content_digest(paste0(f, ".gone"), "Run", "SRR1", "KEEP")))
})

test_that("QC table rewritten with the same used rows stays fresh (restamped); a used value change rebuilds", {
  x <- products_test_collection()
  collection_products_update(x$ctx)
  qc_file <- x$ctx$qc_file
  man_path <- file.path(x$dir, "app_products", ".library_metrics.manifest.rds")
  man <- readRDS(man_path)
  expect_length(man$content, 1L)
  expect_false(is.na(man$content[[1]]$digest))
  qc <- data.table::fread(qc_file)
  # rewrite: rows of another Run, row order and an unused column change, used rows identical
  qc2 <- rbind(qc, data.table::data.table(Run = "OTHER2", Frame_usage_0 = 3, rRNA_Pct = 9))[c(6, 5:1)]
  qc2[, notes := "x"]
  data.table::fwrite(qc2, qc_file); bump_mtime(qc_file, 30)
  dry <- collection_products_update(x$ctx, dry_run = TRUE)
  expect_identical(unname(status_of(dry)[c("library_geneset_scores", "library_metrics")]), c("fresh", "fresh"))
  res <- collection_products_update(x$ctx)
  expect_identical(unname(status_of(res)[c("library_geneset_scores", "library_metrics")]), c("fresh", "fresh"))
  expect_match(res[id == "library_metrics"]$reason, "restamped")
  man2 <- readRDS(man_path)
  expect_identical(man2$inputs$mtime[man2$inputs$path == path.expand(qc_file)], round(as.numeric(file.mtime(qc_file)), 3))
  expect_identical(man2$content[[1]]$digest, man$content[[1]]$digest)
  expect_identical(man2$built_at, man$built_at)
  res <- collection_products_update(x$ctx)          # now on the size/mtime fast path
  expect_identical(res[id == "library_metrics"]$reason, "")
  # a used value of a collection Run changes: rebuilt
  qc2[Run == x$runs[1], Frame_usage_0 := 1]
  data.table::fwrite(qc2, qc_file); bump_mtime(qc_file, 60)
  res <- collection_products_update(x$ctx)
  expect_identical(res[id == "library_metrics"]$status, "built")
  expect_identical(fst::read_fst(file.path(x$dir, "app_products", "library_metrics_all_samples-Homo_sapiens.fst"))$frame0[1], 1)
  # the gene-set scores only read Run + BioProject: still fresh
  expect_identical(res[id == "library_geneset_scores"]$status, "fresh")
})

test_that("ortholog partners: canonical organism collections only, any species name shape (t1210)", {
  root <- withr::local_tempdir()
  exp_dir <- file.path(root, "experiments"); dir.create(exp_dir)
  coll <- function(name, org) {
    ref <- file.path(root, paste0("ref_", gsub("[^A-Za-z0-9]", "", name))); dir.create(ref, showWarnings = FALSE)
    file.create(file.path(ref, "gene_symbol_tx_table.fst"))
    writeLines(c(sprintf('"name","%s","results","x","","",""', name),
                 sprintf('"gff","%s","","","organism","%s",""', file.path(ref, "a.gtf.db"), org),
                 '"libtype","stage","rep","condition","fraction","filepath","Run"'),
               file.path(exp_dir, paste0(name, ".csv")))
    ref
  }
  keep <- c("Mus musculus", "Echinochloa crus-galli", "Synechocystis pcc6803", "Zymomonas mobilis ZM4",
            "Sars cov2", "Porcine epidemic diarrhea virus")
  refs <- vapply(keep, function(o) coll(paste0("all_samples-", gsub(" ", "_", o)), o), character(1))
  coll("all_samples-Homo_sapiens", "Homo sapiens")                   # the collection itself
  coll("all_samples-Homo_sapiens_RNA", "Homo sapiens")               # modality set
  coll("all_samples-Mus_musculus_RNA", "Mus musculus")               # same organism field, listed before/after the canonical one
  coll("all_samples-Mus_musculus.v2", "Mus musculus")
  coll("all_samples-Mus_musculus_SSU", "Mus musculus")
  coll("all_samples-Homo_sapiens_12_may_2025", "Homo sapiens")       # dated snapshot
  coll("all_samples-HEK293", "Homo sapiens")                         # cell line subset
  coll("all_samples-Homo_sapiens_x_Rozman_2025_ivt", "Homo sapiens x Rozman 2025 ivt")
  coll("all_samples-all_species", "all_species")
  p <- app_ortholog_partners(list(exp_dir = exp_dir, organism = "Homo sapiens"))
  expect_setequal(names(p), keep)
  expect_identical(unname(p[keep]), unname(refs))
})
