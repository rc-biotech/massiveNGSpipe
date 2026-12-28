# Organism masters (pipeline_merge_org) and collections (pipeline_collection_org) on a two-study fake organism built
# from ORFik's template genome/annotation. ORFik's config is mocked so experiments and tracks live in a temp folder.
skip_if_not_installed("rtracklayer")
skip_on_os("windows")

fake_organism <- function(env = parent.frame()) {
  root <- tempfile("mergeworld"); dir.create(root)
  withr::defer(unlink(root, recursive = TRUE), envir = env)
  # a fork deadlock must fail the test, not hang the suite (run_forked kills its children after this many seconds)
  withr::local_options(list(massiveNGSpipe.fork_timeout = 600), .local_envir = env)
  bam <- file.path(root, "bam"); exp_dir <- file.path(root, "exp"); dir.create(bam); dir.create(exp_dir)
  testthat::local_mocked_bindings(config = function(...) c(exp = exp_dir, bam = bam, ref = root, fastq = root),
                                  .package = "ORFik", .env = env)
  txdb <- system.file("extdata/references/homo_sapiens", "Homo_sapiens_dummy.gtf.db", package = "ORFik")
  fa <- system.file("extdata/references/homo_sapiens", "Homo_sapiens_dummy.fasta", package = "ORFik")
  tpl <- function(x) system.file("extdata/Homo_sapiens_sample", paste0("RFP_", x, ".ofst"), package = "ORFik")
  studies <- c(PRJTESTA = "WT", PRJTESTB = "Mutant")
  for (s in names(studies)) {
    d <- file.path(bam, paste0(s, "-homo_sapiens"), "aligned", "pshifted")
    dir.create(file.path(d, "pshifted_merged"), recursive = TRUE)
    dir.create(file.path(d, "unique_mappers", "pshifted_merged"), recursive = TRUE)
    runs <- paste0("SRR", c(PRJTESTA = 1000, PRJTESTB = 2000)[[s]] + 1:2)
    file.copy(tpl(paste0(studies[[s]], "_rep", 1:2)), file.path(d, paste0(runs, ".ofst")))
    # study pools: all mappers = rep1 + rep2 rows, unique mappers = rep1 only (both point P-site tables)
    a <- rbind(fst::read_fst(tpl(paste0(studies[[s]], "_rep1"))), fst::read_fst(tpl(paste0(studies[[s]], "_rep2"))))
    fst::write_fst(a, file.path(d, "pshifted_merged", "RFP.ofst"))
    file.copy(tpl(paste0(studies[[s]], "_rep1")), file.path(d, "unique_mappers", "pshifted_merged", "RFP.ofst"))
    ORFik::create.experiment(d, exper = paste0(s, "-homo_sapiens"), txdb = txdb, fa = fa, organism = "Homo sapiens",
                             libtype = "RFP", rep = 1:2, saveDir = exp_dir)
    df <- ORFik::read.experiment(paste0(s, "-homo_sapiens"), validate = FALSE, output.env = new.env())
    suppressMessages(ORFik::countTable_regions(df, lib.type = "ofst", forceRemake = TRUE, BPPARAM = BiocParallel::SerialParam()))
  }
  config <- list(all_mappers = TRUE, split_unique_mappers = TRUE, preset = "Ribo-seq", mode = "online",
                 config = c(bam = bam, exp = exp_dir))
  list(root = root, bam = bam, exp = exp_dir, config = config, txdb = txdb,
       done = c("Homo sapiens" = "PRJTESTA-homo_sapiens", "Homo sapiens" = "PRJTESTB-homo_sapiens"))
}

pools <- function(w, mapper) {
  sub <- if (mapper == "all") "" else "unique_mappers"
  data.table::rbindlist(lapply(c("PRJTESTA", "PRJTESTB"), function(s)
    fst::read_fst(file.path(w$bam, paste0(s, "-homo_sapiens"), "aligned", "pshifted", sub, "pshifted_merged", "RFP.ofst"),
                  as.data.table = TRUE)), fill = TRUE)
}

master_files <- function(dir) {
  f <- list.files(dir, recursive = TRUE, full.names = TRUE)
  # Log.progress.tsv (ORFik >= 1.29.36 mergeLibs progress log) holds wall-clock times and rates: never byte-identical
  f <- f[!grepl("merge_input_files.csv$|removal_summary|Log\\.progress\\.tsv$", f)]
  stats::setNames(unname(tools::md5sum(f)), sub(paste0("^", dir, "/"), "", f))
}

test_that("organism master: totals, per-position sums, covRle, bigWig and count tables are correct for both mappers", {
  w <- fake_organism()
  suppressMessages(pipeline_merge_org(w$config, pipelines = list(), done_experiments = w$done, suffix = "_test",
                                      parallel_mappers = TRUE))
  out <- file.path(w$bam, "all_merged-Homo_sapiens_test")
  inv <- data.table::fread(file.path(out, "merge_input_files.csv"))
  expect_equal(nrow(inv), 4L); expect_setequal(inv$mapper, c("all", "unique"))
  df <- ORFik::read.experiment("all_merged-Homo_sapiens_test", validate = FALSE, output.env = new.env())
  expect_equal(nrow(df), 1L)
  for (mapper in c("all", "unique")) {
    d <- df; if (mapper == "unique") ORFik::uniqueMappers(d) <- TRUE
    # read each branch's own files from its folder (filepath(d, "default") resolves to the all-mapper track)
    master <- file.path(ORFik::libFolder(d), "all.ofst")
    m <- fst::read_fst(master, as.data.table = TRUE)
    p <- pools(w, mapper)
    expect_equal(sum(as.numeric(m$score)), sum(as.numeric(p$score)))
    key <- c("seqnames", "start", "strand", "size")
    exp_sum <- p[, .(score = sum(score)), by = key][order(seqnames, start, strand, size)]
    got <- m[, .(score = sum(score)), by = key][order(seqnames, start, strand, size)]
    got[, (key[c(1, 3)]) := lapply(.SD, as.character), .SDcols = key[c(1, 3)]]
    exp_sum[, (key[c(1, 3)]) := lapply(.SD, as.character), .SDcols = key[c(1, 3)]]
    expect_equal(got, exp_sum, ignore_attr = TRUE)
    # covRle = summed P-sites per strand and position
    cov <- ORFik::fimport(file.path(ORFik::libFolder(d), "cov_RLE", "all.covqs"))
    expect_equal(sum(sum(ORFik::f(cov))) + sum(sum(ORFik::r(cov))), sum(as.numeric(p$score)))
    fwd <- p[strand == "+", .(s = sum(score)), by = .(seqnames = as.character(seqnames), start)]
    expect_true(all(mapply(function(ch, st, s) as.numeric(ORFik::f(cov)[[ch]][st]) == s, fwd$seqnames, fwd$start, fwd$s)))
    # bigWig = covRle, per strand
    bw <- list.files(file.path(ORFik::libFolder(d), "bigwig"), "\\.bigWig$", full.names = TRUE)
    expect_setequal(basename(bw), c("all_forward.bigWig", "all_reverse.bigWig"))
    imp <- rtracklayer::import.bw(grep("forward", bw, value = TRUE), as = "RleList")
    for (ch in names(ORFik::f(cov))) expect_equal(as.numeric(imp[[ch]]), as.numeric(ORFik::f(cov)[[ch]]))
    # count tables = direct weighted overlaps of the P-sites
    ct <- qs2::qs_read(file.path(ORFik::libFolder(d), "QC_STATS", "countTable_cds.qs"))
    gr <- ORFik::fimport(master)
    cds <- ORFik::loadRegion(w$txdb, "cds")
    expect_equal(unname(SummarizedExperiment::assay(ct)[, 1]), unname(ORFik::countOverlapsW(cds[rownames(ct)], gr, "score")))
  }
})

test_that("parallel and sequential merges give byte-identical masters", {
  w <- fake_organism()
  suppressMessages(pipeline_merge_org(w$config, pipelines = list(), done_experiments = w$done, suffix = "_par",
                                      parallel_mappers = TRUE))
  suppressMessages(pipeline_merge_org(w$config, pipelines = list(), done_experiments = w$done, suffix = "_seq",
                                      parallel_mappers = FALSE))
  a <- master_files(file.path(w$bam, "all_merged-Homo_sapiens_par"))
  b <- master_files(file.path(w$bam, "all_merged-Homo_sapiens_seq"))
  expect_setequal(names(a), names(b))
  expect_true(any(grepl("bigWig$", names(a)))); expect_true(any(grepl("unique_mappers/", names(a))))
  # qs count tables embed the experiment name in colData; compare their assays instead of bytes
  qs <- grepl("countTable_.*\\.qs$", names(a))
  expect_identical(a[!qs], b[names(a)[!qs]])
  for (f in names(a)[qs]) expect_identical(SummarizedExperiment::assay(qs2::qs_read(file.path(w$bam, "all_merged-Homo_sapiens_par", f))),
                                           SummarizedExperiment::assay(qs2::qs_read(file.path(w$bam, "all_merged-Homo_sapiens_seq", f))))
})

test_that("collection: all samples kept, count matrix is the column-bound study tables with Run and study keys", {
  w <- fake_organism()
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_test",
                                           BPPARAM = BiocParallel::SerialParam()))
  df <- ORFik::read.experiment("all_samples-Homo_sapiens_test", validate = FALSE, output.env = new.env())
  expect_equal(nrow(df), 4L)
  studies <- lapply(w$done, ORFik::read.experiment, validate = FALSE, output.env = new.env())
  expect_equal(ORFik::filepath(df, "default"), unlist(lapply(studies, ORFik::filepath, type = "default"), use.names = FALSE))
  for (region in c("mrna", "cds", "leaders", "trailers")) {
    ct <- qs2::qs_read(file.path(ORFik::QCfolder(df), paste0("countTable_", region, ".qs")))
    parts <- lapply(studies, function(s) SummarizedExperiment::assay(ORFik::countTable(s, region, type = "summarized")))
    expect_equal(unname(SummarizedExperiment::assay(ct)), unname(do.call(cbind, parts)))
    expect_equal(ct$Run, unlist(lapply(studies, ORFik::runIDs), use.names = FALSE))
    expect_equal(as.character(ct$study), rep(c("PRJTESTA", "PRJTESTB"), each = 2), info = paste(ct$study, collapse = ","))
    expect_equal(unname(readRDS(file.path(ORFik::QCfolder(df), paste0("totalCounts_", region, ".rds")))),
                 unname(colSums(SummarizedExperiment::assay(ct))))
    expect_identical(names(readRDS(file.path(ORFik::QCfolder(df), paste0("totalCounts_", region, ".rds")))), ct$Run)
  }
  gl <- readRDS(file.path(ORFik::QCfolder(df), "libSizes_gene_mrna.rds"))
  expect_identical(names(gl), ORFik::runIDs(df))
  expect_identical(attr(gl, "version"), "1")
})

test_that("collection with config$count_fst = TRUE also writes exact fst count tables (opt-in)", {
  skip_if_not(collection_count_fst_available(), "ORFik without countTable_fst_write")
  w <- fake_organism()
  w$config$count_fst <- TRUE
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_test",
                                           BPPARAM = BiocParallel::SerialParam()))
  df <- ORFik::read.experiment("all_samples-Homo_sapiens_test", validate = FALSE, output.env = new.env())
  for (region in c("mrna", "cds", "leaders", "trailers")) {
    ct <- qs2::qs_read(file.path(ORFik::QCfolder(df), paste0("countTable_", region, ".qs")))
    expect_identical(ORFik::countTable_fst(df, region), SummarizedExperiment::assay(ct))
    libs <- ORFik::countTable_fst_index(df, region, "libraries")
    expect_identical(libs$Run, ct$Run)
  }
  # default (no count_fst): no fst directory
  w2 <- fake_organism()
  suppressMessages(pipeline_collection_org(w2$config, pipelines = list(), done_experiments = w2$done, path_suffix = "_test",
                                           BPPARAM = BiocParallel::SerialParam()))
  df2 <- ORFik::read.experiment("all_samples-Homo_sapiens_test", validate = FALSE, output.env = new.env())
  expect_false(dir.exists(file.path(ORFik::QCfolder(df2), "countTable_fst")))
})

test_that("collection refuses study count tables whose labels do not match the experiment", {
  w <- fake_organism()
  s <- ORFik::read.experiment(w$done[[1]], validate = FALSE, output.env = new.env())
  f <- file.path(ORFik::QCfolder(s), "countTable_mrna.qs")
  ct <- qs2::qs_read(f); colnames(ct) <- rev(colnames(ct)); qs2::qs_save(ct, f)
  expect_error(suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done,
                                                        path_suffix = "_test", BPPARAM = BiocParallel::SerialParam())),
               "do not match the experiment labels")
})

test_that("run_forked returns results in order, keeps NULL results and propagates errors", {
  r <- run_forked(list(a = function() 1, b = function() NULL, c = function() "x"), parallel = TRUE)
  expect_identical(r, list(a = 1, b = NULL, c = "x"))
  expect_identical(run_forked(list(a = function() 1, b = function() NULL), parallel = FALSE), list(a = 1, b = NULL))
  expect_error(run_forked(list(ok = function() 1, bad = function() stop("boom")), parallel = TRUE), "bad.*boom")
})

test_that("run_forked kills children that do not finish within the timeout instead of hanging", {
  skip_if_not(dir.exists("/proc"))
  t0 <- Sys.time()
  expect_error(run_forked(list(fast = function() 1, stuck = function() Sys.sleep(120)), parallel = TRUE, timeout = 3),
               "stuck.*did not finish within 3 s")
  expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 60)
  expect_identical(run_forked(list(a = function() 1, b = function() NULL), parallel = TRUE, timeout = 60),
                   list(a = 1, b = NULL))
  expect_error(run_forked(list(bad = function() stop("boom")), parallel = TRUE, timeout = 60), "bad.*boom")
})

test_that("in_forked_child() is TRUE only in forked children (ofst_derive then runs single-threaded)", {
  expect_false(in_forked_child())
  expect_true(run_forked(list(a = function() in_forked_child()), parallel = TRUE)$a)
})

test_that("collection with count_tables = FALSE writes the experiment only (side-by-side cache prebuild)", {
  w <- fake_organism()
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_csvonly",
                                           BPPARAM = BiocParallel::SerialParam(), count_tables = FALSE))
  df <- ORFik::read.experiment("all_samples-Homo_sapiens_csvonly", validate = FALSE, output.env = new.env())
  expect_equal(nrow(df), 4L)
  expect_false(any(file.exists(file.path(ORFik::QCfolder(df), paste0("countTable_", c("mrna", "cds"), ".qs")))))
  # the later full run over the same build fills the count tables and keeps the experiment identical
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_csvonly",
                                           BPPARAM = BiocParallel::SerialParam()))
  df2 <- ORFik::read.experiment("all_samples-Homo_sapiens_csvonly", validate = FALSE, output.env = new.env())
  expect_equal(ORFik::filepath(df2, "default"), ORFik::filepath(df, "default"))
  expect_true(file.exists(file.path(ORFik::QCfolder(df2), "countTable_cds.qs")))
})

test_that("group tracks (several libraries): one-pass derive equals the separate steps", {
  skip_if(utils::packageVersion("ORFik") < "1.29.25", "multi-library ofst_derive needs ORFik >= 1.29.25")
  tmpl <- ORFik::ORFik.template.experiment()
  rfp <- tmpl[tmpl$libtype == "RFP", ][1:2, ]
  run <- function(opt) {
    d <- file.path(tempfile(paste0("grp_", opt)), "exp"); dir.create(d, recursive = TRUE)
    for (i in 1:2) {
      x <- fst::read_fst(ORFik::filepath(rfp[i, ], "default"), as.data.table = TRUE)
      x <- x[, .(score = sum(score)), keyby = .(seqnames, start, strand, size)]; data.table::setkey(x, NULL)
      fst::write_fst(x, file.path(d, paste0("grp", i, ".ofst")))
    }
    ORFik::create.experiment(d, exper = paste0("grp_", opt), txdb = tmpl@txdb, fa = tmpl@fafile, libtype = "RFP",
                             condition = c("grp1", "grp2"), organism = "Homo sapiens", saveDir = d)
    df <- ORFik::read.experiment(file.path(d, paste0("grp_", opt, ".csv")), output.env = new.env())
    withr::with_options(list(massiveNGSpipe.ofst_derive = opt), suppressMessages(make_additional_formats_internal(df, parallel = FALSE)))
    d
  }
  a <- run(TRUE); b <- run(FALSE)
  withr::defer({unlink(dirname(a), recursive = TRUE); unlink(dirname(b), recursive = TRUE)})
  fa <- sort(setdiff(list.files(a, recursive = TRUE), "grp_TRUE.csv")); fb <- sort(setdiff(list.files(b, recursive = TRUE), "grp_FALSE.csv"))
  expect_identical(fa, fb)
  for (f in fa[grepl("\\.(covqs|qs)$", fa)]) expect_equal(ORFik:::read_RDSQS(file.path(a, f)), ORFik:::read_RDSQS(file.path(b, f)), info = f)
  for (f in fa[grepl("\\.bigWig$", fa)]) {
    x <- rtracklayer::import.bw(file.path(a, f)); y <- rtracklayer::import.bw(file.path(b, f))
    expect_equal(sum(x$score * BiocGenerics::width(x)), sum(y$score * BiocGenerics::width(y)), info = f)
  }
})

test_that("collection without a suffix calls the RiboCrypt ortholog index hook; suffixed builds do not", {
  w <- fake_organism()
  calls <- list()
  # explicit .package: without it testthat aborts when ORFik is also loaded with pkgload ("Multiple packages loaded")
  local_mocked_bindings(refresh_ortholog_species_index = function(organisms, config, ...) {
    calls[[length(calls) + 1]] <<- organisms; invisible("mocked") }, .package = "massiveNGSpipe")
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_hook",
                                           BPPARAM = BiocParallel::SerialParam(), count_tables = FALSE))
  expect_length(calls, 0)
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done,
                                           BPPARAM = BiocParallel::SerialParam(), count_tables = FALSE))
  expect_equal(calls, list("Homo sapiens"))
})

test_that("unmocked, the collection hook finds no index in the fake world and the step completes", {
  w <- fake_organism()
  expect_message(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done,
                                         BPPARAM = BiocParallel::SerialParam(), count_tables = FALSE),
                 "Ortholog species index: no index")
  expect_true(file.exists(file.path(w$exp, "all_samples-Homo_sapiens.csv")))
})

test_that("collection keeps the studies' Run ids when the file names hold no SRR/ERR/DRR id (local studies)", {
  w <- fake_organism()
  # local studies: Run ids that are not in the file names (the file-name search would find SRR... or nothing)
  for (s in w$done) {
    f <- file.path(w$exp, paste0(s, ".csv")); x <- readLines(f)
    writeLines(sub(",\"?SRR([0-9]+)\"?$", ",LIB\\1", x), f)
  }
  studies <- lapply(w$done, ORFik::read.experiment, validate = FALSE, output.env = new.env())
  expect_equal(unlist(lapply(studies, ORFik::runIDs), use.names = FALSE), paste0("LIB", c(1001, 1002, 2001, 2002)))
  suppressMessages(pipeline_collection_org(w$config, pipelines = list(), done_experiments = w$done, path_suffix = "_runs",
                                           BPPARAM = BiocParallel::SerialParam(), count_tables = FALSE))
  df <- ORFik::read.experiment("all_samples-Homo_sapiens_runs", validate = FALSE, output.env = new.env())
  expect_equal(ORFik::runIDs(df), paste0("LIB", c(1001, 1002, 2001, 2002)))
  # studies without a Run column: the file-name search, as before
  no_run <- df; no_run$Run <- NULL
  expect_equal(collection_run_ids(no_run), paste0("SRR", c(1001, 1002, 2001, 2002)))
})
