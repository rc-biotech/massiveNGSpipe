# Pathway scores (collection product "library_geneset_scores" v2) and the cross-species atlas on synthetic data.

pathway_toy <- function(n_genes = 300L, n_study = 4L, per_study = 10L, seed = 1L) {
  set.seed(seed)
  n_lib <- n_study * per_study
  runs <- data.table::data.table(Run = sprintf("SRR%05d", seq_len(n_lib)), study = rep(paste0("PRJ", seq_len(n_study)), each = per_study),
                                 libtype = "RFP", inhibitor = "chx")
  base <- stats::rexp(n_genes, 1 / 200) + 20
  # module A (genes 1:20) shares a library factor, module B (21:40) independent noise
  fa <- stats::rnorm(n_lib, 0, 0.5)
  lf <- matrix(stats::rnorm(n_genes * n_lib, 0, 0.3), n_genes, n_lib)
  lf[1:20, ] <- lf[1:20, ] + rep(fa, each = 20)
  counts <- matrix(stats::rpois(n_genes * n_lib, base * exp(lf) * 2000), n_genes, n_lib,
                   dimnames = list(paste0("T", seq_len(n_genes)), runs$Run))
  genes <- data.table::data.table(tx = rownames(counts), gene = sprintf("ENSG%011d", seq_len(n_genes)), symbol = paste0("SYM", seq_len(n_genes)))
  modules <- data.table::data.table(module = rep(c("A", "B"), each = 20), symbol = paste0("SYM", 1:40), hgene = sprintf("ENSG%011d", 1:40),
                                    label = rep(c("Module A", "Module B"), each = 20), group = "g")
  list(counts = counts, genes = genes, runs = runs, modules = modules, fa = fa)
}

toy_params <- function() {
  p <- pathway_params(); p$n_null <- 200L; p$min_libs <- 10L; p$min_studies <- 2L; p$min_cds_reads <- 1e3; p
}

test_that("coupling detects the co-regulated module and not the independent one", {
  x <- pathway_toy()
  res <- pathway_collection_compute(x$counts, x$genes, x$runs, "Homo sapiens", NULL, x$modules, params = toy_params())
  cp <- res$coupling
  expect_true(all(c("A", "B") %in% cp$module))
  expect_true(all(cp$evaluated))
  expect_lt(cp[module == "A", p_emp], 0.01)
  expect_gt(cp[module == "B", p_emp], 0.01)
  expect_gt(cp[module == "A", excess], cp[module == "B", excess])
  expect_identical(cp[module == "A", label], "Module A")
  expect_true(res$filter$pass)
  expect_equal(nrow(res$members[module == "A"]), 20L)
  expect_true(all(c("r_A", "r_B") %in% names(res$gene_coupling)))
  expect_true(nrow(res$per_study) > 0L)
  expect_equal(nrow(res$pairs), 1L)
})

test_that("library scores: one row per Run, fig6 = study-centred abs, ctr has study median 0, score tracks the factor", {
  x <- pathway_toy()
  res <- pathway_collection_compute(x$counts, x$genes, x$runs, "Homo sapiens", NULL, x$modules, params = toy_params())
  s <- res$library_scores
  expect_identical(s$Run, x$runs$Run)
  expect_true(all(paste0(c("abs_", "rel_", "ctr_", "fig6_"), "A") %in% names(s)))
  expect_true(all(paste0("bg_d", 1:10) %in% names(s)))
  expect_equal(s[, mean(fig6_A), by = study]$V1, rep(0, 4), tolerance = 1e-12)
  expect_equal(s[, stats::median(ctr_A), by = study]$V1, rep(0, 4), tolerance = 1e-12)
  expect_equal(s$fig6_A, s$abs_A - stats::ave(s$abs_A, s$study), tolerance = 1e-12)
  expect_gt(stats::cor(s$fig6_A, x$fa - stats::ave(x$fa, x$runs$study)), 0.9)
  expect_true(all(s$fig6_set) && all(s$eligible) && all(s$n_study == 10L))
})

test_that("inhibitor and low-depth libraries are scored (abs) but not centred", {
  x <- pathway_toy()
  x$runs[1, inhibitor := "harringtonine"]
  x$counts[, 2] <- 0; x$counts[1:50, 2] <- 1
  res <- pathway_collection_compute(x$counts, x$genes, x$runs, "Homo sapiens", NULL, x$modules, params = toy_params())
  s <- res$library_scores
  expect_false(s$elongation[1]); expect_true(s$low_depth[2])
  expect_false(any(s$eligible[1:2])); expect_false(any(s$fig6_set[1:2]))
  expect_true(all(is.na(s$fig6_A[1:2])) && all(is.na(s$ctr_A[1:2])))
  expect_false(is.na(s$abs_A[1]))
  expect_equal(res$filter$libs, 38L)
})

test_that("too few libraries: no coupling, flags still written", {
  x <- pathway_toy(n_study = 2L, per_study = 3L)
  res <- pathway_collection_compute(x$counts, x$genes, x$runs, "Homo sapiens", NULL, x$modules, params = toy_params())
  expect_false(res$filter$pass)
  expect_null(res$coupling)
  expect_identical(res$library_scores$Run, x$runs$Run)
  expect_false(any(res$library_scores$fig6_set))
})

test_that("non-human species: orthologs by best human partner, family rule keeps the most expressed paralog", {
  x <- pathway_toy()
  x$genes[, gene := paste0("Y", seq_len(.N))]
  orth <- data.table::data.table(organism_1 = "Homo sapiens", gene_1 = c(sprintf("ENSG%011d", 1:40), "ENSG00000000001"),
                                 organism_2 = "Fakeus organismus", gene_2 = c(paste0("Y", 1:40), "Y300"),
                                 type = "ortholog_one2one", identity_1 = c(rep(80, 40), 15), identity_2 = c(rep(80, 40), 15),
                                 score = 1, high_confidence = c(rep(1L, 40), 0L))
  hs <- data.table::data.table(hgene = sprintf("ENSG%011d", 1:40), symbol = paste0("SYM", 1:40))
  o <- pathway_human_orthologs(orth, "Fakeus organismus", hs)
  expect_equal(nrow(o), 41L)
  res <- pathway_collection_compute(x$counts, x$genes, x$runs, "Fakeus organismus", o, x$modules, params = toy_params())
  # the 15 % identity pair is below the family-rule minimum: Y300 never enters module A
  expect_false("Y300" %in% res$members$gene)
  expect_equal(res$coupling[module == "A", coverage], 1)
  expect_lt(res$coupling[module == "A", p_emp], 0.01)
})

test_that("ortholog evidence tiers and the family rule: new low-confidence tiers stay out by default (w250)", {
  ty <- c("ortholog_one2one", "rbh", "ortholog_one2many", "ortholog_many2many", "ortholog_one2one", "rbh",
          "rbh_domain", "paralog_inparalog", "besthit_oneway", "something_else")
  hc <- c(1L, 1L, 1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L)
  expect_identical(ortholog_tier(ty, hc), c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 5L, 6L, NA))
  orth <- data.table::data.table(organism_1 = "Homo sapiens", gene_1 = sprintf("ENSG%011d", 1:6),
                                 organism_2 = "Fakeus organismus", gene_2 = paste0("Y", 1:6),
                                 type = c("ortholog_one2one", "rbh", "ortholog_many2many", "rbh_domain", "paralog_inparalog", "besthit_oneway"),
                                 identity_1 = c(80, 15, 25, 80, 80, 80), identity_2 = c(80, 15, 25, 80, 80, 80),
                                 score = 1, high_confidence = c(1L, 1L, 0L, 0L, 0L, 0L))
  hs <- data.table::data.table(hgene = sprintf("ENSG%011d", 1:6), symbol = paste0("SYM", 1:6))
  o <- pathway_human_orthologs(orth, "Fakeus organismus", hs)       # table without a tier column: derived
  expect_identical(o[order(gene), tier], c(1L, 1L, 3L, 4L, 5L, 6L))
  P <- pathway_params()
  expect_identical(P$family_max_tier, 3L)
  expect_identical(sort(pathway_ortholog_filter(o, P)$gene), c("Y1", "Y2", "Y3"))      # hc, or >= 20 % identity, tier <= 3
  expect_identical(sort(pathway_ortholog_filter(o, modifyList(P, list(family_max_tier = 5L)))$gene), paste0("Y", 1:5))
  expect_identical(sort(pathway_ortholog_filter(o, modifyList(P, list(family_max_tier = 6L)))$gene), paste0("Y", 1:6))
  # on a table with only the pre-2026-12-18 edge types the default rule equals the old one (hc == 1 | identity >= 20)
  old <- o[tier <= 3L]
  expect_identical(pathway_ortholog_filter(old, P), old[hc == 1L | identity >= P$min_identity_family])
  # a tier column in the table wins over the derived one
  orth2 <- data.table::copy(orth)[, tier := c(1L, 1L, 3L, 3L, 3L, 9L)]
  expect_identical(sort(pathway_ortholog_filter(pathway_human_orthologs(orth2, "Fakeus organismus", hs), P)$gene), paste0("Y", 1:5))
  # params without family_max_tier (older option lists): default 3
  P0 <- P; P0$family_max_tier <- NULL
  expect_identical(sort(pathway_ortholog_filter(o, P0)$gene), c("Y1", "Y2", "Y3"))
})

test_that("the collection product builds all outputs and the atlas classifies states", {
  x <- pathway_toy()
  root <- withr::local_tempdir()
  dir <- file.path(root, "all_samples-Homo_sapiens"); ref <- file.path(root, "ref")
  dir.create(file.path(dir, "QC_STATS"), recursive = TRUE); dir.create(ref)
  qs2::qs_save(x$counts, file.path(dir, "QC_STATS", "countTable_cds.qs"))
  fst::write_fst(data.frame(ensembl_gene_id = x$genes$gene, external_gene_name = x$genes$symbol, ensembl_tx_name = x$genes$tx),
                 file.path(ref, "gene_symbol_tx_table.fst"))
  qc_file <- file.path(root, "qc.csv")
  data.table::fwrite(data.table::data.table(Run = x$runs$Run, BioProject = x$runs$study, INHIBITOR = "chx"), qc_file)
  mod_file <- file.path(root, "modules.tsv"); data.table::fwrite(x$modules, mod_file, sep = "\t")
  p <- toy_params()
  withr::local_options(massiveNGSpipe.pathway_params = p)
  local_mocked_bindings(pathway_modules_human = function(file = mod_file) data.table::fread(mod_file, sep = "\t"))
  ctx <- collection_product_context(dir = dir, runs = x$runs$Run, study = x$runs$study, organism = "Homo sapiens",
                                    qc_file = qc_file, reference_dir = ref, exp_dir = root)
  res <- collection_products_update(ctx, products = "library_geneset_scores")
  expect_identical(res$status, "built")
  out <- file.path(dir, "app_products", pathway_output_names())
  expect_true(all(file.exists(out)))
  s <- fst::read_fst(out[1], as.data.table = TRUE)
  expect_identical(s$Run, x$runs$Run)
  expect_identical(basename(out[1]), "library_geneset_scores.fst")
  expect_true(all(c("score_TOP", "score_ISR") %in% names(s)))   # deprecated aliases (modules RP / ISR absent here: NA)
  expect_true(all(is.na(s$score_TOP)))
  # the public metrics table takes only the score_ aliases, never the (unpublished) module scores
  m <- collection_products_update(ctx, products = "library_metrics")
  lm <- fst::read_fst(file.path(dir, "app_products", "library_metrics_all_samples-Homo_sapiens.fst"), as.data.table = TRUE)
  expect_true(all(c("score_TOP", "score_ISR") %in% names(lm)))
  expect_false(any(grepl("^(abs|rel|ctr|fig6|bg)_", names(lm))))
  expect_identical(collection_products_update(ctx, products = "library_geneset_scores")$status, "fresh")
  # atlas from this collection: A significant, B not detected / underpowered (single species, few studies)
  at <- pathway_atlas_build(file.path(dir, "app_products"), min_modules_species = 1L,
                            absence = data.table::data.table(scope = character(), module = character(), reason = character()))
  expect_identical(at[module == "A", state], "significant")
  expect_true(at[module == "B", state] %in% c("not detected", "underpowered"))
  expect_identical(at$clade[1], "Mammals")
  # a species failing the library filter: one "not evaluated" row per module (all species listed), or left out
  d2 <- file.path(root, "failed", "app_products"); dir.create(d2, recursive = TRUE)
  fst::write_fst(data.frame(sp = "Mus musculus", libs = 5L, studies = 1L, pass = FALSE), file.path(d2, "pathway_filter.fst"))
  no_abs <- data.table::data.table(scope = character(), module = character(), reason = character())
  at2 <- pathway_atlas_build(c(file.path(dir, "app_products"), d2), min_modules_species = 1L, absence = no_abs)
  expect_identical(at2[sp == "Mus musculus", state], c("not evaluated", "not evaluated"))
  expect_true(all(!is.na(at2[sp == "Mus musculus", filter_reason])) && all(is.na(at2[sp == "Homo sapiens", filter_reason])))
  expect_identical(at2[sp == "Homo sapiens", state], at[, state])
  at3 <- pathway_atlas_build(c(file.path(dir, "app_products"), d2), min_modules_species = 1L, absence = no_abs, include_failed = FALSE)
  expect_false("Mus musculus" %in% at3$sp)
})

test_that("deprecated aliases: score_TOP = ctr_RP, score_ISR = ctr_ISR, NA when a module is missing", {
  s <- data.table::data.table(Run = c("a", "b", "c"), ctr_RP = c(0.1, -0.2, NA), ctr_ISR = c(1, 2, 3), rel_RP = 9)
  a <- pathway_score_aliases(s)
  expect_identical(a$score_TOP, s$ctr_RP)
  expect_identical(a$score_ISR, s$ctr_ISR)
  expect_false("score_TOP" %in% names(s))          # input not modified by reference
  b <- pathway_score_aliases(s[, .(Run, ctr_RP)])
  expect_true(all(is.na(b$score_ISR)) && is.double(b$score_ISR))
})
