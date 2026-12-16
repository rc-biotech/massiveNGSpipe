library(data.table)

toy_obo <- function() {
  f <- tempfile(fileext = ".obo")
  writeLines(c(
    "format-version: 1.2", "data-version: releases/2099-01-01", "",
    "[Term]", "id: GO:0000001", "name: root process", "namespace: biological_process", "",
    "[Term]", "id: GO:0000002", "name: child A", "namespace: biological_process", "is_a: GO:0000001 ! root process", "",
    "[Term]", "id: GO:0000003", "name: child B", "namespace: biological_process", "alt_id: GO:0000099",
    "is_a: GO:0000001 ! root process", "",
    "[Term]", "id: GO:0000004", "name: grandchild", "namespace: biological_process", "is_a: GO:0000002 ! child A",
    "relationship: part_of GO:0000003 ! child B", "relationship: regulates GO:0000005 ! other", "",
    "[Term]", "id: GO:0000005", "name: other", "namespace: molecular_function", "",
    "[Term]", "id: GO:0000006", "name: old", "namespace: biological_process", "is_obsolete: true",
    "replaced_by: GO:0000002", "",
    "[Typedef]", "id: part_of", "name: part of"), f)
  f
}

test_that("go_obo_read parses terms, relations, alt ids and obsolete terms", {
  o <- go_obo_read(toy_obo())
  expect_equal(o$version, "releases/2099-01-01")
  expect_equal(nrow(o$terms), 6L)
  expect_equal(o$terms[term_id == "GO:0000005", ontology], "MF")
  expect_true(o$terms[term_id == "GO:0000006", obsolete])
  expect_equal(o$terms[term_id == "GO:0000003", alt_ids], "GO:0000099")
  expect_setequal(o$edges[child == "GO:0000004", paste(rel, parent)],
                  c("is_a GO:0000002", "part_of GO:0000003", "regulates GO:0000005"))
})

test_that("go_ancestors follows is_a + part_of only and go_propagate maps alt / obsolete ids", {
  o <- go_obo_read(toy_obo())
  a <- go_ancestors(o$edges)
  expect_setequal(a[term_id == "GO:0000004", ancestor], c("GO:0000004", "GO:0000002", "GO:0000003", "GO:0000001"))
  d <- data.table(gene_id = c("g1", "g2", "g3", "g4"), term_id = c("GO:0000004", "GO:0000099", "GO:0000006", "GO:0000005"))
  p <- go_propagate(d, a, o$terms)
  expect_setequal(p[gene_id == "g1", term_id], c("GO:0000004", "GO:0000002", "GO:0000003", "GO:0000001"))
  expect_setequal(p[gene_id == "g2", term_id], c("GO:0000003", "GO:0000001"))   # alt id -> primary id
  expect_setequal(p[gene_id == "g3", term_id], c("GO:0000002", "GO:0000001"))   # obsolete -> replaced_by
  expect_equal(p[gene_id == "g4", term_id], "GO:0000005")                        # not via regulates
})

test_that("go_map_source matches ids first (locus tag underscore variants) and only unique symbols", {
  genes <- data.table(ensembl_gene_id = c("BSU_00010", "BSU_00020", "LOC123", "g4", "g5"),
                      ensembl_tx_name = c("t1", "t2", "t3", "t4", "t5"),
                      external_gene_name = c("dnaA", "dnaN", NA, "abcA", "dup"), uniprot_id = NA_character_)
  keys <- go_gene_keys(genes)
  src <- list(ids = data.table(id = c("P1", "P2", "P3"), key_value = go_norm_key(c("BSU00010", "X9", "Z1"))),
              symbols = data.table(id = c("P2", "P3", "P4", "P5"), key_value = c("DNAN", "ABCA", "DUP", "DUP")),
              go = data.table(id = c("P1", "P2", "P3", "P4", "P5"), term_id = c("GO:1", "GO:2", "GO:3", "GO:4", "GO:5")))
  m <- go_map_source(keys, src)
  expect_equal(m[gene_id == "BSU_00010", match], "id")
  expect_equal(m[gene_id == "BSU_00020", term_id], "GO:2")
  expect_equal(m[gene_id == "g4", match], "symbol")
  expect_false("g5" %in% m$gene_id)           # ambiguous symbol in the source
  bridge <- data.table(gene_id = "LOC123", key_value = "GID:123")
  src2 <- list(ids = data.table(id = "P9", key_value = "GID:123"), symbols = data.table(id = character(), key_value = character()),
               go = data.table(id = "P9", term_id = "GO:9"))
  expect_equal(go_map_source(keys, src2)$gene_id, "LOC123")   # LOC ids carry their GeneID
})

toy_store <- function() {
  set.seed(1)
  genes <- sprintf("g%03d", 1:200)
  gg <- rbind(data.table(gene_id = genes[1:40], term_id = "T1"), data.table(gene_id = genes[21:60], term_id = "T2"),
              data.table(gene_id = genes[1:38], term_id = "T3"), data.table(gene_id = genes[100:150], term_id = "T4"),
              data.table(gene_id = genes, term_id = "T5"))
  terms <- data.table(term_id = paste0("T", 1:5), name = paste("term", 1:5), ontology = "BP", n_genes = gg[, .N, by = term_id]$N)
  list(gene_go = gg, terms = terms, genes = genes)
}

test_that("go_ora equals the one-sided Fisher test and respects the universe", {
  s <- toy_store()
  sets <- go_sets(s, s$genes[1:180], min_size = 5, max_size = 190)
  hits <- c(s$genes[1:15], s$genes[190:195])   # 190.. are outside the universe
  r <- go_ora(sets, hits)
  t1 <- r[term_id == "T1"]
  expect_equal(t1$n_group, 15L); expect_equal(t1$n_universe, 180L); expect_equal(t1$n_hits, 15L)
  ft <- fisher.test(matrix(c(15, 0, 25, 140), 2), alternative = "greater")$p.value
  expect_equal(t1$pvalue, ft, tolerance = 1e-10)
  expect_false("T5" %in% r$term_id && r[term_id == "T5", set_size] > 180)
  expect_true(all(r$padj >= r$pvalue))
})

test_that("go_rank reproduces limma::cameraPR", {
  skip_if_not_installed("limma")
  s <- toy_store()
  set.seed(2)
  st <- setNames(rnorm(200), s$genes); st[1:40] <- st[1:40] + 1; st[100:150] <- st[100:150] - 0.5
  sets <- go_sets(s, s$genes, min_size = 5, max_size = 150)
  r <- go_rank(sets, st)
  idx <- split(sets$gene_id, sets$term_id)
  lim <- limma::cameraPR(st, lapply(idx, function(g) match(g, names(st))), inter.gene.cor = 0.01, sort = FALSE)
  m <- r[match(rownames(lim), term_id)]
  expect_equal(m$pvalue, lim$PValue, tolerance = 1e-8)
  expect_equal(m$direction, as.character(lim$Direction))
  expect_equal(r[term_id == "T1", direction], "Up")
})

test_that("go_reduce clusters overlapping significant terms", {
  s <- toy_store()
  sets <- go_sets(s, s$genes, min_size = 5, max_size = 150)
  r <- go_reduce(go_ora(sets, s$genes[1:30]), sets, padj_max = 0.05)
  expect_equal(r[term_id == "T1", cluster], r[term_id == "T3", cluster])   # 38/40 shared
  expect_equal(sum(r[cluster == r[term_id == "T1", cluster], representative]), 1L)
})

test_that("go_contrast_groups builds 1D and 2D groups with directions", {
  ids <- sprintf("g%03d", 1:6)
  res <- rbind(
    data.table(measure = "rna", gene_id = ids, lfc = c(2, -2, 0.1, 1.5, 0, 0), stat = c(5, -5, 0.2, 4, 0, 0),
               padj = c(0.001, 0.001, 0.9, 0.01, 0.9, NA), pvalue = c(1e-4, 1e-4, 0.8, 1e-3, 0.8, NA), class = NA_character_),
    data.table(measure = "ribo", gene_id = ids, lfc = c(2, -2, 2, 0.1, 0, 0), stat = c(5, -5, 4, 0.1, 0, 0),
               padj = c(0.001, 0.001, 0.001, 0.9, 0.9, NA), pvalue = c(1e-4, 1e-4, 1e-4, 0.8, 0.8, NA), class = NA_character_),
    data.table(measure = "te", gene_id = ids, lfc = c(0, 0, 1.9, -1.4, 0, 0), stat = c(0, 0, 4, -4, 0, 0),
               padj = c(0.9, 0.9, 0.001, 0.01, 0.9, NA), pvalue = c(0.8, 0.8, 1e-4, 1e-3, 0.8, NA),
               class = c("Forwarded", "Forwarded", "Translation", "Buffered", "No change", "Not tested")))
  g <- go_contrast_groups(res)
  expect_setequal(g$groups[axis == "rna" & group == "up", gene_id], c("g001", "g004"))
  expect_equal(g$groups[axis == "class" & group == "Translation up", gene_id], "g003")
  expect_equal(g$groups[axis == "class" & group == "Buffered down", gene_id], "g004")
  expect_setequal(g$groups[axis == "class" & grepl("Forwarded", group), group], c("Forwarded up", "Forwarded down"))
  expect_false("g006" %in% g$universe$class)
  expect_equal(length(g$universe$rna), 5L)
})

test_that("go_enrich_study runs end to end on a toy differential product", {
  s <- toy_store()
  set.seed(3)
  mk <- function(m, shift) {
    lfc <- rnorm(200, 0, 0.3); lfc[1:40] <- lfc[1:40] + shift
    se <- rep(0.2, 200); st <- lfc / se; p <- 2 * pnorm(-abs(st))
    data.table(contrast_id = "C:a_vs_b", measure = m, id = paste0("tx", 1:200), gene = paste0("S", 1:200),
               mean = 10, lfc = lfc, se = se, shrunk = NA_real_, stat = st, pvalue = p, padj = p.adjust(p, "BH"),
               class = NA_character_)
  }
  res <- rbind(mk("rna", 0), mk("ribo", 1.5), mk("te", 1.5))
  res[measure == "te", class := "No change"]
  res[measure == "te" & padj < 0.05 & lfc > 0, class := "Translation"]
  idx <- data.table(contrast_id = "C:a_vs_b", measure = c("rna", "ribo", "te"), tested = TRUE)
  t2g <- data.table(id = paste0("tx", 1:200), gene_id = s$genes, symbol = paste0("S", 1:200))
  out <- go_enrich_study(res, idx, s, t2g, min_size = 5, max_size = 150)
  expect_true(all(c("results", "groups") %in% names(out)))
  r <- out$results
  expect_true(r[axis == "ribo" & group == "up" & term_id == "T1", padj] < 1e-6)
  expect_true(r[axis == "class" & group == "Translation up" & term_id == "T1", padj] < 1e-6)
  expect_equal(r[axis == "ribo" & group == "ranked" & term_id == "T1", direction], "Up")
  expect_false(any(r$axis == "rna" & r$group == "up" & r$term_id == "T1" & r$padj < 0.05))
  expect_match(r[axis == "ribo" & group == "up" & term_id == "T1", genes], "^S")
  expect_true(out$groups[axis == "ribo" & group == "up", n_sig_terms] >= 1L)
})

test_that("go_external_links prefill g:Profiler and STRING and skip unsupported organisms", {
  l <- go_external_links(c("RPL3", "RPS6", "RPS6", NA), organism_gprofiler = "hsapiens", taxid = "9606")
  expect_match(l[["gprofiler"]], "^https://biit.cs.ut.ee/gprofiler/gost\\?organism=hsapiens&query=RPL3%0ARPS6&")
  expect_match(l[["string"]], "identifiers=RPL3%0DRPS6&species=9606$")
  expect_true(is.na(go_external_links("x")[["gprofiler"]]))
})

test_that("go plots build for a toy result", {
  s <- toy_store()
  sets <- go_sets(s, s$genes, min_size = 5, max_size = 150)
  r <- go_reduce(go_ora(sets, s$genes[1:30]), sets)
  r[, `:=`(contrast_id = "C", axis = "ribo", group = "up", analysis = "ora", name = paste("term", term_id))]
  expect_s3_class(go_plot_dot(r, "C", "ribo", "up"), "ggplot")
  expect_s3_class(go_plot_groups(r, "C"), "ggplot")
})

test_that("go_source_gff reads PGAP GO terms and aliases; build uses them and bridges old locus tags", {
  gff <- tempfile(fileext = ".gff")
  writeLines(c("##gff-version 3",
    "chr\tRefSeq\tgene\t1\t90\t.\t+\t.\tID=gene-ABC_RS00005;Name=dnaA;gbkey=Gene;gene=dnaA;locus_tag=ABC_RS00005;old_locus_tag=Abc_0001",
    "chr\tProtein Homology\tCDS\t1\t90\t.\t+\t0\tID=cds-WP_1.1;Parent=gene-ABC_RS00005;Dbxref=GenBank:WP_1.1;Ontology_term=GO:0000004,GO:0000005;go_process=grandchild|0000004||IEA;locus_tag=ABC_RS00005;protein_id=WP_1.1",
    "chr\tRefSeq\tgene\t100\t190\t.\t+\t.\tID=gene-ABC_RS00010;locus_tag=ABC_RS00010;old_locus_tag=Abc_0002",
    "chr\tProtein Homology\tCDS\t100\t190\t.\t+\t0\tID=cds-WP_2.1;Parent=gene-ABC_RS00010;locus_tag=ABC_RS00010;protein_id=WP_2.1"), gff)
  src <- go_source_gff(gff)
  expect_setequal(src$go[gene == "ABC_RS00005", term_id], c("GO:0000004", "GO:0000005"))
  expect_true(all(go_norm_key(c("Abc_0002", "WP_2.1")) %in% src$aliases[gene == "ABC_RS00010", key_value]))
  o <- go_obo_read(toy_obo())
  genes <- data.table(ensembl_gene_id = c("ABC_RS00005", "ABC_RS00010"), ensembl_tx_name = c("ABC_RS00005", "ABC_RS00010"),
                      external_gene_name = c("dnaA", NA))
  uni <- list(ids = data.table(id = "Q1", key_value = go_norm_key("Abc_0002")), symbols = data.table(id = character(), key_value = character()),
              go = data.table(id = "Q1", term_id = "GO:0000003"))
  s <- go_annotation_build(genes, o, uniprot = uni, gff = src)
  expect_setequal(s$gene_go[gene_id == "ABC_RS00005", term_id], c("GO:0000004", "GO:0000002", "GO:0000003", "GO:0000001", "GO:0000005"))
  expect_setequal(s$gene_go[gene_id == "ABC_RS00010", term_id], c("GO:0000003", "GO:0000001"))   # via old_locus_tag
  expect_equal(s$mapping[gene_id == "ABC_RS00010", sources], "uniprot")
  gtf <- tempfile(fileext = ".gtf")
  writeLines('chr\tens\tgene\t1\t9\t.\t+\t.\tgene_id "G1"; gene_name "abc"; db_xref "GeneID:42";', gtf)
  expect_true("GID:42" %in% go_source_gff(gtf)$aliases$key_value)
})

test_that("go_annotation_transfer fills only unannotated genes and flags them", {
  s <- toy_store(); s$mapping <- data.table(gene_id = unique(s$gene_go$gene_id), n_direct = 1L, sources = "uniprot", match = "id")
  s$coverage <- list()
  target <- list(gene_go = data.table(gene_id = "x1", term_id = "T4"), terms = s$terms[term_id == "T4"],
                 mapping = data.table(gene_id = "x1", n_direct = 1L, sources = "uniprot", match = "id"), coverage = list())
  pairs <- data.table(gene = c("x1", "x2", "x3"), hub_gene = c("g001", "g002", "nohub"))
  t <- go_annotation_transfer(target, s, pairs)
  expect_equal(t$gene_go[gene_id == "x1", term_id], "T4")                    # direct annotation kept, nothing added
  expect_setequal(t$gene_go[gene_id == "x2", term_id], c("T1", "T3", "T5"))
  expect_true(all(t$gene_go[gene_id == "x2", transferred]))
  expect_false(any(t$gene_go[gene_id == "x1", transferred]))
  expect_false("x3" %in% t$gene_go$gene_id)
  expect_equal(t$coverage$n_transferred, 1L)
})

test_that("systematic ids with dots are not truncated and ambiguous keys never map (review A1)", {
  expect_equal(go_norm_key(c("Tb927.8.1234", "SPAC1952.02", "ENST00000263025.9", "XP_011493262.1", "AAC73112.1", "C34E10.1")),
               c("TB927.8.1234", "SPAC1952.02", "ENST00000263025", "XP011493262", "AAC73112", "C34E10.1"))
  genes <- data.table(ensembl_gene_id = c("Tb927.8.1234", "Tb927.8.1235", "SPAC1952.02"),
                      ensembl_tx_name = c("Tb927.8.1234:mRNA", "Tb927.8.1235:mRNA", "SPAC1952.02.1"), external_gene_name = NA_character_)
  keys <- go_gene_keys(genes)
  src <- list(ids = data.table(id = c("P1", "P2", "P3", "P4"), key_value = go_norm_key(c("Tb927.8.1234", "TB927.8", "SPAC1952.02", "SPAC1952"))),
              symbols = data.table(id = character(), key_value = character()),
              go = data.table(id = c("P1", "P2", "P3", "P4"), term_id = c("GO:1", "GO:2", "GO:3", "GO:4")))
  m <- go_map_source(keys, src)
  expect_equal(m[gene_id == "Tb927.8.1234", term_id], "GO:1")
  expect_false("Tb927.8.1235" %in% m$gene_id)
  expect_equal(m[gene_id == "SPAC1952.02", term_id], "GO:3")
  # a key naming two of our genes is never used
  g2 <- data.table(ensembl_gene_id = c("a", "b"), ensembl_tx_name = c("SHARED", "SHARED"), external_gene_name = NA_character_)
  s2 <- list(ids = data.table(id = "Q", key_value = "SHARED"), symbols = data.table(id = character(), key_value = character()),
             go = data.table(id = "Q", term_id = "GO:9"))
  expect_equal(nrow(go_map_source(go_gene_keys(g2), s2)), 0L)
})

test_that("strain-prefixed locus tags map and synonyms cannot capture other genes (review A5)", {
  genes <- data.table(ensembl_gene_id = c("ZMO1_ZMO0374", "g2"), ensembl_tx_name = c("t1", "t2"), external_gene_name = c(NA, "abcB"))
  keys <- go_gene_keys(genes)
  src <- list(ids = data.table(id = c("U1", "U2", "U3"), key_value = go_norm_key(c("ZMO0374", "X", "Y"))),
              symbols = data.table(id = c("U2", "U3"), key_value = c("ABCB", "ABCB"), primary = c(TRUE, FALSE)),
              go = data.table(id = c("U1", "U3"), term_id = c("GO:1", "GO:3")))
  m <- go_map_source(keys, src)
  expect_equal(m[gene_id == "ZMO1_ZMO0374", term_id], "GO:1")
  expect_false("g2" %in% m$gene_id)   # ABCB is the primary symbol of unannotated U2: the synonym of U3 must not win
})

test_that("stratified ORA: one stratum = hypergeometric; removes an expression-confounded signal (review A2)", {
  expect_equal(go_phyper_sum(5, 20, 100, 15), phyper(4, 20, 80, 15, lower.tail = FALSE), tolerance = 1e-10)
  expect_equal(go_phyper_sum(6, c(10, 10), c(50, 50), c(8, 7)),
               sum(sapply(0:20, function(a) dhyper(a, 10, 40, 8) * phyper(6 - a - 1, 10, 40, 7, lower.tail = FALSE))), tolerance = 1e-10)
  set.seed(5)
  genes <- sprintf("g%04d", 1:1000)
  expr <- setNames(rexp(1000), genes)
  hi <- names(sort(expr, decreasing = TRUE))
  # term = 80 genes drawn from the top 30% expressed; group = genes called by a power curve that depends on expression only
  term <- sample(hi[1:300], 80)
  pcall <- setNames(pmin(0.9, 0.02 + 0.6 * rank(expr) / 1000)^3, genes)
  hits <- genes[runif(1000) < pcall[genes]]
  store <- list(gene_go = rbind(data.table(gene_id = term, term_id = "T"), data.table(gene_id = genes, term_id = "ALL")),
                terms = data.table(term_id = c("T", "ALL"), name = c("t", "all"), ontology = "BP", n_genes = c(80L, 1000L)))
  sets <- go_sets(store, genes, min_size = 5, max_size = 1000)
  plain <- go_ora(sets, hits)
  strat <- go_ora(sets, hits, strata = go_strata(expr))
  expect_lt(plain[term_id == "T", pvalue], 1e-3)
  expect_gt(strat[term_id == "T", pvalue], 0.01)
  one <- go_ora(sets, hits, strata = setNames(rep(1L, 1000), genes))
  expect_equal(one[term_id == "T", pvalue], plain[term_id == "T", pvalue], tolerance = 1e-8)
})

test_that("go_term_correlation recovers the inter-gene correlation and go_rank uses it (review A3)", {
  set.seed(6)
  nc <- 200; genes <- sprintf("g%03d", 1:300)
  common <- rnorm(nc)
  z <- matrix(rnorm(300 * nc), 300, dimnames = list(genes, NULL))
  z[1:50, ] <- sqrt(0.3) * matrix(common, 50, nc, byrow = TRUE) + sqrt(0.7) * z[1:50, ]
  sets <- rbind(data.table(term_id = "COR", gene_id = genes[1:50]), data.table(term_id = "IND", gene_id = genes[101:150]))
  rc <- go_term_correlation(z, sets, shrink = 0)
  expect_equal(rc[term_id == "COR", rho_raw], 0.3, tolerance = 0.1)
  expect_lt(abs(rc[term_id == "IND", rho_raw]), 0.05)
  s <- toy_store(); st <- setNames(rnorm(200), s$genes); st[1:40] <- st[1:40] + 1
  sets2 <- go_sets(s, s$genes, min_size = 5, max_size = 150)
  a <- go_rank(sets2, st, rho = 0.01); b <- go_rank(sets2, st, rho = c(T1 = 0.4))
  expect_gt(b[term_id == "T1", pvalue], a[term_id == "T1", pvalue])
  expect_equal(b[term_id == "T3", rho], 0.01)
})

test_that("go_reduce on driver genes merges terms carried by the same hits across ontologies (review A4)", {
  res <- data.table(ontology = c("BP", "CC", "BP"), term_id = c("A", "B", "C"), pvalue = c(1e-9, 1e-8, 1e-7), padj = c(1e-8, 1e-7, 1e-6),
                    genes = list(paste0("r", 1:30), paste0("r", 1:25), c(paste0("r", 1:3), paste0("x", 1:20))))
  sets <- data.table(term_id = character(), gene_id = character())
  r <- go_reduce(res, sets, members = "genes")
  expect_equal(r[term_id == "B", cluster], r[term_id == "A", cluster])
  expect_false(r[term_id == "C", cluster] == r[term_id == "A", cluster])
  expect_equal(sum(r$representative), 2L)
})

test_that("the store guard warns on a collision-like store", {
  f <- tempfile(fileext = ".obo")
  writeLines(c("data-version: test", "", unlist(lapply(2:41, function(i) c("[Term]", sprintf("id: GO:%07d", i), sprintf("name: t%d", i),
                                                                         "namespace: biological_process", "is_a: GO:0000001", ""))),
               "[Term]", "id: GO:0000001", "name: root", "namespace: biological_process"), f)
  o <- go_obo_read(f)
  genes <- data.table(ensembl_gene_id = sprintf("G%03d", 1:300), ensembl_tx_name = sprintf("T%03d", 1:300), external_gene_name = NA_character_)
  terms <- sprintf("GO:%07d", 2:41)
  one <- list(ids = data.table(id = "P001", key_value = "G001"), symbols = data.table(id = character(), key_value = character()),
              go = data.table(id = "P001", term_id = terms))
  expect_silent(go_annotation_build(genes, o, uniprot = one))
  # the same 40-term set on every gene (what a prefix collision produced) triggers the guard
  src2 <- list(ids = data.table(id = sprintf("P%03d", 1:300), key_value = go_norm_key(genes$ensembl_gene_id)),
               symbols = data.table(id = character(), key_value = character()),
               go = data.table(id = rep(sprintf("P%03d", 1:300), each = 40), term_id = rep(terms, 300)))
  expect_warning(go_annotation_build(genes, o, uniprot = src2), "implausible")
})

test_that("go_tx2gene uses gene_symbol_tx_table, else the newest txLengths cache", {
  d <- tempfile("ref"); dir.create(file.path(d, "ORFik_optimized"), recursive = TRUE)
  fst::write_fst(data.frame(tx_id = 1:3, tx_name = c("T1", "T2", "T3"), gene_id = c("G1", "G1", "G2")),
                 file.path(d, "ORFik_optimized", "a_txLengths.fst"))
  # empty symbol table (as in 22 reference folders) -> txLengths fallback, symbol = gene id
  fst::write_fst(data.frame(), file.path(d, "gene_symbol_tx_table.fst"))
  x <- go_tx2gene(d)
  expect_equal(x$id, c("T1", "T2", "T3")); expect_equal(x$gene_id, c("G1", "G1", "G2")); expect_equal(x$symbol, x$gene_id)
  fst::write_fst(data.frame(ensembl_gene_id = c("G1", "G2"), external_gene_name = c("ABC", "DEF"), ensembl_tx_name = c("T1", "T3")),
                 file.path(d, "gene_symbol_tx_table.fst"))
  y <- go_tx2gene(d)
  expect_equal(y$id, c("T1", "T3")); expect_equal(y$symbol, c("ABC", "DEF"))
  unlink(file.path(d, c("gene_symbol_tx_table.fst", "ORFik_optimized/a_txLengths.fst")))
  expect_error(go_tx2gene(d), "No gene_symbol_tx_table")
})

test_that("go_axis_rho: rotated forwarded axis takes max(rna, ribo) rho, translational the te rho", {
  rho <- data.table(axis = c("rna", "ribo", "te", "rna", "ribo", "te"), term_id = rep(c("A", "B"), each = 3),
                    rho = c(0.3, 0.2, 0.05, 0.01, 0.1, 0.02))
  expect_equal(go_axis_rho(rho, "rot_forwarded")[c("A", "B")], c(A = 0.3, B = 0.1))
  expect_equal(go_axis_rho(rho, "rot_translational")[c("A", "B")], c(A = 0.05, B = 0.02))
  expect_equal(go_axis_rho(rho, "rna")[c("A", "B")], c(A = 0.3, B = 0.01))
  expect_equal(go_axis_rho(NULL, "te"), 0.01)
})

test_that("gene-term pairs with only NAS / ND evidence in gene2go are dropped from every source", {
  f <- tempfile(fileext = ".obo")
  writeLines(c("data-version: test", "", "[Term]", "id: GO:0000001", "name: root", "namespace: biological_process", "",
               "[Term]", "id: GO:0000002", "name: real", "namespace: biological_process", "is_a: GO:0000001", "",
               "[Term]", "id: GO:0000003", "name: nas only", "namespace: biological_process", "is_a: GO:0000001", ""), f)
  o <- go_obo_read(f)
  genes <- data.table(ensembl_gene_id = c("ENSG00000000001", "ENSG00000000002"), ensembl_tx_name = c("ENST1", "ENST2"),
                      external_gene_name = c("ABC", "DEF"))
  gi <- data.table(tax_id = "9606", GeneID = c("1", "2"), Symbol = c("ABC", "DEF"), LocusTag = "-", Synonyms = "-",
                   dbXrefs = c("Ensembl:ENSG00000000001", "Ensembl:ENSG00000000002"), type_of_gene = "protein-coding")
  g2 <- data.table(tax_id = "9606", GeneID = c("1", "1", "2", "2"), GO_ID = c("GO:0000002", "GO:0000003", "GO:0000003", "GO:0000003"),
                   Evidence = c("IDA", "NAS", "NAS", "IMP"), Qualifier = "involved_in")
  nc <- go_source_ncbi(gi, g2)
  expect_equal(nc$weak$term_id, "GO:0000003"); expect_equal(nc$weak$id, "GID:1")
  up <- list(ids = data.table(id = c("P1", "P2"), key_value = c("ENSG00000000001", "ENSG00000000002")),
             symbols = data.table(id = character(), key_value = character()),
             go = data.table(id = c("P1", "P1", "P2"), term_id = c("GO:0000002", "GO:0000003", "GO:0000003")))
  s <- go_annotation_build(genes, o, uniprot = up, ncbi = nc)
  gg <- s$gene_go
  # gene 1: NAS-only pair dropped from UniProt too; gene 2: NAS + IMP evidence keeps the pair
  expect_false(any(gg$gene_id == "ENSG00000000001" & gg$term_id == "GO:0000003"))
  expect_true(any(gg$gene_id == "ENSG00000000001" & gg$term_id == "GO:0000002"))
  expect_true(any(gg$gene_id == "ENSG00000000002" & gg$term_id == "GO:0000003"))
  expect_gte(s$coverage$weak_rows_dropped, 1L)
})
