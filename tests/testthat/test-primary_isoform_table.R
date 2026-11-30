pit_line <- function(feat, start, end, gene, tx, tags = character()) {
  tg <- paste0(vapply(tags, function(t) paste0(' tag "', t, '";'), ""), collapse = "")
  paste("1", "test", feat, start, end, ".", "+", ".", paste0('gene_id "', gene, '"; transcript_id "', tx, '";', tg),
        sep = "\t")
}
pit_tx <- function(gene, tx, exons, cds = list(), tags = character()) {
  st <- min(unlist(exons)); en <- max(unlist(exons))
  c(pit_line("transcript", st, en, gene, tx, tags),
    vapply(exons, function(e) pit_line("exon", e[1], e[2], gene, tx), ""),
    vapply(cds, function(e) pit_line("CDS", e[1], e[2], gene, tx), character(1)))
}
# A: t2 MANE (APPRIS on t1); B: t4 canonical, t5 APPRIS principal + longer CDS; C: non-coding;
# D: no tags, t8 longest CDS, t9 has the Ribo signal on its variable part
pit_reference <- function() {
  td <- tempfile("pit_ref_"); dir.create(file.path(td, "testorg"), recursive = TRUE)
  gtf <- file.path(td, "testorg", "Test.v1_ensembl.gtf")
  writeLines(c(
    pit_tx("A", "t1", list(c(100, 400)), list(c(110, 390))),
    pit_tx("A", "t2", list(c(100, 300)), list(c(110, 250)), tags = c("basic", "Ensembl_canonical", "MANE_Select")),
    pit_tx("A", "t3", list(c(100, 800))),
    pit_tx("B", "t4", list(c(1000, 1200)), list(c(1010, 1150)), tags = c("basic", "Ensembl_canonical")),
    pit_tx("B", "t5", list(c(1000, 1300)), list(c(1010, 1290)), tags = "basic"),
    pit_tx("C", "t6", list(c(2000, 2100))),
    pit_tx("C", "t7", list(c(2000, 2300))),
    pit_tx("D", "t8", list(c(3000, 3100), c(3300, 3450)), list(c(3010, 3100), c(3300, 3440))),
    pit_tx("D", "t9", list(c(3000, 3100), c(3150, 3250)), list(c(3010, 3100), c(3150, 3240)))), gtf)
  txdb <- suppressWarnings(suppressMessages(txdbmaker::makeTxDbFromGFF(gtf)))
  AnnotationDbi::saveDb(txdb, paste0(gtf, ".db"))
  appris <- file.path(td, "appris_test.txt")
  writeLines(c("gA\tA\tt1\t-\tPRINCIPAL:1", "gB\tB\tt5\t-\tPRINCIPAL:1", "gB\tB\tt4\t-\tALTERNATIVE:2"), appris)
  list(dir = td, gtf = gtf, appris = appris)
}

test_that("read_appris_principal parses labels and rejects other files", {
  f <- tempfile(); writeLines(c("g\tG1\tT1.2\tCCDS1\tPRINCIPAL:3", "g\tG1\tT2\t-\tALTERNATIVE:1",
                                "g\tG1\tT1.2\t-\tMINOR"), f)
  a <- read_appris_principal(f)
  expect_equal(a$id, c("T1.2", "T2"))
  expect_equal(a$appris_label, c("PRINCIPAL:3", "ALTERNATIVE:1"))
  expect_equal(a$appris_principal, c(3L, NA))
  h <- tempfile(); writeLines(c("Gene name\tGene ID\tTranscript ID\tCCDS ID\tAPPRIS Annotation\tMANE",
                                "g\tG1\tT5\tCCDS1\tPRINCIPAL:4\tMANE_Select", "g\tG1\tT6\t\tALTERNATIVE:1\t"), h)
  expect_equal(read_appris_principal(h)$appris_principal, c(4L, NA))
  bad <- tempfile(); writeLines(c("<html>", "<body>not found</body>"), bad)
  expect_error(read_appris_principal(bad))
  bad2 <- tempfile(); writeLines("g\tG1\tT1\t-\tPRINCIPAL:9", bad2)
  expect_error(read_appris_principal(bad2), "labels")
})

test_that("primary_isoform_signals reads GTF tags and NCBI GFF evidence", {
  f <- tempfile(fileext = ".gff3")
  writeLines(c(
    "1\tBestRefSeq\tmRNA\t1\t100\t.\t+\t.\tID=rna-NM_1.1;Parent=gene-X;tag=RefSeq Select",
    paste0("1\tGnomon\tmRNA\t1\t120\t.\t+\t.\tID=rna-XM_2.1;Parent=gene-X;model_evidence=Supporting evidence ",
           "includes similarity to: 3 Proteins%2C and 100%25 coverage of the annotated genomic feature by RNAseq ",
           "alignments%2C including 7 samples with support for all annotated introns")), f)
  s <- primary_isoform_signals(f)
  expect_equal(s$id, c("NM_1.1", "XM_2.1"))
  expect_equal(s$ncbi_curated, c(TRUE, FALSE))
  expect_equal(s$refseq_select, c(TRUE, FALSE))
  expect_equal(s$ncbi_evidence, c(0, 7030))
})

test_that("primary_isoform_table: tier order, schema, provenance and idempotency", {
  skip_if_not_installed("txdbmaker")
  r <- pit_reference()
  tab <- primary_isoform_table("testorg", r$gtf, appris = r$appris, expression_tracks = NULL, references_dir = r$dir)
  expect_equal(names(tab), PRIMARY_ISOFORM_COLUMNS)
  p <- tab[primary == TRUE]
  expect_equal(p$gene_id, c("A", "B", "C", "D"))
  expect_equal(p$tx_name, c("t2", "t5", "t7", "t8"))     # MANE > APPRIS > canonical; longest tx / CDS fallbacks
  expect_equal(p$primary_method, c("mane", "appris_principal", "longest_tx", "longest_cds"))
  expect_equal(tab[tx_name == "t3"]$candidate, FALSE)     # non-coding transcript of a coding gene
  expect_true(is.na(tab[tx_name == "t3"]$gene_rank))
  expect_equal(tab[tx_name == "t4"]$appris_label, "ALTERNATIVE:2")
  expect_equal(tab[gene_id == "B"]$gene_rank, 1:2)
  expect_true(tab[tx_name == "t5"]$gencode_basic)
  expect_false(tab[tx_name == "t1"]$gencode_basic)
  out <- primary_isoform_table_path("testorg", r$dir)
  expect_true(file.exists(out))
  back <- read_primary_isoform_table("testorg", references_dir = r$dir)
  expect_equal(back$tx_name, tab$tx_name)
  expect_equal(back$primary, tab$primary)
  prov <- attr(back, "provenance")
  expect_equal(unname(prov["organism"]), "testorg")
  expect_equal(unname(prov["use_appris"]), "TRUE")
  expect_match(prov["tier_order"], "^mane > appris_principal > ensembl_canonical")
  # idempotent: same inputs -> stored table returned, file untouched
  m0 <- file.mtime(out); Sys.sleep(1.1)
  again <- primary_isoform_table("testorg", r$gtf, appris = r$appris, expression_tracks = NULL, references_dir = r$dir)
  expect_equal(file.mtime(out), m0)
  expect_equal(again$tx_name, tab$tx_name)
  # other inputs: error unless overwrite; APPRIS labels only -> canonical decides gene B
  expect_error(primary_isoform_table("testorg", r$gtf, appris = r$appris, use_appris = FALSE,
                                     expression_tracks = NULL, references_dir = r$dir), "overwrite")
  noap <- primary_isoform_table("testorg", r$gtf, appris = r$appris, use_appris = FALSE, expression_tracks = NULL,
                                references_dir = r$dir, overwrite = TRUE)
  expect_equal(noap[primary == TRUE & gene_id == "B"]$tx_name, "t4")
  expect_equal(noap[tx_name == "t5"]$appris_principal, 1L)  # stored, not used
  expect_equal(read_primary_isoform_table(out, primary_only = TRUE)$tx_name, c("t2", "t4", "t7", "t8"))
})

test_that("expression tier: isoform-resolved Ribo density decides genes without annotation evidence", {
  skip_if_not_installed("txdbmaker")
  r <- pit_reference()
  si <- GenomeInfoDb::Seqinfo("1", 10000)
  cov <- GenomicRanges::GRanges("1", IRanges::IRanges(c(3020, 3150:3240), width = 1),
                                score = c(500, rep(1, 91)), seqinfo = si)
  fw <- file.path(r$dir, "fw.bigWig"); rv <- file.path(r$dir, "rv.bigWig")
  rtracklayer::export.bw(cov, fw)
  rtracklayer::export.bw(GenomicRanges::GRanges("1", IRanges::IRanges(1, 1), score = 0, seqinfo = si), rv)
  ex <- primary_isoform_expression(paste0(r$gtf, ".db"), c(fw, rv))
  expect_equal(ex[tx_name == "t9"]$ribo_width, 91)
  expect_equal(ex[tx_name == "t9"]$ribo_signal, 91)        # the shared-CDS peak at 3020 is ignored
  expect_equal(ex[tx_name == "t8"]$ribo_signal, 0)
  expect_true(ex[tx_name == "t9"]$ribo_informative)
  tab <- primary_isoform_table("testorg", r$gtf, appris = NULL, expression_tracks = c(fw, rv),
                               references_dir = r$dir, write = FALSE)
  p <- tab[primary == TRUE]
  expect_equal(p[gene_id == "D"]$tx_name, "t9")
  expect_equal(p[gene_id == "D"]$primary_method, "expression")
  expect_equal(p[gene_id == "B"]$tx_name, "t4")            # canonical beats expression
  expect_false(file.exists(primary_isoform_table_path("testorg", r$dir)))
  auto <- primary_isoform_table("testorg", r$gtf, expression_tracks = NULL, references_dir = r$dir, write = FALSE)
  expect_true(all(is.na(auto$appris_label)))               # unregistered species: no APPRIS
  expect_equal(unname(attr(auto, "provenance")["appris"]), "none")
})

test_that("register_primary_isoform_species upserts the user registry", {
  td <- tempfile("pit_reg_"); dir.create(td)
  s0 <- primary_isoform_sources(td)
  expect_true(all(c("mus_musculus", "danio_rerio") %in% s0$organism))
  expect_false(s0[organism == "danio_rerio"]$use_appris)
  register_primary_isoform_species("ovis_aries", note = "no APPRIS", references_dir = td)
  register_primary_isoform_species("danio_rerio", "e113v49", note = "test", references_dir = td)
  register_primary_isoform_species("danio_rerio", "e113v49", note = "test", references_dir = td)
  s <- primary_isoform_sources(td)
  expect_equal(nrow(s), nrow(s0) + 1L)
  expect_equal(s[organism == "danio_rerio"]$appris_release, "e113v49")
  expect_true(s[organism == "danio_rerio"]$use_appris)
  expect_true(is.na(s[organism == "ovis_aries"]$appris_release))
  expect_equal(nrow(fread(file.path(td, "primary_isoform_sources.csv"))), 2L)
  expect_error(register_primary_isoform_species("x", "../../etc", references_dir = td))
  expect_error(register_primary_isoform_species("x", use_appris = TRUE, references_dir = td))
})

test_that("primary_isoform_set: tier table first, primary_isoforms.csv fallback, subset works", {
  skip_if_not_installed("txdbmaker")
  r <- pit_reference()
  dir.create(file.path(r$dir, "oldorg"))
  fwrite(data.table(gene_id = c("A", "B"), tx_name = c("t1", "t4"), method = c("longest_cds", "ensembl_canonical"),
                    coding = TRUE, tx_len = 1, cds_len = 1, n_tx = 2), file.path(r$dir, "oldorg", "primary_isoforms.csv"))
  old <- primary_isoform_set("oldorg", references_dir = r$dir)
  expect_equal(old$tx_name, c("t1", "t4"))
  expect_equal(unique(old$source), "primary_isoforms_csv")
  expect_error(primary_isoform_set("oldorg", references_dir = r$dir, fallback = FALSE), "No primary-isoform table")
  expect_error(primary_isoform_set("none", references_dir = r$dir), "No primary-isoform table")
  primary_isoform_table("testorg", r$gtf, appris = r$appris, expression_tracks = NULL, references_dir = r$dir)
  # a stale primary_isoforms.csv next to the tier table is ignored
  fwrite(data.table(gene_id = "A", tx_name = "t1", method = "x"), file.path(r$dir, "testorg", "primary_isoforms.csv"))
  p <- primary_isoform_set("testorg", references_dir = r$dir)
  expect_equal(p$tx_name, c("t2", "t5", "t7", "t8"))
  expect_equal(p$method, c("mane", "appris_principal", "longest_tx", "longest_cds"))
  expect_equal(unique(p$source), "tiers")
  expect_equal(unname(attr(p, "provenance")["organism"]), "testorg")
  tr <- data.table(ensembl_tx_name = c("t1", "t2", "t5", "t4"), type = c("uORF", "uORF", "dORF", "NTE"))
  s <- subset_primary_isoforms(tr, p)
  expect_equal(s$table$ensembl_tx_name, c("t2", "t5"))
})
