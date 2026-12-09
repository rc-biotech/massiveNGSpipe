# Synthetic references: high- and low-coverage GTFs with ncRNA biotypes; merge order of sources
make_ref <- function(lines) {
  skip_if_not_installed("txdbmaker")
  d <- tempfile("symref"); dir.create(d)
  gtf <- file.path(d, "ann.gtf"); writeLines(lines, gtf)
  txdb <- suppressWarnings(suppressMessages(txdbmaker::makeTxDbFromGFF(gtf, organism = "Homo sapiens")))
  AnnotationDbi::saveDb(txdb, paste0(gtf, ".db"))
  list(dir = d, gtf = gtf, db = paste0(gtf, ".db"))
}
gl <- function(id, name, biotype, start, tx = paste0("ENST", id)) {
  attr <- paste0('gene_id "', id, '"; ', if (!is.na(name)) paste0('gene_name "', name, '"; ') else "",
                 'gene_biotype "', biotype, '";')
  c(paste0("chr1\tsrc\tgene\t", start, "\t", start + 99, "\t.\t+\t.\t", attr),
    paste0("chr1\tsrc\ttranscript\t", start, "\t", start + 99, "\t.\t+\t.\t", attr, ' transcript_id "', tx, '";'),
    paste0("chr1\tsrc\texon\t", start, "\t", start + 99, "\t.\t+\t.\t", attr, ' transcript_id "', tx, '";'))
}
genes10 <- function(named) {
  bt <- c(rep("protein_coding", 6), "rRNA", "tRNA", "snoRNA", "lncRNA")
  nm <- c("ATF4", "XBP1", "GAPDH", "ACTB", "EEF2", "TDH3", "RNA18S", "TRNA1", "SNORD1", "MALAT1")
  nm[!named] <- NA
  unlist(lapply(1:10, function(i) gl(sprintf("ENSG%011d", i), nm[i], bt[i], i * 1000)))
}

test_that("high-coverage GTF is accepted alone; low coverage falls through and merges (fill only, priority kept)", {
  hi <- make_ref(genes10(rep(TRUE, 10)))
  calls <- character()
  extra <- list(hub = data.frame(gene_id = sprintf("ENSG%011d", 1:10), symbol = paste0("HUB", 1:10)))
  r <- get_symbols(hi$db, file.path(hi$dir, "gene_symbol_tx_table.fst"), org = "Homo sapiens",
                   sources = c("gtf", "hub"), extra = extra, accept_coverage = 0.9)
  expect_true(file.exists(file.path(hi$dir, "gene_symbol_tx_table.fst")))
  expect_identical(r$coverage[biotype == "ALL", sources_tried], "gtf")  # stopped after GTF (100% >= 90%)
  expect_true(all(r$table$symbol_source == "gtf"))
  expect_identical(names(r$table), c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name", "uniprot_id", "symbol_source"))

  lo <- make_ref(genes10(c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE)))  # 40%
  extra <- list(hub = data.frame(gene_id = sprintf("ENSG%011d", c(1, 2, 4, 8)), symbol = c("WRONG", "XBP1", "ACTB", "TRNA1")),
                hub2 = data.frame(gene_id = c("ENSG00000000002", "ENSG00000000005", "ENSG00000000009"), symbol = c("LOSER", "EEF2", "SNORD1")))
  expect_warning(r <- get_symbols(lo$db, file.path(lo$dir, "gene_symbol_tx_table.fst"), org = "Homo sapiens",
                   sources = c("gtf", "hub", "hub2"), extra = extra, accept_coverage = 0.95, warn_coverage = 0.95),
                 "Low gene symbol coverage")
  s <- setNames(r$table$external_gene_name, r$table$ensembl_gene_id)
  expect_identical(unname(s[c("ENSG00000000001", "ENSG00000000002", "ENSG00000000004", "ENSG00000000005", "ENSG00000000008", "ENSG00000000009")]), c("ATF4", "XBP1", "ACTB", "EEF2", "TRNA1", "SNORD1"))
  src <- setNames(r$table$symbol_source, r$table$ensembl_gene_id)
  expect_identical(unname(src[c("ENSG00000000001", "ENSG00000000002", "ENSG00000000005", "ENSG00000000006")]), c("gtf", "hub", "hub2", "none"))
  cv <- r$coverage
  expect_equal(cv[biotype == "ALL", pct_named], 90)
  expect_equal(cv[biotype == "ALL", n_gtf], 4)
  expect_equal(cv[biotype == "ALL", n_hub], 3)
  expect_true(all(c("rRNA", "tRNA", "snoRNA", "lncRNA", "protein_coding") %in% cv$biotype))
  expect_equal(cv[biotype == "protein_coding", pct_named], round(100 * 5 / 6, 2))
  expect_true(file.exists(file.path(lo$dir, "gene_symbol_coverage.csv")))
})

test_that("existing table is the first source on rebuild; nothing written over without force", {
  lo <- make_ref(genes10(c(rep(FALSE, 9), TRUE)))
  p <- file.path(lo$dir, "gene_symbol_tx_table.fst")
  fst::write_fst(data.table::data.table(ensembl_gene_id = "ENSG00000000001", external_gene_name = "OLDNAME", ensembl_tx_name = "TG01",
                                        uniprot_id = NA_character_, symbol_source = "biomart"), p)
  expect_null(get_symbols(lo$db, p, org = "Homo sapiens", sources = "gtf"))
  r <- suppressWarnings(get_symbols(lo$db, p, org = "Homo sapiens", force = TRUE, sources = c("existing", "gtf"), write = FALSE))
  s <- setNames(r$table$external_gene_name, r$table$ensembl_gene_id)
  expect_identical(unname(s[c("ENSG00000000001", "ENSG00000000010")]), c("OLDNAME", "MALAT1"))
  expect_identical(fst::read_fst(p)$external_gene_name, "OLDNAME")  # write = FALSE leaves the file
})

test_that("biomart source (mocked martservice) fills genes after the GTF; NCBI annotations skip BioMart", {
  lo <- make_ref(genes10(c(TRUE, rep(FALSE, 9))))
  local_mocked_bindings(biomart_gene_names = function(host, schema, dataset, ...)
    if (host == "www.ensembl.org") data.table::data.table(gene_id = sprintf("ENSG%011d", 1:3), symbol = c("NOTME", "XBP1", "GAPDH")))
  r <- suppressWarnings(get_symbols(lo$db, file.path(lo$dir, "s.fst"), org = "Homo sapiens", sources = c("gtf", "biomart"), write = FALSE))
  s <- setNames(r$table$external_gene_name, r$table$ensembl_gene_id)
  expect_identical(unname(s[sprintf("ENSG%011d", 1:3)]), c("ATF4", "XBP1", "GAPDH"))
  expect_equal(r$coverage[biotype == "ALL", n_biomart], 2)
})

test_that("rebuild keeps the existing rows exactly (uniprot, original source)", {
  lo <- make_ref(genes10(c(rep(FALSE, 9), TRUE)))
  p <- file.path(lo$dir, "gene_symbol_tx_table.fst")
  fst::write_fst(data.table::data.table(ensembl_gene_id = sprintf("ENSG%011d", 1), external_gene_name = "OLD",
    ensembl_tx_name = paste0("ENST", sprintf("ENSG%011d", 1)), uniprot_id = "P1", symbol_source = "biomart"), p)
  r <- suppressWarnings(get_symbols(lo$db, p, org = "Homo sapiens", force = TRUE, sources = c("existing", "gtf"), write = FALSE))
  x <- r$table[ensembl_gene_id == sprintf("ENSG%011d", 1)]
  expect_identical(c(x$external_gene_name, x$uniprot_id, x$symbol_source), c("OLD", "P1", "biomart"))
  expect_identical(r$table[ensembl_gene_id == sprintf("ENSG%011d", 10)]$symbol_source, "gtf")
})

test_that("rebuild keeps the row order of the existing table (first row per gene = app default isoform)", {
  two <- function(id, start, txs) {  # one gene, several transcripts, txdb order = tx order given
    attr <- paste0('gene_id "', id, '"; gene_biotype "protein_coding";')
    c(paste0("chr1\tsrc\tgene\t", start, "\t", start + 999, "\t.\t+\t.\t", attr),
      unlist(lapply(seq_along(txs), function(k) {
        s <- start + 10 * (k - 1)
        c(paste0("chr1\tsrc\ttranscript\t", s, "\t", start + 999, "\t.\t+\t.\t", attr, ' transcript_id "', txs[k], '";'),
          paste0("chr1\tsrc\texon\t", s, "\t", start + 999, "\t.\t+\t.\t", attr, ' transcript_id "', txs[k], '";'))
      })))
  }
  lo <- make_ref(c(two("G1", 1000, c("T1a", "T1b", "T1c")), two("G2", 5000, c("T2a", "T2b")), two("G3", 9000, "T3a")))
  p <- file.path(lo$dir, "gene_symbol_tx_table.fst")
  # existing table: G2 before G1, canonical T1b first, T1c and G3 unknown
  fst::write_fst(data.table::data.table(ensembl_gene_id = c("G2", "G2", "G1", "G1"), external_gene_name = c("B", "B", "A", "A"),
    ensembl_tx_name = c("T2b", "T2a", "T1b", "T1a"), uniprot_id = NA_character_, symbol_source = "biomart"), p)
  r <- suppressWarnings(get_symbols(lo$db, p, org = "Homo sapiens", force = TRUE, sources = "existing", write = FALSE))
  expect_identical(r$table$ensembl_tx_name, c("T2b", "T2a", "T1b", "T1a", "T1c", "T3a"))
  expect_identical(r$table$external_gene_name, c("B", "B", "A", "A", "A", NA))
})
