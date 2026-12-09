test_that("symbols_canonical_first: MANE > Ensembl canonical > primary_isoforms.csv > existing order", {
  d <- tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  gtf <- file.path(d, "a.gtf")
  line <- function(g, t, tag = NULL) paste0("1\tensembl\ttranscript\t1\t100\t.\t+\t.\tgene_id \"", g, "\"; transcript_id \"", t, "\";",
                                           paste0(" tag \"", tag, "\";", collapse = ""))
  writeLines(c(line("G1", "T1a"), line("G1", "T1b", "Ensembl_canonical"), line("G1", "T1c", c("Ensembl_canonical", "MANE_Select")),
               line("G2", "T2a"), line("G2", "T2b", "Ensembl_canonical"),
               line("G3", "T3a"), line("G3", "T3b"), line("G4", "T4a"), line("G4", "T4b")), gtf)
  prim <- file.path(d, "primary_isoforms.csv")
  data.table::fwrite(data.table::data.table(gene_id = c("G1", "G2", "G3"), tx_name = c("T1a", "T2a", "T3b")), prim)
  dt <- data.table::data.table(ensembl_gene_id = c("G2", "G1", "G3", "G1", "G2", "G4", "G3", "G1", "G4"),
                               external_gene_name = c("B", "A", "C", "A", "B", NA, "C", "A", NA),
                               ensembl_tx_name = c("T2a", "T1a", "T3a", "T1b", "T2b", "T4b", "T3b", "T1c", "T4a"))
  res <- symbols_canonical_first(data.table::copy(dt), gtf, prim)
  expect_equal(res$ensembl_tx_name, c("T2b", "T2a", "T1c", "T1a", "T1b", "T3b", "T3a", "T4b", "T4a"))
  expect_equal(attr(res, "canonical_source"), c("ensembl_canonical", "mane", "primary_isoforms", "none"))
  # contents unchanged, only order
  expect_equal(nrow(res), nrow(dt))
  expect_setequal(paste(res$ensembl_tx_name, res$external_gene_name), paste(dt$ensembl_tx_name, dt$external_gene_name))
  # no annotation info at all: genes grouped in first-appearance order, otherwise existing order
  res0 <- symbols_canonical_first(data.table::copy(dt), NA_character_, file.path(d, "missing.csv"))
  expect_equal(res0$ensembl_tx_name, c("T2a", "T2b", "T1a", "T1b", "T1c", "T3a", "T3b", "T4b", "T4a"))
  # idempotent
  expect_equal(symbols_canonical_first(data.table::copy(res), gtf, prim)$ensembl_tx_name, res$ensembl_tx_name)
})

test_that("primary_isoform_tags reads a '~' path", {
  home_dir <- path.expand("~")
  d <- tempfile(tmpdir = home_dir, pattern = ".mngsp_test_tags"); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  gtf <- file.path(d, "a.gtf")
  writeLines("1\tensembl\ttranscript\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; tag \"Ensembl_canonical\";", gtf)
  tilde <- sub(paste0("^", home_dir), "~", gtf)
  expect_equal(primary_isoform_tags(tilde)$id, "T1")
})
