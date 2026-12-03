test_that("append_symbols tolerates extra host columns", {
  host <- data.table::data.table(ensembl_gene_id = "G1", external_gene_name = "A",
                                 ensembl_tx_name = "T1", uniprot_id = "P1",
                                 symbol_source = "biomart")
  res <- append_symbols(host, c("v1", "v2"), c("vt1", "vt2"))
  expect_equal(nrow(res), 3)
  expect_equal(ncol(res), 5)
  expect_true(all(is.na(res$symbol_source[2:3])))
  expect_equal(res$ensembl_tx_name, c("T1", "vt1", "vt2"))
})
