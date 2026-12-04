test_that("symbols_from_gtf reads NCBI and Ensembl style names, drops placeholders", {
  gtf <- tempfile(fileext = ".gtf")
  writeLines(c(
    'chr1\tBestRefSeq\tgene\t1\t100\t.\t+\t.\tgene_id "ATF4"; gene "ATF4"; gbkey "Gene";',
    'chr1\tBestRefSeq\ttranscript\t1\t100\t.\t+\t.\tgene_id "ATF4"; transcript_id "NM_1.1"; gene "ATF4";',
    'chr1\tGnomon\tgene\t200\t300\t.\t+\t.\tgene_id "LOC101"; gene "LOC101";',
    'chr1\tGnomon\ttranscript\t200\t300\t.\t+\t.\tgene_id "LOC101"; transcript_id "XM_2.1"; gene "LOC101";',
    'chr1\tena\tgene\t400\t500\t.\t+\t.\tgene_id "b0014"; gene_name "dnaK"; locus_tag "b0014";',
    'chr1\tena\ttranscript\t400\t500\t.\t+\t.\tgene_id "b0014"; transcript_id "AAC73125";',
    'chr1\tena\tgene\t600\t700\t.\t+\t.\tgene_id "SCO1234"; gene_name "SCO1234"; locus_tag "SCO1234";',
    'chr1\tena\ttranscript\t600\t700\t.\t+\t.\tgene_id "SCO1234"; transcript_id "CAB1";',
    'chr1\tensembl\tgene\t800\t900\t.\t+\t.\tgene_id "ENSG01"; gene_name "XBP1";',
    'chr1\tensembl\ttranscript\t800\t900\t.\t+\t.\tgene_id "ENSG01"; transcript_id "ENST01"; gene_name "XBP1";'), gtf)
  s <- symbols_from_gtf(gtf)
  expect_s3_class(s, "data.table")
  expect_identical(names(s), c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name", "uniprot_id", "symbol_source"))
  got <- setNames(s$external_gene_name, s$ensembl_tx_name)
  expect_identical(unname(got[c("NM_1.1", "XM_2.1", "AAC73125", "CAB1", "ENST01")]),
                   c("ATF4", NA, "dnaK", NA, "XBP1"))
  expect_identical(s$symbol_source[s$ensembl_tx_name == "XM_2.1"], "none")
})

test_that("stable-id-like gene ids are not used as symbols", {
  gtf <- tempfile(fileext = ".gtf")
  writeLines(c(
    'chr1\tensembl\tgene\t1\t100\t.\t+\t.\tgene_id "Zm00001eb000010"; gene_biotype "protein_coding";',
    'chr1\tensembl\ttranscript\t1\t100\t.\t+\t.\tgene_id "Zm00001eb000010"; transcript_id "Zm00001eb000010_T001";',
    'chr1\tBestRefSeq\tgene\t200\t300\t.\t+\t.\tgene_id "HAC1";',
    'chr1\tBestRefSeq\ttranscript\t200\t300\t.\t+\t.\tgene_id "HAC1"; transcript_id "NM_9.1";'), gtf)
  s <- symbols_from_gtf(gtf)
  expect_identical(s$external_gene_name[match(c("Zm00001eb000010_T001", "NM_9.1"), s$ensembl_tx_name)], c(NA, "HAC1"))
})

test_that("systematic / locus ids are not symbols; gene-level names work without transcript_id", {
  expect_true(all(symbol_is_stable_id(c("SKDI_04G7090", "NCAS_0A03510", "YDR157W", "AT1G01010", "Zm00001eb000010", "SAOUHSC_00001", "Os01g0100100"))))
  expect_false(any(symbol_is_stable_id(c("ATF4", "XBP1", "GAPDH", "dnaK", "HAC1", "Tnnt3", "C1qtnf12", "rps13"))))
  gff <- tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3",
    "NC_1\tRefSeq\tgene\t1\t300\t.\t+\t.\tID=gene-SAOUHSC_00001;Name=dnaA;gene=dnaA;locus_tag=SAOUHSC_00001",
    "NC_1\tRefSeq\tCDS\t1\t300\t.\t+\t0\tID=cds-1;Parent=gene-SAOUHSC_00001",
    "NC_1\tRefSeq\tgene\t400\t700\t.\t+\t.\tID=gene-SAOUHSC_00002;Name=SAOUHSC_00002;locus_tag=SAOUHSC_00002",
    "NC_1\tRefSeq\tCDS\t400\t700\t.\t+\t0\tID=cds-2;Parent=gene-SAOUHSC_00002"), gff)
  g <- symbols_from_gtf_genes(gff)
  expect_identical(g$symbol[match(c("SAOUHSC_00001", "SAOUHSC_00002"), g$gene_id)], c("dnaA", NA))
})
