# tRNAscan / GtRNAdb r22 reference per organism: offline (downloads mocked with a synthetic tarball).
mk_tarball <- function(prefix, dest) {
  d <- tempfile("gtrnadb_src"); dir.create(d)
  writeLines(c(">X_tRNA-Ala-AGC-1-1 (tRNAscan-SE ID: chr1.trna1) Ala (AGC) 72 bp Sc: 80 chr1:11-82 (+)",
               "GGGGGTATAGCTCAGTGGTAGAGCGCGTGCTTAGCATGCACGAGGTCCTGGGTTCGATCCCCAGTACCTCCA"),
             file.path(d, paste0(prefix, "-tRNAs.fa")))
  writeLines(c(">X_tRNA-Ala-AGC-1-1 mature", "GGGGGUAUAGCUCAGUGGUAGAGCGCGUGCUUAGCAUGCACGAGGUCCUGGGUUCGAUCCCCAGUACCUCCA"),
             file.path(d, paste0(prefix, "-mature-tRNAs.fa")))
  writeLines("chr1\t10\t82\ttRNA-Ala-AGC-1-1\t1000\t+\t10\t82\t0\t1\t72,\t0,", file.path(d, paste0(prefix, "-tRNAs.bed")))
  writeLines("chr1\t1\t11\t82\tAla\tAGC\t0\t0\t80\t\t\t\t\t\t\thigh confidence set",
             file.path(d, paste0(prefix, "-tRNAs-confidence-set.out")))
  old <- setwd(d); on.exit(setwd(old))
  utils::tar(dest, files = list.files(d), compression = "gzip", tar = "internal")
  dest
}

mock_download <- function(prefix, log = new.env()) {
  log$urls <- character()
  function(url, dest) {
    log$urls <- c(log$urls, url)
    if (grepl("-stats\\.html$", url)) {
      writeLines("<pre>tRNAscan-SE v.2.0.12 (Nov 2022) scan results\nOverall scan speed: 1 bp/sec</pre>", dest)
    } else mk_tarball(prefix, dest)
    invisible(dest)
  }
}

idx <- data.table::data.table(domain = c("eukaryota", "eukaryota", "eukaryota", "bacteria", "bacteria"),
                              genome_id = c("Xspec2", "Btaur8", "Btaur9", "Bact_one_A", "Bact_one_B"),
                              name = c("Xus specius (Test 2020)", "Bos taurus (Cow 2014)", "Bos taurus (Cow 2018)",
                                       "Bactus one A", "Bactus one B"),
                              file_prefix = c("xusSpe2", "bosTau8", "bosTau9", "bactOne_A", "bactOne_B"))

test_that("bundled GtRNAdb index and pins load", {
  i <- trna_gtrnadb_index()
  expect_true(nrow(i) > 4000)
  expect_true(all(c("domain", "genome_id", "name", "file_prefix") %in% names(i)))
  expect_equal(trna_gtrnadb_genome("Homo sapiens", "homo_sapiens", i)$genome_id, "Hsapi38")
  expect_equal(trna_gtrnadb_genome("Synechocystis sp. PCC 6803", "synechocystis_pcc6803", i)$genome_id, "Syne_PCC_6803")
})

test_that("genome lookup: binomial, newest build, ambiguous strains, missing", {
  expect_equal(trna_gtrnadb_genome("Xus specius", "xus_specius", idx)$genome_id, "Xspec2")
  expect_equal(trna_gtrnadb_genome("Bos taurus", "bos_taurus", idx)$genome_id, "Btaur9")
  amb <- trna_gtrnadb_genome("Bactus one", "bactus_one", idx)
  expect_equal(nrow(amb), 0); expect_match(attr(amb, "reason"), "2 GtRNAdb genomes")
  no <- trna_gtrnadb_genome("Nonexistus nada", "nonexistus_nada", idx)
  expect_equal(nrow(no), 0); expect_match(attr(no, "reason"), "not in GtRNAdb")
  expect_equal(nrow(trna_gtrnadb_genome("Xus specius extra", "xus_specius", idx[1])), 1)  # subspecies words ignored
})

test_that("trna_reference_fetch installs gtrnadb_r22 + current symlink, README, SHA256SUMS; then skips", {
  ref <- tempfile("ref"); dir.create(file.path(ref, "xus_specius"), recursive = TRUE)
  log <- new.env()
  local_mocked_bindings(trna_download = mock_download("xusSpe2", log))
  x <- trna_reference_fetch("Xus specius", ref_dir = ref, index = idx)
  expect_equal(log$urls[1], "https://gtrnadb.ucsc.edu/genomes/eukaryota/Xspec2/xusSpe2-tRNAs.tar.gz")
  cur <- file.path(ref, "xus_specius", "tRNAscan", "current")
  expect_equal(Sys.readlink(cur), "gtrnadb_r22")
  expect_true(file.exists(x$trnas_fa)); expect_true(file.exists(x$mature_fa)); expect_true(file.exists(x$bed))
  expect_match(x$confidence_out, "confidence-set\\.out$")
  expect_equal(x$genome_id, "Xspec2")
  rd <- readLines(x$readme)
  expect_true(any(grepl("release 22", rd))); expect_true(any(grepl("md5 `[0-9a-f]{32}`", rd)))
  expect_true(any(grepl("v.2.0.12", rd))); expect_true(any(grepl("CCA not added", rd)))
  sums <- read.table(file.path(x$dir, "SHA256SUMS"), col.names = c("sha", "file"))
  expect_true(all(c("README.md", "xusSpe2-tRNAs.tar.gz", "xusSpe2-tRNAs.fa") %in% sums$file))
  expect_equal(sums$sha[sums$file == "xusSpe2-tRNAs.fa"],
               digest::digest(file.path(x$dir, "xusSpe2-tRNAs.fa"), algo = "sha256", file = TRUE))
  expect_false(any(grepl("partial", list.files(file.path(ref, "xus_specius", "tRNAscan"), all.files = TRUE))))
  n <- length(log$urls)
  trna_reference_fetch("Xus specius", ref_dir = ref, index = idx)  # existing: no download
  expect_equal(length(log$urls), n)
  expect_equal(trna_reference("Xus specius", ref_dir = ref)$genome_id, "Xspec2")
})

test_that("a species GtRNAdb lacks is recorded quietly and never errors; composites skipped", {
  ref <- tempfile("ref"); dir.create(file.path(ref, "nonexistus_nada"), recursive = TRUE)
  dir.create(file.path(ref, "xus_specius_x_virus"))
  local_mocked_bindings(trna_download = function(url, dest) stop("must not download"))
  expect_null(trna_reference_fetch("Nonexistus nada", ref_dir = ref, index = idx))
  m <- file.path(ref, "nonexistus_nada", "tRNAscan", "gtrnadb_r22_missing.txt")
  expect_true(file.exists(m)); expect_match(readLines(m)[3], "not in GtRNAdb")
  expect_null(trna_reference("Nonexistus nada", ref_dir = ref))
  expect_null(trna_reference_fetch("Xus specius x virus", dir = file.path(ref, "xus_specius_x_virus"), index = idx))
  expect_false(dir.exists(file.path(ref, "xus_specius_x_virus", "tRNAscan")))
})

test_that("backfill reports existing, installed and missing per folder", {
  ref <- tempfile("ref")
  for (f in c("xus_specius", "nonexistus_nada")) {
    dir.create(file.path(ref, f), recursive = TRUE); saveRDS(1, file.path(ref, f, "outputs.rds"))
  }
  local_mocked_bindings(trna_download = mock_download("xusSpe2"))
  b <- trna_reference_backfill(ref, pause = 0, index = idx)
  expect_equal(b[order(folder)]$status, c("missing", "installed"))
  b2 <- trna_reference_backfill(ref, pause = 0, index = idx)
  expect_equal(b2[folder == "xus_specius"]$status, "existing")
})

test_that("a pinned genome writes its note (strain) into the README", {
  ref <- tempfile("ref"); dir.create(file.path(ref, "campylobacter_jejuni"), recursive = TRUE)
  i2 <- data.table::data.table(domain = "bacteria", genome_id = "Camp_jeju_jejuni_NCTC_11168_ATCC_700819",
                               name = "Campylobacter jejuni subsp. jejuni NCTC 11168 ATCC 700819", file_prefix = "campJeju")
  local_mocked_bindings(trna_download = mock_download("campJeju"))
  x <- trna_reference_fetch("Campylobacter jejuni", ref_dir = ref, index = i2)
  expect_true(any(grepl("^- Genome choice: same strain", readLines(x$readme))))
})
