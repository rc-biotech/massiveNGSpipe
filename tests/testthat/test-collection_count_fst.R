test_that("fst count tables of a collection: opt-in flag, builder, exact read-back", {
  skip_if_not(collection_count_fst_available(), "ORFik without countTable_fst_write")
  expect_false(collection_count_fst_enabled(NULL))
  expect_false(collection_count_fst_enabled(list()))
  expect_true(collection_count_fst_enabled(list(count_fst = TRUE)))
  withr::with_options(list(massiveNGSpipe.count_fst = TRUE), {
    expect_true(collection_count_fst_enabled(list()))
    expect_false(collection_count_fst_enabled(list(count_fst = FALSE)))
  })
  coll <- tempfile("all_samples-Toy"); qc <- file.path(coll, "QC_STATS"); dir.create(qc, recursive = TRUE)
  ref <- tempfile("ref"); dir.create(file.path(ref, "ORFik_optimized"), recursive = TRUE)
  tx <- paste0("tx", 1:6)
  fst::write_fst(data.frame(tx_name = tx, gene_id = c("g1", "g1", "g2", "g3", "g3", "g4"), tx_len = 10L),
                 file.path(ref, "ORFik_optimized", "toy_txLengths.fst"))
  m <- matrix(as.integer(c(0:17, 5:0, 1:6)), 6, 5, dimnames = list(tx, c("RFP_r1", "RFP_r1", "RFP_a", "RFP_b", "RFP_c")))
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = m),
          colData = S4Vectors::DataFrame(Run = paste0("SRR", 1:5), study = c("A", "A", "B", "B", "B")))
  qs2::qs_save(se, file.path(qc, "countTable_cds.qs"))
  out <- collection_count_fst(coll, ref, regions = c("cds", "mrna"))
  expect_named(out, "cds")
  expect_identical(ORFik::countTable_fst(file.path(qc, "countTable_fst"), "cds"), m)
  expect_identical(ORFik::countTable_fst(file.path(qc, "countTable_fst"), "cds", genes = "g3", libraries = "SRR4"),
                   m[4:5, 4, drop = FALSE])
  # the pipeline hook: writes from the in-memory table, never throws
  man <- collection_write_count_fst(se, qc, "leaders", collection_count_fst_genes(NULL, ref),
                                    source = file.path(qc, "countTable_cds.qs"))
  expect_true(man$validated)
  expect_identical(ORFik::countTable_fst(qc, "leaders", genes = "g1"), m[1:2, ])
  expect_warning(bad <- collection_write_count_fst(m[c(1, 1), ], qc, "trailers"), "not written")
  expect_null(bad)
})

test_that("a collection fst table is current, Run-keyed, and stale after the qs is rebuilt", {
  skip_if_not(collection_count_fst_available(), "ORFik without countTable_fst_write")
  coll <- tempfile("all_samples-Toy"); qc <- file.path(coll, "QC_STATS"); dir.create(qc, recursive = TRUE)
  tx <- paste0("tx", 1:6)
  m <- matrix(as.integer(1:30), 6, 5, dimnames = list(tx, c("RFP_r1", "RFP_r1", "RFP_a", "RFP_b", "RFP_c")))
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = m),
          colData = S4Vectors::DataFrame(Run = paste0("SRR", 1:5), study = c("A", "A", "B", "B", "B")))
  qs2::qs_save(se, file.path(qc, "countTable_cds.qs"))
  collection_count_fst(coll, NULL, regions = "cds")
  fstdir <- file.path(qc, "countTable_fst")
  # the collection's library key is the Run (collection labels repeat)
  expect_identical(ORFik::countTable_fst_index(fstdir, "cds", "libraries")$fst_name, paste0("SRR", 1:5))
  expect_identical(ORFik::countTable_fst(fstdir, "cds", libraries = "SRR2"), m[, 2, drop = FALSE])
  expect_error(ORFik::countTable_fst(fstdir, "cds", libraries = "RFP_r1"), "Ambiguous")
  # a later collection run rewrites the qs; if the fst write fails the old table must not be read
  Sys.sleep(0.05)
  m2 <- m; m2[1, 1] <- 999L
  se2 <- se; SummarizedExperiment::assay(se2) <- m2
  qs2::qs_save(se2, file.path(qc, "countTable_cds.qs"))
  expect_error(ORFik::countTable_fst(fstdir, "cds"), "stale")
  expect_warning(w <- collection_write_count_fst(m2[c(1, 1), ], qc, "cds"), "not written")
  expect_null(w)
  expect_error(ORFik::countTable_fst(fstdir, "cds"), "stale")
  # a rebuild from the new qs makes it current again
  collection_count_fst(coll, NULL, regions = "cds")
  expect_identical(ORFik::countTable_fst(fstdir, "cds"), m2)
})
