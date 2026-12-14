test_that("motif selection rejects whole transcripts beyond FASTA bounds", {
  fai <- GRanges("mt", IRanges(1, 100))
  cds <- GRangesList(edge = fai, over = c(fai, GRanges("mt", IRanges(101, 103))),
                     utr = fai, absent = GRanges("other", IRanges(1, 3)))
  mrna <- cds
  mrna[["utr"]] <- GRanges("mt", IRanges(1, 101))
  expect_setequal(motif_invalid_ids(cds, mrna, fai), c("over", "utr", "absent"))
  expect_length(motif_invalid_ids(cds["edge"], mrna["edge"], fai), 0L)
})

test_that("motif_out_of_bounds flags windows past a record end, keeps in-bounds ones", {
  sizes <- c(chr = 1000L)
  w <- GRangesList(a = GRanges("chr", IRanges(1, 600)), b = GRanges("chr", IRanges(500, 1099)),
                   c = GRanges("chr", IRanges(c(10, 900), c(300, 1000))), d = GRanges("chr", IRanges(0, 599)))
  expect_identical(motif_out_of_bounds(w, sizes), c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(motif_out_of_bounds(GRangesList(), sizes), logical())
})
