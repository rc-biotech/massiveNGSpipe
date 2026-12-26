library(data.table)

# genome_match_rates_sam() geometry, no STAR: removed bases next to plus- and minus-strand insert alignments must be
# compared with the reference bases just outside the insert (the 5' side of a minus-strand read lies at pos + width)
test_that("genome-match rates read the reference next to the insert on both strands", {
  set.seed(1)
  td <- tempfile("gate_geom_"); dir.create(td)
  ref <- Biostrings::DNAStringSet(c(chr1 = paste(sample(c("A", "C", "G", "T"), 400, TRUE), collapse = "")))
  fa <- file.path(td, "ref.fa"); Biostrings::writeXStringSet(ref, fa)
  r <- as.character(ref[[1]])
  rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  # plus read: ref[96:100] removed 5', insert ref[101:130], ref[131:134] removed 3'
  # minus read: insert = revcomp(ref[201:230]), removed 5' = revcomp(ref[231:235]), removed 3' = revcomp(ref[197:200])
  insert <- c(substr(r, 101, 130), rc(substr(r, 201, 230)))
  removed5 <- c(substr(r, 96, 100), rc(substr(r, 231, 235)))
  removed3 <- c(substr(r, 131, 134), rc(substr(r, 197, 200)))
  sam <- data.table(id = 1:2, flag = c(0L, 16L), rname = "chr1", pos = c(101L, 201L), cigar = "30M")
  empty <- data.table(side = character(), distance = integer(), tested = integer(), matched = integer(),
                      rate = numeric(), chance = numeric(), kappa = numeric())
  out <- genome_match_rates_sam(sam, removed5, insert, removed3, list(fasta = fa), empty)
  expect_equal(out[side == "5p", distance], 1:5)
  expect_equal(out[side == "3p", distance], 1:4)
  expect_true(all(out$tested == 2L & out$matched == 2L))

  # one base off (removed bases taken one position further out) no longer matches everywhere
  shifted5 <- c(substr(r, 95, 99), rc(substr(r, 232, 236)))
  off <- genome_match_rates_sam(sam, shifted5, insert, removed3, list(fasta = fa), empty)
  expect_lt(sum(off[side == "5p", matched]), 10L)
})
