test_that("PAS-seq preset flags: trim + collapse + end-to-end align, pas_sites instead of pshift", {
  f <- libtype_flags("PAS-seq")
  expect_true(all(c("trim", "collapsed", "aligned", "cleanbam", "exp", "ofst", "pas_sites", "merged_lib",
                    "covrle", "bigwig", "pcounts") %in% f))
  expect_false(any(c("pshifted", "valid_pshift", "cigar_collapse") %in% f))
  expect_true(which(f == "pas_sites") > which(f == "ofst"))
  expect_true(which(f == "pas_sites") < which(f == "merged_lib"))
  flags <- pipeline_flags(tempfile(), preset = "PAS-seq", create_dirs = FALSE)
  steps <- flag_grouping(flags)
  expect_true("pipe_pas_sites" %in% names(steps))
  expect_true(all(vapply(names(steps), function(x) is.function(get(x, mode = "function")), logical(1))))
  # existing presets unchanged
  expect_true("pshifted" %in% libtype_flags("Ribo-seq"))
  expect_false("pas_sites" %in% libtype_flags("Ribo-seq"))
  expect_false("pas_sites" %in% libtype_flags("RNA-seq"))
  expect_error(libtype_flags("PAS"), "valid preset")
})

test_that("pas_detect_front finds a random + fixed synthetic prefix (PAS-Seq NNNCC)", {
  set.seed(1)
  rnd <- function(n, k) vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), k, TRUE), collapse = ""), "")
  reads <- paste0(rnd(500, 3), "CC", rnd(500, 38))
  expect_equal(pas_detect_front(reads), 5L)
  expect_equal(pas_detect_front(rnd(500, 40)), 0L)
})

test_that("pas_trim_reads: tail, adapter, degraded adapter, internal A runs", {
  ins <- "GATTACAGGCTTCAGCTAGCTTGCG" # 25 nt insert
  reads <- c(paste0("ACGCC", ins, "AAAAAAAAAAAAAAAAGGGAAAAGGGG"),  # tail + degraded adapter
             paste0("ACGCC", ins, "AAAAAAAA"),                     # tail at read end (>= 6)
             paste0("ACGCC", ins, "AGATCGGAAGAGCACAC"),            # adapter, no tail
             paste0("ACGCC", "GATTAAAAAATCTTTGAAATAGGGCCCGT"),     # internal genomic A6: not a tail
             paste0("ACGCC", "GGACA", "AAAAAAAAAAAAAAAAAAAAAAA"),  # tail, insert too short
             paste0("ACGCC", "GGAC"))                              # too short, no tail
  tr <- pas_trim_reads(reads, front = 5L)
  expect_equal(tr$seq[1:3], rep(ins, 3))
  expect_equal(tr$polyA, c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(tr$seq[4], "GATTAAAAAATCTTTGAAATAGGGCCCGT")
  expect_equal(tr$class, c("kept", "kept", "kept", "kept", "polyA_short", "too_short"))
  # tail + TruSeq adapter (QuantSeq / PAT-seq layout), 12 nt front cut
  q <- paste0("NNNNNNNNNNNN", ins, "AAAAAAAAAAAAAAAAAAAAGATCGGAAGAGCACACGTCTG")
  tq <- pas_trim_reads(q, front = 12L)
  expect_equal(tq$seq, ins); expect_true(tq$polyA)
  # convention: genomic A's directly before the tail cannot be told apart from it and go with it
  ta <- pas_trim_reads(paste0(ins, "TTA", strrep("A", 15)))
  expect_equal(ta$seq, paste0(ins, "TT"))
})

test_that("pas_trim_collapse_file writes ORFik collapsed fasta with poly(A) reads first and stats", {
  td <- tempfile(); dir.create(td)
  ins1 <- "GATTACAGGCTTCAGCTAGCTTGCG"; ins2 <- "CCCTTTGGGAAACCCTTTGGGTTTAC"
  seqs <- c(rep(paste0("ACGCC", ins2), 3), rep(paste0("TTACC", ins1, "AAAAAAAAAAAAGGG"), 2),
            paste0("GGACC", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAA"))
  fq <- file.path(td, "x.fastq.gz")
  con <- gzfile(fq, "w")
  writeLines(as.vector(rbind(paste0("@r", seq_along(seqs)), seqs, "+", strrep("I", nchar(seqs)))), con)
  close(con)
  row <- pas_trim_collapse_file(fq, "SRRTEST", td, protocol = "pas_seq", front = 5L, chunk_size = 2)
  fa <- readLines(file.path(td, "SINGLE", "collapsed_trimmed_SRRTEST.fasta.gz"))
  expect_equal(fa, c(">seq1_x2", ins1, ">seq2_x3", ins2))
  st <- pas_trim_stats(td, "SRRTEST")
  expect_equal(st$polyA_max_id, 1L)
  expect_equal(st$reads_total, 6)
  expect_equal(st$reads_kept, 5)
  expect_equal(st$reads_polyA_short, 1)
  expect_equal(st$polyA_fraction, 3 / 6)
  expect_equal(row$trim_engine, "pas")
  expect_equal(row$barcode5p_size, 5L)
})

test_that("pas_protocol_for_runs: manual csv > config > auto", {
  td <- tempfile(); dir.create(td)
  cfg <- list(pas_protocol = "quantseq_fwd")
  p <- pas_protocol_for_runs(c("A", "B"), td, cfg)
  expect_equal(p$protocol, c("quantseq_fwd", "quantseq_fwd"))
  fwrite(data.table(Run = "B", protocol = "pat_seq", front = 3L), file.path(td, "pas_protocol_manual.csv"))
  p <- pas_protocol_for_runs(c("A", "B"), td, cfg)
  expect_equal(p$protocol, c("quantseq_fwd", "pat_seq"))
  expect_equal(p$front, c(NA_integer_, 3L))
  p <- pas_protocol_for_runs(c("A", "B"), td, list(pas_protocol = c(A = "pas_seq")))
  expect_equal(p$protocol, c("pas_seq", "pat_seq"))
  expect_equal(pas_protocol_for_runs("A", tempfile(), list())$protocol, "auto")
  expect_error(pas_protocol_for_runs("A", tempfile(), list(pas_protocol = "nope")), "Unknown PAS protocol")
})

test_that("pas_site_ends: strand-aware 3' ends, poly(A) id split, unique filter; internal priming; near ends", {
  td <- tempfile(); dir.create(td)
  # chr1: 300 nt; downstream of + site at 120 is A-rich (internal priming), others are not
  chr <- paste0(strrep("C", 120), "AAAAAAAAAA", strrep("G", 170))
  fa <- file.path(td, "g.fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chr1 = chr)), fa)
  Rsamtools::indexFa(fa)
  sam <- file.path(td, "x.sam")
  writeLines(c("@HD\tVN:1.0\tSO:coordinate", "@SQ\tSN:chr1\tLN:300",
               "seq1_x5\t0\tchr1\t101\t255\t20M\t*\t0\t0\t*\t*\tNH:i:1",       # + : 3' end 120, poly(A)
               "seq2_x2\t16\tchr1\t201\t255\t20M\t*\t0\t0\t*\t*\tNH:i:1",      # - : 3' end 201, poly(A)
               "seq3_x7\t0\tchr1\t151\t255\t10M50N10M\t*\t0\t0\t*\t*\tNH:i:2", # spliced +, multi, no tail
               "seq4_x1\t0\tchr1\t101\t255\t20M\t*\t0\t0\t*\t*\tNH:i:1"),      # same end as seq1, no tail
             sam)
  bam <- Rsamtools::asBam(sam, file.path(td, "x"), overwrite = TRUE)
  s <- pas_site_ends(bam, polyA_max_id = 2L)
  expect_equal(start(s), c(120L, 201L))
  expect_equal(as.character(strand(s)), c("+", "-"))
  expect_equal(s$score, c(5L, 2L))
  a <- pas_site_ends(bam, polyA_max_id = 2L, reads = "all")
  expect_equal(start(a), c(120L, 220L, 201L))
  expect_equal(a$score, c(6L, 7L, 2L))
  expect_equal(sum(a$score), 15L)
  expect_equal(sum(a$score[start(a) == 220L]), 7L)
  u <- pas_site_ends(bam, polyA_max_id = NA_integer_, reads = "polyA", unique_only = TRUE)
  expect_equal(sum(u$score), 8L)
  ip <- pas_internal_priming(s, fa)
  expect_equal(ip, c(TRUE, FALSE))
  tx_ends <- GRanges("chr1", IRanges(c(140, 260), width = 1), c("+", "-"))
  expect_equal(pas_fraction_near_ends(s, tx_ends, 50L), 5 / 7)
})
