library(data.table)
# Review of 39a882b (codex review-mngsp-39a882b): untested 3' side, de novo candidate walked to the read start,
# a 1-nt synthetic base equal to the genomic base before the insert, stale ready.json.

gr_random <- function(n, width) replicate(n, paste0(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = ""))
gr_write_fastq <- function(seqs, file) {
  writeLines(as.vector(rbind(paste0("@r", seq_along(seqs)), seqs, "+", strrep("I", nchar(seqs)))), file)
  file
}

test_that("genome_gate_widths needs evidence beyond composition; genome_gate_status never passes an untested side", {
  r <- data.table(side = c("5p", "3p"), distance = 1L, tested = 500L, matched = 500L, rate = 1,
                  chance = c(1, 0.3), kappa = c(NA, 1))
  expect_equal(genome_gate_widths(r), c("5p" = 0L, "3p" = 1L))
  expect_equal(genome_gate_widths(r, composition = FALSE), c("5p" = 1L, "3p" = 1L))
  r2 <- copy(r)[, `:=`(chance = 0.6, kappa = 0)]       # synthetic A, genomic A in 60%: rate 0.6 = chance
  r2[, rate := 0.6]
  expect_equal(genome_gate_widths(r2), c("5p" = 0L, "3p" = 0L))
  # status: 3' cut with no 3' rates is untestable, not pass
  r5 <- r[side == "5p"][, `:=`(chance = 0.3, kappa = 1, rate = 0.25, matched = 125L)]
  expect_equal(genome_gate_status(r5, c("5p" = 0L, "3p" = 0L), 5L, 4L)$status, "untestable")
  expect_equal(genome_gate_status(r5, c("5p" = 0L, "3p" = 0L), 5L, 4L)$untested, "3p")
  expect_equal(genome_gate_status(r5, c("5p" = 0L, "3p" = 0L), 5L, 0L)$status, "pass")
  expect_equal(genome_gate_status(r[side == "5p"], c("5p" = 0L, "3p" = 0L), 1L, 0L)$status, "untestable")
})

test_that("review cases on a small genome (STAR)", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  star <- tryCatch(suppressMessages(STAR.install()), error = function(e) "")
  skip_if(!nzchar(star) || !file.exists(star), "STAR not available")
  set.seed(301)
  d <- withr::local_tempdir()
  g <- paste(sample(c("A", "C", "G", "T"), 2e5, TRUE), collapse = "")
  genome <- Biostrings::DNAStringSet(c(chr1 = g))
  dir.create(file.path(d, "ref"))
  Biostrings::writeXStringSet(genome, file.path(d, "ref", "genome.fa"))
  ann <- c(genome = file.path(d, "ref", "genome.fa"), gtf = NA)
  rdir <- file.path(d, "ref", "insert_reference")
  ref <- insert_reference_build(ann, file.path(d, "ref", "STAR_index"), out_dir = rdir, star = star)
  # MEDIUM: stale ready.json (index removed) is rebuilt, not handed to STAR
  unlink(file.path(rdir, "star", "SA"))
  expect_message(ref <- insert_reference_build(ann, file.path(d, "ref", "STAR_index"), out_dir = rdir, star = star),
                 "stale")
  expect_true(file.exists(file.path(rdir, "star", "SA")))

  adapter <- "TGGAATTCTCGGGTGCCAAGG"
  s <- insert_trim_settings(list(genome_match_reads = 3000))
  trim <- file.path(d, "trim"); dir.create(trim)

  # HIGH 1: 1000 reads, 35-nt genomic fragments + known adapter, all tied at the longest trimmed length.
  # Manual 0/4 cut: the 4 removed 3' bases are genomic -> 3' cut 0 (39a882b kept 4 and said "pass")
  st <- sample(100:(1.9e5), 1000)
  f1 <- gr_write_fastq(substr(paste0(substring(g, st, st + 34L), adapter), 1, 50), file.path(d, "SRR3P.fastq"))
  b1 <- data.table(id = "SRR3P", adapter = adapter, barcode_detected = TRUE, barcode5p_size = 0, barcode3p_size = 4)
  o1 <- classic_genome_gate(b1, f1, adapter, trim, s, ref, source = "manual")
  expect_equal(o1$barcode3p_size, 0L)
  expect_equal(o1$genome_gate, "shrunk")
  expect_equal(o1$genome_gate_untested, "")
  # one identical fragment in every read: composition cannot separate genomic from synthetic -> untestable, kept
  f1b <- gr_write_fastq(rep(substr(paste0(substr(g, 5001, 5035), adapter), 1, 50), 1000), file.path(d, "SRR3Q.fastq"))
  o1b <- classic_genome_gate(copy(b1)[, id := "SRR3Q"], f1b, adapter, trim, s, ref, source = "manual")
  expect_equal(o1b$barcode3p_size, 4L)
  expect_equal(o1b$genome_gate, "untestable")
  # 5' testable (random UMI), 3' cut without adapter in the reads: never "pass"
  f1c <- gr_write_fastq(paste0(gr_random(1000, 5), substring(g, st, st + 44L)), file.path(d, "SRR3R.fastq"))
  o1c <- classic_genome_gate(copy(b1)[, `:=`(id = "SRR3R", barcode5p_size = 5)], f1c, adapter, trim, s, ref,
                             source = "manual")
  expect_equal(o1c$genome_gate, "untestable")
  expect_equal(o1c$genome_gate_untested, "3p")
  expect_equal(o1c$barcode5p_size, 5L)

  # HIGH 3: 1-nt synthetic A tag on 300 unique inserts, each preceded by a genomic A: the manual 1/0 cut stays
  cand <- 100:(1.9e5)
  cand <- cand[substring(g, cand - 1L, cand - 1L) == "A"]
  sa <- sample(cand, 300)
  f3 <- gr_write_fastq(substr(paste0("A", substring(g, sa, sa + 29L), adapter), 1, 50), file.path(d, "SRRTAG.fastq"))
  b3 <- data.table(id = "SRRTAG", adapter = adapter, barcode_detected = TRUE, barcode5p_size = 1, barcode3p_size = 0)
  o3 <- classic_genome_gate(b3, f3, adapter, trim, s, ref, source = "manual")
  expect_equal(o3$barcode5p_size, 1L)
  expect_false(o3$genome_gate %in% c("shrunk", "pass"))
  # control: 1 real genomic base (natural composition) before the insert is still given back
  sg <- sample(100:(1.9e5), 300)
  f3b <- gr_write_fastq(substr(paste0(substring(g, sg - 1L, sg + 29L), adapter), 1, 50), file.path(d, "SRRG1.fastq"))
  o3b <- classic_genome_gate(copy(b3)[, id := "SRRG1"], f3b, adapter, trim, s, ref, source = "manual")
  expect_equal(o3b$barcode5p_size, 0L)

  # HIGH 2: identical 40-nt genomic reads, no adapter: the de novo walk reaches position 1; rejected
  reads <- rep(substr(g, 70001, 70040), 1000)
  novo <- adapter_denovo(reads)
  expect_false(is.null(novo))
  expect_equal(as.integer(regexpr(novo, reads[1], fixed = TRUE)), 1L)
  rej <- denovo_adapter_genome_gate(reads, unname(novo), ref, file.path(d, "gate_start"), s)
  expect_false(rej$accept)
  fs <- gr_write_fastq(reads, file.path(d, "SRRID.fastq"))
  withr::local_options(massiveNGSpipe.insert_reference = ref, massiveNGSpipe.insert_trim = s)
  expect_false(identical(unname(adapter_scan_reads(fs)), unname(novo)))
  # ... while adapter dimers (adapter at the read start, not in the genome) are not rejected by this branch
  dim <- rep(paste0("CTGTAGGCACCATCAATCG", strrep("A", 21)), 1000)
  expect_true(denovo_adapter_genome_gate(dim, "CTGTAGGCACCA", ref, file.path(d, "gate_dimer"), s)$accept)
  # alignment failure (stale reference path): not tested, accepted, no error
  bad <- list(star = file.path(d, "missing_star"), fasta = file.path(d, "missing.fa"))
  expect_true(denovo_adapter_genome_gate(reads, unname(novo), bad, file.path(d, "gate_bad"), s)$accept)
})
