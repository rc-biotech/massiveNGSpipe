library(data.table)
# Genome-match gate on barcodes_manual.csv rows and de novo adapters (trim_shift_audit_20261130): one gate
# implementation (genome_match_rates() + genome_gate_widths(), R/insert_trim.R) for detector, insert-finder and
# manual cuts.

gm_random <- function(n, width) replicate(n, paste0(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = ""))
gm_write_fastq <- function(seqs, file) {
  writeLines(as.vector(rbind(paste0("@r", seq_along(seqs)), seqs, "+", strrep("I", nchar(seqs)))), file)
  file
}
gm_star <- function() tryCatch(suppressMessages(STAR.install()), error = function(e) "")

test_that("genome_match_gate_manual setting: default TRUE, validated, in pipeline_config and the CLI", {
  expect_true(insert_trim_settings(list())$genome_match_gate_manual)
  expect_false(insert_trim_settings(list(genome_match_gate_manual = FALSE))$genome_match_gate_manual)
  expect_error(insert_trim_settings(list(genome_match_gate_manual = NA)), "genome_match_gate_manual")
  expect_true(isTRUE(eval(formals(pipeline_config)$genome_match_gate_manual)))
  expect_true("genome_match_gate_manual" %in% vapply(cli_options(), function(o) o$name, ""))
})

test_that("manual rows skip the gate only when genome_match_gate_manual = FALSE; no reference is recorded", {
  d <- withr::local_tempdir()
  f <- gm_write_fastq(gm_random(10, 40), file.path(d, "SRRM.fastq"))
  bdt <- data.table(id = "SRRM", adapter = "disable", barcode_detected = TRUE, barcode5p_size = 5, barcode3p_size = 0)
  off <- classic_genome_gate(bdt, f, "disable", d, insert_trim_settings(list(genome_match_gate_manual = FALSE)),
                             reference = NULL, source = "manual")
  expect_identical(off, bdt)
  on <- classic_genome_gate(bdt, f, "disable", d, insert_trim_settings(list()), reference = NULL, source = "manual")
  expect_equal(on$genome_gate, "no_reference")
  expect_equal(on$genome_gate_source, "manual")
  expect_equal(on$barcode5p_size, 5)
  # detector cuts are gated whatever genome_match_gate_manual says
  det <- classic_genome_gate(bdt, f, "disable", d, insert_trim_settings(list(genome_match_gate_manual = FALSE)),
                             reference = NULL, source = "detector")
  expect_equal(det$genome_gate_source, "detector")
  expect_true(barcode_manually_specified(d, "SRRM") == FALSE)
  fwrite(data.table(Run = "SRRM", barcode5p_size = 5, barcode3p_size = 0), file.path(d, "barcodes_manual.csv"))
  expect_true(barcode_manually_specified(d, "SRRM"))
  expect_true(trim_manually_specified(d, "SRRM"))
  expect_false(barcode_manually_specified(d, "SRRN"))
})

test_that("gate on manual rows, untestable libraries and de novo adapters (STAR on a small genome)", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  star <- gm_star()
  skip_if(!nzchar(star) || !file.exists(star), "STAR not available")
  set.seed(1130)
  d <- withr::local_tempdir()
  g <- paste(sample(c("A", "C", "G", "T"), 2e5, TRUE), collapse = "")
  frag <- substr(g, 50001, 50080)                       # an abundant 80-nt "rRNA" fragment, also a second copy
  genome <- Biostrings::DNAStringSet(c(chr1 = g, chr2 = paste0(paste(sample(c("A", "C", "G", "T"), 5000, TRUE),
                                                                    collapse = ""), frag)))
  dir.create(file.path(d, "ref"))
  Biostrings::writeXStringSet(genome, file.path(d, "ref", "genome.fa"))
  ref <- insert_reference_build(c(genome = file.path(d, "ref", "genome.fa"), gtf = NA),
                                file.path(d, "ref", "STAR_index"), out_dir = file.path(d, "ref", "insert_reference"),
                                star = star)
  starts <- sample(100:(1.9e5), 3000)
  ins <- substring(g, starts, starts + 29L)
  up <- substring(g, starts - 5L, starts - 1L)
  adapter <- "TGGAATTCTCGGGTGCCAAGG"
  s <- insert_trim_settings(list(genome_match_reads = 3000))
  trim <- file.path(d, "trim"); dir.create(trim)
  bdt <- data.table(id = "SRRMAN", adapter = adapter, barcode_detected = TRUE, barcode5p_size = 5, barcode3p_size = 0)

  # (a) PRJNA554781-type manual row 5/0 on reads with no barcode: all 5 bases are genomic -> applied cut 0
  f <- gm_write_fastq(substr(paste0(up, ins, adapter, strrep("C", 20)), 1, 50), file.path(d, "SRRMAN.fastq"))
  gated <- classic_genome_gate(bdt, f, adapter, trim, s, ref, source = "manual")
  expect_equal(gated$barcode5p_size, 0L)
  expect_equal(gated$classic_barcode5p_size, 5L)
  expect_equal(gated$genome_gate, "shrunk")
  expect_equal(gated$genome_gate_source, "manual")
  expect_false(gated$barcode_detected)

  # (b) a real 5-nt UMI in a manual row stays
  f2 <- gm_write_fastq(substr(paste0(gm_random(3000, 5), ins, adapter, strrep("C", 20)), 1, 50),
                       file.path(d, "SRRUMI.fastq"))
  kept <- classic_genome_gate(copy(bdt)[, id := "SRRUMI"], f2, adapter, trim, s, ref, source = "manual")
  expect_equal(kept$barcode5p_size, 5L)
  expect_equal(kept$genome_gate, "pass")

  # (c) reads not from this genome: untestable, cut kept, status says so
  f3 <- gm_write_fastq(substr(paste0(gm_random(3000, 5), gm_random(3000, 30), adapter, strrep("C", 20)), 1, 50),
                       file.path(d, "SRRFOR.fastq"))
  unt <- classic_genome_gate(copy(bdt)[, id := "SRRFOR"], f3, adapter, trim, s, ref, source = "manual")
  expect_equal(unt$genome_gate, "untestable")
  expect_equal(unt$barcode5p_size, 5L)

  # (d) barcode_trim_pass with a barcodes_manual.csv row: the manual cut is gated, the row is not rewritten
  fwrite(data.table(Run = "SRRMAN", barcode5p_size = 5, barcode3p_size = 0), file.path(trim, "barcodes_manual.csv"))
  withr::local_options(massiveNGSpipe.insert_trim = s, massiveNGSpipe.insert_reference = ref)
  out <- barcode_trim_pass(bdt, data.table(Run = "SRRMAN", LIBRARYTYPE = "RFP"), d, trim, f)
  expect_equal(out$barcode5p_size, 0L)
  expect_equal(out$genome_gate_source, "manual")
  expect_equal(fread(file.path(trim, "barcodes_manual.csv"))$barcode5p_size, 5L)
  col <- Biostrings::readDNAStringSet(file.path(trim, "SINGLE", "collapsed_trimmed_SRRMAN.fasta.gz"))
  expect_true(mean(as.character(col) %in% paste0(up, ins)) > 0.95)

  # (e) de novo adapter that is an abundant fragment (pre-trimmed submission): rejected
  # pre-trimmed submission: reads are fragments with variable 5' ends (no adapter in the reads)
  o <- sample(1:20, 1500, TRUE)
  pre <- c(substring(frag, o, o + 49L), substring(g, starts[1:1500], starts[1:1500] + 34L))
  cand <- substr(frag, 41, 52)
  rej <- denovo_adapter_genome_gate(pre, cand, ref, file.path(d, "gate1"), s)
  expect_false(rej$accept)
  expect_gte(rej$genomic3, 6L)
  # candidate near the read start (after the upstream walk): the segment aligns, the bases before it are genomic
  rej5 <- denovo_adapter_genome_gate(pre, substr(frag, 12, 23), ref, file.path(d, "gate5"), s)
  expect_false(rej5$accept)
  # ... and a real (non-genomic) adapter after genomic inserts passes
  real <- paste0(substring(g, starts, starts + 29L), "CTGTAGGCACCATCAAT")
  acc <- denovo_adapter_genome_gate(real, "CTGTAGGCACCA", ref, file.path(d, "gate2"), s)
  expect_true(acc$accept)
  expect_equal(acc$genomic3, 0L)
  # no reference or gate off: not tested, accepted
  expect_true(denovo_adapter_genome_gate(pre, cand, NULL, file.path(d, "gate3"), s)$accept)
  expect_true(denovo_adapter_genome_gate(pre, cand, ref, file.path(d, "gate4"),
                                         insert_trim_settings(list(genome_match_gate = FALSE)))$accept)

  # (f) adapter_scan_reads(): the fragment is not returned as the adapter
  fs <- gm_write_fastq(pre, file.path(d, "SRRPRE.fastq"))
  expect_equal(unname(adapter_scan_reads(fs)), "disable")
  expect_length(list.files(d, pattern = "^\\.adapter_gate_", all.files = TRUE), 0L)
})

test_that("genome_match_rates reads the reference of each read's own alignment when removed lengths differ", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  star <- gm_star()
  skip_if(!nzchar(star) || !file.exists(star), "STAR not available")
  set.seed(1131)
  d <- withr::local_tempdir()
  # two chromosomes of different length: misindexed lookups go out of range or to the wrong sequence
  genome <- Biostrings::DNAStringSet(c(chrA = paste(sample(c("A", "C", "G", "T"), 1e5, TRUE), collapse = ""),
                                       chrB = paste(sample(c("A", "C", "G", "T"), 3e4, TRUE), collapse = "")))
  dir.create(file.path(d, "ref"))
  Biostrings::writeXStringSet(genome, file.path(d, "ref", "genome.fa"))
  ref <- insert_reference_build(c(genome = file.path(d, "ref", "genome.fa"), gtf = NA),
                                file.path(d, "ref", "STAR_index"), out_dir = file.path(d, "ref", "insert_reference"),
                                star = star)
  n <- 1200
  chrom <- sample(c("chrA", "chrB"), n, TRUE)
  st <- ifelse(chrom == "chrA", sample(50:(1e5 - 100), n, TRUE), sample(50:(3e4 - 100), n, TRUE))
  seqs <- as.character(genome)[chrom]
  ins <- substring(seqs, st, st + 29L)
  w5 <- sample(c(0L, 2L, 4L), n, TRUE)                  # variable genomic 5' flank per read (insert-finder style)
  up <- substring(seqs, st - w5, st - 1L)
  rates <- genome_match_rates(up, ins, rep("", n), ref, d)
  expect_true(all(rates[side == "5p"]$rate > 0.97))
  expect_equal(rates[side == "5p" & distance == 1]$tested, sum(w5 > 0))
})
