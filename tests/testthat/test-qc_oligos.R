# Depletion oligo candidates: QC only, from stored fastp JSON and collapsed reads; tiny synthetic inputs.

test_that("oligo_fastp_stats reads dimer, too-short and adapter from a fastp JSON", {
  d <- tempfile("oligo"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  js <- file.path(d, "report_TEST.json")
  jsonlite::write_json(list(
    summary = list(before_filtering = list(total_reads = 1000), after_filtering = list(total_reads = 700)),
    filtering_result = list(passed_filter_reads = 700, low_quality_reads = 0, too_many_N_reads = 10,
                            adapter_dimer_reads = 50, too_short_reads = 240, too_long_reads = 0),
    duplication = list(rate = 0.5),
    adapter_cutting = list(adapter_trimmed_reads = 900, read1_adapter_sequence = "CTGTAGGCACCATCAAT"),
    command = "fastp --in1 x"), js, auto_unbox = TRUE)
  x <- oligo_fastp_stats(js)
  expect_equal(x$raw_reads, 1000); expect_equal(x$passed_reads, 700)
  expect_equal(x$dimer_pct, 5); expect_equal(x$too_short_pct, 24); expect_equal(x$adapter_trimmed_pct, 90)
  expect_equal(x$adapter, "CTGTAGGCACCATCAAT"); expect_equal(x$duplication_pct, 50)
  expect_true(is.na(oligo_fastp_stats(NULL)$raw_reads))
  # adapter given on the command line only
  jsonlite::write_json(list(summary = list(before_filtering = list(total_reads = 10)), filtering_result = list(),
                            command = "fastp --adapter_sequence AGATCGGAAGAGC --in1 x"), js, auto_unbox = TRUE)
  expect_equal(oligo_fastp_stats(js)$adapter, "AGATCGGAAGAGC")
})

test_that("oligo_top_sequences reads the head of a collapsed fasta and sorts by count", {
  d <- tempfile("oligo"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "collapsed_trimmed_TEST.fasta.gz")
  con <- gzfile(f, "w"); writeLines(c(">seq1_x100", "ACGTACGTAC", ">seq2_x300", "acgtTTTT", ">seq3_x5", "GGGG"), con); close(con)
  x <- oligo_top_sequences(f, top_n = 2)
  expect_equal(x$seq, c("ACGTTTTT", "ACGTACGTAC")); expect_equal(x$count, c(300, 100))
  expect_equal(nrow(oligo_top_sequences(f, top_n = 10)), 3L)
  dir.create(file.path(d, "SINGLE"))
  file.copy(f, file.path(d, "SINGLE", "collapsed_trimmed_SRR1.fasta.gz"))
  file.copy(f, file.path(d, "SINGLE", "collapsed_trimmed_SRR10.fasta.gz"))
  expect_equal(basename(massiveNGSpipe:::oligo_collapsed_file(d, "SRR1")), "collapsed_trimmed_SRR1.fasta.gz")
  expect_true(is.na(massiveNGSpipe:::oligo_collapsed_file(d, "SRR2")))
})

test_that("oligo_top_sequences joins sequences that are wrapped over several lines", {
  fa <- tempfile(fileext = ".fasta.gz"); on.exit(unlink(fa), add = TRUE)
  long <- strrep("ACGTA", 20)
  con <- gzfile(fa, "w")
  writeLines(c(">seq1_x9", "ACGT", ">seq2_x8", substring(long, 1, 80), substring(long, 81), ">seq3_x7", "GGGA", ">seq4_x6",
               substring(long, 3, 82), substring(long, 83), ">seq5_x5", "TTTT"), con); close(con)
  for (n in 1:6) {
    x <- oligo_top_sequences(fa, top_n = n)
    expect_equal(x$count, head(c(9, 8, 7, 6, 5), n))
    expect_equal(x$seq, head(c("ACGT", long, "GGGA", substring(long, 3), "TTTT"), n))
  }
})

test_that("oligo_rrna_peaks clusters overlapping fragments and gives the antisense oligo of the seed", {
  rec <- paste0(strrep("A", 10), "GATTACAGATTACAGATTACAGATTACAGATTAC", strrep("C", 40), "TTTGGGCCCAAATTTGGGCCCAAATTTGG", strrep("T", 10))
  ref <- list(seqs = c(R28 = rec), classes = data.table::data.table(record = "R28", class = "28S", source = "NR_X.1:101-300"))
  frags <- data.table::data.table(
    Run = c("a", "a", "b", "b", "c"), study = c("s1", "s1", "s1", "s1", "s2"), record = "R28", strand = "+",
    start = c(11L, 12L, 11L, 85L, 85L), end = c(40L, 40L, 40L, 113L, 113L),
    count = c(50, 10, 40, 5, 30), share = c(0.05, 0.01, 0.04, 0.005, 0.03))
  libs <- data.table::data.table(Run = c("a", "b", "c", "d"), study = c("s1", "s1", "s2", "s2"))
  p <- massiveNGSpipe:::oligo_rrna_peaks(frags, ref, libs, min_share = 0.01)$peaks
  expect_equal(nrow(p), 2L)
  expect_equal(p$seed_start, c(11L, 85L))            # 12-40 joins the 11-40 peak
  expect_equal(p$mean_share_pct, 100 * c(0.10, 0.035) / 4)
  expect_equal(p$n_libraries, c(2L, 1L)); expect_equal(p$n_studies, c(1L, 1L))
  expect_equal(p$fragment_seq[1], substring(rec, 11, 40))
  expect_equal(p$oligo_antisense[1], as.character(Biostrings::reverseComplement(Biostrings::DNAString(substring(rec, 11, 40)))))
  expect_equal(p$source_start, c(111L, 185L))
  expect_equal(p$median_share_pct[1], 100 * 0.02)   # shares a=0.06, b=0.04, c=0, d=0
})

test_that("oligo_align_unique places a fragment on the preferred rRNA record", {
  star <- getOption("massiveNGSpipe.star_binary", unname(Sys.which("STAR")))
  skip_if_not(nzchar(star) && file.exists(star), "STAR not available")
  d <- tempfile("oligo"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  set.seed(2); rnd <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  frag <- "ACCAGCTCCGGGACGGCTGGGAGTCGTAC"
  r1 <- paste0(rnd(150), frag, rnd(150)); r2 <- paste0(rnd(60), frag, rnd(200))
  fa <- file.path(d, "r.fa"); writeLines(c(">B_var", r2, ">A_main", r1), fa)
  idx <- massiveNGSpipe:::rrna_qc_index(fa, file.path(d, "STAR_index"), star = star)
  h <- massiveNGSpipe:::oligo_align_unique(c(frag, rnd(30), "ACGT"), idx, file.path(d, "tmp"), 1, star,
                                           record_order = c("A_main", "B_var"))
  expect_equal(nrow(h), 1L)
  expect_equal(h$record, "A_main"); expect_equal(h$start, 151L); expect_equal(h$end, 151L + nchar(frag) - 1L)
  h2 <- massiveNGSpipe:::oligo_align_unique(as.character(Biostrings::reverseComplement(Biostrings::DNAString(frag))),
                                            idx, file.path(d, "tmp"), 1, star, record_order = c("A_main", "B_var"))
  expect_equal(h2$strand, "-")
})

test_that("oligo_guess_class names GTF rRNA records", {
  expect_equal(massiveNGSpipe:::oligo_guess_class(c("RDN18-1_rRNA", "RDN25-1_rRNA", "RDN58-1_rRNA", "RDN5-2_rRNA", "ETS1-1_rRNA", "X"), 1),
               c("18S", "25S/28S", "5.8S", "5S", "spacer", "rRNA"))
})

test_that("oligo_technical_ranking merges length variants and ranks adapters", {
  tech <- data.table::data.table(Run = c("a", "b", "c"), study = c("s1", "s2", "s3"), adapter = c("AGATCGGAAGAG", "AGATCGGAAGAG", NA),
                                 dimer_pct = c(1, 3, NA), too_short_pct = 1, adapter_trimmed_pct = 90)
  v <- "TCCCTGGTGGTCTAGTGGTTAGGATTCGG"
  top <- data.table::data.table(Run = c("a", "a", "b", "c"), study = c("s1", "s1", "s2", "s3"),
                                seq = c(v, paste0(v, "C"), v, "GGGGGGGGGGGGGGGGGGGGGGGG"), count = c(100, 50, 80, 5),
                                share = c(0.01, 0.005, 0.02, 0.0001), record = NA_character_, class_label = "unannotated")
  r <- massiveNGSpipe:::oligo_technical_ranking(tech, top, min_share = 0.001)
  a <- r[kind == "adapter"]; o <- r[kind == "overrepresented_non_rRNA"]
  expect_equal(a$sequence, "AGATCGGAAGAG"); expect_equal(a$n_libraries, 2L); expect_equal(a$median_dimer_pct, 2)
  expect_equal(nrow(o), 1L); expect_equal(o$sequence, v); expect_equal(o$n_studies, 2L)
  expect_equal(o$mean_share_supporting, mean(c(0.015, 0.02)))
})

test_that("oligo_greedy_cluster joins overlapping intervals to the heaviest seed", {
  cl <- massiveNGSpipe:::oligo_greedy_cluster(c("r", "r", "r", "q"), "+", c(10L, 12L, 50L, 12L), c(40L, 41L, 80L, 41L), c(1, 5, 3, 2))
  expect_equal(cl, c(1L, 1L, 2L, 3L))
})

test_that("tRNA labels and trna_qc_reference resolution", {
  cl <- data.table::data.table(record = c("Homo_sapiens_tRNA-Gly-GCC-1-1", "MT-TL1"), class = c("tRNA_nuclear:Gly-GCC", "tRNA_mt"))
  expect_equal(massiveNGSpipe:::oligo_trna_labels(c("Homo_sapiens_tRNA-Gly-GCC-1-1", "MT-TL1", "tK(CUU)D1_tRNA"), cl),
               c("tRNA:Gly-GCC", "tRNA:mt:MT-TL1", "tRNA:tK(CUU)D1_tRNA"))
  d <- tempfile("ref"); dir.create(file.path(d, "homo_sapiens", "trna_qc", "v1"), recursive = TRUE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  fa <- file.path(d, "homo_sapiens", "trna_qc", "v1", "homo_sapiens_tRNA_qc_v1.fa"); writeLines(c(">a", "ACGT"), fa)
  expect_equal(trna_qc_reference("Homo sapiens", ref_dir = d), fa)
  expect_true(is.na(trna_qc_reference("mus_musculus", ref_dir = d, must_exist = FALSE)))
  expect_error(trna_qc_reference("mus_musculus", ref_dir = d))
  expect_null(massiveNGSpipe:::oligo_trna_reference("homo_sapiens", NA, d))
})
