library(data.table)

it_random <- function(n, width) replicate(n, paste0(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = ""))
it_write_fastq <- function(seqs, file) {
  con <- if (grepl("\\.gz$", file)) gzfile(file, "wt") else file(file, "wt")
  writeLines(as.vector(rbind(paste0("@r", seq_along(seqs)), seqs, "+", strrep("I", nchar(seqs)))), con)
  close(con)
  file
}
it_collapsed <- function(path) {
  x <- Biostrings::readDNAStringSet(path)
  counts <- as.integer(sub(".*_x", "", names(x)))
  setNames(counts, as.character(x))
}

test_that("insert_trim_settings has the it07 defaults and validates", {
  s <- insert_trim_settings(list())
  expect_identical(s$insert_finder, "it07")
  expect_false(s$insert_refine); expect_false(s$insert_pool)
  expect_identical(s$insert_min_length, 19L)
  expect_true(s$insert_keep_unresolved); expect_true(s$genome_match_gate)
  expect_equal(s$genome_match_max_rate, 0.5)
  expect_true(insert_reference_needed(s))
  expect_false(insert_reference_needed(insert_trim_settings(list(genome_match_gate = FALSE))))
  expect_error(insert_trim_settings(list(insert_finder = "it11")), "it07")
  expect_error(insert_trim_settings(list(genome_match_max_rate = 0)), "genome_match_max_rate")
  expect_error(insert_trim_settings(list(insert_min_length = 0)), "insert_min_length")
  expect_true(all(c("insert_finder", "insert_refine", "insert_pool", "insert_refine_amb5", "insert_pool_median_drop",
                    "insert_min_length", "insert_keep_unresolved", "insert_sample_reads", "genome_match_gate",
                    "genome_match_max_rate", "genome_match_reads") %in% names(formals(pipeline_config))))
  expect_identical(eval(formals(pipeline_config)$insert_finder), "it07")
})

test_that("genome_gate_widths counts genomic positions from the insert outward", {
  rates <- data.table(side = c(rep("5p", 4), rep("3p", 2)), distance = c(1:4, 1:2),
                      tested = c(500, 500, 500, 50, 500, 500), matched = 0,
                      rate = c(0.95, 0.9, 0.24, 0.99, 0.27, 0.8))
  expect_equal(genome_gate_widths(rates, 0.5), c("5p" = 2L, "3p" = 0L))
  # too few tested reads stop the run (position 4 is not reached anyway)
  rates$rate[3] <- 0.9
  expect_equal(genome_gate_widths(rates, 0.5)[["5p"]], 3L)
  expect_equal(genome_gate_widths(rates[0], 0.5), c("5p" = 0L, "3p" = 0L))
})

test_that("trimcollapse --cuts applies per-read insert coordinates and counts rejections", {
  skip_if(Sys.which("cc") == "", "no C compiler")
  d <- withr::local_tempdir()
  reads <- c("AAAACCCCGGGGTTTTACGTACGTAC",   # keep [4, 20)
             "TTTTTTTTTTTTTTTTTTTTTTTTTT",   # dimer
             "GGGGGGGGGGCCCCCCCCCCAAAAAA",   # right_unknown from 2: kept to the end with keep_unresolved
             "CCCCCCCCCCCCCCCCCCCCCCCCCC")   # abstain: dropped
  f <- it_write_fastq(reads, file.path(d, "SRRCUT.fastq"))
  calls <- file.path(d, "calls.tsv")
  writeLines(c("id\tstart\tend\tend_lo\tend_hi\tanchor\tstatus\tstart_hi\tstart_lo\traw_length\tkeep",
               "r1\t4\t20\t20\t20\t0\tcalled\t4\t4\t26\t1",
               "r2\t0\t-1\t-1\t-1\t0\tdimer\t0\t0\t26\t0",
               "r3\t2\t-1\t-1\t-1\t0\tright_unknown\t2\t2\t26\t0",
               "r4\t-1\t-1\t-1\t-1\t0\tabstain\t-1\t-1\t26\t0"), calls)
  out <- trimcollapse_run(f, file.path(d, "a"), "disable", min.length = 10, cuts = calls, threads = 2)
  got <- it_collapsed(out)
  expect_equal(got[["CCCCGGGGTTTTACGT"]], 1L)
  expect_equal(got[["GGGGGGGGCCCCCCCCCCAAAAAA"]], 1L)
  expect_length(got, 2L)
  js <- jsonlite::fromJSON(file.path(d, "a", "trim", "report_SRRCUT.json"))
  expect_equal(js$summary$before_filtering$total_reads, 4)
  expect_equal(js$summary$after_filtering$total_reads, 2)
  expect_equal(js$filtering_result$adapter_dimer_reads, 1)
  expect_equal(js$filtering_result$insert_rejected_reads, 1)
  expect_equal(js$filtering_result$insert_unresolved_kept_reads, 1)
  out2 <- trimcollapse_run(f, file.path(d, "b"), "disable", min.length = 10, cuts = calls, cuts_keep_unresolved = FALSE,
                           threads = 2)
  expect_length(it_collapsed(out2), 1L)
  # a calls file that does not match the reads fails loudly
  writeLines(readLines(calls)[1:3], calls)
  expect_error(suppressWarnings(trimcollapse_run(f, file.path(d, "c"), "disable", cuts = calls, threads = 2)), "fewer lines")
})

test_that("manual tables and paired input keep the classic trim; Ribo-seq single-end runs use the insert finder", {
  skip_if(Sys.which("cc") == "", "no C compiler")
  d <- withr::local_tempdir()
  f <- it_write_fastq(it_random(10, 30), file.path(d, "SRRX.fastq"))
  ss <- data.table(Run = "SRRX", LIBRARYTYPE = "RFP")
  s <- insert_trim_settings(list())
  expect_true(insert_trim_eligible(ss, d, f, NULL, s))
  expect_false(insert_trim_eligible(ss, d, f, file.path(d, "SRRX_2.fastq"), s))
  expect_false(insert_trim_eligible(copy(ss)[, LIBRARYTYPE := "RNA"], d, f, NULL, s))
  expect_false(insert_trim_eligible(ss, d, f, NULL, insert_trim_settings(list(insert_finder = "off"))))
  fwrite(data.table(Run = "SRRX", barcode5p_size = 3, barcode3p_size = 0), file.path(d, "barcodes_manual.csv"))
  expect_false(insert_trim_eligible(ss, d, f, NULL, s))
  unlink(file.path(d, "barcodes_manual.csv"))
  fwrite(data.table(Run = "SRRX", adapter = "TGGAATTCTCGG"), file.path(d, "adapters_manual.csv"))
  expect_false(insert_trim_eligible(ss, d, f, NULL, s))
  # a manual row for another run does not block this one
  fwrite(data.table(Run = "SRRY", adapter = "TGGAATTCTCGG"), file.path(d, "adapters_manual.csv"))
  expect_true(insert_trim_eligible(ss, d, f, NULL, s))
})

test_that("insert_trim_pass trims a fixed 5' barcode and 3' adapter per read without a reference", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  set.seed(71)
  d <- withr::local_tempdir()
  ins <- rep(it_random(400, 30), 3)
  adapter <- "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"
  reads <- substr(paste0("GATCAGT", ins, adapter, strrep("A", 20)), 1, 50)
  f <- it_write_fastq(reads, file.path(d, "SRRIT.fastq.gz"))
  trimmed <- file.path(d, "trim"); dir.create(trimmed)
  bdt <- data.table(id = "SRRIT", adapter = "passed", barcode_detected = FALSE, barcode5p_size = 0, barcode3p_size = 0)
  # unguarded finder (insert_guard = "off"): the finder's own layout, not the (placeholder) detector row
  withr::local_options(massiveNGSpipe.insert_trim = insert_trim_settings(list(insert_guard = "off")),
                       massiveNGSpipe.insert_reference = NULL)
  out <- insert_trim_pass(bdt, data.table(Run = "SRRIT", LIBRARYTYPE = "RFP"), d, trimmed, f)
  got <- it_collapsed(file.path(trimmed, "SINGLE", "collapsed_trimmed_SRRIT.fasta.gz"))
  expect_setequal(names(got), unique(ins))
  expect_equal(sum(got), length(ins))
  expect_equal(out$trim_engine, "insert_finder_it07")
  expect_equal(out$barcode5p_size, 7L)
  expect_equal(out$classic_barcode5p_size, 0)
  expect_equal(out$genome_gate, "no_reference")
  expect_true(file.exists(file.path(trimmed, "insert_finder", "SRRIT_layout.tsv")))
  expect_length(list.files(file.path(trimmed, "insert_finder"), pattern = "calls"), 0L)
})

test_that("genome-match gate gives genomic 'barcode' bases back and keeps a random barcode cut", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  star <- tryCatch(suppressMessages(STAR.install()), error = function(e) "")
  skip_if(!nzchar(star) || !file.exists(star), "STAR not available")
  set.seed(72)
  d <- withr::local_tempdir()
  genome <- Biostrings::DNAStringSet(c(chr1 = paste(sample(c("A", "C", "G", "T"), 2e5, TRUE), collapse = "")))
  dir.create(file.path(d, "ref"))
  Biostrings::writeXStringSet(genome, file.path(d, "ref", "genome.fa"))
  ref <- insert_reference_build(c(genome = file.path(d, "ref", "genome.fa"), gtf = NA),
                                file.path(d, "ref", "STAR_index"), out_dir = file.path(d, "ref", "insert_reference"),
                                star = star)
  expect_true(file.exists(file.path(d, "ref", "insert_reference", "ready.json")))
  g <- as.character(genome[[1]])
  starts <- sample(100:(2e5 - 200), 3000)
  ins <- substring(g, starts, starts + 29L)
  up <- substring(g, starts - 6L, starts - 1L)            # 6 genomic bases before each insert
  adapter <- "TGGAATTCTCGGGTGCCAAGG"
  # (a) a spurious 6-nt 5' "barcode" that is really genome: the classic gate must give it back
  reads_genomic <- substr(paste0(up, ins, adapter, strrep("C", 20)), 1, 50)
  f <- it_write_fastq(reads_genomic, file.path(d, "SRRGEN.fastq"))
  bdt <- data.table(id = "SRRGEN", adapter = adapter, barcode_detected = TRUE, barcode5p_size = 6, barcode3p_size = 0)
  s <- insert_trim_settings(list(genome_match_reads = 3000))
  dir.create(file.path(d, "trim"))
  gated <- classic_genome_gate(bdt, f, adapter, file.path(d, "trim"), s, ref)
  expect_equal(gated$barcode5p_size, 0L)
  expect_equal(gated$genome_gate, "shrunk")
  expect_equal(gated$genome_gate_5p_genomic, 6L)
  # (b) a random 6-nt barcode: the cut stays
  reads_random <- substr(paste0(it_random(3000, 6), ins, adapter, strrep("C", 20)), 1, 50)
  f2 <- it_write_fastq(reads_random, file.path(d, "SRRRND.fastq"))
  kept <- classic_genome_gate(copy(bdt)[, id := "SRRRND"], f2, adapter, file.path(d, "trim"), s, ref)
  expect_equal(kept$barcode5p_size, 6L)
  expect_equal(kept$genome_gate, "pass")
  # (c) 4 random + 2 genomic bases: the cut shrinks to the random part
  mixed <- substr(paste0(it_random(3000, 4), substr(up, 5, 6), ins, adapter, strrep("C", 20)), 1, 50)
  f3 <- it_write_fastq(mixed, file.path(d, "SRRMIX.fastq"))
  part <- classic_genome_gate(copy(bdt)[, id := "SRRMIX"], f3, adapter, file.path(d, "trim"), s, ref)
  expect_equal(part$barcode5p_size, 4L)
  # (d) the insert-finder path runs the gate on its own cuts: a fixed 7-nt barcode passes and stays cut
  withr::local_options(massiveNGSpipe.insert_trim = modifyList(s, list(insert_guard = "off")),
                       massiveNGSpipe.insert_reference = ref)
  f4 <- it_write_fastq(substr(paste0("GATCAGT", ins, adapter, strrep("C", 20)), 1, 50), file.path(d, "SRRFIX.fastq"))
  out <- insert_trim_pass(copy(bdt)[, id := "SRRFIX"], data.table(Run = "SRRFIX", LIBRARYTYPE = "RFP"), d,
                          file.path(d, "trim"), f4)
  expect_equal(out$genome_gate, "pass")
  expect_equal(out$barcode5p_size, 7L)
  expect_true(file.exists(file.path(d, "trim", "insert_finder", "SRRFIX_genome_gate.csv")))
  got <- it_collapsed(file.path(d, "trim", "SINGLE", "collapsed_trimmed_SRRFIX.fasta.gz"))
  expect_true(mean(names(got) %in% ins) > 0.95)
})

test_that("streamed calls (insert finder piped into trimcollapse) give the same trim as the calls file", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  set.seed(73)
  d <- withr::local_tempdir()
  ins <- rep(it_random(500, 28), 4)
  adapter <- "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"
  reads <- substr(paste0(it_random(2000, 3), ins, adapter, strrep("A", 20)), 1, 50)
  reads[1:50] <- substr(paste0("CGT", adapter, strrep("A", 30)), 1, 50)      # dimers
  f <- it_write_fastq(reads, file.path(d, "SRRST.fastq.gz"))
  bdt <- data.table(id = "SRRST", adapter = "passed", barcode_detected = FALSE, barcode5p_size = 0, barcode3p_size = 0)
  ss <- data.table(Run = "SRRST", LIBRARYTYPE = "RFP")
  withr::local_options(massiveNGSpipe.insert_trim = insert_trim_settings(list(insert_guard = "off")),
                       massiveNGSpipe.insert_reference = NULL)
  res <- lapply(c(file = FALSE, stream = TRUE), function(stream) {
    withr::local_options(massiveNGSpipe.insert_stream = stream)
    od <- file.path(d, if (stream) "s" else "f"); trimmed <- file.path(od, "trim"); dir.create(trimmed, recursive = TRUE)
    out <- insert_trim_pass(bdt, ss, od, trimmed, f)
    list(out = out, got = it_collapsed(file.path(trimmed, "SINGLE", "collapsed_trimmed_SRRST.fasta.gz")),
         json = jsonlite::fromJSON(file.path(trimmed, "report_SRRST.json"))$filtering_result,
         layout = readLines(file.path(trimmed, "insert_finder", "SRRST_layout.tsv")))
  })
  expect_identical(res$stream$got, res$file$got)
  expect_identical(res$stream$json, res$file$json)
  expect_identical(res$stream$layout, res$file$layout)
  expect_identical(res$stream$out, res$file$out)
  expect_equal(sum(res$stream$got), length(ins) - 50)
})

test_that("w66 default: the insert finder is guarded by the classic detector call; insert_guard = \"off\" restores it", {
  expect_identical(insert_trim_settings(list())$insert_guard, "detector")
  expect_identical(insert_trim_settings(list(insert_guard = "off"))$insert_guard, "off")
  expect_identical(eval(formals(pipeline_config)$insert_guard), "detector")
  expect_identical(eval(formals(pipeline_config)$insert_finder), "it07")
  testthat::local_mocked_bindings(blas_set_num_threads = function(...) NULL, omp_set_num_threads = function(...) NULL,
                                  .package = "RhpcBLASctl")
  cfg <- pipeline_config(project_dir = tempfile("mNGSp_test_"), mode = "local", preset = "empty", verbose = FALSE,
                         google_url = NULL)
  s <- insert_trim_settings(cfg)
  expect_identical(s$insert_finder, "it07"); expect_identical(s$insert_guard, "detector"); expect_true(s$genome_match_gate)
  cfg_old <- pipeline_config(project_dir = tempfile("mNGSp_test_"), mode = "local", preset = "empty", verbose = FALSE,
                             google_url = NULL, insert_guard = "off")
  expect_identical(insert_trim_settings(cfg_old)$insert_guard, "off")
  expect_error(insert_trim_settings(list(insert_guard = TRUE)), "insert_guard")
  # guard from the detector row: ACGT adapters of >= 5 nt are kept, "passed"/missing adapters mean none
  expect_identical(insert_detector_guard(data.table(adapter = "TGGAATTCTCGG", barcode5p_size = 4, barcode3p_size = 2)),
                   list(adapter = "TGGAATTCTCGG", cut5 = 4L, cut3 = 2L))
  expect_identical(insert_detector_guard(data.table(adapter = "AAAAAAAAAA", barcode5p_size = 16, barcode3p_size = 0))$adapter,
                   "AAAAAAAAAA")
  expect_identical(insert_detector_guard(data.table(adapter = "passed", barcode5p_size = 0, barcode3p_size = 0))$adapter, "")
  expect_null(insert_detector_guard(data.table(adapter = "TGGAATTCTCGG", barcode5p_size = NA, barcode3p_size = 0)))
})

test_that("guarded insert_trim_pass (default) cuts the detector widths per read, same with streamed and file calls", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  set.seed(75)
  d <- withr::local_tempdir()
  ins <- rep(it_random(400, 30), 3)
  adapter <- "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"
  reads <- substr(paste0(it_random(1200, 7), ins, adapter, strrep("A", 20)), 1, 52)
  f <- it_write_fastq(reads, file.path(d, "SRRGD.fastq.gz"))
  bdt <- data.table(id = "SRRGD", adapter = "TGGAATTCTCGGGTGCCAAGG", barcode_detected = TRUE,
                    barcode5p_size = 7, barcode3p_size = 0)
  ss <- data.table(Run = "SRRGD", LIBRARYTYPE = "RFP")
  withr::local_options(massiveNGSpipe.insert_trim = insert_trim_settings(list()), massiveNGSpipe.insert_reference = NULL)
  res <- lapply(c(file = FALSE, stream = TRUE), function(stream) {
    withr::local_options(massiveNGSpipe.insert_stream = stream)
    od <- file.path(d, if (stream) "s" else "f"); trimmed <- file.path(od, "trim"); dir.create(trimmed, recursive = TRUE)
    msg <- capture_messages(out <- insert_trim_pass(bdt, ss, od, trimmed, f))
    list(out = out, msg = msg, got = it_collapsed(file.path(trimmed, "SINGLE", "collapsed_trimmed_SRRGD.fasta.gz")))
  })
  expect_identical(res$stream$got, res$file$got)
  expect_true(any(grepl("detector guard 7/0", res$stream$msg)))
  got <- res$stream$got
  expect_setequal(names(got), unique(ins))
  expect_equal(sum(got), length(ins))
  expect_equal(res$stream$out$trim_engine, "insert_finder_it07")
  expect_equal(res$stream$out$barcode5p_size, 7L)
  expect_equal(res$stream$out$classic_barcode5p_size, 7)
})

test_that("trimcollapse cuts_command fails loudly when the calls command fails", {
  skip_if(Sys.which("cc") == "", "no C compiler")
  d <- withr::local_tempdir()
  f <- it_write_fastq(c("AAAACCCCGGGGTTTTACGTACGTAC", "GGGGGGGGGGCCCCCCCCCCAAAAAA"), file.path(d, "SRRCC.fastq"))
  calls <- c("id\tstart\tend\tend_lo\tend_hi\tanchor\tstatus\tstart_hi\tstart_lo\traw_length\tkeep",
             "r1\t4\t20\t20\t20\t0\tcalled\t4\t4\t26\t1", "r2\t0\t20\t20\t20\t0\tcalled\t0\t0\t26\t1")
  writeLines(calls, file.path(d, "c.tsv"))
  ok <- trimcollapse_run(f, file.path(d, "a"), "disable", min.length = 10, threads = 2,
                         cuts_command = paste("cat", shQuote(file.path(d, "c.tsv"))))
  expect_length(it_collapsed(ok), 2L)
  expect_error(suppressWarnings(trimcollapse_run(f, file.path(d, "b"), "disable", threads = 2,
                                                 cuts_command = "echo broken >&2; exit 3")), "trimcollapse failed")
  expect_error(trimcollapse_run(f, file.path(d, "c"), "disable", cuts = file.path(d, "c.tsv"), cuts_command = "true"),
               "not both")
})

test_that("a mixed layout (every read abstains) falls back to the classic trim instead of an empty library", {
  skip_if(Sys.which("cc") == "" || Sys.which("g++") == "", "no compilers")
  set.seed(74)
  d <- withr::local_tempdir()
  n <- 4000
  ins <- it_random(n, 30)
  a1 <- "ATCGTAGATCGGAAGAGCACACGTCT"; a2 <- "TGGAATTCTCGGGTGCCAAGGAACTC"
  reads <- substr(paste0(ins, ifelse(seq_len(n) %% 2 == 0, a1, a2), strrep("C", 20)), 1, 52)
  f <- it_write_fastq(reads, file.path(d, "SRRMX.fastq.gz"))
  lay <- file.path(d, "l.tsv")
  find_read_inserts(f, file.path(d, "c.tsv"), lay)
  skip_if_not(identical(unname(read_insert_layout(lay)["mixed"]), "1"), "synthetic library not called mixed")
  trimmed <- file.path(d, "trim"); dir.create(trimmed)
  bdt <- data.table(id = "SRRMX", adapter = a1, barcode_detected = FALSE, barcode5p_size = 0, barcode3p_size = 0)
  ss <- data.table(Run = "SRRMX", LIBRARYTYPE = "RFP", LibraryLayout = "SINGLE")
  withr::local_options(massiveNGSpipe.insert_trim = insert_trim_settings(list()), massiveNGSpipe.insert_reference = NULL,
                       massiveNGSpipe.fast_trim = TRUE)
  expect_null(suppressMessages(insert_trim_pass(bdt, ss, d, trimmed, f)))
  out <- suppressMessages(barcode_trim_pass(bdt, ss, d, trimmed, f))
  expect_equal(out$trim_engine, "classic")
  expect_match(out$insert_reason, "abstain")
  js <- jsonlite::fromJSON(file.path(trimmed, "report_SRRMX.json"))
  expect_gt(js$summary$after_filtering$total_reads, n / 4)
})


test_that("a directory lock without its pid file does not break the reference build or pool delivery", {
  td <- tempfile("lockpid_"); dir.create(td)
  lock <- file.path(td, "lock"); dir.create(lock)
  expect_true(is.na(lock_owner_pid(lock)))                       # no pid file yet
  file.create(file.path(lock, "pid")); expect_true(is.na(lock_owner_pid(lock)))   # empty
  writeLines("12345", file.path(lock, "pid")); expect_identical(lock_owner_pid(lock), 12345L)

  # insert_reference_build(): another process holds the lock but has not written its pid: wait, then time out (NULL),
  # instead of failing with "cannot open the connection" (pipeline_trim() then ran with the gate silently off)
  genome <- file.path(td, "g.fa"); writeLines(c(">c1", strrep("ACGT", 10)), genome)
  out_dir <- file.path(td, "insref"); dir.create(file.path(out_dir, ".build_lock"), recursive = TRUE)
  res <- NULL
  expect_message(res <- insert_reference_build(c(genome = genome, gtf = NA), index = td, out_dir = out_dir,
                                               star = "STAR", wait_minutes = 0.001), "timed out")
  expect_null(res)

  # demultiplex_pool_deliver(): a fresh lock without a pid is in use, with a clear message
  pool_dir <- file.path(td, "raw", "poolX", "multiplexed"); dir.create(pool_dir, recursive = TRUE)
  dir.create(file.path(td, "demultiplexed_pools", "poolX", ".lock"), recursive = TRUE)
  expect_error(demultiplex_pool_deliver(pool_dir, data.table::data.table(), data.table::data.table(),
                                        list(config = c(bam = td))), "just created")
})
