insert_finder_fixture <- function(sequences, directory, compressed = FALSE) {
  input <- file.path(directory, if (compressed) "reads.fq.gz" else "reads.fq")
  output <- file.path(directory, "calls.tsv")
  layout <- file.path(directory, "layout.tsv")
  con <- if (compressed) gzfile(input, "wt") else file(input, "wt")
  records <- mapply(function(seq, index) {
    c(paste0("@read", index, " sample label"), seq, "+", strrep("I", nchar(seq)))
  }, sequences, seq_along(sequences))
  writeLines(as.vector(records), con)
  close(con)
  find_read_inserts(input, output, layout)
  list(calls = read.delim(output, stringsAsFactors = FALSE),
       layout = read.delim(layout, header = FALSE, fill = TRUE, colClasses = "character"),
       input = input)
}

insert_finder_random <- function(n, width) {
  replicate(n, paste0(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = ""))
}

test_that("joint fixed barcode and random flanks expose the exact insert", {
  set.seed(61)
  directory <- withr::local_tempdir()
  insert <- rep(insert_finder_random(300, 30), 5)
  n <- length(insert)
  b5 <- rep(c("ACTGGC", "CGGTCA", "TGCCAT"), each = 5, length.out = n)
  adapter <- "AGATCGGAAGAGCACACGTCTGAACTCCAGT"
  reads <- paste0(insert_finder_random(n, 6), b5, insert, insert_finder_random(n, 5),
                  "ATCGT", adapter)
  # Test a substitution and an internal indel in the shared adapter.
  i <- 12 + 30 + 5 + 5 + 7
  substr(reads[1], i, i) <- if (substr(reads[1], i, i) == "C") "A" else "C"
  reads[2] <- paste0(substr(reads[2], 1, i), "T", substring(reads[2], i + 1))
  result <- insert_finder_fixture(reads, directory, compressed = TRUE)
  expect_equal(unique(result$calls$start), 12)
  expect_equal(unique(result$calls$end), 42)
  expect_equal(unique(result$calls$status), "called")
  expect_equal(result$layout$V2[match(c("random5", "fixed5_width", "random3", "fixed3_width"),
                                      result$layout$V1)], c("6", "6", "5", "5"))
  expect_equal(result$calls$id[1:2], c("read1", "read2"))
})

test_that("OTTR A or G junction and dimers are handled per read", {
  set.seed(62)
  insert <- rep(insert_finder_random(200, 28), 4)
  n <- length(insert)
  left <- insert_finder_random(n + 24, 7)
  tag <- rep(c("A", "G"), length.out = length(left))
  adapter <- "GATCGGAAGAGCACACGTCTGAACTCCAGT"
  result <- insert_finder_fixture(paste0(left, c(insert, rep("", 24)), tag, adapter),
                                  withr::local_tempdir())
  expect_equal(unique(result$calls$start[seq_len(n)]), 7)
  expect_equal(unique(result$calls$end[seq_len(n)]), 35)
  expect_equal(unique(tail(result$calls$status, 24)), "dimer")
})

test_that("poly(A) tails expose templated As in an interval and identify empty inserts", {
  set.seed(63)
  insert <- rep(paste0(insert_finder_random(200, 26), "CAAA"), 4)
  n <- length(insert)
  tails <- strrep("A", sample(10:30, n + 20, replace = TRUE))
  adapter <- "AGATCGGAAGAGCACACGTCTGAACTCCAGT"
  reads <- paste0("GGG", c(insert, rep("", 20)), tails, adapter)
  reads[3] <- substr(reads[3], 1, 47)
  result <- insert_finder_fixture(reads, withr::local_tempdir())
  bio <- result$calls[seq_len(n), ]
  expect_equal(unique(bio$start), 3)
  expect_equal(unique(bio$status), "ambiguous")
  expect_true(all(bio$end_lo <= 33 & 33 <= bio$end_hi))
  expect_equal(unique(tail(result$calls$status, 20)), "dimer")
})

test_that("incompatible layouts and unavailable read-through remain unresolved", {
  set.seed(64)
  insert <- insert_finder_random(700, 30)
  mixed <- paste0(insert, rep(c("AGATCGGAAGAGCACACGTCT", "TGGAATTCTCGGGTGCC"),
                              times = c(490L, 210L)))
  result <- insert_finder_fixture(mixed, withr::local_tempdir())
  expect_equal(unique(result$calls$status), "abstain")
  clipped <- insert_finder_fixture(substr(insert, 1, 26), withr::local_tempdir())
  expect_equal(unique(clipped$calls$status), "right_unknown")
  expect_equal(unique(clipped$calls$end), -1)
})

test_that("path and malformed input failures leave no output", {
  directory <- withr::local_tempdir()
  input <- file.path(directory, "bad.fq")
  out <- file.path(directory, "calls.tsv")
  layout <- file.path(directory, "layout.tsv")
  writeLines(c("@one", "ACCTG", "+", "I"), input)
  expect_error(find_read_inserts(input, out, out), "distinct")
  expect_error(find_read_inserts(input, out, layout, sample_reads = 0), "positive")
  expect_error(find_read_inserts(input, out, layout), "quality")
  expect_false(file.exists(out))
  expect_false(file.exists(layout))
})

test_that("guarded terminal widths apply to borrowed and inferred pretrimmed layouts", {
  set.seed(67)
  directory <- withr::local_tempdir()
  input <- file.path(directory, "reads.fq")
  calls <- file.path(directory, "calls.tsv")
  layout <- file.path(directory, "layout.tsv")
  widths <- rep(19:38, each = 10)
  inserts <- vapply(widths, function(n) insert_finder_random(1, n), character(1))
  sequences <- paste0("TT", inserts, "TGCTA")
  writeLines(as.vector(rbind(paste0("@", seq_along(sequences)), sequences,
                            "+", strrep("I", nchar(sequences)))), input)
  find_read_inserts(input, calls, layout,
                    guarded = list(adapter = "", cut5 = 2L, cut3 = 5L))
  result <- read.delim(calls)
  expect_true(all(result$start == 2 & result$start_hi == 2))
  expect_equal(result$end, nchar(sequences) - 5L)
  expect_true(all(result$status == "called"))
})

test_that("a possible added T has a populated 5-prime interval", {
  set.seed(65)
  insert <- rep(insert_finder_random(220, 28), 4)
  first <- ifelse(seq_along(insert) %% 5L == 1L, "T", "")
  # The biological first base is held constant within fragment families.
  seq <- paste0(first, insert, "CTGTAGGCACCATCAATAGATCGGAAGAG")
  result <- insert_finder_fixture(seq, withr::local_tempdir())
  expect_true(is.numeric(result$calls$start_hi))
  expect_true(all(result$calls$start_hi >= result$calls$start))
  expect_equal(result$calls$start_hi[1L], result$calls$start[1L] + 1L)
})

test_that("an anchored oligo(dT) primer base (D-Plex/CATS A10CA10) is not called insert", {
  set.seed(64)
  insert <- rep(paste0(insert_finder_random(200, 29), sample(c("C", "G", "T"), 200, TRUE)), 4)
  n <- length(insert)
  adapter <- "AGATCGGAAGAGCACACGTCTGAACTCCAGT"
  # documented D-Plex read: 12 nt UMI + GGG + insert + [poly(A) tail] + AAAAAAAAAACAAAAAAAAAA + TruSeq
  tails <- strrep("A", sample(0:12, n, replace = TRUE))
  reads <- paste0("GGG", insert, tails, "AAAAAAAAAACAAAAAAAAAA", adapter)
  result <- insert_finder_fixture(reads, withr::local_tempdir())
  expect_equal(unique(result$calls$start), 3)
  expect_equal(unique(result$calls$end), 33)     # 3 + 30: the insert's last base, not the anchor C
  # an insert that really ends in a non-A after a short A run keeps its last base
  plain <- paste0("GGG", insert, strrep("A", sample(10:30, n, replace = TRUE)), adapter)
  expect_equal(unique(insert_finder_fixture(plain, withr::local_tempdir())$calls$end), 33)
})

test_that("the it07 poly(A) point drives the length and dimer filter", {
  set.seed(63)
  directory <- withr::local_tempdir()
  adapter <- "AGATCGGAAGAGCACACGTCTGAACTCCAGT"
  insert <- rep(paste0(insert_finder_random(200, 26), "CAAA"), 4)
  reads <- paste0("GGG", c(insert, rep("", 20)), strrep("A", sample(10:30, 820, TRUE)), adapter)
  ordinary <- insert_finder_fixture(reads, directory)
  strict <- file.path(directory, "strict.tsv")
  find_read_inserts(ordinary$input, strict, file.path(directory, "strict.layout"),
                    insert_min_length = 31L)
  stricter <- read.delim(strict)
  expect_equal(ordinary$calls$raw_length, nchar(reads))
  expect_true(all(ordinary$calls$keep[seq_along(insert)] == 1L))
  expect_true(all(tail(ordinary$calls$keep, 20) == 0L))
  expect_equal(stricter$end, ordinary$calls$end)
  expect_true(all(stricter$keep == 0L))
  expect_equal(ordinary$layout$V2[ordinary$layout$V1 == "insert_method"], "sequence")
})

test_that("pooled evaluation can respect the explicit read limit", {
  skip_if(Sys.which("python3") == "", "Python is unavailable")
  set.seed(68)
  directory <- withr::local_tempdir()
  sequences <- paste0(insert_finder_random(200, 27), "CTGTAGGCACCATCAATAGATCGGAAGAG")
  base <- insert_finder_fixture(sequences, directory)
  calls <- file.path(directory, "pool.tsv")
  layout <- file.path(directory, "pool.layout")
  find_read_inserts(base$input, calls, layout, reads_to_process = 12L, insert_pool = TRUE)
  expect_equal(read.delim(calls), head(base$calls, 12))
  details <- readLines(layout)
  expect_true("insert_reason\tpool_rejected" %in% details)
  expect_true("seq_reads\t12" %in% details)
})

test_that("pooling only accepts a sufficient drop with an unchanged adapter", {
  python <- Sys.which("python3")
  skip_if(python == "", "Python is unavailable")
  assets <- system.file("insertfinder", package = "massiveNGSpipe")
  code <- paste(
    "import sys; sys.path.insert(0, sys.argv[1]);",
    "from insert_policy import pool_decision as decide;",
    "assert decide(30, 29, True, 1) == 'pool';",
    "assert decide(30, 28, False, 1) == 'sequence';",
    "assert decide(30, 29.5, True, 1) == 'sequence';",
    "assert decide(30, 30.5, True, 1) == 'refine';",
    "assert decide(30, 31, False, 1) == 'refine';",
    "assert decide(None, 31, False, 1) == 'sequence'"
  )
  expect_equal(system2(python, c("-B", "-c", shQuote(code), shQuote(assets))), 0L)
})

test_that("the ambiguity gate controls STAR invocation and publishes refinement results", {
  star <- Sys.getenv("INSERT_FINDER_TEST_STAR", unset = Sys.which("STAR"))
  skip_if(star == "" || !file.exists(star), "STAR is unavailable")
  skip_if(Sys.which("python3") == "", "Python is unavailable")
  set.seed(620)
  directory <- withr::local_tempdir()
  reference <- insert_finder_random(1, 9000)
  fa <- file.path(directory, "tx.fa")
  index <- file.path(directory, "index")
  dir.create(index)
  writeLines(c(">tx1", reference), fa)
  log <- file.path(directory, "STAR.log")
  expect_equal(system2(star, c("--runMode genomeGenerate --runThreadN 1",
    "--genomeSAindexNbases 5 --genomeChrBinNbits 8 --limitGenomeGenerateRAM 30000000",
    "--genomeDir", shQuote(index), "--genomeFastaFiles", shQuote(fa),
    "--outFileNamePrefix", shQuote(file.path(directory, "build_"))),
    stdout = log, stderr = log), 0L)

  starts <- seq.int(2L, 8500L, by = 7L)
  starts <- starts[substring(reference, starts - 1L, starts - 1L) != "T" &
                   substring(reference, starts, starts) != "T"]
  adapter <- "CTGTAGGCACCATCAATAGATCGGAAGAG"
  added <- seq_along(starts) %% 5L == 0L
  reads <- paste0(ifelse(added, "T", ""), substring(reference, starts, starts + 27L), adapter)
  fq <- file.path(directory, "reads.fq")
  writeLines(as.vector(rbind(paste0("@", seq_along(reads)), reads, "+", strrep("I", nchar(reads)))), fq)
  for (threshold in c(0, 1)) {
    calls <- file.path(directory, paste0(threshold, ".tsv"))
    layout <- file.path(directory, paste0(threshold, ".layout"))
    find_read_inserts(fq, calls, layout, guarded = list(adapter = adapter, cut5 = 0L, cut3 = 0L),
                      reference = index, reference_fasta = fa, star = star,
                      reference_mode = "refine", insert_refine_amb5 = threshold)
    if (threshold == 0) {
      expect_true("insert_reason\tamb5" %in% readLines(layout))
      tab <- read.delim(calls)
      expect_equal(tab$start, as.integer(added))
      expect_true(all(tab$keep == 1L))
    } else {
      expect_true("insert_method\tsequence" %in% readLines(layout))
    }
  }
})
