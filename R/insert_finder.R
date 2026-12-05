#' Infer per-read biological insert boundaries
#'
#' Learn one library layout from a prefix of a single-end FASTQ, then stream
#' zero-based, half-open insert coordinates to a TSV. An ambiguous poly(A)
#' call includes an inclusive interval of possible end coordinates. The end
#' field is a conservative point estimate. Reference refinement can move
#' this estimate within the compatible interval.
#' Reference refinement estimates point priors on the initial sample. In
#' combined mode, short terminal adapter prefixes can support a call when
#' reference placement and a calibrated flank width agree.
#' A possible variable 5' addition is reported as the inclusive interval
#' from start_lo to start_hi.
#' A coordinate of -1 marks an unresolved end. A guarded right-censored read
#' can report the observed raw length in end_lo. A dimer has no insert end.
#' Layout evidence, including proposed flank types and anchoring support, is
#' written to a second TSV.
#' @param file Path to a single-end FASTQ or FASTQ.gz file.
#' @param calls Path for the per-read TSV. Must not already exist.
#' @param layout Path for the key-value layout TSV. Must not already exist.
#' @param sample_reads Number of reads used to learn the layout.
#' @param reads_to_process Maximum number of calls to write. Use NULL for all.
#' @param guarded Optional list with a guarded detector's adapter, cut5, and cut3. The adapter may be a
#'   comma-separated list (mixed adapters, detector v4): each read is cut at the earliest of them.
#'   Supply an empty adapter for input already stripped of adapters.
#' @param reference,reference_fasta Optional STAR transcript index and the exact
#'   FASTA used to build it. These enable alignment-assisted interval refinement
#'   using Python 3.10 or later when a gate triggers.
#' @param star STAR executable for optional interval refinement.
#' @param reference_threads Number of STAR threads used for refinement.
#' @param reference_mode Defaults to `"intervals"`. Use `"refine"` for per-read reference refinement,
#'   `"learn"` to calibrate flank widths and apply them without further
#'   alignment, `"intervals"` to calibrate and align only candidate 5' additions
#'   and poly(A) intervals, or `"both"` to also attempt junction rescue.
#' @param reference_sample_reads Number of input reads used for reference
#'   calibration, at most 200,000. Use a compact CDS or transcript index with
#'   rRNA and tRNA. The reference and FASTA must have matching identifiers.
#' @param insert_refine_amb5 Minimum share of valid sequence-only insert calls
#'   with an ambiguous 5' start to trigger refinement when a reference is
#'   provided. Dimers and unresolved reads are excluded from the denominator.
#' @param insert_pool Enable the it11 single-library pooled fit after the
#'   ambiguity check. Requires Python 3.10 or later. If the pooled median
#'   rises, use reference refinement when available, otherwise keep seq-only.
#' @param insert_pool_median_drop Minimum decrease in median point insert width
#'   to accept pooling. Pooling also requires the same adapter.
#' @param insert_min_length Minimum width for a valid call to have `keep = 1`.
#'   Dimers, unresolved calls and shorter inserts have `keep = 0`. The poly(A)
#'   point is the it07 estimate. Its interval remains available for refinement.
#' @details The layout records the chosen method and gate reason. With pooling
#'   or reference enabled, it also records sequence-only widths and flags a
#'   median rise under refinement without vetoing the output. Medians describe
#'   point widths of called and ambiguous inserts before the length filter.
#' @return Invisibly, named paths for the calls and layout files.
#' @export
find_read_inserts <- function(file, calls, layout, sample_reads = 18000L, reads_to_process = NULL,
                              guarded = NULL, reference = NULL, reference_fasta = NULL,
                              star = "STAR", reference_threads = 1L,
                              reference_mode = c("intervals", "refine", "learn", "both"),
                              reference_sample_reads = min(6000L, sample_reads),
                              insert_refine_amb5 = 0.3, insert_pool = FALSE,
                              insert_pool_median_drop = 1, insert_min_length = 19L) {
  reference_mode <- match.arg(reference_mode)
  valid_count <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= 1 && x <= .Machine$integer.max && x == trunc(x)
  }
  finite_scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!finite_scalar(insert_refine_amb5) || insert_refine_amb5 < 0 || insert_refine_amb5 > 1) {
    stop("insert_refine_amb5 must be a proportion between 0 and 1")
  }
  if (!is.logical(insert_pool) || length(insert_pool) != 1L || is.na(insert_pool)) {
    stop("insert_pool must be TRUE or FALSE")
  }
  if (!finite_scalar(insert_pool_median_drop) || insert_pool_median_drop <= 0) {
    stop("insert_pool_median_drop must be positive")
  }
  if (!valid_count(insert_min_length)) stop("insert_min_length must be a positive integer")
  paths <- list(file, calls, layout)
  if (!all(vapply(paths, function(path) {
    is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path)
  }, logical(1)))) stop("Expected one nonempty path for file, calls and layout")
  file <- path.expand(file)
  calls <- path.expand(calls)
  layout <- path.expand(layout)
  if (!file.exists(file) || dir.exists(file)) stop("FASTQ does not name an existing file")
  if (!all(dir.exists(dirname(c(calls, layout))))) stop("Output directories must exist")
  canonical <- function(path) file.path(normalizePath(dirname(path)), basename(path))
  if (any(file.exists(c(calls, layout))) || identical(canonical(calls), canonical(layout))) {
    stop("Use two distinct, fresh output paths")
  }
  if (!valid_count(sample_reads) || (!is.null(reads_to_process) && !valid_count(reads_to_process))) {
    stop("Read limits must be positive integers")
  }
  guard_args <- insert_guard_args(guarded)
  use_reference <- !is.null(reference) || !is.null(reference_fasta)
  if (use_reference) {
    if (!is.character(reference) || length(reference) != 1L || !dir.exists(reference) ||
        !is.character(reference_fasta) || length(reference_fasta) != 1L ||
        !file.exists(reference_fasta) || dir.exists(reference_fasta) ||
        !valid_count(reference_threads) || !is.character(star) || length(star) != 1L) {
      stop("Supply a STAR index, matching reference FASTA, and positive thread count")
    }
    if (!valid_count(reference_sample_reads) || reference_sample_reads > 200000L) {
      stop("Reference calibration needs 1 to 200,000 input reads")
    }
    star <- unname(Sys.which(path.expand(star)))
    if (!nzchar(star)) stop("Reference refinement requires STAR")
  }
  if (use_reference || insert_pool) {
    python <- unname(Sys.which("python3"))
    policy <- system.file("insertfinder", "insert_policy.py", package = "massiveNGSpipe")
    if (!nzchar(python) || !nzchar(policy)) stop("Insert gates require Python 3.10 or later")
  }
  calls_tmp <- tempfile(".insert_calls_", tmpdir = dirname(calls))
  layout_tmp <- tempfile(".insert_layout_", tmpdir = dirname(layout))
  err <- tempfile(".insert_log_")
  refined_tmp <- tempfile(".insert_refined_", tmpdir = dirname(calls))
  on.exit(unlink(c(calls_tmp, layout_tmp, err, refined_tmp)), add = TRUE)
  binary <- insert_finder_binary()
  limit <- if (is.null(reads_to_process)) 0L else as.integer(reads_to_process)
  status <- system2(binary,
    c(shQuote(file), as.integer(sample_reads),
      limit, shQuote(layout_tmp), guard_args, paste0("--min-insert=", as.integer(insert_min_length)),
      paste0("--threads=", insert_finder_threads())),
    stdout = calls_tmp, stderr = err)
  if (!identical(as.integer(status), 0L)) {
    stop("Insert finder failed: ", paste(readLines(err, warn = FALSE), collapse = "\n"))
  }
  completed_calls <- calls_tmp
  if (use_reference || insert_pool) {
    ref_args <- if (use_reference) {
      c("--reference", shQuote(path.expand(reference)), "--fasta", shQuote(path.expand(reference_fasta)),
        "--star", shQuote(star), "--threads", as.integer(reference_threads),
        "--learn", as.integer(reference_sample_reads), "--mode", reference_mode)
    }
    status <- system2(python,
      c("-B", shQuote(c(policy, file, calls_tmp, layout_tmp, refined_tmp, binary)),
        "--sample", as.integer(sample_reads), "--limit", limit, "--amb5", insert_refine_amb5,
        if (insert_pool) "--pool", "--drop", insert_pool_median_drop,
        "--min-insert", as.integer(insert_min_length), ref_args), stdout = err, stderr = err)
    if (!identical(as.integer(status), 0L)) {
      stop("Insert gates failed: ", paste(readLines(err, warn = FALSE), collapse = "\n"))
    }
    completed_calls <- refined_tmp
  } else {
    insert_layout_sequence_method(layout_tmp)
  }
  # Hard links publish completed files without replacing a file created by another caller.
  if (!file.link(completed_calls, calls)) stop("Cannot publish calls file")
  if (!file.link(layout_tmp, layout)) {
    unlink(calls)
    stop("Cannot publish layout file")
  }
  invisible(c(calls = calls, layout = layout))
}

insert_finder_binary <- function() {
  src <- system.file("insertfinder", "insertfinder.cpp", package = "massiveNGSpipe")
  if (!nzchar(src)) stop("Insert finder source is missing")
  ext <- if (.Platform$OS.type == "windows") ".exe" else ""
  key <- tools::md5sum(src)[[1L]]
  binary <- file.path(tempdir(), paste0("insertfinder-", key, ext))
  if (file.exists(binary)) return(binary)
  cc <- unname(Sys.which("g++"))
  if (!nzchar(cc)) stop("The insert finder needs g++ with C++17 and zlib")
  tmp <- tempfile("insertfinder-build-", fileext = ext)
  on.exit(unlink(tmp), add = TRUE)
  # ISA-L inflate (header shipped with trimcollapse) when libisal is installed, else zlib only; same calls either way
  isal_inc <- file.path(dirname(dirname(src)), "trimcollapse", "isal")
  out <- suppressWarnings(system2(cc, c("-O3", "-std=c++17", "-DHAVE_ISAL", paste0("-I", shQuote(isal_inc)), shQuote(src),
                                        "-lz", "-pthread", "-l:libisal.so.2", "-o", shQuote(tmp)),
                                  stdout = TRUE, stderr = TRUE))
  if (!file.exists(tmp) || !is.null(attr(out, "status"))) {
    unlink(tmp)
    out <- suppressWarnings(system2(cc, c("-O3", "-std=c++17", shQuote(src), "-lz", "-pthread", "-o", shQuote(tmp)),
                                    stdout = TRUE, stderr = TRUE))
  }
  if (!file.exists(tmp) || !is.null(attr(out, "status"))) {
    stop("Cannot compile the insert finder: ", paste(out, collapse = "\n"))
  }
  if (!file.rename(tmp, binary) && !file.exists(binary)) stop("Cannot cache the insert finder")
  binary
}

#' Command-line arguments of the insert finder binary for a guarded layout (character(0) without one)
#' @noRd
insert_guard_args <- function(guarded) {
  if (is.null(guarded)) return(character())
  valid_width <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) &&
    x >= 0 && x <= .Machine$integer.max && x == trunc(x)
  if (!is.list(guarded) || !is.character(guarded$adapter) ||
      length(guarded$adapter) != 1L || is.na(guarded$adapter) ||
      !grepl("^$|^[ACGT]{5,}(,[ACGT]{5,})*$", guarded$adapter) ||
      !valid_width(guarded$cut5) || !valid_width(guarded$cut3)) {
    stop("Supply a guarded list with adapter and non-negative integer cut5 and cut3")
  }
  adapter <- if (nzchar(guarded$adapter)) guarded$adapter else "-"
  c(adapter, as.integer(guarded$cut5), as.integer(guarded$cut3))
}

#' Shell command that streams the sequence-only (it07) calls of a whole file to standard output
#'
#' Same binary, arguments and calls as \code{find_read_inserts()} without reference refinement or pooling, for
#' \code{trimcollapse_run(cuts_command = )}: the calls go through a pipe instead of a 1-2 GB TSV and the insert finder
#' runs alongside trimcollapse. The layout is written to \code{layout} before the first call (append the method lines
#' with \code{insert_layout_sequence_method()} afterwards, as \code{find_read_inserts()} does).
#' @return character, the command (paths quoted)
#' @noRd
insert_finder_stream_command <- function(file, layout, sample_reads = 18000L, guarded = NULL, insert_min_length = 19L) {
  file <- path.expand(file); layout <- path.expand(layout)
  if (!file.exists(file) || dir.exists(file)) stop("FASTQ does not name an existing file")
  if (file.exists(layout)) stop("Use a fresh layout path")
  paste(c(shQuote(insert_finder_binary()), shQuote(file), as.integer(sample_reads), 0L, shQuote(layout),
          insert_guard_args(guarded), paste0("--min-insert=", as.integer(insert_min_length)),
          paste0("--threads=", insert_finder_threads())), collapse = " ")
}

#' Threads of the insert finder's per-read calls (option massiveNGSpipe.insertfinder_threads, default 4)
#'
#' Reading and decompression stay on one thread; calls are identical for any thread count.
#' @noRd
insert_finder_threads <- function() {
  t <- suppressWarnings(as.integer(getOption("massiveNGSpipe.insertfinder_threads", 4L)))
  if (length(t) != 1L || is.na(t) || t < 1L) 1L else t
}

#' Method lines find_read_inserts() appends to a sequence-only layout
#' @noRd
insert_layout_sequence_method <- function(layout) {
  cat("insert_method\tsequence\ninsert_reason\tsequence\ninsert_refinement_median_rise\t0\n",
      file = layout, append = TRUE)
}
