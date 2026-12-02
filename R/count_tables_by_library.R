#' Count tables per study, parallel over libraries
#'
#' Same output as \code{ORFik::countTable_regions(df, lib.type = lib.type, forceRemake = TRUE)} (identical
#' SummarizedExperiment objects, same files \code{<out.dir>/QC_STATS/countTable_<region>.qs}), but organised the fast
#' way (Håkon 2026-11-17; codex_tasks/count_step_20261117): the region ranges are loaded ONCE in the parent and shared with
#' forked workers; each worker imports one library and counts it against every region; the parent binds the per-library
#' vectors into the study tables. ORFik instead loads all libraries, then counts them serially per region (at most 4 useful
#' workers). Measured 48-sample study: 61 s -> 34 s (8 workers), 48 s -> 23 s (16 workers). Per library the counts use
#' ORFik's run-length range sums when available (identical output, about 3x less CPU; speed_20261130).
#' @param df an ORFik experiment at the wanted \code{uniqueMappers()} setting
#' @param out.dir,regions,library.names as in \code{ORFik::countTable_regions()}
#' @param BPPARAM BiocParallel backend (forking keeps the shared ranges copy-on-write)
#' @param count_cache reuse validated per-sample coverage counts (default FALSE)
#' @param lib.type "cov" (covRle, default; RFP P-site coverage) or "ofst" (aligned reads, counted score weighted like
#'  ORFik's \code{countOverlapsW(weight = "score")}: read counts, used for RNA-seq)
#' @param chunk_BPPARAM BiocParallel backend over the row chunks of one ofst library (default serial; masters: one
#'  library of up to 2^31 reads)
#' @return named list of SummarizedExperiment, one per region (invisible)
#' @noRd
count_regions_by_library <- function(df, out.dir = ORFik::libFolder(df), regions = c("mrna", "leaders", "cds", "trailers"),
                                     library.names = ORFik::bamVarName(df), BPPARAM = BiocParallel::SerialParam(),
                                     count_cache = FALSE, lib.type = "cov",
                                     chunk_BPPARAM = BiocParallel::SerialParam()) {
  lib.type <- match.arg(lib.type, c("cov", "ofst"))
  paths <- ORFik::filepath(df, lib.type)
  stopifnot(length(paths) == length(library.names), all(file.exists(paths)))
  o <- asNamespace("ORFik")
  ranges <- lapply(regions, function(r) get("loadRegionCustom", o)(df, r, "tx", FALSE)); names(ranges) <- regions
  style <- GenomeInfoDb::seqinfo(df); um <- ORFik::uniqueMappers(df)
  if (count_cache) {
    ids <- as.character(ORFik::runIDs(df))
    if (length(ids) != length(paths) || anyNA(ids) || any(!nzchar(ids)) ||
        anyDuplicated(ids) || any(basename(ids) != ids) || any(ids %in% c(".", "..")))
      stop("Cache requires unique, safe Run identifiers")
    cache_dir <- file.path(out.dir, "QC_STATS", ".per_sample_counts")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    region_hash <- digest::digest(ranges, algo = "xxhash64")
  }
  # Range sums over the coverage runs (ORFik >= 1.29.18 .cov_regions_counts(), one C++ sweep per chromosome strand):
  # identical vectors to countOverlapsW() (it falls back to it per region where the fast path does not apply), ~3x less
  # CPU per library (speed_20261130). options(massiveNGSpipe.count_fast_path = FALSE) keeps countOverlapsW().
  fast <- lib.type == "cov" && isTRUE(getOption("massiveNGSpipe.count_fast_path", TRUE)) &&
    exists(".cov_regions_counts", o, inherits = FALSE)
  # ofst: score weighted like ORFik's makeSummarizedExperimentFromBam() (weight "score" when the column exists);
  # countOverlapsW() ignores strand for libraries whose rna_strand attribute is "unstranded"
  count_lib <- if (fast) function(lib) get(".cov_regions_counts", o)(ranges, lib) else function(lib) {
    w <- if (lib.type == "ofst" && "score" %in% colnames(S4Vectors::mcols(lib))) "score" else NULL
    lapply(ranges, function(x) ORFik::countOverlapsW(x, lib, weight = w))
  }
  per_lib <- BiocParallel::bplapply(seq_along(paths), function(i) {
    if (count_cache) {
      info <- file.info(paths[i])
      key <- list(schema = 1L, path = normalizePath(paths[i], mustWork = TRUE),
                  size = info$size, mtime = as.numeric(info$mtime),
                  content = digest::digest(file = paths[i], algo = "xxhash64"),
                  regions = region_hash, orfik = as.character(utils::packageVersion("ORFik")),
                  lib.type = lib.type, chrStyle = style, only_unique_mappers = um)
      cache_file <- file.path(cache_dir, paste0(ids[i], ".qs"))
      entry <- tryCatch(qs2::qs_read(cache_file), error = function(e) NULL)
      valid <- is.list(entry) && identical(names(entry), c("key", "counts")) &&
        identical(entry$key, key) && is.list(entry$counts) &&
        identical(names(entry$counts), names(ranges)) &&
        all(vapply(seq_along(ranges), function(j) {
          x <- entry$counts[[j]]
          is.numeric(x) && is.null(dim(x)) && length(x) == length(ranges[[j]]) &&
            (is.null(names(x)) || identical(names(x), names(ranges[[j]]))) &&
            all(is.finite(x))
        }, logical(1)))
      if (valid) return(entry$counts)
    }
    # ofst (RNA reads): row chunks of the file, summed (count_ofst_reads(): same vectors, bounded memory, ORFik's
    # one-sweep read counter when available)
    counts <- if (lib.type == "cov") count_lib(ORFik::fimport(paths[i], chrStyle = style, only_unique_mappers = um)) else
      count_ofst_reads(paths[i], ranges, chrStyle = style, chunk_BPPARAM = chunk_BPPARAM)
    if (count_cache) {
      tmp <- tempfile(tmpdir = cache_dir)
      on.exit(unlink(tmp), add = TRUE)
      qs2::qs_save(list(key = key, counts = counts), tmp)
      if (!file.rename(tmp, cache_file)) stop("Cannot write count cache: ", cache_file)
    }
    counts
  }, BPPARAM = BPPARAM)
  res <- lapply(seq_along(regions), function(j) {
    mat <- data.table::as.data.table(do.call(cbind, lapply(per_lib, `[[`, j)))
    colnames(mat) <- library.names
    get("SummarizedExperimentExp", o)(df, mat, ranges[[j]], library.names)
  }); names(res) <- regions
  qc <- file.path(out.dir, "QC_STATS"); dir.create(qc, showWarnings = FALSE, recursive = TRUE)
  for (j in seq_along(regions)) {
    dest <- file.path(qc, paste0("countTable_", regions[j], ".qs")); tmp <- tempfile(tmpdir = qc)
    qs2::qs_save(res[[j]], tmp); if (!file.rename(tmp, dest)) stop("Cannot write count table: ", dest)
  }
  invisible(res)
}

#' Read counts of regions from one aligned-reads OFST file, in row chunks
#'
#' Same vectors (values, type, names) as \code{lapply(ranges, ORFik::countOverlapsW, subject =
#' ORFik::fimport(path, chrStyle = chrStyle), weight = "score" if present)}: a read counts once per transcript it
#' overlaps (any reference block, strand aware; "unstranded" RNA libraries ignore strand), collapsed reads by their
#' score. Counting is additive over reads, so row chunks of \code{chunk_rows} reads are counted separately and summed
#' (bounded memory for libraries and masters of 10^8 - 2^31 reads). Per chunk ORFik's one-sweep counter
#' \code{.ofst_regions_counts()} (ORFik >= 1.29.28: all regions in one C++ pass, 10-60x faster) is used when the loaded
#' ORFik has it, else countOverlapsW per region (identical numbers).
#' @param path an OFST file of aligned reads (columns seqnames, start, cigar, strand[, score])
#' @param ranges named list of GRangesList (regions)
#' @param chrStyle seqinfo / style as for \code{ORFik::fimport()}
#' @param chunk_rows reads per chunk, default \code{getOption("massiveNGSpipe.count_chunk_rows", 5e7)}
#' @param chunk_BPPARAM BiocParallel backend over chunks (each worker holds one chunk, ~3-4 GB per 5e7 reads)
#' @return named list of count vectors, one per region
#' @noRd
count_ofst_reads <- function(path, ranges, chrStyle = NULL, chunk_rows = getOption("massiveNGSpipe.count_chunk_rows", 5e7),
                             chunk_BPPARAM = BiocParallel::SerialParam()) {
  o <- asNamespace("ORFik")
  count_lib <- function(lib) {
    w <- if ("score" %in% colnames(S4Vectors::mcols(lib))) "score" else NULL
    if (exists(".ofst_regions_counts", o, inherits = FALSE)) {
      res <- get(".ofst_regions_counts", o)(ranges, lib, weight = w)
      names(res) <- names(ranges); res
    } else lapply(ranges, function(x) ORFik::countOverlapsW(x, lib, weight = w))
  }
  meta <- fst::metadata_fst(path)
  n <- meta$nrOfRows
  # paired-end (cigar1/cigar2), GRanges-type or small files: the whole library as ORFik imports it
  if (!("cigar" %in% meta$columnNames) || n <= chunk_rows) return(count_lib(ORFik::fimport(path, chrStyle = chrStyle)))
  record <- get("rna_strand_record", o)(path)   # as fimport(): strand provenance of RNA OFSTs
  if (!is.null(record) && !isTRUE(record$normalized)) stop("OFST RNA provenance is not normalized: ", path)
  from <- seq(1, n, by = chunk_rows)
  per_chunk <- BiocParallel::bplapply(from, function(a) {
    d <- fst::read_fst(path, from = a, to = min(n, a + chunk_rows - 1), as.data.table = TRUE)
    x <- get("matchSeqStyle", o)(get("getGAlignments", o)(d), chrStyle); d <- NULL
    if (!is.null(record)) attr(x, "rna_strand") <- record$read_strand
    count_lib(x)
  }, BPPARAM = chunk_BPPARAM)
  out <- lapply(seq_along(ranges), function(j) {
    v <- lapply(per_chunk, `[[`, j)
    acc <- Reduce(`+`, lapply(v, as.numeric))
    # countOverlapsW type: integer for unweighted / integer scores (sum kept double if it leaves the integer range)
    if (all(vapply(v, is.integer, logical(1))) && all(abs(acc) <= .Machine$integer.max)) acc <- as.integer(acc)
    names(acc) <- names(v[[1]])
    acc
  })
  names(out) <- names(ranges)
  out
}
