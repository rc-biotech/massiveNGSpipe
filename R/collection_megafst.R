# Incremental, resource-checked megafst / megacovrle builders.
#
# The megafst of an organism collection (all_samples-<Organism>) stores every library's P-site
# coverage as one integer column per Run in fixed genomic pages (one fst file per page and strand,
# collection_tables_indexed/coverage_<chr>_part<N>_{forward,reverse}.fst) plus coverage_index.fst.
# Page layout, file names, column values and the index are the same as the original
# fst_megaformat_make() output; what changes is how pages are produced:
#
# * Libraries are streamed in batches straight from their per-library covRle files; the page
#   writer does not need the whole-collection megacovrle in memory.
# * A manifest (Run, covRle path, mtime, size, ctime, inode) records what each page set contains. On rerun only
#   new libraries are appended (fst fork append_columns_fst, no rewrite of existing columns) and
#   libraries whose covRle changed are replaced (replace_existing_columns). Removed libraries,
#   changed layout or accumulated replacement garbage trigger a full rebuild.
# * Full rebuilds are written to a staging directory, validated, then each file is renamed into
#   place (index last), preserving unrelated files in the live directory.
# * Every load is preceded by a RAM check that waits for memory and finally errors.
# * Appends are idempotent: a page's existing column names are the source of truth, so an
#   interrupted build resumes where it stopped.
# Benchmarks and design notes: ~/shared_workspace/hakon_playground/megafst.

MEGAFST_FORMAT_VERSION <- 1L

#' Linux MemAvailable in GB (GiB), NA where unavailable
#' @return numeric
#' @noRd
megafst_memory_available_gb <- function() {
  if (!file.exists("/proc/meminfo")) return(NA_real_)
  line <- grep("^MemAvailable:", readLines("/proc/meminfo", warn = FALSE), value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", line)) / 1024^2
}

#' Wait until a load of needed_gb fits, keeping keep_free_gb for everyone else; error on timeout
#'
#' Polls MemAvailable every poll_seconds. Errors after timeout_minutes instead of loading into a
#' machine that cannot hold it (an OOM kill would also hit unrelated jobs).
#' @param needed_gb numeric, estimated GB the next load will allocate
#' @param what character, label for messages
#' @param keep_free_gb numeric, memory that must remain available after the load
#' @param timeout_minutes numeric, give up after this long
#' @param poll_seconds numeric
#' @param available_fun function returning available GB (injectable for tests)
#' @return invisible(TRUE)
#' @noRd
wait_for_memory <- function(needed_gb, what, keep_free_gb = 32, timeout_minutes = 120,
                            poll_seconds = 60, available_fun = megafst_memory_available_gb) {
  start <- Sys.time()
  repeat {
    avail <- available_fun()
    if (is.na(avail)) {
      warning("Available memory unknown on this system; loading ", what, " without a RAM check")
      return(invisible(TRUE))
    }
    if (avail - needed_gb >= keep_free_gb) return(invisible(TRUE))
    waited <- as.numeric(difftime(Sys.time(), start, units = "mins"))
    if (waited >= timeout_minutes) {
      stop(sprintf(paste("Not enough memory to load %s: needs ~%.1f GB and %.0f GB must stay free,",
                         "but only %.1f GB is available after waiting %.0f minutes."),
                   what, needed_gb, keep_free_gb, avail, waited), call. = FALSE)
    }
    message(sprintf("-- Waiting for memory (%s): need %.1f GB + %.0f GB reserve, %.1f GB available (%.0f/%.0f min)",
                    what, needed_gb, keep_free_gb, avail, waited, timeout_minutes))
    Sys.sleep(poll_seconds)
  }
}

#' Per-library input signature: Run, covRle path, mtime and size
#' @param runs character
#' @param cov_paths character, same order as runs
#' @return data.table
#' @noRd
megafst_library_table <- function(runs, cov_paths) {
  stopifnot(length(runs) == length(cov_paths), !anyDuplicated(runs), all(file.exists(cov_paths)))
  sig <- file_sig(cov_paths)
  data.table(Run = runs, cov_path = normalizePath(cov_paths), cov_mtime = sig$mtime,
             cov_size = sig$size, cov_ctime = sig$ctime, cov_inode = sig$inode)
}

#' Page layout of a collection, identical to the original fst_megaformat_make() order and names
#' @param seqinfo Seqinfo of the collection genome
#' @param tile_size integer, page length in nt
#' @param output_dir character, directory the index will point to
#' @param bp2 integer, legacy chromosome interleave factor (kept for identical page order)
#' @return data.table chr, part, start, end, file_forward, file_reverse
#' @noRd
megafst_page_table <- function(seqinfo, tile_size, output_dir, bp2 = 5) {
  stopifnot(tile_size >= 1, tile_size <= .Machine$integer.max)
  seqinfo <- seqinfo[GenomeInfoDb::seqnames(seqinfo)[order(GenomeInfoDb::seqlengths(seqinfo), decreasing = TRUE)]]
  seqinfo <- seqinfo[GenomeInfoDb::seqnames(seqinfo)[order(rep(seq(bp2), length.out = length(GenomeInfoDb::seqlengths(seqinfo))))]]
  lens <- GenomeInfoDb::seqlengths(seqinfo)
  stopifnot(!anyNA(lens))
  rbindlist(lapply(names(lens), function(chr) {
    n_tiles <- ceiling(lens[[chr]] / tile_size)
    part <- seq_len(n_tiles)
    start <- as.integer((part - 1) * tile_size + 1)   # integer, as in the original IRanges-based index
    end <- as.integer(pmin(part * tile_size, lens[[chr]]))
    base <- file.path(output_dir, paste0("coverage_", chr, "_part", part))
    data.table(chr = chr, part = part, start = start, end = end,
               file_forward = paste0(base, "_forward.fst"), file_reverse = paste0(base, "_reverse.fst"))
  }))
}

#' Decide what an update needs
#' @param old data.table or NULL, previous manifest
#' @param new data.table, current megafst_library_table()
#' @param params_old list or NULL, previous layout parameters
#' @param params_new list, current layout parameters
#' @param compact_fraction numeric, rebuild when replaced columns since the last full build
#' would exceed this fraction of all columns (replacement payloads stay in the files)
#' @return list(mode = "none" | "incremental" | "full", reason, add, replace)
#' @noRd
megafst_plan <- function(old, new, params_old, params_new, compact_fraction = 0.25,
                         max_appends = 64, batch_size = 500) {
  full <- function(reason) list(mode = "full", reason = reason, add = new$Run, replace = character(),
                                removed = character(), tombstones = character())
  if (is.null(old) || is.null(params_old)) return(full("no manifest"))
  layout_keys <- c("format_version", "tile_size", "compress", "seq_names", "seq_lengths")
  if (!identical(params_old[layout_keys], params_new[layout_keys])) return(full("layout parameters changed"))
  # Removed libraries become tombstones (2026-10-18): their columns stay in the pages, zeroed, and are dropped
  # from the manifest; readers select columns by Run (RiboCrypt passes the experiment's runs). Before, one removed
  # library forced a full rebuild (human: ~5.5 h for 4,123 libraries after removing 61 duplicates).
  tomb_old <- params_old$tombstones %||% character()
  removed <- setdiff(old$Run, new$Run)
  m <- merge(new, old, by = "Run", all.x = TRUE, suffixes = c("", "_old"), sort = FALSE)
  revived <- intersect(m[is.na(cov_path_old)]$Run, tomb_old)   # column still in the pages: overwrite it
  add <- setdiff(m[is.na(cov_path_old)]$Run, revived)
  replace <- c(m[!is.na(cov_path_old) & sig_changed(m)]$Run, revived)
  tombstones <- union(setdiff(tomb_old, revived), removed)
  replaced_total <- (params_old$replaced_since_full %||% 0) + length(replace)
  if (replaced_total + length(tombstones) > compact_fraction * nrow(new)) {
    return(full(sprintf("%d replaced + %d tombstoned columns since last full build exceed %.0f%% of %d libraries",
                        replaced_total, length(tombstones), 100 * compact_fraction, nrow(new))))
  }
  # Each append/replace pass adds a column segment to every page; > ~80 segments slow cold reads
  # (benchmark B5), so compact with a staged full rebuild before that.
  passes <- ceiling(length(add) / batch_size) + ceiling(length(replace) / batch_size) + (length(removed) > 0)
  appends_total <- (params_old$appends_since_full %||% 0) + passes
  if (passes > 0 && appends_total > max_appends) {
    return(full(sprintf("%d append passes since last full build exceed %d (segment compaction)",
                        appends_total, max_appends)))
  }
  if (!length(add) && !length(replace) && !length(removed))
    return(list(mode = "none", reason = "up to date", add = character(), replace = character(),
                removed = character(), tombstones = tomb_old))
  list(mode = "incremental", reason = sprintf("%d new, %d changed, %d removed (tombstoned) libraries",
                                              length(add), length(replace), length(removed)),
       add = add, replace = replace, removed = removed, tombstones = tombstones, passes = passes)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Write one batch of libraries into every page (both strands)
#'
#' op "add": write the page if missing, else append only columns not yet present (idempotent
#' resume). op "replace": replace existing columns in place (fst fork). Each page's values are
#' as.integer(covRle_strand[[chr]][start:end]) exactly as in the original builder.
#' @param covs named list (names = Run) of covRle
#' @param pages data.table from megafst_page_table() with page files in the target directory
#' @param op "add" or "replace"
#' @param compress fst compression
#' @param refresh character, Runs (op "add" only) whose columns may already exist from an interrupted pass with an
#' older input: where present they are replaced, where absent added (restart safety, see megafst_update)
#' @param BPPARAM BiocParallel param for pages of one chromosome (forked workers share covs)
#' @return invisible(NULL)
#' @noRd
megafst_write_batch <- function(covs, pages, op = c("add", "replace"), compress = 50,
                                BPPARAM = BiocParallel::SerialParam(), refresh = character()) {
  op <- match.arg(op)
  runs <- names(covs)
  stopifnot(length(runs) == length(covs), !anyDuplicated(runs), !anyNA(runs))
  use_rle <- megafst_rle_available()
  # NB: never call fst::threads_fst() inside the forked workers: changing the OpenMP thread count in
  # a child forked after the parent used OpenMP deadlocks (all workers in futex_wait; human megafst,
  # 2026-10-13). Workers inherit the parent's fst thread setting.
  write_page <- function(i, pages, strand_list, runs, file_col, op, compress) {
    file <- pages[[file_col]][i]
    present <- if (file.exists(file)) fst::metadata_fst(file)$columnNames else character()
    if (op == "add" && length(stale <- intersect(intersect(runs, refresh), present))) {
      write_cols(i, pages, strand_list, file, stale, "replace", present)   # stale columns of an interrupted pass
      present <- fst::metadata_fst(file)$columnNames
    }
    todo <- if (op == "add") setdiff(runs, present) else intersect(runs, present)
    if (op == "replace" && length(todo) != length(runs)) {
      stop("Cannot replace libraries missing from page ", file, ": ",
           paste(setdiff(runs, present), collapse = ", "))
    }
    if (!length(todo)) return(invisible(NULL))
    write_cols(i, pages, strand_list, file, todo, op, present)
  }
  write_cols <- function(i, pages, strand_list, file, todo, op, present) {
    chr <- pages$chr[i]
    if (use_rle) {
      # C++ path (fst fork >= 0.9.9.9006): each library's runs are decoded into one reused buffer
      # (binary search on precomputed run ends, parallel fill) while compressing; byte-identical
      # to the R path below, ~4-5x faster, no dense page in memory.
      vals <- lapply(strand_list[todo], function(x) S4Vectors::runValue(x[[chr]]))
      ends <- lapply(run_ends[todo], `[[`, chr)
      if (op == "replace") {
        fst::replace_rle_columns_fst(vals, ends, todo, pages$start[i], pages$end[i], file, compress = compress, ends = TRUE)
      } else if (!length(present)) {
        tmp <- paste0(file, ".tmp")
        fst::write_rle_columns_fst(vals, ends, todo, pages$start[i], pages$end[i], tmp, compress = compress, ends = TRUE)
        stopifnot(file.rename(tmp, file))
      } else {
        fst::append_rle_columns_fst(vals, ends, todo, pages$start[i], pages$end[i], file, compress = compress, ends = TRUE)
      }
      return(invisible(NULL))
    }
    window <- IRanges::IRanges(pages$start[i], pages$end[i])
    dt <- setDT(lapply(strand_list[todo], function(x) as.integer(x[[chr]][window])))
    setnames(dt, todo)
    if (op == "replace") {
      fst::replace_existing_columns(file, dt, compress = compress)
    } else if (!length(present)) {
      tmp <- paste0(file, ".tmp")
      fst::write_fst(dt, tmp, compress = compress)
      stopifnot(file.rename(tmp, file))
    } else {
      fst::append_columns_fst(dt, file, compress = compress)
    }
    invisible(NULL)
  }
  for (strand in c("forward", "reverse")) {
    strand_list <- lapply(covs, if (strand == "forward") f else r)
    # cumulative run ends once per library and chromosome, shared by all pages (forked workers)
    run_ends <- if (use_rle) lapply(strand_list, function(x) lapply(x, function(chr_rle)
      cumsum(as.numeric(S4Vectors::runLength(chr_rle))))) else NULL
    file_col <- if (strand == "forward") "file_forward" else "file_reverse"
    # One parallel pass over all pages of this strand: forked workers share strand_list
    # (one fork set per strand per batch, not per chromosome).
    BiocParallel::bplapply(seq_len(nrow(pages)), write_page, pages = pages, strand_list = strand_list,
                           runs = runs, file_col = file_col, op = op, compress = compress,
                           BPPARAM = BPPARAM)
    rm(strand_list, run_ends); gc(FALSE)
  }
  invisible(NULL)
}

#' Zero the columns of removed libraries in every page (tombstones)
#'
#' Removed libraries keep their columns until the next full build; zeroing them means a reader that loads all
#' columns (e.g. \code{load_collection(path)} without \code{columns}) gets no signal from them. One run of zeros
#' per page, so this pass is cheap.
#' @param pages page table
#' @param runs character, columns to zero (must be present in every page)
#' @inheritParams megafst_write_batch
#' @return invisible(NULL)
#' @noRd
megafst_zero_columns <- function(pages, runs, compress = 50, BPPARAM = BiocParallel::SerialParam()) {
  if (!length(runs)) return(invisible(NULL))
  stopifnot(megafst_rle_available())
  chr_len <- pages[, .(len = max(end)), by = chr]
  zero_page <- function(i, pages, file_col) {
    file <- pages[[file_col]][i]
    present <- fst::metadata_fst(file)$columnNames
    todo <- intersect(runs, present)
    if (!length(todo)) return(invisible(NULL))
    len <- as.numeric(chr_len[chr == pages$chr[i]]$len)
    fst::replace_rle_columns_fst(rep(list(0L), length(todo)), rep(list(len), length(todo)), todo,
                                 pages$start[i], pages$end[i], file, compress = compress, ends = TRUE)
    invisible(NULL)
  }
  for (file_col in c("file_forward", "file_reverse"))
    BiocParallel::bplapply(seq_len(nrow(pages)), zero_page, pages = pages, file_col = file_col, BPPARAM = BPPARAM)
  invisible(NULL)
}

#' Is the fst fork's run-length column writer available?
#' @return logical(1)
#' @noRd
megafst_rle_available <- function() {
  isTRUE(getOption("massiveNGSpipe.megafst_rle", TRUE)) &&
    exists("replace_rle_columns_fst", envir = asNamespace("fst"), inherits = FALSE) &&
    "ends" %in% names(formals(fst::write_rle_columns_fst))
}

#' Check every page has exactly the expected columns and row count
#' @param pages data.table from megafst_page_table()
#' @param runs character, expected column names
#' @param tombstones character, columns of removed libraries that may remain (zeroed) until the next full build
#' @return invisible(TRUE); errors listing offending files
#' @noRd
megafst_validate_pages <- function(pages, runs, tombstones = character()) {
  files <- c(pages$file_forward, pages$file_reverse)
  rows <- rep(pages$end - pages$start + 1, 2)
  bad <- character()
  for (k in seq_along(files)) {
    if (!file.exists(files[k])) { bad <- c(bad, paste(files[k], "missing")); next }
    m <- fst::metadata_fst(files[k])
    if (m$nrOfRows != rows[k]) bad <- c(bad, paste(files[k], "rows", m$nrOfRows, "!=", rows[k]))
    if (!setequal(m$columnNames, c(runs, tombstones)) || anyDuplicated(m$columnNames))
      bad <- c(bad, paste(files[k], "columns differ from manifest"))
  }
  if (length(bad)) stop("megafst validation failed:\n", paste(utils::head(bad, 20), collapse = "\n"),
                        if (length(bad) > 20) paste0("\n... and ", length(bad) - 20, " more"))
  invisible(TRUE)
}

#' Stream libraries in RAM-checked batches into the pages
#' @param lib data.table from megafst_library_table() restricted to the libraries to write
#' @param pages page table in the target directory
#' @param op "add" or "replace"
#' @param batch_size integer, libraries loaded at once
#' @param covrle_memory_ratio numeric, in-memory GB per GB of covRle file (measured ~10x)
#' @inheritParams wait_for_memory
#' @return invisible(NULL)
#' @noRd
megafst_stream_libraries <- function(lib, pages, op, batch_size, compress, BPPARAM,
                                     covrle_memory_ratio = 11, keep_free_gb = 32,
                                     timeout_minutes = 120, workers = resource_threads("collection", BiocParallel::bpnworkers(BPPARAM)),
                                     refresh = character()) {
  if (!nrow(lib)) return(invisible(NULL))
  batches <- split(seq_len(nrow(lib)), ceiling(seq_len(nrow(lib)) / batch_size))
  max_page_rows <- max(pages$end - pages$start + 1)
  for (b in seq_along(batches)) {
    rows <- batches[[b]]
    covs_gb <- sum(lib$cov_size[rows]) * covrle_memory_ratio / 1024^3
    # Per forked worker: the dense page batch (+ one copy while writing) and, worst case, a
    # copy-on-write duplicate of the batch's strand list (half the covRle). Underestimating this
    # got a 12-worker human build OOM-killed (2026-10-13).
    per_worker_gb <- 1.5 * (max_page_rows * length(rows) * 4 * 2 / 1024^3 + covs_gb / 2)  # 1.5: R temporaries
    label <- sprintf("megafst batch %d/%d (%d libraries)", b, length(batches), length(rows))
    wait_for_memory(covs_gb + per_worker_gb, label, keep_free_gb, timeout_minutes)
    avail <- megafst_memory_available_gb()
    fit <- if (is.na(avail)) workers else floor((avail - keep_free_gb - 1.5 * covs_gb) / per_worker_gb)
    n_workers <- max(1L, min(workers, fit))
    bp <- if (n_workers == workers || !is(BPPARAM, "MulticoreParam")) BPPARAM else
      BiocParallel::MulticoreParam(n_workers, exportglobals = FALSE, log = FALSE)
    message(sprintf("--- %s batch %d/%d: %d libraries, %d workers (%.0f GB/worker, %.0f GB available)",
                    op, b, length(batches), length(rows), n_workers, per_worker_gb, avail))
    covs <- lapply(lib$cov_path[rows], ORFik:::read_RDSQS, nthread = 5)
    names(covs) <- lib$Run[rows]
    megafst_write_batch(covs, pages, op, compress, bp, refresh = refresh)
    rm(covs); gc(FALSE)
  }
  invisible(NULL)
}

#' Build or incrementally update one collection's megafst
#'
#' @param runs character, Run IDs (column names), in collection order
#' @param cov_paths character, per-library covRle files, same order
#' @param seqinfo Seqinfo of the collection genome
#' @param output_dir character, live collection_tables_indexed directory
#' @param tile_size integer page length (default 2e6; must be < 2^31, keep small for cold reads)
#' @param batch_size integer libraries per loaded batch (large keeps segment count low)
#' @param max_appends integer, staged full rebuild after this many append/replace passes
#' @param compress fst compression
#' @param compact_fraction see megafst_plan()
#' @param force logical, force a full rebuild
#' @param adopt_existing logical, if no manifest exists but the live pages hold a subset of these
#' libraries with the same layout, use them as the baseline instead of rebuilding (missing libraries
#' are appended, those whose covRle is newer than the pages are replaced). Avoids a full rebuild when first enabling caching.
#' @param seed_dir FALSE (default), NULL or character: megafst directory whose pages may seed a full rebuild (NULL: the
#' existing pages of \code{output_dir}). Off by default: measured 2026-12-04 on C. elegans (361 libraries, 106 pages),
#' copying dense page columns was ~4x slower per library than the C++ run-length writer from covRle (seeded 2.9 min vs
#' 1.7 min full, values identical); it only pays off when covRle files are slow to read or no longer exist. A full rebuild (no manifest, compaction, side-by-side build) then copies the
#' columns of libraries whose covRle signature (path, mtime, size, ctime, inode) is unchanged since the seed was
#' written straight from the seed pages (read page columns, write the new page) and computes only new and changed
#' libraries from covRle. Removed and tombstoned libraries are dropped. The seed must have the same page layout;
#' otherwise (and with \code{force = TRUE}) every library is read from covRle. Column order of
#' a seeded build: seeded libraries first, then computed ones (readers select columns by Run).
#' @inheritParams megafst_stream_libraries
#' @return list(plan, output_dir), invisibly
#' @export
megafst_update <- function(runs, cov_paths, seqinfo, output_dir, tile_size = 2e6, batch_size = 500,
                           compress = 50, compact_fraction = 0.25, max_appends = 64, force = FALSE,
                           adopt_existing = TRUE, covrle_memory_ratio = 11, keep_free_gb = 32,
                           timeout_minutes = 120,
                           BPPARAM = BiocParallel::MulticoreParam(4, exportglobals = FALSE, log = FALSE),
                           bp2 = 5, seed_dir = FALSE) {
  output_dir <- sub("/+$", "", output_dir)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  lock <- filelock::lock(file.path(dirname(output_dir), paste0(".", basename(output_dir), ".lock")),
                         exclusive = TRUE, timeout = 0)
  if (is.null(lock)) stop("Another megafst build holds the lock for ", output_dir)
  on.exit(filelock::unlock(lock), add = TRUE)

  # Under the lock no other builder writes here, so any *.tmp is left by an interrupted run
  megafst_remove_stale_tmp(c(output_dir, paste0(output_dir, ".staging")))
  index_path <- file.path(output_dir, "coverage_index.fst")
  lib <- megafst_library_table(runs, cov_paths)
  pages <- megafst_page_table(seqinfo, tile_size, output_dir, bp2)
  params <- list(format_version = MEGAFST_FORMAT_VERSION, tile_size = as.numeric(tile_size),
                 compress = as.numeric(compress), seq_names = unique(pages$chr),
                 seq_lengths = as.numeric(pages[, max(end), by = chr]$V1), replaced_since_full = 0,
                 appends_since_full = 0)
  state <- megafst_load_state(output_dir)
  old <- sig_upgrade_legacy(state$old, lib, state$written_at); params_old <- state$params
  has_state <- !is.null(state$old)

  if (is.null(old) && adopt_existing && !force && file.exists(index_path)) {
    adopted <- megafst_try_adopt(lib, pages, index_path, params)
    if (!is.null(adopted)) { old <- adopted$old; params_old <- adopted$params
      message("-- Adopted existing megafst pages as the cache baseline (", nrow(old), " libraries)") }
  }
  plan <- if (force) list(mode = "full", reason = "forced", add = lib$Run, replace = character(),
                         removed = character(), tombstones = character()) else
    megafst_plan(old, lib, params_old, params, compact_fraction, max_appends, batch_size)
  # An interrupted incremental pass may have added columns of libraries that are neither listed now nor in the state
  # (not tombstones either): the pages would then fail validation forever. Rebuild in that case.
  orphans <- setdiff(megafst_pending_read(output_dir)$Run, c(lib$Run, old$Run, params_old$tombstones))
  if (plan$mode != "full" && length(orphans)) {
    plan <- list(mode = "full", reason = paste0("interrupted pass left columns of ", length(orphans),
                                                " libraries no longer listed"),
                 add = lib$Run, replace = character(), removed = character(), tombstones = character())
  }
  message("-- megafst plan: ", plan$mode, " (", plan$reason, ")")
  staging <- paste0(output_dir, ".staging")
  if (plan$mode != "full" && dir.exists(staging)) unlink(staging, recursive = TRUE)  # stale partial full build
  if (plan$mode == "none") {
    params$tombstones <- plan$tombstones
    if (!has_state || !is.null(state$legacy) || isTRUE(state$compat_stale))
      megafst_save_state(lib, params, output_dir)  # persist adoption / migrate / repair the compatibility copy
    return(invisible(list(plan = plan, output_dir = output_dir)))
  }

  if (plan$mode == "incremental") {
    params$replaced_since_full <- (params_old$replaced_since_full %||% 0) + length(plan$replace)
    params$appends_since_full <- (params_old$appends_since_full %||% 0) + plan$passes
    # Pending-pass journal: the signatures of the libraries this pass writes. After a crash, a library whose input
    # changed since the journal was written may already have the OLD values in some pages: rewrite it everywhere.
    refresh <- megafst_pending_begin(output_dir, lib[Run %in% c(plan$add, plan$replace)])
    megafst_stream_libraries(lib[Run %in% plan$replace], pages, "replace", batch_size, compress, BPPARAM,
                             covrle_memory_ratio, keep_free_gb, timeout_minutes)
    megafst_stream_libraries(lib[Run %in% plan$add], pages, "add", batch_size, compress, BPPARAM,
                             covrle_memory_ratio, keep_free_gb, timeout_minutes, refresh = refresh)
    if (length(plan$removed)) megafst_zero_columns(pages, plan$removed, compress, BPPARAM)
    params$tombstones <- plan$tombstones
    megafst_validate_pages(pages, lib$Run, params$tombstones)
    if (!file.exists(index_path)) fst::write_fst(pages, index_path)
    megafst_save_state(lib, params, output_dir)   # commit point, then the journal goes
    unlink(megafst_pending_path(output_dir))
    return(invisible(list(plan = plan, output_dir = output_dir)))
  }

  # Full rebuild in staging (resumable). staging/megafst_staging.rds records the signatures the staged pages were
  # written from: unusable staging (no record, other layout, extra libraries) is wiped, changed inputs are rewritten.
  refresh <- megafst_staging_prepare(staging, lib, params)
  staging_pages <- copy(pages)
  staging_pages[, file_forward := file.path(staging, basename(file_forward))]
  staging_pages[, file_reverse := file.path(staging, basename(file_reverse))]
  seeded <- character()
  if (!force && !isFALSE(seed_dir)) {
    seed <- megafst_seed_runs(if (is.null(seed_dir)) output_dir else seed_dir, lib, pages, params)
    seeded <- setdiff(seed$runs, refresh)
    if (length(seeded)) {
      message(sprintf("-- Seeded full rebuild: %d of %d libraries copied from %s, %d from covRle",
                      length(seeded), nrow(lib), seed$dir, nrow(lib) - length(seeded)))
      megafst_copy_columns(seed$dir, seeded, staging_pages, batch_size, compress, BPPARAM, keep_free_gb, timeout_minutes)
    }
  }
  megafst_stream_libraries(lib[!Run %in% seeded], staging_pages, "add", batch_size, compress, BPPARAM,
                           covrle_memory_ratio, keep_free_gb, timeout_minutes, refresh = refresh)
  megafst_staging_record(staging, lib, params)   # staged pages now match `lib`
  megafst_validate_pages(staging_pages, lib$Run)
  # Publish: rename each page into place (atomic per file), drop stale pages, index + state last
  new_files <- c(staging_pages$file_forward, staging_pages$file_reverse)
  stopifnot(all(file.rename(new_files, file.path(output_dir, basename(new_files)))))
  stale <- setdiff(list.files(output_dir, "^coverage_.*_part[0-9]+_(forward|reverse)\\.fst$"),
                   basename(new_files))
  if (length(stale)) unlink(file.path(output_dir, stale))
  tmp_index <- paste0(index_path, ".tmp"); fst::write_fst(pages, tmp_index)
  stopifnot(file.rename(tmp_index, index_path))
  megafst_save_state(lib, params, output_dir)
  unlink(megafst_pending_path(output_dir))
  unlink(staging, recursive = TRUE)
  invisible(list(plan = plan, output_dir = output_dir))
}

#' Libraries whose seed-page columns can be reused unchanged in a full rebuild
#'
#' @param seed_dir character, megafst directory with a manifest (state or legacy manifest + params)
#' @param lib data.table, megafst_library_table() of the rebuild
#' @param pages page table of the rebuild
#' @param params layout parameters of the rebuild
#' @return list(dir, runs): runs (in \code{lib} order) whose signature equals the seed manifest's and whose column is in
#' every seed page; runs is empty when the seed is missing, unreadable or has another layout
#' @noRd
megafst_seed_runs <- function(seed_dir, lib, pages, params) {
  none <- list(dir = seed_dir, runs = character())
  seed_dir <- sub("/+$", "", seed_dir)
  if (!dir.exists(seed_dir)) return(none)
  st <- tryCatch(megafst_load_state(seed_dir), error = function(e) NULL)
  if (is.null(st) || is.null(st$old) || is.null(st$params)) return(none)
  layout_keys <- c("format_version", "tile_size", "compress", "seq_names", "seq_lengths")
  if (!identical(st$params[layout_keys], params[layout_keys])) {
    message("-- Seed ", seed_dir, " has another page layout: not used"); return(none)
  }
  files <- file.path(seed_dir, basename(c(pages$file_forward, pages$file_reverse)))
  if (!all(file.exists(files))) { message("-- Seed ", seed_dir, " lacks pages: not used"); return(none) }
  old <- sig_upgrade_legacy(st$old, lib, st$written_at)
  m <- merge(lib, old, by = "Run", all.x = FALSE, suffixes = c("", "_old"), sort = FALSE)
  runs <- setdiff(m[!sig_changed(m)]$Run, st$params$tombstones)
  present <- Reduce(intersect, lapply(files, function(f) fst::metadata_fst(f)$columnNames))
  list(dir = seed_dir, runs = lib$Run[lib$Run %in% intersect(runs, present)])
}

#' Copy library columns from seed pages into (staging) pages, in RAM-checked column batches
#'
#' Per page: read the batch's columns from the seed page, write them as a new page or append them (one column segment
#' per batch, as a covRle batch). Columns already present (interrupted run) are skipped, so this resumes.
#' @param seed_dir character, directory of the seed pages (same basenames as \code{pages})
#' @param runs character, columns to copy
#' @inheritParams megafst_stream_libraries
#' @return invisible(NULL)
#' @noRd
megafst_copy_columns <- function(seed_dir, runs, pages, batch_size, compress, BPPARAM, keep_free_gb = 32,
                                 timeout_minutes = 120,
                                 workers = resource_threads("collection", BiocParallel::bpnworkers(BPPARAM))) {
  if (!length(runs)) return(invisible(NULL))
  batches <- split(runs, ceiling(seq_along(runs) / batch_size))
  max_page_rows <- max(pages$end - pages$start + 1)
  copy_page <- function(i, pages, file_col, cols) {
    dst <- pages[[file_col]][i]
    present <- if (file.exists(dst)) fst::metadata_fst(dst)$columnNames else character()
    todo <- setdiff(cols, present)
    if (!length(todo)) return(invisible(NULL))
    dt <- fst::read_fst(file.path(seed_dir, basename(dst)), columns = todo, as.data.table = TRUE)
    if (!length(present)) {
      tmp <- paste0(dst, ".tmp"); fst::write_fst(dt, tmp, compress = compress); stopifnot(file.rename(tmp, dst))
    } else fst::append_columns_fst(dt, dst, compress = compress)
    invisible(NULL)
  }
  for (b in seq_along(batches)) {
    cols <- batches[[b]]
    per_worker_gb <- 1.5 * max_page_rows * length(cols) * 4 * 2 / 1024^3   # dense page batch + write buffer
    label <- sprintf("megafst seed copy batch %d/%d (%d libraries)", b, length(batches), length(cols))
    wait_for_memory(per_worker_gb, label, keep_free_gb, timeout_minutes)
    avail <- megafst_memory_available_gb()
    fit <- if (is.na(avail)) workers else floor((avail - keep_free_gb) / per_worker_gb)
    n_workers <- max(1L, min(workers, fit))
    bp <- if (n_workers == workers || !is(BPPARAM, "MulticoreParam")) BPPARAM else
      BiocParallel::MulticoreParam(n_workers, exportglobals = FALSE, log = FALSE)
    message(sprintf("--- seed copy batch %d/%d: %d libraries, %d workers", b, length(batches), length(cols), n_workers))
    for (file_col in c("file_forward", "file_reverse"))
      BiocParallel::bplapply(seq_len(nrow(pages)), copy_page, pages = pages, file_col = file_col, cols = cols,
                             BPPARAM = bp)
  }
  invisible(NULL)
}

#' Delete *.tmp files left by an interrupted write (call only while holding the collection lock)
#' @param dirs character, directories to clean (missing ones are ignored)
#' @return invisible(character), removed files
#' @noRd
megafst_remove_stale_tmp <- function(dirs) {
  tmp <- unlist(lapply(dirs[dir.exists(dirs)], list.files, pattern = "\\.tmp$", full.names = TRUE))
  if (length(tmp)) {
    message("-- Removing ", length(tmp), " stale .tmp file(s) from an interrupted run")
    unlink(tmp)
  }
  invisible(tmp)
}

megafst_state_path <- function(output_dir) file.path(output_dir, "megafst_state.rds")
megafst_pending_path <- function(output_dir) file.path(output_dir, "megafst_pending.rds")

#' Read the collection state: one file (libs + params + tombstones + counters) committed with a single rename
#'
#' Before 2026-12 the manifest (fst) and params (rds) were two files: a crash between the two renames lost the
#' tombstones and counters (review M4). Legacy pairs are still read (`legacy` = TRUE) and migrated on the next save.
#' The pair is still written after each commit as a compatibility copy for scripts that read the manifest directly;
#' if a newer copy disagrees with the state, an older package version wrote it and the pair is used.
#' @return list(old, params, written_at, legacy); old and params are NULL when absent
#' @noRd
megafst_load_state <- function(output_dir) {
  sp <- megafst_state_path(output_dir)
  mp <- file.path(output_dir, "megafst_manifest.fst"); pp <- file.path(output_dir, "megafst_params.rds")
  if (file.exists(sp)) {
    st <- readRDS(sp)
    old <- data.table::as.data.table(st$lib)
    # The compatibility manifest is a copy of the state. If it differs, an older package version (which only knows
    # the manifest + params pair) updated the pages after this state was written: trust the pair, not the state.
    compat_ok <- !file.exists(mp) || isTRUE(tryCatch({
      man <- fst::read_fst(mp, columns = MEGAFST_COMPAT_COLS, as.data.table = TRUE)
      isTRUE(all.equal(man, old[, MEGAFST_COMPAT_COLS, with = FALSE], check.attributes = FALSE))
    }, error = function(e) FALSE))
    # A differing manifest OLDER than the state is a crash between the state commit and the copy: trust the state
    # (the copy is rewritten on the next save, see `compat_stale`).
    if (compat_ok || file.mtime(mp) < file.mtime(sp))
      return(list(old = old, params = st$params, written_at = as.numeric(file.mtime(sp)), legacy = NULL,
                  compat_stale = !compat_ok || !file.exists(pp)))
    message("-- megafst_manifest.fst differs from megafst_state.rds (written by an older version): using the manifest")
  }
  list(old = if (file.exists(mp)) fst::read_fst(mp, as.data.table = TRUE),
       params = if (file.exists(pp)) readRDS(pp), written_at = if (file.exists(mp)) as.numeric(file.mtime(mp)) else NA_real_,
       legacy = if (file.exists(mp)) TRUE)
}

#' Columns of the legacy manifest that the compatibility copy must match (readers: analysis scripts that check
#' covRle paths/sizes/mtimes, e.g. artefact_gs_codex.R, culprit_finder.R)
#' @noRd
MEGAFST_COMPAT_COLS <- c("Run", "cov_path", "cov_mtime", "cov_size")

megafst_save_state <- function(lib, params, output_dir) {
  sp <- megafst_state_path(output_dir)
  tmp <- paste0(sp, ".tmp"); saveRDS(list(lib = lib, params = params, version = 2L), tmp)
  stopifnot(file.rename(tmp, sp))   # the single commit point
  # Compatibility copies for readers of the old pair (scripts read megafst_manifest.fst directly). Written after the
  # commit; megafst_load_state() only trusts the state while the manifest copy agrees with it.
  mp <- file.path(output_dir, "megafst_manifest.fst"); pp <- file.path(output_dir, "megafst_params.rds")
  tmp <- paste0(mp, ".tmp"); fst::write_fst(lib, tmp); stopifnot(file.rename(tmp, mp))
  tmp <- paste0(pp, ".tmp"); saveRDS(params, tmp); stopifnot(file.rename(tmp, pp))
  invisible(NULL)
}

#' Journal the signatures of the libraries a pass is about to write; return the Runs to rewrite everywhere
#'
#' If a journal from an interrupted pass exists, Runs in it whose input signature differs from the journal's may
#' have old values in some pages (added before the crash). Journal entries of still-listed Runs keep their OLDEST
#' signature until the pass commits, so repeated crashes stay detected.
#' @param lib data.table, libraries of this pass
#' @return character, Runs to refresh
#' @noRd
megafst_pending_read <- function(output_dir) {
  path <- megafst_pending_path(output_dir)
  if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL)
}

megafst_pending_begin <- function(output_dir, lib) {
  path <- megafst_pending_path(output_dir)
  prev <- megafst_pending_read(output_dir)
  refresh <- character()
  journal <- lib
  if (!is.null(prev) && nrow(prev)) {
    m <- merge(lib, prev, by = "Run", all.x = FALSE, suffixes = c("", "_old"), sort = FALSE)
    refresh <- m[sig_changed(m)]$Run
    journal <- rbind(prev[Run %in% lib$Run], lib[!Run %in% prev$Run], fill = TRUE)
    if (length(refresh)) message("-- ", length(refresh), " librar(ies) changed since an interrupted pass: rewriting all pages")
  }
  tmp <- paste0(path, ".tmp"); saveRDS(journal, tmp); stopifnot(file.rename(tmp, path))
  refresh
}

#' Validate staging from an interrupted full build; return the Runs whose staged columns are stale
#' @return character, Runs to rewrite in staging (changed or unrecorded input)
#' @noRd
megafst_staging_prepare <- function(staging, lib, params) {
  rec_path <- file.path(staging, "megafst_staging.rds")
  layout_keys <- c("format_version", "tile_size", "compress", "seq_names", "seq_lengths")
  rec <- if (file.exists(rec_path)) tryCatch(readRDS(rec_path), error = function(e) NULL)
  usable <- !is.null(rec) && identical(rec$params[layout_keys], params[layout_keys]) && all(rec$lib$Run %in% lib$Run)
  if (dir.exists(staging) && !usable) {
    message("-- Discarding unusable staging from an interrupted full build")
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, showWarnings = FALSE)
  if (!usable) { megafst_staging_record(staging, lib, params); return(character()) }
  m <- merge(lib, rec$lib, by = "Run", all.x = TRUE, suffixes = c("", "_old"), sort = FALSE)
  refresh <- m[sig_changed(m)]$Run
  # Record libraries new to this attempt before writing them (with their signature now), so a later attempt that
  # no longer lists them sees them as extra and wipes staging instead of failing validation on their columns.
  new_runs <- setdiff(lib$Run, rec$lib$Run)
  if (length(new_runs)) megafst_staging_record(staging, rbind(rec$lib, lib[Run %in% new_runs], fill = TRUE), params)
  if (length(refresh)) message("-- ", length(refresh), " staged librar(ies) changed or unrecorded: rewriting them")
  refresh
}

megafst_staging_record <- function(staging, lib, params) {
  path <- file.path(staging, "megafst_staging.rds")
  tmp <- paste0(path, ".tmp"); saveRDS(list(lib = lib, params = params), tmp); stopifnot(file.rename(tmp, path))
}

#' Use pre-caching pages as the baseline if they match the current libraries and layout
#' @return NULL (cannot adopt) or list(old, params)
#' @noRd
megafst_try_adopt <- function(lib, pages, index_path, params) {
  idx <- tryCatch(fst::read_fst(index_path, as.data.table = TRUE), error = function(e) NULL)
  if (is.null(idx) || nrow(idx) != nrow(pages) ||
      !identical(idx[, .(chr = as.character(chr), start = as.numeric(start), end = as.numeric(end))],
                 pages[, .(chr = as.character(chr), start = as.numeric(start), end = as.numeric(end))])) return(NULL)
  files <- file.path(dirname(index_path), basename(c(pages$file_forward, pages$file_reverse)))
  if (!all(file.exists(files))) return(NULL)
  cols <- fst::metadata_fst(files[1])$columnNames
  # Pages may hold a subset of today's libraries (collection grew): adopt them and let the plan
  # append the rest. Libraries in the pages but no longer in the collection need a full rebuild.
  if (!length(cols) || anyDuplicated(cols) || !all(cols %in% lib$Run)) return(NULL)
  if (!all(vapply(files, function(f) setequal(fst::metadata_fst(f)$columnNames, cols), logical(1)))) return(NULL)
  oldest_page <- min(as.numeric(file.info(files)$mtime))
  old <- copy(lib[match(cols, Run)])
  # A library whose covRle is newer than the oldest page (by mtime, or by ctime: preserved-mtime imports) may not
  # be reflected: mark it changed
  old[cov_mtime > oldest_page | cov_ctime > oldest_page, cov_mtime := -1]
  list(old = old, params = params)
}

#' Build or incrementally update one collection's per-strand megacovrle
#'
#' Product: megalist_covrle/all_covrles_<Org>_{forward,reverse}.qs, lists (names = Run) of
#' RleList per library, in collection order. Cached with its own manifest: unchanged runs are kept,
#' changed runs re-read, new runs added, removed runs dropped; nothing is rewritten when up to date.
#' Every load is RAM-checked (in-memory size ~10x the qs file size).
#' @inheritParams megafst_update
#' @param file_paths character(2), forward and reverse output files
#' @param collection_csv character, collection experiment CSV (for adopting pre-caching files)
#' @return invisibly the plan mode
#' @export
megacovrle_update <- function(runs, cov_paths, file_paths, force = FALSE, covrle_memory_ratio = 11,
                              keep_free_gb = 32, timeout_minutes = 120, collection_csv = NULL) {
  stopifnot(length(file_paths) == 2)
  dir.create(dirname(file_paths[1]), showWarnings = FALSE, recursive = TRUE)
  manifest_path <- file.path(dirname(file_paths[1]), "megacovrle_manifest.fst")
  lock <- filelock::lock(file.path(dirname(file_paths[1]), ".megacovrle.lock"), exclusive = TRUE, timeout = 0)
  if (is.null(lock)) stop("Another megacovrle build holds the lock for ", dirname(file_paths[1]))
  on.exit(filelock::unlock(lock), add = TRUE)
  megafst_remove_stale_tmp(dirname(file_paths[1]))
  lib <- megafst_library_table(runs, cov_paths)
  old <- if (file.exists(manifest_path) && all(file.exists(file_paths)) && !force)
    sig_upgrade_legacy(fst::read_fst(manifest_path, as.data.table = TRUE), lib, file.mtime(manifest_path)) else NULL
  # Adopt pre-caching files (unnamed, collection order) without loading them, if they are newer
  # than the collection definition and every covRle: names come from the manifest on next load.
  if (is.null(old) && !force && all(file.exists(file_paths)) && !is.null(collection_csv) &&
      file.exists(collection_csv)) {
    built <- min(as.numeric(file.info(file_paths)$mtime))
    if (built > as.numeric(file.info(collection_csv)$mtime) && built > max(lib$cov_mtime, lib$cov_ctime)) {
      tmp <- paste0(manifest_path, ".tmp"); fst::write_fst(lib, tmp); stopifnot(file.rename(tmp, manifest_path))
      message("-- Adopted existing megacovrle as cache baseline (", nrow(lib), " libraries)")
      return(invisible("adopted"))
    }
  }
  if (is.null(old)) {
    mode <- "full"; read_runs <- lib$Run; removed <- character()
  } else {
    m <- merge(lib, old, by = "Run", all.x = TRUE, suffixes = c("", "_old"), sort = FALSE)
    read_runs <- m[sig_changed(m)]$Run
    removed <- setdiff(old$Run, lib$Run)
    mode <- if (length(read_runs) || length(removed) || !identical(old$Run, lib$Run)) "incremental" else "none"
  }
  message(sprintf("-- megacovrle plan: %s (%d to read, %d removed)", mode, length(read_runs), length(removed)))
  if (mode == "none") return(invisible("none"))
  new_gb <- sum(lib[Run %in% read_runs]$cov_size) * covrle_memory_ratio / 1024^3
  for (s in 1:2) {
    keep_gb <- if (mode == "full") 0 else file.size(file_paths[s]) * covrle_memory_ratio / 1024^3
    wait_for_memory(keep_gb + new_gb, paste("megacovrle", c("forward", "reverse")[s]), keep_free_gb, timeout_minutes)
    strand_list <- if (mode == "full") list() else ORFik:::read_RDSQS(file_paths[s], nthread = 5)
    if (length(strand_list) && is.null(names(strand_list)) && length(strand_list) == nrow(old))
      names(strand_list) <- old$Run   # adopted pre-caching file: manifest order = list order
    if (length(strand_list) && (is.null(names(strand_list)) || !all(names(strand_list) %in% old$Run)))
      stop("Existing megacovrle ", file_paths[s], " does not match its manifest; rerun with force = TRUE")
    strand_list <- strand_list[intersect(names(strand_list), setdiff(lib$Run, read_runs))]
    for (k in which(lib$Run %in% read_runs)) {
      cov <- ORFik:::read_RDSQS(lib$cov_path[k], nthread = 5)
      strand_list[[lib$Run[k]]] <- if (s == 1) f(cov) else r(cov)
    }
    strand_list <- strand_list[lib$Run]
    stopifnot(identical(names(strand_list), lib$Run))
    attr(strand_list, "strand") <- c("+", "-")[s]
    tmp <- paste0(file_paths[s], ".tmp")
    qs2::qs_save(strand_list, tmp, nthreads = resource_threads("io", 5))
    stopifnot(file.rename(tmp, file_paths[s]))
    rm(strand_list); gc(FALSE)
  }
  tmp <- paste0(manifest_path, ".tmp"); fst::write_fst(lib, tmp); stopifnot(file.rename(tmp, manifest_path))
  invisible(mode)
}
