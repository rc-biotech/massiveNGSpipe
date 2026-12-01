# Per-sample-cached replacement for shift_qc()'s whole-experiment
# reload, confirmed live on GSE151959-homo_sapiens, 2026-10-07: fixing
# ONE sample out of 25 and rerunning cost ~33 real minutes once the
# ofst/covrle/bigwig per-sample resume was working correctly, and
# nearly all of that remaining time was this one stage. Root cause:
# shift_qc() reloads EVERY sample's pshifted library from disk TWICE
# per call -- once inside shiftPlots() for the shift-barplot hitMap,
# once again inside orfFrameDistributions()->outputLibs() for the
# frame/periodicity table -- with no per-sample cache, so an unchanged
# sibling's data is reloaded and recomputed exactly as much as the one
# sample that actually changed. shiftPlots() additionally accepts a
# BPPARAM argument that is never used anywhere in its body (confirmed
# by reading ORFik's source directly) -- its per-sample loop is
# hard-serial.
#
# shift_qc_cached() replaces that call: each sample is loaded AT MOST
# ONCE per call (the barplot hitMap and the frame table are both
# derived from the same in-memory library), results are cached
# per-sample on disk under QCfolder(df)/per_sample_qc/, and a sample
# whose cache is already newer than its own pshifted file is never
# reloaded at all. The combined outputs (Ribo_frames_all.csv,
# Ribo_frames_badzero.csv, pshifts_barplots.png, the good/warning/
# no_data verdict) are therefore just a concatenation/reassembly of
# per-sample pieces -- cached or freshly computed -- not a fresh
# whole-experiment pass every time.
#
# A sample whose single-load computation errors (shift_qc_one_sample()
# returning a "shift_qc_sample_error") gets no cache written and blocks
# study QC completion, rather than being silently counted as zero reads
# or omitted from a successful study verdict. Successful siblings remain
# cached; only incomplete samples are retried, since no cache means
# shift_qc_cache_valid() stays FALSE for it.

#' Directory holding one experiment's cached per-sample pshift-QC pieces
#'
#' Namespaced by mapper mode (\code{uniqueMappers(df)}): \code{QCfolder(df)}
#' can be shared when an experiment supplies a fixed resultFolder;
#' experiments using the libFolder fallback already separate mapper modes.
#' The two passes' underlying pshifted files are at different paths and
#' must never validate each other's cache. Without this, the
#' unique-mappers pass could see a just-written all-mappers cache whose
#' mtime happens to postdate ITS OWN (different-path) pshifted file and
#' wrongly treat it as already fresh -- silently skipping real
#' computation and serving the wrong mapper mode's data.
#' @param df an ORFik experiment
#' @return character, directory path (not guaranteed to exist yet)
#' @noRd
shift_qc_cache_dir <- function(df) {
  file.path(QCfolder(df), "per_sample_qc", "v2_complete_TIS_windows", if (uniqueMappers(df)) "unique" else "all")
}

#' The cache file paths for one sample (one row of df)
#' @param df_one_row an ORFik experiment subset to exactly one row
#' @return list(hitmap = character, frames = character, lendist = character; the length distribution is optional)
#' @noRd
shift_qc_cache_paths <- function(df_one_row) {
  run_id <- ORFik::runIDs(df_one_row)
  cache_dir <- shift_qc_cache_dir(df_one_row)
  list(hitmap = file.path(cache_dir, paste0(run_id, "_hitmap.rds")),
       frames = file.path(cache_dir, paste0(run_id, "_frames.csv")),
       lendist = file.path(cache_dir, paste0(run_id, "_lendist.csv")))
}

#' Resolve the expected P-site ofst path without raw-library fallback
#'
#' ORFik::filepath(type = "pshifted") can return an existing raw ofst/BAM
#' when P-sites are missing. Validation needs the expected shifted path,
#' including when it does not exist. Kept as a plain function for tests.
#' @param df an ORFik experiment subset to one or more rows
#' @return character, one expected P-site path per row
#' @noRd
pshifted_filepath <- function(df_one_row) {
  # Missing P-sites must not resolve to raw ofst/BAM through filepath().
  raw_paths <- ofst_filepath(df_one_row)
  file.path(libFolder(df_one_row), "pshifted",
            paste0(tools::file_path_sans_ext(basename(raw_paths)), "_pshifted.ofst"))
}

#' Is this sample's QC cache present and at least as new as its pshifted file?
#'
#' The freshness check (not just existence) is what makes a redone
#' sample (e.g. a barcode fix followed by a reshift) correctly trigger
#' recomputation -- its pshifted file gets a newer mtime than the old
#' cache, which was written against the PREVIOUS version of that file.
#' @param df_one_row an ORFik experiment subset to exactly one row
#' @return logical
#' @noRd
shift_qc_cache_valid <- function(df_one_row, need_hitmap = TRUE) {
  pshifted_path <- pshifted_filepath(df_one_row)
  if (!file.exists(pshifted_path)) return(FALSE)
  # the length distribution is optional (older caches lack it); the hitMap (shift-barplot data) is only needed for the
  # (at most 39) plotted libraries, so the other libraries are never required to carry it
  paths <- unlist(shift_qc_cache_paths(df_one_row)[c(if (need_hitmap) "hitmap", "frames")])
  if (!all(file.exists(paths))) return(FALSE)
  cache_mtime <- min(file.info(paths)$mtime)
  cache_mtime >= file.info(pshifted_path)$mtime
}

#' Compute one sample's shift-QC pieces from exactly ONE library load
#'
#' Loads this sample's pshifted library once and derives both the
#' shift-barplot \code{hitMap} (\code{ORFik::shiftPlots()}'s own
#' per-sample computation) and the frame/periodicity table
#' (\code{ORFik::regionPerReadLength()}'s own per-library computation,
#' as used inside \code{orfFrameDistributions()}) from that single
#' in-memory object -- see this file's header for why that matters.
#' @param df_one_row an ORFik experiment subset to exactly one row
#' @param cds,mrna GRangesList, loaded ONCE for the whole experiment by
#' the caller (never reloaded per sample)
#' @param upstream,downstream numeric, passed to \code{windowPerReadLength()}
#' @param weight character, default "score"
#' @return list(hitmap = data.table, frames = data.table, name_short =
#' character) on success. On failure, an object of class
#' \code{c("shift_qc_sample_error", "error", "condition")} with a
#' \code{message} element -- the caller must skip caching for this
#' sample and exclude it from aggregation (see \code{\link{shift_qc_cached}}),
#' never treat a failure as if the sample had zero reads.
#' @noRd
shift_qc_one_sample <- function(df_one_row, cds, mrna, upstream, downstream, weight = "score",
                                plot_cds = cds, plot_mrna = mrna, name_short = NULL,
                                exons = NULL, need_hitmap = TRUE, win = NULL) {
  tryCatch({
    path <- pshifted_filepath(df_one_row)
    if (is.null(name_short)) name_short <- ORFik::bamVarName(df_one_row, skip.experiment = TRUE)
    if (!is.null(exons) && identical(weight, "score")) {
      # single-pass path (R/shift_qc_single_pass.R): ONE plain fst read; frame table and length distribution come from
      # that read; the GRanges (fimport) is only built when the shift-barplot data is needed for this library
      dt <- qc_read_ofst(path)
      frames <- qc_frame_sums(dt, exons)
      lendist <- qc_length_distribution(dt)
      hitmap <- NULL
      if (need_hitmap) {
        hitmap <- if (!is.null(win)) qc_hitmap(dt, win, upstream) else {   # win: TIS-window table, see qc_window_table()
          lib <- ORFik::fimport(path, seqinfo(df_one_row))
          ORFik::windowPerReadLength(plot_cds, plot_mrna, lib, upstream = upstream, downstream = downstream)
        }
        hitmap[, frame := position %% 3]
      }
      if (nrow(frames) > 0) {
        frames[, length := fraction]
        frames[, fraction := rep(sub("^RFP_", "", name_short), nrow(frames))]
      }
      return(list(hitmap = hitmap, frames = frames, lendist = lendist, name_short = name_short))
    }
    style <- seqinfo(df_one_row)
    lib <- ORFik::fimport(path, style)

    hitmap <- ORFik::windowPerReadLength(plot_cds, plot_mrna, lib, upstream = upstream, downstream = downstream)
    hitmap[, frame := position %% 3]

    frames <- ORFik::regionPerReadLength(cds, lib, withFrames = TRUE, scoring = "frameSumPerL",
                                         weight = weight, drop.zero.dt = TRUE,
                                         exclude.zero.cov.grl = length(lib) == 0,
                                         BPPARAM = BiocParallel::SerialParam())
    if (nrow(frames) > 0) {
      frames[, length := fraction]
      frames[, fraction := rep(sub("^RFP_", "", name_short), nrow(frames))]
    }
    list(hitmap = hitmap, frames = frames, name_short = name_short)
  }, error = function(e) {
    structure(list(message = conditionMessage(e)),
             class = c("shift_qc_sample_error", "error", "condition"))
  })
}

#' Write one sample's shift-QC cache
#' @param df_one_row an ORFik experiment subset to exactly one row
#' @param result a successful \code{\link{shift_qc_one_sample}} result
#' @return invisible(NULL)
#' @noRd
write_shift_qc_cache <- function(df_one_row, result) {
  paths <- shift_qc_cache_paths(df_one_row)
  dir.create(dirname(paths$hitmap), showWarnings = FALSE, recursive = TRUE)
  if (!is.null(result$hitmap)) saveRDS(result$hitmap, paths$hitmap) else suppressWarnings(file.remove(paths$hitmap))
  if (!is.null(result$lendist)) data.table::fwrite(result$lendist, paths$lendist)
  data.table::fwrite(result$frames, paths$frames)
  invisible(NULL)
}

#' Read one sample's shift-QC cache back
#' @param df_one_row an ORFik experiment subset to exactly one row
#' @return list(hitmap = data.table, frames = data.table)
#' @noRd
read_shift_qc_cache <- function(df_one_row, what = c("hitmap", "frames")) {
  paths <- shift_qc_cache_paths(df_one_row)
  out <- list()
  if ("hitmap" %in% what) out$hitmap <- readRDS(paths$hitmap)
  if ("frames" %in% what) out$frames <- data.table::fread(paths$frames)
  out
}

#' Cached, per-sample replacement for \code{shift_qc()}
#'
#' Same external contract as \code{shift_qc()} (writes
#' \code{Ribo_frames_all.csv}, \code{Ribo_frames_badzero.csv},
#' \code{pshifts_barplots.png}, the good/warning/no_data verdict flag,
#' and the adapter/barcode QC check) but loads each sample's pshifted
#' library AT MOST once per call, and only for samples whose cache is
#' missing or stale -- see this file's own header.
#' @param df an ORFik experiment
#' @param BPPARAM BiocParallel param, used to parallelize across
#' samples that need (re)computation
#' @param max_no_adapter_removed_pct passed to
#' \code{check_adapter_barcode_quality()}
#' @return invisible(NULL)
#' @noRd
#' Transcript annotation context \code{shift_qc_one_sample()} needs:
#' upstream/downstream window sizes plus cds/mrna regions
#'
#' Factored out of \code{shift_qc_cached()} itself so it's one plain,
#' directly mockable massiveNGSpipe function in tests, the same way
#' \code{shift_qc_one_sample()}/\code{shift_qc_build_combined_plot()}
#' already are -- \code{ORFik::filterTranscripts()}/\code{loadRegion()}
#' need a real transcript annotation to run at all, which a lightweight
#' test fixture (no real genome) can't provide.
#' @param df an ORFik experiment
#' @return list(upstream, downstream, cds, mrna)
#' @noRd
# Resolve labels on the FULL experiment: bamVarName() defaults suppress
# fraction/condition/replicate fields once df is reduced to a single row.
shift_qc_sample_names <- function(df) ORFik::bamVarName(df, skip.experiment = TRUE)

shift_qc_annotation_context <- function(df) {
  has_leaders <- length(filterTranscripts(df, 5, 0, 0, stopOnEmpty = FALSE))
  upstream <- ifelse(has_leaders, 5, 0)
  downstream <- 20
  cds <- loadRegion(df, part = "cds")
  mrna <- loadRegion(df, part = "mrna")
  # Match ORFik::shiftPlots(): clipped TIS windows must never be rescaled
  # to 100 positions and then labelled as nucleotide offsets / reading frames.
  # Keep all CDSs for the independent whole-CDS frame distribution.
  plot_tx <- filterTranscripts(df, upstream, downstream + 1, 0)
  list(upstream = upstream, downstream = downstream, cds = cds, mrna = mrna,
       plot_cds = cds[names(cds) %in% plot_tx],
       plot_mrna = mrna[names(mrna) %in% plot_tx],
       sample_names = shift_qc_sample_names(df))
}

# QCfolder() can be shared between mapper modes for a fixed resultFolder.
# Without a fixed resultFolder, ORFik already separates these directories. Keep public reports
# beside the corresponding library branch while leaving existing cache keys
# unchanged, so interrupted computations remain reusable.
shift_qc_output_dir <- function(df) {
  folder <- QCfolder(df)
  if (uniqueMappers(df) && basename(dirname(folder)) != "unique_mappers")
    folder <- file.path(dirname(folder), "unique_mappers", basename(folder))
  folder
}

shift_qc_cached <- function(df, BPPARAM = bpparam(), max_no_adapter_removed_pct = 80) {
  subset <- if (nrow(df) >= 40) seq(39) else seq(nrow(df))

  # hitMaps (shift-barplot data) are only needed for the plotted subset (first 39 libraries)
  need_hitmap <- seq_len(nrow(df)) %in% subset
  needs_compute <- !vapply(seq_len(nrow(df)), function(i) shift_qc_cache_valid(df[i, ], need_hitmap[i]), logical(1))

  if (any(needs_compute)) {
    # Annotation (transcript filtering, cds/mrna) is only ever needed
    # to compute a sample's QC from scratch -- skip it entirely when
    # every sample's cache is already valid, instead of always paying
    # for a genome/annotation load regardless of whether anything
    # changed.
    ctx <- shift_qc_annotation_context(df)
    upstream <- ctx$upstream; downstream <- ctx$downstream
    cds <- ctx$cds; mrna <- ctx$mrna
    plot_cds <- if (is.null(ctx$plot_cds)) cds else ctx$plot_cds
    plot_mrna <- if (is.null(ctx$plot_mrna)) mrna else ctx$plot_mrna
    sample_names <- ctx$sample_names
    # flat CDS exon table, built ONCE for all libraries (shared by the workers)
    exons <- if (isTRUE(getOption("massiveNGSpipe.shift_qc_single_pass", TRUE)))
      tryCatch(qc_cds_exon_table(cds), error = function(e) NULL) else NULL
    win <- if (!is.null(exons) && any(needs_compute & need_hitmap))
      tryCatch(qc_window_table(plot_cds, plot_mrna, upstream, downstream), error = function(e) NULL) else NULL
    idx <- which(needs_compute)
    results <- BiocParallel::bplapply(idx, function(i, df, cds, mrna, upstream, downstream, plot_cds, plot_mrna, sample_names, exons, need_hitmap, win) {
      res <- shift_qc_one_sample(df[i, ], cds, mrna, upstream, downstream,
                                 plot_cds = plot_cds, plot_mrna = plot_mrna,
                                 name_short = if (is.null(sample_names)) NULL else sample_names[i],
                                 exons = exons, need_hitmap = need_hitmap[i], win = win)
      # Write AS SOON AS this one sample finishes, inside the worker,
      # instead of returning it to the master for a deferred write
      # after the WHOLE batch completes. Each sample's cache files are
      # its own, distinct paths (shift_qc_cache_paths()), so concurrent
      # workers writing their own sample's files is safe. This is what
      # makes an interrupted run actually resumable: a kill/crash
      # partway through the batch now keeps every already-finished
      # sample cached, instead of losing the whole batch's progress
      # because nothing had been persisted yet. Confirmed live,
      # 2026-10-08: the OLD deferred-write design meant a multi-hour
      # PRJNA637713 valid_pshift run, if ever killed, would have lost
      # every sample's work regardless of how many had already
      # finished computing well before the kill.
      if (!inherits(res, "shift_qc_sample_error")) write_shift_qc_cache(df[i, ], res)
      res
    }, df = df, cds = cds, mrna = mrna, upstream = upstream, downstream = downstream,
       plot_cds = plot_cds, plot_mrna = plot_mrna, sample_names = sample_names,
       exons = exons, need_hitmap = need_hitmap, win = win, BPPARAM = BPPARAM)
    for (j in seq_along(idx)) {
      res <- results[[j]]
      if (inherits(res, "shift_qc_sample_error")) {
        warning("shift_qc_cached(): sample ", ORFik::runIDs(df[idx[j], ]),
               " failed, skipping cache for this sample: ", res$message)
      }
    }
  }

  ok <- vapply(seq_len(nrow(df)), function(i) shift_qc_cache_valid(df[i, ], need_hitmap[i]), logical(1))
  QCFolder <- shift_qc_output_dir(df)
  if (!all(ok)) {
    failed <- ORFik::runIDs(df[which(!ok), ])
    stop("Incomplete P-shift QC for ", name(df), ": ", sum(!ok), "/", length(ok),
         " samples lack a valid cache (", paste(failed, collapse = ", "),
         "). Successful sample caches are retained for retry.")
  }
  dir.create(QCFolder, recursive = TRUE, showWarnings = FALSE)
  ok_idx <- which(ok)
  cached <- lapply(ok_idx, function(i) read_shift_qc_cache(df[i, ], what = "frames"))

  # fill = TRUE: a sample whose frames table came back with ZERO rows
  # (e.g. no periodicity-covered regions at all) never goes through
  # shift_qc_one_sample()'s own `if (nrow(frames) > 0)` column-
  # augmentation (length/fraction renaming), so its cached frames.csv
  # keeps a shorter column set (3 columns: fraction/frame/score) than
  # a non-empty sample's (4: +length). rbindlist() errors on that
  # mismatch without fill=TRUE -- safe to add here specifically
  # because a 0-row table contributes zero ROWS to the result
  # regardless of its own column set, so this can never introduce an
  # NA-padded row into frameQC; it only lets a genuinely-empty sample's
  # table merge in as a no-op instead of crashing the whole
  # experiment's aggregation. Confirmed live, 2026-10-08,
  # PRJNA637713-zea_mays/SRR13808095 (21-byte, header-only frames.csv).
  frame_list <- lapply(cached, `[[`, "frames")
  # Label-independent key: Run per library (last column), only when the experiment has run ids
  runs <- run_ids_or_null(df)
  if (!is.null(runs))
    frame_list <- Map(function(x, r) {x[, Run := rep(r, nrow(x))]; x}, frame_list, runs[ok_idx])
  frameQC <- data.table::rbindlist(frame_list, fill = TRUE)
  if (nrow(frameQC) > 0) {
    frameQC[, frame := as.factor(frame)]
    frameQC[, fraction := as.factor(fraction)]
    frameQC[, percent := (score / sum(score)) * 100, by = fraction]
    frameQC[, percent_length := (score / sum(score)) * 100, by = .(fraction, length)]
    frameQC[, best_frame := (percent_length / max(percent_length)) == 1, by = .(fraction, length)]
    frameQC[, fraction := factor(fraction, levels = unique(fraction), ordered = TRUE)]
  } else {
    frameQC <- data.table::data.table(frame = factor(), fraction = factor(), length = numeric(),
                                      score = numeric(), percent = numeric(),
                                      percent_length = numeric(), best_frame = logical())
    if (!is.null(runs)) frameQC[, Run := character()]
  }
  if ("Run" %in% names(frameQC)) data.table::setcolorder(frameQC, c(setdiff(names(frameQC), "Run"), "Run"))
  zero_frame <- frameQC[frame == 0 & best_frame == FALSE, ]

  data.table::fwrite(frameQC, file = file.path(QCFolder, "Ribo_frames_all.csv"))
  data.table::fwrite(zero_frame, file = file.path(QCFolder, "Ribo_frames_badzero.csv"))

  plot_idx <- intersect(ok_idx, subset)
  # options(massiveNGSpipe.shift_qc_plot = FALSE) skips the combined QC picture (~1.5 min per 48-sample study); frame tables
  # and the verdict are still computed. A stale picture is removed so it cannot be mistaken for the current shifts.
  if (length(plot_idx) > 0) {
    png_path <- file.path(shift_qc_output_dir(df), "pshifts_barplots.png")
    hitmaps <- vapply(plot_idx, function(i) shift_qc_cache_paths(df[i, ])$hitmap, "")
    plot_is_current <- !any(needs_compute[plot_idx]) && all(file.exists(c(png_path, paste0(png_path, ".fst"), hitmaps))) &&
      file.info(png_path)$mtime >= max(file.info(hitmaps)$mtime)
    if (isTRUE(getOption("massiveNGSpipe.shift_qc_plot", TRUE)) && plot_is_current) {
      message("P-shift QC plot is current (no plotted library recomputed), not rebuilt: ", png_path)
    } else if (isTRUE(getOption("massiveNGSpipe.shift_qc_plot", TRUE))) {
      shift_qc_plot_guarded(df, plot_idx)
    } else {
      output <- file.path(shift_qc_output_dir(df), "pshifts_barplots.png")
      suppressWarnings(file.remove(c(output, paste0(output, ".fst"))))
      message("Skipped pshift QC plot (option massiveNGSpipe.shift_qc_plot = FALSE)")
    }
  }

  trimmed_dir <- file.path(bam_dir_from_df(df), "trim")
  check_adapter_barcode_quality(bam_dir_from_df(df), trimmed_dir, max_no_adapter_removed_pct)
  periodicity_check_flag(zero_frame, QCFolder, has_cds_data = nrow(frameQC) > 0)
  invisible(NULL)
}

#' Run a massiveNGSpipe function in a child R process with a memory ceiling and a time limit
#'
#' For optional outputs (QC pictures, failure reports) that must never block or kill a pipeline stage. The child loads
#' the same massiveNGSpipe build as this session (staged worker library, \code{load_all()} of the dev checkout, or the
#' installed package) and calls \code{fn_name} from its namespace with \code{args}. The child process tree is stopped
#' when its resident memory exceeds \code{max_gb} or when it runs longer than \code{timeout_min}.
#' 2026-12-01 (Valen batch 4 wave 08): the in-process failed-shift report (QCreport) of a Drosophila study held the
#' P-shift stage worker at 100\% CPU for > 2.5 h with a pdf device open; no later study of the stage was processed.
#' @param fn_name character, name of a function in the massiveNGSpipe namespace (or its imports/base)
#' @param args list, arguments for that function
#' @param max_gb numeric, resident memory limit of the child (GB)
#' @param timeout_min numeric, wall-time limit of the child (minutes), Inf for none
#' @param poll numeric, seconds between checks
#' @return list(ok = logical, why = character (empty when ok), value = the function result when ok)
#' @noRd
guarded_child_call <- function(fn_name, args = list(), max_gb = 16, timeout_min = 30, poll = 2) {
  staged <- staged_worker_lib()
  px <- callr::r_bg(function(fn_name, args, dev, staged) {
    if (!is.null(staged)) { .libPaths(c(staged, .libPaths())); loadNamespace("massiveNGSpipe", lib.loc = staged) }
    else if (is.null(dev)) loadNamespace("massiveNGSpipe")
    else suppressMessages(pkgload::load_all(dev, quiet = TRUE, helpers = FALSE, attach_testthat = FALSE))
    do.call(get(fn_name, envir = asNamespace("massiveNGSpipe")), args)
  }, args = list(fn_name = fn_name, args = args, dev = if (is.null(staged)) dev_package_path() else NULL,
                 staged = staged),
  package = FALSE)
  on.exit(if (px$is_alive()) px$kill_tree(), add = TRUE)
  started <- Sys.time()
  while (px$is_alive()) {
    Sys.sleep(min(poll, max(0.1, timeout_min * 60 - as.numeric(difftime(Sys.time(), started, units = "secs")))))
    if (!px$is_alive()) break
    rss <- tryCatch(px$get_memory_info()[["rss"]], error = function(e) 0)
    if (rss > max_gb * 1024^3) {
      px$kill_tree(); reap_zombie_children()
      return(list(ok = FALSE, why = paste0("child process exceeded ", max_gb, " GB"), value = NULL))
    }
    if (as.numeric(difftime(Sys.time(), started, units = "mins")) > timeout_min) {
      px$kill_tree(); reap_zombie_children()
      return(list(ok = FALSE, why = paste0("child process exceeded the time limit of ", timeout_min, " min"),
                  value = NULL))
    }
    reap_zombie_children(keep = px$get_pid())
  }
  res <- tryCatch(px$get_result(), error = function(e) e)
  reap_zombie_children()
  if (inherits(res, "error")) return(list(ok = FALSE, why = conditionMessage(res), value = NULL))
  list(ok = TRUE, why = "", value = res)
}

#' Build the combined shift-barplot in a child process with a memory ceiling and a time limit
#'
#' 2026-11-05 (iwasaki_1k_yeast, 1152 libraries): building this 39-sample plot inside the pipeline session repeatedly
#' grew the R process past 58 GB (allocation in ggplotGrob via ORFik::pSitePlot); the host then terminated the session
#' with SIGTERM. The same plot built standalone from the same cached hitMaps takes 1.6 GB, and the trigger was not
#' found. The plot is a QC picture only (frame tables and the verdict flag do not depend on it), so it is built in a
#' child process (\code{guarded_child_call()}) that is stopped when it exceeds \code{max_gb} or \code{timeout_min};
#' the plot is then skipped with a warning and a stale plot from an earlier run is removed so it cannot be mistaken
#' for the current shifts.
#' @param df an ORFik experiment
#' @param plot_idx integer, row indices passed to \code{shift_qc_build_combined_plot()}
#' @param max_gb numeric, resident memory limit of the plotting process
#' @param timeout_min numeric, wall-time limit of the plotting process in minutes (a normal 39-sample plot takes
#'  ~1.5 min), option \code{mngsp.shift_plot_timeout_min}
#' @param poll numeric, seconds between memory checks
#' @return invisible(TRUE) when the plot was written, else invisible(FALSE)
#' @noRd
shift_qc_plot_guarded <- function(df, plot_idx, max_gb = getOption("mngsp.shift_plot_max_gb", 16),
                                  timeout_min = getOption("mngsp.shift_plot_timeout_min", 30), poll = 2) {
  output <- file.path(shift_qc_output_dir(df), "pshifts_barplots.png")
  res <- guarded_child_call("shift_qc_build_combined_plot", list(df = df, plot_idx = plot_idx),
                            max_gb = max_gb, timeout_min = timeout_min, poll = poll)
  if (!res$ok) {
    suppressWarnings(file.remove(c(output, paste0(output, ".fst"))))
    warning("Combined P-shift plot for ", name(df), " skipped: ", res$why, call. = FALSE)
    return(invisible(FALSE))
  }
  message("Saved pshift plots to location: ", output)
  invisible(TRUE)
}

#' Reassemble the combined shift-barplot from cached per-sample hitMaps
#'
#' Mirrors \code{ORFik::shiftPlots()}'s own plot-assembly tail exactly
#' (same \code{pSitePlot()} call, same \code{arrangeGrob()}/
#' \code{ggsave()} sizing formulas, same output paths/filenames), but
#' reads each sample's \code{hitMap} from its cache file instead of
#' calling \code{fimport()} -- no library reload needed for this part
#' at all.
#' @param df an ORFik experiment
#' @param plot_idx integer, row indices (into \code{df}) to include,
#' already capped to \code{shift_qc_cached()}'s own max-39 subset
#' @return invisible(NULL)
#' @noRd
shift_qc_build_combined_plot <- function(df, plot_idx) {
  lib_names <- ORFik::bamVarName(df[plot_idx, ], skip.experiment = TRUE)
  plots <- lapply(seq_along(plot_idx), function(x) {
    hitmap <- read_shift_qc_cache(df[plot_idx[x], ], what = "hitmap")$hitmap
    miniTitle <- gsub("_", " ", lib_names[x])
    p <- ORFik::pSitePlot(hitmap, scoring = "transcriptNormalized",
                          facet = TRUE, frameSum = TRUE, title = miniTitle)
    attr(p, "data") <- hitmap
    p
  })
  data <- data.table::rbindlist(lapply(plots, function(p) attr(p, "data")), idcol = TRUE)
  res <- do.call(gridExtra::arrangeGrob, c(plots, ncol = 1, top = "Ribo-seq"))

  output <- file.path(shift_qc_output_dir(df), "pshifts_barplots.png")
  dir.create(dirname(output), showWarnings = FALSE, recursive = TRUE)
  dpi <- ifelse(length(plot_idx) < 22, 300, 200)
  height_scaler <- 95
  ggplot2::ggsave(output, res, width = 225, height = (length(res) - 1) * height_scaler,
                  units = "mm", dpi = dpi, limitsize = FALSE)
  fst::write_fst(data, paste0(output, ".fst"))
  message("Saved pshift plots to location: ", output)
  invisible(NULL)
}

#' Run ids of an experiment for output tables
#'
#' Same rule as ORFik's internal runIDsForOutput(): NULL when the experiment has no (non-empty) Run column,
#' else one id per row (NA where empty). Per-library tables then get a Run column next to the label key.
#' @param df an ORFik experiment
#' @return NULL or character
#' @noRd
run_ids_or_null <- function(df) {
  runs <- tryCatch(as.character(ORFik::runIDs(df)), error = function(e) NULL)
  if (!length(runs)) return(NULL)
  runs[is.na(runs) | !nzchar(runs)] <- NA_character_
  if (all(is.na(runs))) return(NULL)
  runs
}
