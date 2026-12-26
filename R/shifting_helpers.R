#' Try to shift 3 times, 1 strict shifting (full FFT), 2. less strict (wavelet),
#' 3. Hard 12 for allowed species
#' @noRd
shiftFootprintsByExperimentSafe <- function(df, shifting_table, accepted_lengths,
                                            allowed_hard12_species, BPPARAM,
                                            max_no_adapter_removed_pct = 80) {
  fft_files <- fft_strength_files(df)
  fft_strengths <- names(fft_files)

  fft_strength <- fft_strengths[1]
  res <- tryCatch(shiftFootprintsByExperiment(df, output_format = "ofst",
                                              accepted.lengths = accepted_lengths,
                                              shift.list = shifting_table,
                                              BPPARAM = BPPARAM),
                  error = function(e) {
                    message(conditionMessage(e))
                    message(name(df))
                    message("P-shifting failed with strict FFT, trying weak!")
                    return(e)
                  })

  if (inherits(res, "error") && isTRUE(getOption("massiveNGSpipe.pshift_per_library", FALSE))) {
    # opt-in (pipeline_config(pshift_per_library = TRUE)): strict, then weak, per library instead of a study-wide weak pass
    fft_strength <- fft_strengths[4]
    res <- pshift_per_library(df, shifting_table, accepted_lengths, BPPARAM)
    if (inherits(res, "error") && !(organism(df) %in% allowed_hard12_species)) return(res)  # failing runs listed; no study-wide report
  }
  if(inherits(res, "error")) {
    fft_strength <- fft_strengths[2]
    res <- tryCatch(shiftFootprintsByExperiment(df, output_format = "ofst",
                                                accepted.lengths = accepted_lengths,
                                                shift.list = shifting_table,
                                                strict.fft = FALSE,
                                                BPPARAM = BPPARAM),
                    error = function(e) {
                      message(conditionMessage(e))
                      message(name(df))
                      message("P-shifting failed also failed with weak FFT")
                      return(e)
                    })
    if(inherits(res, "error")) {

      if (organism(df) %in% allowed_hard12_species) {
        fft_strength <- fft_strengths[3]
        shifting_table <- template_shift_table(df, accepted_lengths)
        res <- tryCatch(shiftFootprintsByExperiment(df, output_format = "ofst",
                                                    accepted.lengths = accepted_lengths,
                                                    shift.list = shifting_table,
                                                    strict.fft = FALSE,
                                                    BPPARAM = BPPARAM),
                        error = function(e) {
                          message(conditionMessage(e))
                          message(name(df))
                          message("P-shifting failed also failed for hard 12nt,
                                    Fix manually (skipping to next project!)")
                          return(e)
                        })
      } else {
        message("Fix manually (skipping to next project!)")
        bad_pshifting_report(df, max_no_adapter_removed_pct)
      }
    }
  }
  if(!inherits(res, "error")) {
    suppressWarnings(file.remove(fft_files[!(names(fft_files) %in% fft_strength)]))
    dir.create(QCfolder(df), showWarnings = FALSE)
    suppressWarnings(saveRDS(fft_strength, fft_files[fft_strength]))
  }

  return(res)
}

shifts_load_safe <- function(df, reuse_shifts_if_existing) {
  shifting_table <- NULL
  if (reuse_shifts_if_existing) {
    shifts <- suppressWarnings(try(shifts_load(df), silent = TRUE))
    if (!is(shifts, "try-error")) {
      if (length(shifts) > 0) {
        shifting_table <- shifts
        length_original <- length(shifts)
        rfp_files <- filepath(df, "ofst")
        if (!all(names(shifting_table) %in% rfp_files)) {
          names(shifting_table) <- shift_table_names_to_files(names(shifting_table), rfp_files, runIDs(df))
        }
        stopifnot(length(shifting_table) == length_original)
        if (length(shifting_table) != nrow(df)) {
          shifting_table <- shifting_table[rfp_files]
          names(shifting_table) <- rfp_files
        }
        stopifnot(length(shifting_table) == nrow(df))
      }
    }
  }
  return(shifting_table)
}

#' Rename shift-table entries (keyed by old ofst paths) to the experiment's current ofst paths
#'
#' Each Run is matched to the table entry whose file stem is that Run (pipeline prefixes and mate suffixes allowed,
#' \code{output_run_id()}), else to the single entry whose name contains the Run id. The entry matched for Run k gets
#' \code{files[k]}; unmatched entries keep their old name. The table order is free: tables merged from subset passes
#' (\code{pshift_needed_subset()}) are not in experiment order. Before 2026-12-26 the names were assigned as
#' \code{files[hits]}, i.e. table position i got the file of Run \code{hits[i]}, which gave every library the
#' offsets of another library whenever the table order was not an involution of the experiment order, and grep()
#' matched Run ids inside longer Run ids.
#' @param table_names character, names of the saved shift table
#' @param files character, current ofst paths of the experiment (one per Run)
#' @param runs character, Run ids of the experiment (same order as files)
#' @return character, new names (same length as table_names)
#' @noRd
shift_table_names_to_files <- function(table_names, files, runs) {
  stopifnot(length(files) == length(runs))
  runs <- as.character(runs)
  hits <- shift_table_run_hits(table_names, runs)
  if (anyNA(hits)) warning("Shift table: no unique entry for Run(s) ", paste(runs[is.na(hits)], collapse = ", "),
                           "; their entries keep the old names", call. = FALSE)
  if (anyDuplicated(hits[!is.na(hits)])) stop("Shift table entries match several Runs: ",
                                              paste(runs[duplicated(hits) & !is.na(hits)], collapse = ", "))
  out <- table_names
  out[hits[!is.na(hits)]] <- files[!is.na(hits)]
  out
}

#' Which shift-table entry belongs to each Run
#'
#' Shared by \code{shift_table_names_to_files()} and \code{drop_run_shift_offsets()}. Entry names are ofst paths whose
#' file stem is \code{<Run>} (online studies), or carries pipeline prefixes / STAR suffixes, e.g. local studies:
#' \code{collapsed_0min_1_Aligned.sortedByCoord.out.ofst} for Run \code{0min_1}. Per Run: (1) the entry whose stem,
#' without the \code{_Aligned.sortedByCoord.out} suffix and the pipeline prefixes / mate suffixes of
#' \code{output_run_id()}, is the Run id; else (2) the single entry whose file name contains the Run id as a whole token
#' (start/end of the name or one of \code{_ . - /} on both sides). So SRR999999 never matches SRR9999990, 0min_1 never
#' matches 30min_1, and 2hr_1 resolves to collapsed_2hr_1 (step 1) although collapsed_R_2hr_1 contains it as a token.
#' @param table_names character, names of a shift table (ofst paths)
#' @param runs character, Run ids
#' @return integer, one table index per Run (named by Run), NA when no entry or several entries match
#' @noRd
shift_table_run_hits <- function(table_names, runs) {
  vapply(shift_table_run_entries(table_names, runs), function(h) if (length(h) == 1L) h else NA_integer_,
         integer(1))
}

#' All shift-table entries of each Run (same matching rules as \code{shift_table_run_hits()})
#'
#' Exact stem matches are all returned (a table can hold several keys of one Run, e.g. its .ofst and .bam paths);
#' a token match is returned only when it is the single one.
#' @inheritParams shift_table_run_hits
#' @return list of integer vectors (named by Run), integer(0) when no entry matches
#' @noRd
shift_table_run_entries <- function(table_names, runs) {
  runs <- as.character(runs)
  base <- basename(as.character(table_names))
  stems <- sub("_Aligned\\.sortedByCoord\\.out$", "", tools::file_path_sans_ext(base))
  stems <- output_run_id(stems, runs)
  esc <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
  out <- lapply(runs, function(x) {
    h <- which(stems == x)
    if (!length(h)) {
      h <- grep(paste0("(^|[-_./])", esc(x), "([-_./]|$)"), base)
      if (length(h) != 1L) h <- integer(0)
    }
    h
  })
  names(out) <- runs
  out
}

fft_strength_files <- function(df) {
  fft_strengths <- c("strong", "weak", "manual_12", "per_library")
  fft_files <- file.path(QCfolder(df), paste0(fft_strengths, "_periodicity.rds"))
  names(fft_files) <- fft_strengths
  return(fft_files)
}

shift_qc <- function(df, BPPARAM = bpparam(), max_no_adapter_removed_pct = 80) {
  # Default: the per-sample single-read implementation (R/shift_qc_cache.R + shift_qc_single_pass.R: each library read
  # once, frame/length tables from that read, hitMaps only for the plotted 39, per-sample cache, parallel over libraries).
  # Same output files and numbers as the code below; options(massiveNGSpipe.shift_qc_legacy = TRUE) runs the old code.
  if (!isTRUE(getOption("massiveNGSpipe.shift_qc_legacy", FALSE)))
    return(shift_qc_cached(df, BPPARAM = BPPARAM, max_no_adapter_removed_pct = max_no_adapter_removed_pct))
  # Plot max 39 libraries!
  subset <- if (nrow(df) >= 40) {seq(39)} else {seq(nrow(df))}
  has_leaders <- length(filterTranscripts(df, 5, 0, 0, stopOnEmpty = FALSE))
  upstream <- ifelse(has_leaders, 5, 0)
  message("- Shift barplots")
  invisible(shiftPlots(df[subset,], output = "auto", plot.ext = ".png",
                       upstream = upstream, BPPARAM = BPPARAM))
  # Check frame usage
  message("- Frame distributions")
  frameQC <- orfFrameDistributions(df, BPPARAM = BPPARAM)
  remove.experiments(df)
  zero_frame <- frameQC[frame == 0 & best_frame == FALSE,]

  QCFolder <- QCfolder(df)
  data.table::fwrite(frameQC, file = file.path(QCFolder, "Ribo_frames_all.csv"))
  data.table::fwrite(zero_frame, file = file.path(QCFolder, "Ribo_frames_badzero.csv"))

  # Adapter/barcode-quality diagnostic signal (see R/pshift_diagnostics.R):
  # recorded here, alongside the periodicity verdict, since this is the
  # first point after trim where a P-shift-failure classification is
  # actually attempted.
  trimmed_dir <- file.path(bam_dir_from_df(df), "trim")
  check_adapter_barcode_quality(bam_dir_from_df(df), trimmed_dir,
                                max_no_adapter_removed_pct)

  # Store a flag that says good / bad / no-data shifting.
  # nrow(frameQC) == 0 (zero CDS frame data at all, e.g. because almost
  # nothing aligned to real ORFs) is a different situation from
  # nrow(zero_frame) == 0 (perfect periodicity for every read length) --
  # the corrected has_cds_data tells these two apart.
  periodicity_check_flag(zero_frame, QCFolder, has_cds_data = nrow(frameQC) > 0)
}

orfFrameDistributions <- function(df, type = "pshifted", weight = "score",
                                  orfs = loadRegion(df, part = "cds"),
                                  libraries = outputLibs(df, type = type, output.mode = "envirlist", BPPARAM = BPPARAM),
                                  BPPARAM = BiocParallel::bpparam()) {
  frame_sum_per <- regionPerReadLengthPerLib(orfs, libraries, scoring = "frameSumPerL",
                                             weight, BPPARAM)
  if (nrow(frame_sum_per) == 0) frame_sum_per <- data.table(frame = numeric(),
                                                            fraction = numeric(),
                                                            length = numeric(),
                                                            score = numeric())
  frame_sum_per[, frame := as.factor(frame)]
  frame_sum_per[, fraction := as.factor(fraction)]
  frame_sum_per[, percent := (score / sum(score))*100, by = fraction]
  frame_sum_per[, percent_length := (score / sum(score))*100, by = .(fraction, length)]
  frame_sum_per[, best_frame := (percent_length / max(percent_length)) == 1, by = .(fraction, length)]
  frame_sum_per[, fraction := factor(fraction, levels = names(libraries),
                                     labels = gsub("^RFP_", "", names(libraries)), ordered = TRUE)]

  frame_sum_per[, fraction := factor(fraction, levels = unique(fraction), ordered = TRUE)]
  frame_sum_per[]
  return(frame_sum_per)
}

regionPerReadLengthPerLib <- function(grl, libraries, scoring = "frameSumPerL",
                         weight = "score", BPPARAM = BiocParallel::bpparam()) {
  stopifnot(is(libraries, "list"))
  # Frame distribution over all
  frame_sum_per1 <- bplapply(libraries, FUN = function(lib, grl, weight) {
    name <- attr(lib, "name_short")
    message("- ", name)
    total <- regionPerReadLength(grl, lib,
                                 withFrames = TRUE, scoring = "frameSumPerL",
                                 weight = weight, drop.zero.dt = TRUE,
                                 exclude.zero.cov.grl = length(lib) == 0)
    if (nrow(total) > 0) {
      total[, length := fraction]
      total[, fraction := rep(name, nrow(total))]
    }
    return(total)
  }, grl = grl, weight = weight, BPPARAM = BPPARAM)
  # fill = TRUE: same reasoning as shift_qc_cache.R's own aggregation
  # step (R/shift_qc_cache.R, fixed 2026-10-08) -- a library with ZERO
  # rows never goes through the `if (nrow(total) > 0)` column-
  # augmentation above, so its own table keeps a shorter column set
  # (3: fraction/frame/score) than a non-empty library's (4: +length).
  # rbindlist() errors on that mismatch without fill=TRUE; safe to add
  # here for the identical reason -- a 0-row table contributes zero
  # ROWS to the result regardless of its own column set, so this can
  # never introduce an NA-padded row, it only lets a genuinely-empty
  # library merge in as a no-op instead of crashing every other
  # library's aggregation too. Same root cause as the shift_qc_cache.R
  # incident, not yet observed triggering here specifically, found by
  # auditing for the same pattern elsewhere in the codebase.
  return(rbindlist(frame_sum_per1, fill = TRUE))
}

template_shift_table_exps <- function(exps, accepted.lengths = c(20, 21, 25:33)) {
  lapply(exps, function(exp) {
    message(exp)
    df <- read.experiment(exp)
    l <- template_shift_table(df, accepted.lengths = accepted.lengths)
    shifts_save(l, file.path(libFolder(df), "pshifted"))
  })
  return(invisible(TRUE))
}

#' Classify a P-shifted experiment's periodicity as good/warning/no_data
#'
#' \code{nrow(zero_frame) == 0} on its own is ambiguous: it's true both
#' when periodicity is perfect for every read length (no bad rows to
#' report) AND when there is zero CDS frame data at all (e.g. almost
#' nothing aligned to real ORFs, so there was never anything to compute
#' frame usage from in the first place) -- two very different situations.
#' \code{has_cds_data} disambiguates them into a third \code{"no_data"}
#' status, distinct from a genuine \code{"good"} verdict.
#' @param zero_frame data.table, the frame==0 & !best_frame rows from
#' \code{orfFrameDistributions()}'s output (see \code{shift_qc()})
#' @param QCFolder character, directory the status flag files are
#' written to (see \code{QCfolder()})
#' @param has_cds_data logical, default \code{nrow(zero_frame) > 0} --
#' this default deliberately reproduces the historical (buggy) boolean
#' for any caller other than \code{shift_qc()}, which passes the
#' corrected \code{nrow(frameQC) > 0} instead.
#' @return character, one of \code{"good"}, \code{"warning"}, \code{"no_data"}
#' @noRd
periodicity_check_flag <- function(zero_frame, QCFolder,
                                   has_cds_data = nrow(zero_frame) > 0) {
  status_flag_files <- file.path(QCFolder, paste0(c("warning", "good", "no_data"), ".rds"))
  names(status_flag_files) <- c("warning", "good", "no_data")
  if (!has_cds_data) {
    warning("No CDS frame data at all -- nothing aligned to real ORFs?")
    status <- "no_data"
  } else if (any(zero_frame$percent_length < 25)) {
    warning("Some libraries contain shift that is < 25% of CDS coverage")
    status <- "warning"
  } else {
    status <- "good"
  }
  saveRDS(TRUE, status_flag_files[status])
  suppressWarnings(file.remove(status_flag_files[names(status_flag_files) != status]))
  update_qc_diagnostics(file.path(QCFolder, "qc_diagnostics.rds"), periodicity_status = status)
  return(status)
}

#' Per-library strict-then-weak P-site offset detection (opt-in fallback after a failed study-wide strict pass)
#'
#' Each library not already in \code{shifting_table} is detected alone with strict FFT and, only if that fails, weak
#' FFT, so one weak library no longer moves every library of the study to the weak pass. The per-library status is
#' written to \code{<QC>/pshift_per_library.csv}. When every library has offsets they are applied in one native
#' pass; otherwise the study stops with the failing runs listed (exclude them with \code{experiment_remove_runs()}
#' or stage offsets with \code{pshift_stage_offsets()}): libraries are never dropped silently.
#' @return the result of the native shifting call, or an error condition
#' @noRd
pshift_per_library <- function(df, shifting_table, accepted_lengths, BPPARAM = BiocParallel::SerialParam()) {
  message("P-shifting per library (strict, then weak per library): ", name(df))
  files <- filepath(df, "ofst")
  todo <- which(!(files %in% names(shifting_table)))
  txdb <- loadTxdb(df); tx <- loadRegion(txdb, "mrna"); txNames <- filterTranscripts(txdb, 30L, 150L, NULL)
  if (isTRUE(getOption("massiveNGSpipe.pshift_new", FALSE)) && length(todo)) {
    # one shared index cache for all workers (built once here, read by every worker)
    options(ORFik.pshift.cache = file.path(QCfolder(df), "pshift_index_cache"))
    ORFik::detectRibosomeShifts_index(txdb, txNames = txNames)
  }
  pshift_cache <- getOption("ORFik.pshift.cache")
  org <- organism(df)
  det <- BiocParallel::bplapply(files[todo], function(file) {
    # opt-in: options(massiveNGSpipe.pshift_new = TRUE) uses ORFik::detectRibosomeShifts_new() (C++ counting pass on the ofst
    # path, identical offsets, no import); it falls back to detectRibosomeShifts() for unsupported arguments
    use_new <- isTRUE(getOption("massiveNGSpipe.pshift_new", FALSE))
    if (use_new && !is.null(pshift_cache)) options(ORFik.pshift.cache = pshift_cache)   # workers of a SnowParam do not inherit options
    rfp <- if (use_new) file else fimport(file)
    detect <- if (use_new) ORFik::detectRibosomeShifts_new else detectRibosomeShifts
    # ORFik >= 1.29.23 check: organism plausible range, frame-only corrections for prokaryotes (same defaults as
    # shiftFootprintsByExperiment); the C++ fast path (_new) has no check arguments
    check_args <- if (use_new) list() else list(plausible.offsets = ORFik::shift_plausible_offsets(org),
                                                 frame.only = ORFik::shift_is_prokaryote(org))
    for (strict in c(TRUE, FALSE)) {
      s <- tryCatch(do.call(detect, c(list(rfp, txdb, txNames = txNames, tx = tx, accepted.lengths = accepted_lengths,
                                           strict.fft = strict), check_args)), error = function(e) NULL)
      if (!is.null(s) && nrow(s) > 0) return(list(status = if (strict) "strict" else "weak", shifts = s))
    }
    list(status = "failed", shifts = NULL)
  }, BPPARAM = BPPARAM)
  status <- vapply(det, function(x) x$status, character(1))
  report <- data.table(Run = runIDs(df)[todo], file = files[todo], status = status)
  dir.create(QCfolder(df), showWarnings = FALSE, recursive = TRUE)
  report_file <- file.path(QCfolder(df), "pshift_per_library.csv")
  fwrite(report, report_file)
  message("- per library: ", paste(names(table(status)), table(status), collapse = ", "))
  if (any(status == "failed"))
    return(simpleError(paste0("P-shifting per library: no periodic read lengths for ", sum(status == "failed"),
                              " libraries (", paste(report[status == "failed"]$Run, collapse = ", "),
                              "); exclude them with experiment_remove_runs() or stage offsets with ",
                              "pshift_stage_offsets(); per-library table: ", report_file)))
  table_all <- if (is.null(shifting_table)) list() else as.list(shifting_table)
  table_all[files[todo]] <- lapply(det, function(x) x$shifts)
  tryCatch(shiftFootprintsByExperiment(df, output_format = "ofst", accepted.lengths = accepted_lengths,
                                       shift.list = table_all[files], BPPARAM = BPPARAM),
           error = function(e) { message(conditionMessage(e)); e })
}
