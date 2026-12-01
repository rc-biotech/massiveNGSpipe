#' If pshifting fails, Check qc and shift plots
#'
#' Also classifies the likely failure cause (see
#' \code{\link{classify_bad_shift_cause}}) into \code{qc_diagnostics.rds}
#' every call, independent of the \code{bad_shift_report_done.rds} guard
#' below -- that guard exists only to skip the expensive
#' \code{QCreport()}/\code{shiftPlots()} calls on repeat runs, so
#' classification (cheap: just reads already-written files) stays current
#' as upstream trim/align diagnostics evolve even for a study stuck here
#' across many pipeline runs.
#' @param df an ORFik experiment object
#' @param max_no_adapter_removed_pct numeric, percent, see
#' \code{\link{check_adapter_barcode_quality}} (default 80, matching
#' \code{pipeline_config()}'s own default)
#' @return invisible(NULL)
bad_pshifting_report <- function(df, max_no_adapter_removed_pct = 80) {
  message("Running failed pshift report")

  bam_dir <- bam_dir_from_df(df)
  trimmed_dir <- file.path(bam_dir, "trim")
  check_adapter_barcode_quality(bam_dir, trimmed_dir, max_no_adapter_removed_pct)
  cause <- classify_bad_shift_cause(bam_dir)
  message("- Likely cause: ", cause)

  report_flag_path <- file.path(QCfolder(df), "bad_shift_report_done.rds")
  report_exists <- file.exists(report_flag_path)
  if (report_exists) return(invisible(NULL))

  envExp(df) <- new.env()
  out_dir <- file.path(QCfolder(df), "before_pshifting")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  # QCreport() and shiftPlots() run in a child process with a memory ceiling and a time limit: in the stage session
  # the full QCreport ran one process to 42 GB (PRJNA783479, 157 libraries, 2026-10-29), and on Valen (2026-12-01,
  # batch 4 wave 08, a Drosophila study) it held the P-shift stage worker at 100% CPU for > 2.5 h with a pdf device
  # open, so no later study of the stage was processed. The report is diagnostics only: when the child is stopped the
  # report is skipped with a warning and marked done (value "skipped: <reason>"), so a rerun does not wait again.
  res <- guarded_child_call("bad_pshifting_report_plots", list(df = df, out_dir = out_dir),
                            max_gb = getOption("mngsp.bad_shift_report_max_gb", 32),
                            timeout_min = getOption("mngsp.bad_shift_report_timeout_min", 60))
  if (!res$ok) {
    warning("Failed pshift report (QCreport/shiftPlots) for ", name(df), " skipped: ", res$why, call. = FALSE)
    saveRDS(paste0("skipped: ", res$why), report_flag_path)
    return(invisible(NULL))
  }
  saveRDS(TRUE, report_flag_path)
  return(invisible(NULL))
}

#' QC report and shift plots of a study whose P-shifting failed (run in a child by \code{bad_pshifting_report()})
#' @param df an ORFik experiment object
#' @param out_dir directory of the report (\code{<QCfolder>/before_pshifting})
#' @return invisible(TRUE)
#' @noRd
bad_pshifting_report_plots <- function(df, out_dir) {
  barplot_path <- file.path(out_dir, "before_pshift_barplot")
  # Bounded to 39 libraries like shiftPlots below (PRJNA783479, 157 libraries, 42 GB).
  try(QCreport(df[seq(min(nrow(df), 39)), ], out_dir, complex.correlation.plots = FALSE, create.ofst = FALSE))
  try(invisible(shiftPlots(df[seq(min(nrow(df), 39)),], output = barplot_path,
                       plot.ext = ".png")))
  invisible(TRUE)
}
