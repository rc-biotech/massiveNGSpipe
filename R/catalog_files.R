#' Metadata tables of a data freeze
#'
#' A freeze can have its own copy of the shared metadata tables, so the live tables stay unchanged until the freeze is published.
#' When \code{options(massiveNGSpipe.catalog_dir = <folder>)} or the environment variable \code{MNGSP_CATALOG_DIR} names that
#' folder, \code{pipeline_config()} (\code{complete_metadata}), \code{collection_precheck()}, the collection QC flags and all
#' functions that use the done-sample tables take \code{FINAL_LIST.csv}, \code{metadata_done_samples.csv},
#' \code{metadata_done_samples_extended.csv}, \code{metadata_done_samples_extended_qc.csv} and \code{shifts_per_sample.csv} from it.
#' A table that is missing there is an error, never replaced by the live one. Off by default, and only for the online Ribo-seq
#' project (\code{NGS_pipeline}).
#' @param name character, file name of the table
#' @param project character, project folder
#' @param live character, path of the live table
#' @return character path
#' @noRd
catalog_file <- function(name, project, live = file.path(project, name)) {
  dir <- getOption("massiveNGSpipe.catalog_dir", Sys.getenv("MNGSP_CATALOG_DIR"))
  if (is.null(dir) || !nzchar(dir) || basename(project) != "NGS_pipeline") return(live)
  path <- file.path(path.expand(dir), name)
  if (!file.exists(path)) stop("MNGSP_CATALOG_DIR has no ", name, ": ", path)
  path
}
