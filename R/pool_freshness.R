#' Do the study pools hold exactly the current libraries?
#'
#' An organism master is the sum of the study pools (\code{pshifted_merged/<libtype>.ofst}), and its validation compares the
#' master with the pools. A pool that was not rebuilt after a P-shift correction, or after a Run was removed from the study
#' experiment, therefore passes that validation and brings the old reads into the master. This compares the pools with the
#' library files of the experiment, the same files \code{pipe_merge_study()} merges:
#' \itemize{
#'   \item a library file newer than the pool: the pool is stale
#'   \item an experiment CSV newer than the pool (Runs may have been removed or added): the summed score of the pool must
#'     equal the sum over the libraries. \code{sums = "always"} compares the sums of every study, \code{"never"} of none
#' }
#' Read-only.
#' @param experiments character, study experiment names
#' @param config pipeline config
#' @param sums character, when to compare summed scores: "csv_newer" (default), "always" or "never"
#' @param BPPARAM BiocParallel backend, one task per study
#' @return data.table(experiment, mapper, status, reason, pool, n_libraries, pool_sum, library_sum), one row per study and mapper
#'   branch; status is "fresh", "stale" or "error"
#' @export
study_pool_freshness <- function(experiments, config, sums = c("csv_newer", "always", "never"),
                                 BPPARAM = BiocParallel::SerialParam()) {
  sums <- match.arg(sums)
  mappers <- c("all", "unique")[c(isTRUE(config$all_mappers), isTRUE(config$split_unique_mappers))]
  one <- function(e) {
    csv <- overlay_csv(e, file.path(path.expand(config$config[["exp"]]), paste0(e, ".csv")))
    df <- tryCatch(ORFik::read.experiment(csv, in.dir = dirname(csv), validate = FALSE, output.env = new.env()), error = identity)
    if (inherits(df, "error"))
      return(data.table(experiment = e, mapper = mappers, status = "error", reason = conditionMessage(df), pool = NA_character_,
                        n_libraries = NA_integer_, pool_sum = NA_real_, library_sum = NA_real_))
    rbindlist(lapply(mappers, function(m) {
      d <- df
      ORFik::uniqueMappers(d) <- m == "unique"
      folder <- ORFik::libFolder(d, mode = "all")
      pool <- overlay_pools(unique(file.path(folder, "pshifted_merged", paste0(ORFik::libraryTypes(d), ".ofst"))), e, m)
      res <- tryCatch(study_pool_check(pool, ORFik::filepath(d, "pshifted", base_folders = folder), csv, sums),
                      error = function(err) list(status = "error", reason = conditionMessage(err)))
      data.table(experiment = e, mapper = m, status = res$status, reason = res$reason, pool = paste(pool, collapse = ";"),
                 n_libraries = nrow(d), pool_sum = if (is.null(res$pool_sum)) NA_real_ else res$pool_sum,
                 library_sum = if (is.null(res$library_sum)) NA_real_ else res$library_sum)
    }))
  }
  rbindlist(BiocParallel::bplapply(overlay_keep_studies(as.character(experiments)), one, BPPARAM = BPPARAM))
}

#' One pool against its library files
#' @return list(status, reason, pool_sum, library_sum)
#' @noRd
study_pool_check <- function(pool, libraries, csv = NULL, sums = "csv_newer") {
  libraries <- unlist(libraries, use.names = FALSE)
  if (length(pool) != 1L) return(list(status = "error", reason = "one library type per study expected"))
  if (!file.exists(pool)) return(list(status = "stale", reason = "pool missing"))
  gone <- !file.exists(libraries)
  if (any(gone)) return(list(status = "error", reason = paste0(sum(gone), " library file(s) missing, e.g. ", basename(libraries[gone][1L]))))
  built <- file.mtime(pool)
  newer <- file.mtime(libraries) > built
  if (any(newer)) return(list(status = "stale", reason = paste0(sum(newer), " library file(s) newer than the pool, e.g. ",
                                                               basename(libraries[newer][1L]))))
  if (sums == "never" || (sums == "csv_newer" && !(length(csv) && isTRUE(file.mtime(csv) > built))))
    return(list(status = "fresh", reason = ""))
  total <- function(f) sum(as.numeric(fst::read_fst(f, columns = "score")$score))
  a <- total(pool); b <- sum(vapply(libraries, total, 0))
  if (isTRUE(all.equal(a, b, tolerance = 1e-12))) return(list(status = "fresh", reason = "", pool_sum = a, library_sum = b))
  list(status = "stale", pool_sum = a, library_sum = b,
       reason = sprintf("the pool has %.0f reads, the %d current libraries have %.0f", a, length(libraries), b))
}
