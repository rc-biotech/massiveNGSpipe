# Study store: one folder per study accession, shared by the projects of all modalities (Ribo-seq, RNA-seq, disome,
# SSU). Holds the SRA run table and the agent study cache. Opt-in through config$study_store.
#
# <store>/<ACCESSION>/manifest.json            records (kind, id, file, fetched, bytes, md5, origin), digest version
#                     sra/SraRunInfo_<ACC>.csv  run table as ORFik::download.SRA.metadata() writes it
#                     sra/history/              earlier versions (kept when a refresh changed the run set)
#                     raw/<kind>/<id>.<ext>     source records (GEO series, BioSample, paper abstract ...)
#                     digest/study.md, digest/samples.tsv   compact text the agent reads
#                     decisions.md              earlier curation decisions (dated sections, append only)
# <store>/.locks/<ACCESSION>.lock              one writer per study

#' Folder of one study in the study store
#' @param store store folder
#' @param accession study accession (BioProject preferred)
#' @param create logical, create it
#' @return path
#' @export
study_store_dir <- function(store, accession, create = FALSE) {
  if (!grepl("^[A-Za-z0-9_.-]+$", accession)) stop("Not a valid accession for a folder name: ", accession)
  d <- file.path(path.expand(store), accession)
  if (create) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' Run code as the single writer of one study of the store
#'
#' Lock = a folder made atomically with \code{dir.create()} (works on shared storage); a lock older than
#' \code{stale_sec} is taken over (its writer died).
#' @param store store folder
#' @param accession study accession
#' @param code expression to run while holding the lock
#' @param wait_sec how long to wait for another writer
#' @param stale_sec age after which a lock counts as abandoned
#' @return value of code
#' @export
study_store_locked <- function(store, accession, code, wait_sec = 300, stale_sec = 900) {
  dir.create(file.path(store, ".locks"), recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(store, ".locks", paste0(accession, ".lock"))
  t0 <- Sys.time()
  while (!dir.create(lock, showWarnings = FALSE)) {
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "secs"))
    if (!is.na(age) && age > stale_sec) { unlink(lock, recursive = TRUE); next }
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > wait_sec) stop("Study store lock busy: ", lock)
    Sys.sleep(0.2)
  }
  on.exit(unlink(lock, recursive = TRUE))
  force(code)
}

#' Record a file in the manifest of a study folder
#' @noRd
study_store_manifest_add <- function(dir, kind, id, file, origin) {
  mf <- file.path(dir, "manifest.json")
  m <- if (file.exists(mf)) jsonlite::fromJSON(mf, simplifyVector = FALSE) else list(accession = basename(dir), records = list())
  key <- paste(kind, id)
  m$records <- Filter(function(r) paste(r$kind, r$id) != key, m$records)
  m$records[[length(m$records) + 1]] <- list(
    kind = kind, id = id, file = sub(paste0("^", dir, "/?"), "", file), bytes = file.size(file),
    md5 = unname(tools::md5sum(file)), fetched = format(file.mtime(file), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), origin = origin)
  tmp <- paste0(mf, ".tmp", Sys.getpid())
  writeLines(jsonlite::toJSON(m, auto_unbox = TRUE, pretty = TRUE), tmp); file.rename(tmp, mf)
  invisible(m)
}

#' SRA run table of a study: look it up before downloading
#'
#' Order: (1) the shared store, if not older than \code{max_age_days}; (2) the per-project \code{metadata/} folders
#' given in \code{legacy_dirs} (newest copy; adopted into the store); (3) \code{download(accession, outdir)}.
#' The file is then also placed in \code{config$metadata}, where existing code (and ORFik) expects it, so readers of
#' the old path keep working. A refresh that changes the set of runs keeps the previous table in \code{sra/history}
#' and reports added and removed runs (attribute \code{run_changes}); it never edits sheets.
#' With \code{config$study_store} NULL this is the old behaviour (download into \code{config$metadata}).
#' @param accession study accession
#' @param config list from \code{pipeline_config()}
#' @param max_age_days refetch when the stored table is older; Inf = never
#' @param legacy_dirs other projects' metadata folders to search before downloading
#' @param download function(accession, outdir) writing \code{SraRunInfo_<accession>.csv} into outdir
#' @return path of the run table in \code{config$metadata} (attribute origin: store, legacy, download)
#' @export
study_store_runinfo <- function(accession, config, max_age_days = Inf, legacy_dirs = character(),
                                download = function(accession, outdir)
                                  ORFik::download.SRA.metadata(accession, outdir = outdir, abstract = "no", auto.detect = TRUE)) {
  name <- paste0("SraRunInfo_", accession, ".csv")
  local_file <- file.path(config$metadata, name)
  dir.create(config$metadata, recursive = TRUE, showWarnings = FALSE)
  store <- config$study_store
  if (is.null(store)) {
    if (!file.exists(local_file)) download(accession, config$metadata)
    return(structure(local_file, origin = "download"))
  }
  study_store_check_private(store, config)
  fresh <- function(f) file.exists(f) && as.numeric(difftime(Sys.time(), file.mtime(f), units = "days")) <= max_age_days
  dir <- study_store_dir(store, accession, create = TRUE)
  shared <- file.path(dir, "sra", name)
  runs_of <- function(f) if (file.exists(f)) as.character(data.table::fread(f, select = "Run")$Run) else character()
  origin <- "store"; changes <- NULL
  if (!fresh(shared)) study_store_locked(store, accession, {
    if (!fresh(shared)) {                                   # another writer may have filled it while we waited
      dir.create(dirname(shared), showWarnings = FALSE)
      old_runs <- runs_of(shared)
      leg <- file.path(path.expand(legacy_dirs), name); leg <- leg[file.exists(leg)]
      leg <- leg[vapply(leg, fresh, logical(1))]
      tmp <- file.path(dir, "sra", paste0(".tmp", Sys.getpid()))
      dir.create(tmp, showWarnings = FALSE)
      if (length(leg)) {
        file.copy(leg[which.max(file.mtime(leg))], file.path(tmp, name), copy.date = TRUE); origin <- "legacy"
      } else { download(accession, tmp); origin <- "download" }
      if (!file.exists(file.path(tmp, name))) { unlink(tmp, recursive = TRUE); stop("No run table obtained for ", accession) }
      new_runs <- runs_of(file.path(tmp, name))
      if (length(old_runs) && !setequal(old_runs, new_runs)) {
        hist <- file.path(dir, "sra", "history"); dir.create(hist, showWarnings = FALSE)
        file.copy(shared, file.path(hist, sub("\\.csv$", format(file.mtime(shared), "_%Y%m%d.csv"), name)), copy.date = TRUE)
        changes <- list(added = setdiff(new_runs, old_runs), removed = setdiff(old_runs, new_runs))
      }
      file.rename(file.path(tmp, name), shared); unlink(tmp, recursive = TRUE)
      study_store_manifest_add(dir, "sra_runinfo", accession, shared, origin)
    }
  })
  if (!file.exists(local_file) || tools::md5sum(local_file) != tools::md5sum(shared))
    file.copy(shared, local_file, overwrite = TRUE, copy.date = TRUE)
  structure(local_file, origin = origin, run_changes = changes)
}

#' Per-project run tables that could move to a shared store (read-only report)
#' @param metadata_dirs the \code{metadata/} folders of the projects
#' @return data.table: accession, project, bytes, md5, mtime, n_projects, identical
#' @export
study_store_legacy_report <- function(metadata_dirs) {
  f <- unlist(lapply(path.expand(metadata_dirs), list.files, pattern = "^SraRunInfo_.*\\.csv$", full.names = TRUE))
  dt <- data.table(accession = sub("^SraRunInfo_|\\.csv$", "", gsub("^SraRunInfo_(.*)\\.csv$", "\\1", basename(f))),
                   project = basename(dirname(dirname(f))), bytes = file.size(f), md5 = unname(tools::md5sum(f)),
                   mtime = file.mtime(f))
  dt[, `:=`(n_projects = .N, identical = uniqueN(md5) == 1), by = accession]
  dt[order(-n_projects, accession)]
}

#' A local (private) project may only use a store inside its own project folder
#' @noRd
study_store_check_private <- function(store, config) {
  inside <- startsWith(normalizePath(store, mustWork = FALSE), paste0(normalizePath(config$project, mustWork = FALSE), "/"))
  if (identical(config$mode, "local") && !inside)
    stop("A local (private) project must keep its study store inside its own project folder (", config$project,
         "), never in a store shared with online projects")
  invisible(TRUE)
}

#' Copy the stored run table of a study to a project's metadata folder
#' @param store store folder
#' @param accession study accession
#' @param dest file to create (\code{<project>/metadata/SraRunInfo_<accession>.csv})
#' @return TRUE when the store had the table
#' @export
study_store_get <- function(store, accession, dest) {
  shared <- file.path(study_store_dir(store, accession), "sra", paste0("SraRunInfo_", accession, ".csv"))
  if (!file.exists(shared)) return(FALSE)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".tmp", Sys.getpid())
  file.copy(shared, tmp, copy.date = TRUE) && file.rename(tmp, dest)
}

#' Put a run table into the study store (single writer per study)
#'
#' Identical content: nothing happens. A newer file replaces the stored one; an older file with different content
#' only goes to \code{sra/history/}. The replaced version is kept in \code{sra/history/} when the set of runs
#' changed (always with \code{history = "content"}). The source file is never changed.
#' @param store store folder
#' @param accession study accession
#' @param file an \code{SraRunInfo_<accession>.csv}
#' @param origin where it comes from (project name), recorded in the manifest
#' @param history "runs" (default) or "content": when to keep the other version
#' @return "new", "same", "replaced" or "older" (invisible)
#' @export
study_store_put <- function(store, accession, file, origin = "", history = c("runs", "content")) {
  history <- match.arg(history)
  stopifnot(file.exists(file))
  dir <- study_store_dir(store, accession, create = TRUE)
  shared <- file.path(dir, "sra", paste0("SraRunInfo_", accession, ".csv"))
  runs_of <- function(f) tryCatch(as.character(data.table::fread(f, select = "Run")$Run), error = function(e) character())
  invisible(study_store_locked(store, accession, {
    dir.create(dirname(shared), showWarnings = FALSE)
    keep <- function(f) {
      hist <- file.path(dir, "sra", "history"); dir.create(hist, showWarnings = FALSE)
      to <- file.path(hist, sub("\\.csv$", paste0(format(file.mtime(f), "_%Y%m%d_"), substr(tools::md5sum(f), 1, 6), ".csv"), basename(shared)))
      file.copy(f, to, copy.date = TRUE)
    }
    place <- function() {
      tmp <- paste0(shared, ".tmp", Sys.getpid())
      file.copy(file, tmp, copy.date = TRUE); file.rename(tmp, shared)
      study_store_manifest_add(dir, "sra_runinfo", accession, shared, origin)
    }
    if (!file.exists(shared)) { place(); "new" }
    else if (tools::md5sum(shared) == tools::md5sum(file)) "same"
    else {
      differs <- history == "content" || !setequal(runs_of(shared), runs_of(file))
      if (file.mtime(file) >= file.mtime(shared)) { if (differs) keep(shared); place(); "replaced" }
      else { if (differs) keep(file); "older" }
    }
  }))
}
