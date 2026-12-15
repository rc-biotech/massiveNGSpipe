# Membership is physical. A relabelled or rejected row still occupies its Run.
x_projects <- function(family) unique(c(unname(modality_homes(family)), modality_other_project(family)))

x_family <- function(project) {
  for (family in c("online", "local"))
    if (length(project) && project %in% x_projects(family)) return(family)
  NULL
}

# Nested writes (sync -> append -> write) share one advisory lock.
.x_locks <- new.env(parent = emptyenv())
x_lock <- function(project, base_dir) {
  family <- x_family(project)
  if (is.null(family)) return(function() NULL)
  path <- file.path(normalizePath(base_dir, mustWork = TRUE), paste0(".metadata-", family, ".lock"))
  if (identical(.x_locks[[path]], Sys.getpid())) return(function() NULL)
  handle <- filelock::lock(path, timeout = 10000)
  if (is.null(handle)) stop("Metadata family busy: ", path)
  .x_locks[[path]] <- Sys.getpid()
  function() {
    .x_locks[[path]] <- NULL
    filelock::unlock(handle)
  }
}

.x_plan <- new.env(parent = emptyenv())
.x_cache <- new.env(parent = emptyenv())
x_csv <- function(path) {
  if (!file.exists(path)) stop("Missing metadata source: ", path)
  withCallingHandlers(fread(path, integer64 = "double", colClasses = "character"),
                     warning = function(w) stop(conditionMessage(w)))
}

x_runs <- function(dt) {
  ids <- trimws(as.character(dt[["Run"]]))
  if (!"Run" %in% names(dt) || anyNA(ids) || any(!nzchar(ids)))
    stop("Missing or invalid Run in metadata")
  ids
}

known_runs_elsewhere <- function(family, target_project, base_dir = "~/livemount/Bio_data",
                                 refresh = FALSE, use_google = FALSE,
                                 config = list()) {
  projects <- x_projects(family)
  stopifnot(target_project %in% projects)
  base_dir <- normalizePath(base_dir, mustWork = TRUE)
  parts <- lapply(projects, function(p) {
    path <- file.path(base_dir, p, "next_round_manual.csv")
    live <- use_google && p != modality_other_project(family)
    stamp <- file.info(path)[c("size", "mtime")]
    cached <- .x_cache[[path]]
    if (!live && !refresh && file.exists(path) && identical(stamp, cached$stamp))
      return(cached$rows)
    dt <- if (live) modality_read(p, base_dir, TRUE) else x_csv(path)
    column <- function(n) if (n %in% names(dt)) as.character(dt[[n]]) else rep(NA_character_, nrow(dt))
    rows <- data.table(Run = x_runs(dt), source = rep(p, nrow(dt)), LIBRARYTYPE = column("LIBRARYTYPE"),
                       KEEP = column("KEEP"), COMMENT = column("COMMENT"))
    if (!live) .x_cache[[path]] <- list(stamp = stamp, rows = rows)
    rows
  })
  list(rows = rbindlist(parts), blacklist = x_blacklist(base_dir, target_project, use_google, config))
}

# Blacklists are target-specific. Never fall back to a stale CSV on API failure.
x_blacklist <- function(base_dir, target_project, use_google, config) {
  default_path <- file.path(base_dir, target_project, "BLACKLIST.csv")
  custom <- !is.null(config$blacklist) && !identical(path.expand(config$blacklist), default_path)
  if (!custom) config$blacklist <- default_path
  url <- if (use_google) blacklist_url(config)
  bl <- if (!is.null(url)) read_sheet_safe(url) else if (custom || file.exists(config$blacklist))
    x_csv(config$blacklist) else data.table(id = character())
  if (!"id" %in% names(bl)) stop("Invalid blacklist")
  blacklist_normalize(copy(bl))
}

# Replacement writes preserve rows already present in the authoritative destination.
x_filter <- function(dt, project, base_dir, google, replace = FALSE, refresh = TRUE,
                     transfer = NULL, config = list()) {
  family <- x_family(project)
  if (is.null(family) || !nrow(dt)) return(dt)
  ids <- x_runs(dt)
  if (replace) {
    dest <- if (google && project != modality_other_project(family))
      modality_read(project, base_dir, TRUE) else x_csv(file.path(base_dir, project, "next_round_manual.csv"))
    if (all(ids %in% x_runs(dest))) return(dt)
  }
  idx <- known_runs_elsewhere(family, project, base_dir, refresh, google, config)
  rows <- idx$rows
  existing <- ids %in% rows$Run[rows$source == project]
  if (!is.null(transfer)) {
    if (!identical(transfer, .x_plan$current)) stop("Unapproved transfer")
    # Only the planned physical source may be ignored. Other copies still veto.
    for (i in seq_len(nrow(transfer))) {
      t <- transfer[i]
      hit <- which(rows$source == t$from & rows$Run == t$Run)
      if (length(hit) != 1L || t$to != project || !t$action %in% c("move", "park") ||
          trimws(rows$LIBRARYTYPE[hit]) != t$LIBRARYTYPE ||
          !all(trimws(as.character(dt$LIBRARYTYPE[ids == t$Run])) == t$LIBRARYTYPE))
        stop("Invalid or stale transfer: ", t$Run)
      rows <- rows[-hit]
    }
  }
  pos <- match(ids, rows$Run)
  source <- rows$source[pos]
  why <- ifelse(!is.na(pos), "already present", NA_character_)
  bl <- idx$blacklist
  whole <- bl[is.na(run_id)]
  reason <- bl$reason[match(ids, bl$run_id)]
  denied <- ids %in% bl$run_id
  for (cl in intersect(c("BioProject", "study_accession", "SRAStudy"), names(dt))) {
    m <- match(trimws(as.character(dt[[cl]])), whole$id)
    reason[!is.na(m)] <- whole$reason[m[!is.na(m)]]
    denied <- denied | !is.na(m)
  }
  source[denied] <- project
  why[denied] <- paste("blacklist", reason[denied])
  dup <- duplicated(ids) & is.na(why)
  source[dup] <- project
  why[dup] <- "duplicate input"
  skip <- !is.na(why) & !(replace & existing)
  for (i in which(skip))
    message("Skipping Run=", ids[i], " source=", source[i], " target=", project, " reason=", why[i])
  as.data.table(dt)[which(!skip)]
}

x_config <- function(dt, config, google = !is.null(config$google_url), replace = FALSE, refresh = FALSE) {
  if (is.null(config$project)) return(dt)
  x_filter(dt, basename(config$project), dirname(config$project), google,
           replace, refresh, config = config)
}

x_save <- function(dt, config, google_url = NULL) {
  release <- x_lock(basename(config$project), dirname(config$project))
  on.exit(release())
  dt <- x_config(dt, config, !is.null(google_url), TRUE, TRUE)
  if (!is.null(google_url)) dt <- write_sheet_safe(dt, google_url, project_dir = config$project)
  write_csv_atomic(dt, config$temp_metadata)
  dt
}
