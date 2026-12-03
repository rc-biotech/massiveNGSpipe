#' Stat signature of files: size, mtime, ctime and inode
#'
#' mtime and size alone miss replaced inputs when files are copied with preserved mtimes (rsync -t, cp -p; Valen
#' imports). ctime cannot be set by rsync or touch, and an rsync replace (write temp + rename) gives a new inode,
#' as in git's index. Cost: a few extra recomputes after chmod/chown/mv of an input.
#' @param paths character, files (missing files give NA)
#' @return data.table with size, mtime, ctime (numeric seconds) and inode (character, exact for 64 bit ids)
#' @noRd
file_sig <- function(paths) {
  info <- fs::file_info(paths, follow = TRUE)
  data.table::data.table(size = as.numeric(info$size), mtime = as.numeric(info$modification_time),
                         ctime = as.numeric(info$change_time), inode = as.character(info$inode))
}

#' Which rows of a merged (new + `_old` suffixed) signature table changed?
#'
#' @param m data.table from merge(new, old, suffixes = c("", "_old")) with columns cov_path, cov_mtime, cov_size
#' and optionally cov_ctime, cov_inode (old rows without them are legacy rows: compared on mtime and size only).
#' @return logical, TRUE where the library is new or its input changed
#' @noRd
sig_changed <- function(m) {
  neq <- function(a, b) { r <- is.na(a) | is.na(b) | a != b; r }
  ch <- is.na(m$cov_path_old) | m$cov_path != m$cov_path_old | neq(m$cov_mtime, m$cov_mtime_old) |
    neq(m$cov_size, m$cov_size_old)
  for (col in c("cov_ctime", "cov_inode")) {
    old <- m[[paste0(col, "_old")]]
    if (!is.null(old) && !is.null(m[[col]])) ch <- ch | (!is.na(old) & (is.na(m[[col]]) | m[[col]] != old))
  }
  ch
}

#' Make a manifest written before ctime/inode were recorded comparable (no one-time full rebuild)
#'
#' Rows lacking ctime/inode take the current values, except where the input's ctime is newer than the time the
#' manifest was written: that file was replaced or touched since, so mark it changed (cov_mtime = -1).
#' @param old data.table manifest, @param lib data.table current library table,
#' @param written_at numeric, mtime of the old manifest file
#' @return old, with cov_ctime/cov_inode filled
#' @noRd
sig_upgrade_legacy <- function(old, lib, written_at) {
  if (is.null(old) || all(c("cov_ctime", "cov_inode") %in% names(old))) return(old)
  old <- data.table::copy(old)
  i <- match(old$Run, lib$Run)
  old[, cov_ctime := lib$cov_ctime[i]]; old[, cov_inode := lib$cov_inode[i]]
  if (is.finite(written_at)) old[!is.na(i) & lib$cov_ctime[i] > written_at, cov_mtime := -1]
  old
}
