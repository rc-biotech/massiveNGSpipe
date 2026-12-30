#' Products a swap of a rebuilt collection or master would lose
#'
#' A release builds \code{<name><suffix>} side by side and renames it over the live folder. Everything the build does not
#' contain and the swap script does not carry over disappears from the live folder (depletion oligo tables, 2026-12-19).
#' This lists it: folders at the top level, and files in the folders that hold products (\code{QC}, \code{QC_STATS},
#' \code{app_products}, \code{UMAP}, also under \code{unique_mappers}). \code{release_tools/swap.R} stops when the
#' result is not empty.
#' @param old folder that is replaced (live folder before the swap), or its inventory from
#'   \code{collection_swap_inventory()}
#' @param new folder that takes its place
#' @param carried character, paths relative to \code{old} (folders or files) that the swap moves into \code{new} when
#'   \code{new} does not have them
#' @param allow character, relative paths (or folders) that may disappear
#' @param old_name,new_name collection names used in file names (e.g. \code{library_metrics_<name>.fst})
#' @return character, relative paths that would be lost (empty: nothing)
#' @export
collection_swap_lost <- function(old, new, carried = character(), allow = character(), old_name = basename(new),
                                 new_name = basename(new)) {
  before <- if (length(old) == 1L && dir.exists(old)) collection_swap_inventory(old) else old
  after <- gsub(new_name, old_name, collection_swap_inventory(new), fixed = TRUE)
  inside <- function(x, folders) vapply(x, function(p) any(p == folders | startsWith(p, paste0(folders, "/"))), logical(1),
                                        USE.NAMES = FALSE)
  has <- function(p) file.exists(file.path(new, p))
  moved <- carried[!vapply(carried, has, logical(1))]          # a carried folder that the build has too is not moved
  lost <- setdiff(before, after)
  if (length(moved)) lost <- lost[!inside(lost, moved)]
  if (length(allow)) lost <- lost[!inside(lost, allow)]
  lost
}

#' @param dir collection or master folder
#' @return character, relative paths of the top-level folders and of the files in the product folders; tracks, backups,
#'   caches, locks and temporary files are left out
#' @rdname collection_swap_lost
#' @export
collection_swap_inventory <- function(dir) {
  ignore <- "(^\\.)|bak|backup|\\.old|\\.orig|\\.tmp|\\.lock|cache|^Log\\.|^Rplots|_reference$|_status\\.json$"
  top <- list.files(dir)
  top <- top[dir.exists(file.path(dir, top)) & !grepl(ignore, top, ignore.case = TRUE)]
  product_dirs <- c("QC", "QC_STATS", "app_products", "UMAP")
  product_dirs <- c(product_dirs, file.path("unique_mappers", product_dirs))
  files <- unlist(lapply(product_dirs[dir.exists(file.path(dir, product_dirs))], function(d) {
    f <- list.files(file.path(dir, d))
    f <- f[!grepl(ignore, f, ignore.case = TRUE)]
    if (length(f)) file.path(d, f)
  }))
  sort(unique(c(top, files)))
}
