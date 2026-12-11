#' Refresh the RiboCrypt all-species ortholog index after merge / collection steps
#'
#' The Ortholog view of RiboCrypt reads one precomputed index of all organisms
#' (\code{<processed_data>/ortholog_tables/ortholog_species_index/}, built by
#' \code{RiboCrypt::build_ortholog_species_index()}; the full build is
#' \code{Rscript RiboCrypt/inst/scripts/build_ortholog_species_index.R}). Organisms whose merged tracks, count
#' tables, annotation or symbols changed after the build are used through the app's slow path until they are
#' rebuilt. This hook rebuilds them (update mode: the other organisms are kept) at the end of
#' \code{pipeline_merge_org()} and \code{pipeline_collection_org()}.
#'
#' It never fails the calling step: every problem is reported as a message and in the return value. Skipped when
#' \itemize{
#'  \item options(massiveNGSpipe.ortholog_index_refresh = FALSE),
#'  \item the project is not online (\code{config$mode != "online"}): private data never enters the shared index,
#'  \item there is no index yet in \code{out_dir} (the first full build is a manual step),
#'  \item the RiboCrypt that is loaded has no \code{build_ortholog_species_index()} (older install),
#'  \item no requested organism is new or stale in the index (\code{only_changed = TRUE}).
#' }
#' The build runs in a separate R process (callr) with a time limit, so a hanging organism cannot stall the
#' pipeline.
#' @param organisms character, organisms (e.g. "Homo sapiens") whose merged tracks / collection were rebuilt
#' @param config the pipeline config (\code{pipeline_config()}); uses \code{config$mode} and \code{config$config}
#' @param out_dir index directory, default \code{<config bam>/ortholog_tables/ortholog_species_index}
#' @param only_changed logical, rebuild only organisms that are missing from the index or whose recorded inputs
#'  changed since its build
#' @param timeout seconds for the build process, default
#'  \code{getOption("massiveNGSpipe.ortholog_index_timeout", 3600)}
#' @param ribocrypt_src a RiboCrypt source checkout to \code{devtools::load_all()} in the build process, default
#'  \code{getOption("massiveNGSpipe.ribocrypt_src", Sys.getenv("RIBOCRYPT_SRC"))}; "" = the installed package
#' @param skip character, organisms never indexed by this hook, default
#'  \code{getOption("massiveNGSpipe.ortholog_index_skip", "Moneuplotes crassus")} (its locus store build hung
#'  > 20 min on 2026-12-10)
#' @param cores integer, organisms built in parallel
#' @return invisible character(1) status: "disabled", "not online", "no index", "no organisms", "up to date",
#'  "ribocrypt too old", "refreshed: <organisms>" or "failed: <reason>"
#' @export
refresh_ortholog_species_index <- function(organisms, config,
                                           out_dir = file.path(path.expand(config$config[["bam"]]), "ortholog_tables",
                                                               "ortholog_species_index"),
                                           only_changed = TRUE,
                                           timeout = getOption("massiveNGSpipe.ortholog_index_timeout", 3600),
                                           ribocrypt_src = getOption("massiveNGSpipe.ribocrypt_src", Sys.getenv("RIBOCRYPT_SRC")),
                                           skip = getOption("massiveNGSpipe.ortholog_index_skip", "Moneuplotes crassus"),
                                           cores = 2L) {
  done <- function(status) { message("- Ortholog species index: ", status); invisible(status) }
  if (isFALSE(getOption("massiveNGSpipe.ortholog_index_refresh", TRUE))) return(done("disabled"))
  if (!identical(config$mode, "online")) return(done("not online"))
  organisms <- setdiff(unique(as.character(organisms)), skip)
  if (!length(organisms)) return(done("no organisms"))
  if (!file.exists(file.path(out_dir, "ortholog_species_index.qs2"))) return(done("no index"))
  exps_dir <- path.expand(config$config[["exp"]])
  child <- function(out_dir, organisms, exps_dir, src, only_changed, cores) {
    if (nzchar(src)) suppressMessages(devtools::load_all(src, quiet = TRUE)) else suppressMessages(library(RiboCrypt))
    ns <- asNamespace("RiboCrypt")
    if (!exists("build_ortholog_species_index", envir = ns)) return("ribocrypt too old")
    if (only_changed) {
      path <- file.path(out_dir, "ortholog_species_index.qs2")
      x <- qs2::qs_read(path)
      if (exists("ortholog_index_localize_paths", envir = ns)) x <- get("ortholog_index_localize_paths", envir = ns)(x)
      stale <- get("ortholog_index_inputs_changed", envir = ns)(x$inputs, organisms)
      organisms <- organisms[stale | !(organisms %in% as.character(x$species$organism))]
      if (!length(organisms)) return("up to date")
    }
    all_exp <- ORFik::list.experiments(dir = exps_dir, validate = FALSE)
    ns$build_ortholog_species_index(out_dir, all_exp = all_exp, exps_dir = exps_dir, organisms = organisms,
                                    cores = cores, update = TRUE, allow_bio_data = TRUE)
    paste("refreshed:", paste(organisms, collapse = ", "))
  }
  status <- tryCatch(
    callr::r(child, args = list(out_dir = out_dir, organisms = organisms, exps_dir = exps_dir,
                                src = as.character(ribocrypt_src %||% ""), only_changed = only_changed,
                                cores = as.integer(cores)),
             timeout = timeout, show = FALSE),
    error = function(e) paste("failed:", conditionMessage(e)))
  done(status)
}
