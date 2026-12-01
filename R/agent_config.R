# Agent support (opt-in): configuration. Nothing here runs unless an agent config file exists and says enabled: true.

#' Find the agent configuration file
#'
#' Search order: \code{path} (must exist), environment variable \code{MNGSP_AGENT_CONFIG},
#' \code{<project_dir>/agent/agent.yml|json}, \code{~/.config/massiveNGSpipe/agent.yml|json}.
#' @param project_dir project folder of \code{pipeline_config()}
#' @param path explicit file, default NULL
#' @return path of the first existing file, or NULL (agent features off)
#' @export
agent_config_path <- function(project_dir = NULL, path = NULL) {
  if (!is.null(path)) {
    if (!file.exists(path)) stop("Agent config file does not exist: ", path)
    return(path)
  }
  home <- Sys.getenv("XDG_CONFIG_HOME", "~/.config")
  cand <- c(Sys.getenv("MNGSP_AGENT_CONFIG", ""),
            if (!is.null(project_dir)) file.path(project_dir, "agent", c("agent.yml", "agent.json")),
            file.path(home, "massiveNGSpipe", c("agent.yml", "agent.json")))
  cand <- cand[nzchar(cand)]
  hit <- cand[file.exists(path.expand(cand))]
  if (length(hit)) hit[1] else NULL
}

#' Default agent settings (the documented schema of agent.yml)
#' @return named list
#' @export
agent_config_defaults <- function() list(
  enabled = FALSE, backend = "claude", model = "sonnet", effort = "low", tools = "none", timeout_sec = 600,
  limits = list(max_parallel = 2, max_runs_per_call = 60, max_packet_chars = 60000, max_cost_usd_per_study = 0.5,
                max_cost_usd_per_session = 10, max_studies_per_session = 50),
  cache = list(dir = NULL, helper = NULL, max_age_days = 90, max_mb_per_study = 20),
  skills = list("package:metadata-curation"), extensions = list(), output_dir = NULL,
  private = list(allow_local_mode = FALSE, allow_network_fetch = TRUE))

#' Read and validate an agent configuration file
#'
#' YAML (needs the yaml package) or JSON. Unknown keys are an error, so a typo cannot silently disable a limit.
#' @param path file from \code{agent_config_path()}
#' @param project_dir project folder; default locations of the study cache and outputs are below it
#' @return list of class mngsp_agent_config
#' @export
agent_config_read <- function(path, project_dir = dirname(dirname(path))) {
  stopifnot(length(path) == 1, file.exists(path))
  raw <- if (grepl("\\.json$", path)) jsonlite::fromJSON(path, simplifyVector = FALSE) else {
    if (!requireNamespace("yaml", quietly = TRUE)) stop("Reading ", path, " needs the yaml package (or use agent.json)")
    yaml::read_yaml(path)
  }
  def <- agent_config_defaults()
  if (is.null(raw)) raw <- list()
  check_keys <- function(x, d, where) {
    bad <- setdiff(names(x), names(d))
    if (length(bad)) stop("Unknown agent config key(s) in ", where, ": ", paste(bad, collapse = ", "))
  }
  check_keys(raw, def, "top level")
  for (k in c("limits", "cache", "private")) if (!is.null(raw[[k]])) check_keys(raw[[k]], def[[k]], k)
  a <- utils::modifyList(def, raw, keep.null = TRUE)
  for (k in c("dir", "helper")) if (is.null(a$cache[[k]])) a$cache[k] <- list(NULL)
  stopifnot(is.logical(a$enabled), length(a$enabled) == 1)
  if (!a$backend %in% c("claude", "codex", "mock")) stop("agent backend must be claude, codex or mock, not ", a$backend)
  if (!a$tools %in% c("none", "read_cache")) stop("agent tools must be none or read_cache")
  num <- unlist(a$limits)
  if (!is.numeric(num) || anyNA(num) || any(num <= 0)) stop("agent limits must be positive numbers")
  stopifnot(is.numeric(a$timeout_sec), a$timeout_sec > 0, is.logical(unlist(a$private)))
  a$skills <- as.character(unlist(a$skills)); a$extensions <- path.expand(as.character(unlist(a$extensions)))
  missing_ext <- a$extensions[!dir.exists(a$extensions)]
  if (length(missing_ext)) stop("Agent extension folder(s) missing: ", paste(missing_ext, collapse = ", "))
  if (is.null(a$cache$dir)) a$cache$dir <- file.path(project_dir, "agent", "study_cache")
  if (is.null(a$output_dir)) a$output_dir <- file.path(project_dir, "agent", "curation")
  a$file <- path
  structure(a, class = "mngsp_agent_config")
}

#' Is agent curation switched on for this pipeline config?
#' @param config list from \code{pipeline_config()}
#' @return logical
#' @export
agent_enabled <- function(config) {
  f <- config$agent_config
  !is.null(f) && file.exists(f) && isTRUE(agent_config_read(f, config$project)$enabled)
}

#' Text of the skills of an agent config: packaged skill plus local extensions
#'
#' \code{package:<name>} is \code{inst/agent/skills/<name>/SKILL.md}; any other entry is a folder with SKILL.md.
#' Every extension folder may add \code{skills/<name>/EXTENSION.md}; it is appended under "Local rules", which
#' win over the packaged text. YAML front matter is removed (the agent needs no skill discovery).
#' @param agent list from \code{agent_config_read()}
#' @return one character string
#' @export
agent_skill_text <- function(agent) {
  body <- function(f) {
    x <- readLines(f, warn = FALSE)
    fm <- which(x == "---")
    if (length(fm) >= 2 && fm[1] == 1) x <- x[-seq_len(fm[2])]
    paste(x, collapse = "\n")
  }
  out <- character()
  for (s in agent$skills) {
    name <- sub("^package:", "", s)
    f <- if (grepl("^package:", s)) system.file("agent", "skills", name, "SKILL.md", package = "massiveNGSpipe") else
      file.path(s, "SKILL.md")
    if (!nzchar(f) || !file.exists(f)) stop("Skill not found: ", s)
    out <- c(out, body(f))
    ext <- file.path(agent$extensions, "skills", basename(name), "EXTENSION.md")
    for (e in ext[file.exists(ext)])
      out <- c(out, paste0("## Local rules (they win over the rules above)\n", body(e)))
  }
  paste(out, collapse = "\n\n")
}
