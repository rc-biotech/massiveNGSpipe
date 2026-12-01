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
#' YAML or JSON. Unknown keys are an error, so a typo cannot silently disable a limit.
#' @param path file from \code{agent_config_path()}
#' @param project_dir project folder; default locations of the study cache and outputs are below it
#' @return list of class mngsp_agent_config
#' @export
agent_config_read <- function(path, project_dir = dirname(dirname(path))) {
  stopifnot(length(path) == 1, file.exists(path))
  raw <- if (grepl("\\.json$", path)) jsonlite::fromJSON(path, simplifyVector = FALSE) else yaml::read_yaml(path)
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
  if (!a$backend %in% agent_backends()) stop("agent backend must be one of ", paste(agent_backends(), collapse = ", "), ", not ", a$backend)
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

#' Agent backends massiveNGSpipe can call
#'
#' \code{claude} = Claude Code (\code{claude -p}), \code{codex} = OpenAI Codex CLI (\code{codex exec}),
#' \code{gemini} = Gemini CLI (\code{gemini -p}), \code{mock} = offline function for tests.
#' @return character vector
#' @export
agent_backends <- function() c("claude", "codex", "gemini", "mock")

#' Is the agent set up and useable? (pre-test; never calls an agent)
#'
#' Checks, without any model request or network access: the agent config file is found and valid, it is enabled,
#' the backend command exists and is executable, every skill, the prompt templates and the answer schema are present
#' and parse, extension folders are readable, the study store and the output folder are writable, the limits are
#' sane, and a local (private) project has the private switches it needs. Used at the start of
#' \code{curate_metadata(agent = TRUE)}; run it yourself after writing agent.yml.
#' @param config list from \code{pipeline_config()}
#' @param verbose logical, default TRUE: print one line per check
#' @return TRUE when all checks pass, else FALSE; invisible, with attribute \code{report}
#'  (data.table: check, ok, detail)
#' @export
agent_is_found_and_useable <- function(config, verbose = TRUE) {
  rep <- list()
  add <- function(check, ok, detail = "") { rep[[length(rep) + 1]] <<- data.table(check = check, ok = isTRUE(ok), detail = detail); isTRUE(ok) }
  done <- function() {
    report <- rbindlist(rep)
    if (verbose) message(paste0(ifelse(report$ok, "  ok    ", "  FAIL  "), report$check,
                                ifelse(nzchar(report$detail), paste0(": ", report$detail), ""), collapse = "\n"))
    invisible(structure(all(report$ok), report = report))
  }
  f <- config$agent_config
  if (!add("agent config file found", !is.null(f) && file.exists(f),
           if (is.null(f)) "no file; searched <project>/agent/agent.yml and ~/.config/massiveNGSpipe/agent.yml" else f)) return(done())
  a <- tryCatch(agent_config_read(f, config$project), error = function(e) conditionMessage(e))
  if (!add("agent config valid", is.list(a), if (is.character(a)) a else "")) return(done())
  add("agent enabled", a$enabled, if (!isTRUE(a$enabled)) "enabled: false" else "")
  if (a$backend == "mock") add("backend mock function set", is.function(getOption("massiveNGSpipe.agent_mock")),
                               "options(massiveNGSpipe.agent_mock = function(prompt) json)") else {
    bin <- unname(Sys.which(a$backend))
    add(paste0("backend command '", a$backend, "' executable"), nzchar(bin) && file.access(bin, 1) == 0,
        if (nzchar(bin)) bin else "not on PATH")
  }
  add("tools mode supported", a$tools == "none", if (a$tools != "none") "only tools: none is implemented" else "")
  skill <- tryCatch(agent_skill_text(a), error = function(e) e)
  add("skills present", is.character(skill) && nchar(skill) > 200, if (inherits(skill, "error")) conditionMessage(skill) else
    paste(a$skills, collapse = ", "))
  dir <- system.file("agent", package = "massiveNGSpipe")
  tpl <- file.path(dir, "prompts", c("system.md", "curate_study.md"))
  body <- if (all(file.exists(tpl))) paste(readLines(tpl[2], warn = FALSE), collapse = "\n") else ""
  add("prompt templates present", all(vapply(c("{{skill}}", "{{mode}}", "{{schema}}", "{{packet}}"), grepl, logical(1), x = body, fixed = TRUE)), dir)
  sch <- tryCatch(jsonlite::fromJSON(file.path(dir, "schema", "fixes.schema.json"), simplifyVector = FALSE), error = function(e) NULL)
  add("answer schema parses", is.list(sch) && all(c("fixes", "review") %in% names(sch$properties)))
  for (e in a$extensions) add(paste0("extension readable: ", e), dir.exists(e) && file.access(e, 4) == 0)
  writable <- function(d) {                     # the folder, or the nearest existing parent it would be created in
    while (!dir.exists(d) && dirname(d) != d) d <- dirname(d)
    file.access(d, 2) == 0
  }
  store <- if (!is.null(config$study_store) && !identical(config$mode, "local")) config$study_store else a$cache$dir
  add("study store writable", writable(path.expand(store)), store)
  add("output folder writable", writable(path.expand(a$output_dir)), a$output_dir)
  helper <- a$cache$helper
  if (!is.null(helper)) { h <- strsplit(helper, " +")[[1]]
    add("cache helper found", nzchar(Sys.which(h[1])) && all(file.exists(h[-1][grepl("/", h[-1])])), helper) }
  l <- a$limits
  add("limits sane", l$max_parallel <= 16 && l$max_runs_per_call <= 500 && l$max_packet_chars >= 2000 &&
        l$max_cost_usd_per_study <= l$max_cost_usd_per_session,
      paste0("max_parallel ", l$max_parallel, ", runs per call ", l$max_runs_per_call, ", packet chars ", l$max_packet_chars,
             ", USD per study ", l$max_cost_usd_per_study, " / session ", l$max_cost_usd_per_session))
  if (identical(config$mode, "local")) {
    add("local project: private$allow_local_mode", a$private$allow_local_mode, "unpublished data is not sent to an agent without it")
    add("local project: store inside the project", tryCatch(study_store_check_private(a$cache$dir, config), error = function(e) FALSE), a$cache$dir)
  }
  done()
}
