# Agent curation: the compact study packet, the backend call and the validation of the answer.

#' Label columns an agent may propose fixes for
#' @export
agent_label_columns <- function() c("LIBRARYTYPE", "CELL_LINE", "TISSUE", "CONDITION", "GENE", "INHIBITOR", "TIMEPOINT",
                                    "FRACTION", "BATCH", "REPLICATE", "KEEP", "COMMENT")

#' Build the compact packet of one study for the agent
#'
#' One text: study digest (from the study cache), earlier decisions, and one TSV line per run with its source
#' descriptions and current labels. To save tokens: GEO characteristics shared by all runs are stated once, empty
#' columns are dropped, and the digest is cut so the packet stays below \code{limits$max_packet_chars}.
#' @param rows data.table, the sheet rows of one study (Run, sample_title, sample_source, SampleName, labels ...)
#' @param study_dir folder of the study in the study cache (may lack a digest)
#' @param agent agent config
#' @param decisions character, extra earlier decisions (e.g. from extension folders)
#' @return character(1)
#' @export
agent_packet_build <- function(rows, study_dir, agent, decisions = character()) {
  rows <- copy(as.data.table(rows))
  f <- file.path(study_dir, "digest", "study.md")
  digest <- if (file.exists(f)) readLines(f, warn = FALSE) else paste("study:", basename(study_dir), "(no source records cached)")
  fs <- file.path(study_dir, "digest", "samples.tsv")
  shared <- character()
  if (file.exists(fs) && "SampleName" %in% names(rows)) {
    sm <- fread(fs, sep = "\t", colClasses = "character", quote = "")
    kv <- strsplit(sm$characteristics, " \\| ")
    common <- Reduce(intersect, kv)
    if (nrow(sm) > 1 && length(common)) {
      shared <- paste0("characteristics of all samples: ", paste(common, collapse = " | "))
      sm[, characteristics := vapply(kv, function(x) paste(setdiff(x, common), collapse = " | "), "")]
    }
    m <- match(rows$SampleName, sm$gsm)
    rows[, `:=`(geo_title = sm$title[m], geo_source = sm$source[m], geo_characteristics = sm$characteristics[m],
                geo_description = sm$description[m])]
    rows[!is.na(geo_title) & geo_title == sample_title, geo_title := ""]
  }
  fd <- file.path(study_dir, "decisions.md")
  if (file.exists(fd)) decisions <- c(readLines(fd, warn = FALSE), decisions)
  show <- intersect(c("Run", "SampleName", "BioSample", "LibraryStrategy", "LibraryLayout", "spots", "sample_title",
                      "sample_source", "LibraryName", "geo_title", "geo_source", "geo_characteristics", "geo_description",
                      agent_label_columns()), names(rows))
  tab <- rows[, show, with = FALSE]
  for (j in names(tab)) set(tab, j = j, value = { x <- as.character(tab[[j]]); x[is.na(x)] <- ""; gsub("[\t\r\n]+", " ", x) })
  keep <- vapply(tab, function(x) any(nzchar(x)), logical(1)) | names(tab) %in% agent_label_columns()
  tab <- tab[, keep, with = FALSE]
  tsv <- c(paste(names(tab), collapse = "\t"), do.call(paste, c(tab, sep = "\t")))
  org <- if ("ScientificName" %in% names(rows)) paste(unique(rows$ScientificName), collapse = ", ") else ""
  head <- c(paste0("organism: ", org, "; runs: ", nrow(rows)), shared)
  budget <- agent$limits$max_packet_chars - sum(nchar(tsv) + 1) - sum(nchar(head) + 1) - sum(nchar(decisions) + 1) - 200
  if (budget < 500) stop("Packet of ", basename(study_dir), " exceeds max_packet_chars even without the digest; ",
                         "lower max_runs_per_call")
  if (sum(nchar(digest)) > budget) {
    per <- floor(budget / length(digest))
    digest <- ifelse(nchar(digest) > per, paste0(substr(digest, 1, per), " [cut]"), digest)
  }
  paste(c("## study", digest, head, if (length(decisions)) c("## earlier decisions", decisions),
          "## runs (tab separated; label columns show the current values)", tsv), collapse = "\n")
}

#' Compose the prompt (rules + task + packet) from the packaged template
#' @param packet text from \code{agent_packet_build()}
#' @param agent agent config
#' @param mode "fill" or "review"
#' @return list(system, prompt, schema = path of the JSON schema)
#' @export
agent_prompt <- function(packet, agent, mode = c("review", "fill")) {
  mode <- match.arg(mode)
  dir <- system.file("agent", package = "massiveNGSpipe")
  schema <- file.path(dir, "schema", "fixes.schema.json")
  tpl <- paste(readLines(file.path(dir, "prompts", "curate_study.md"), warn = FALSE), collapse = "\n")
  # the packet is data: it must not be able to close its own block
  packet <- gsub("</?study_packet>", "", packet, ignore.case = TRUE)
  vals <- list(skill = agent_skill_text(agent), mode = mode,
               schema = paste(as.character(jsonlite::toJSON(jsonlite::fromJSON(schema, simplifyVector = FALSE), auto_unbox = TRUE))),
               packet = packet)
  for (k in names(vals)) tpl <- sub(paste0("{{", k, "}}"), vals[[k]], tpl, fixed = TRUE)
  list(system = paste(readLines(file.path(dir, "prompts", "system.md"), warn = FALSE), collapse = "\n"),
       prompt = tpl, schema = schema)
}

#' Run one agent call
#'
#' Backends (\code{\link{agent_backends}}):\cr
#' \code{claude}: \code{claude -p} with no tools, no user settings, hooks, skills or MCP servers, our own system prompt
#' and the answer schema, so one call is one model request.\cr
#' \code{codex}: \code{codex exec} in the read-only sandbox with \code{--output-schema}; no session is stored.\cr
#' \code{gemini}: \code{gemini -p} with \code{--output-format json} (answer in \code{response}), written from the
#' public Gemini CLI documentation and not tested against a live account; it has no schema option, the answer is
#' checked by \code{\link{agent_output_validate}} only, and tool calls that need approval are refused by the CLI in
#' non-interactive mode.\cr
#' \code{mock}: offline, \code{getOption("massiveNGSpipe.agent_mock")} = function(prompt) returning the JSON text.\cr
#' The prompt goes in on stdin; the agent gets no directory to write to.
#' @param p list from \code{agent_prompt()}
#' @param agent agent config
#' @param out_dir folder for prompt.md, response.json, stderr.log
#' @param budget_usd cost cap of this call (enforced by the claude backend; others: \code{timeout_sec} only)
#' @return list(text = JSON answer or NA, cost_usd, usage, exit, error)
#' @export
agent_backend_run <- function(p, agent, out_dir, budget_usd = agent$limits$max_cost_usd_per_study) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir)
  writeLines(p$prompt, file.path(out_dir, "prompt.md"))
  if (agent$backend == "mock") {
    mock <- getOption("massiveNGSpipe.agent_mock")
    if (!is.function(mock)) stop("Mock backend needs options(massiveNGSpipe.agent_mock = function(prompt) <json text>)")
    res <- list(text = mock(p$prompt), cost_usd = 0, usage = NULL, exit = 0L, error = "")
    writeLines(res$text, file.path(out_dir, "response.json"))
    return(res)
  }
  cmd <- agent_backend_command(agent, p, out_dir, budget_usd)
  exit <- suppressWarnings(system2(cmd$command, cmd$args, stdin = cmd$stdin, stdout = file.path(out_dir, "response_raw.json"),
                                   stderr = file.path(out_dir, "stderr.log"), timeout = agent$timeout_sec))
  res <- agent_backend_parse(agent$backend, out_dir)
  res$exit <- exit
  if (exit == 124L) res$error <- trimws(paste(res$error, "timeout"))
  if (agent$backend == "gemini" && exit %in% c(1L, 42L, 53L))             # documented gemini exit codes
    res$error <- trimws(paste(res$error, c("1" = "gemini: general error or API failure", "42" = "gemini: input error",
                                           "53" = "gemini: turn limit exceeded")[as.character(exit)]))
  if (!is.na(res$text)) writeLines(res$text, file.path(out_dir, "response.json"))
  res
}

#' Command line of one agent call
#' @inheritParams agent_backend_run
#' @return list(command, args (shell quoted), stdin = file)
#' @export
agent_backend_command <- function(agent, p, out_dir, budget_usd = agent$limits$max_cost_usd_per_study) {
  model <- if (identical(agent$model, "default")) NULL else agent$model
  full <- file.path(out_dir, "prompt_full.md")           # backends without a system prompt option get one text
  if (agent$backend == "claude") {
    schema <- paste(readLines(p$schema, warn = FALSE), collapse = " ")
    return(list(command = "claude", stdin = file.path(out_dir, "prompt.md"), args = c(
      "-p", if (!is.null(model)) c("--model", shQuote(model)), "--output-format", "json", "--tools", shQuote(""),
      "--system-prompt", shQuote(p$system), "--json-schema", shQuote(schema), "--max-budget-usd", budget_usd,
      "--no-session-persistence", "--setting-sources", shQuote(""), "--disable-slash-commands", "--strict-mcp-config")))
  }
  writeLines(c(p$system, "", p$prompt), full)
  if (agent$backend == "codex")
    return(list(command = "codex", stdin = full, args = c(
      "-s", "read-only", "exec", "--skip-git-repo-check", "--ephemeral", "--json", "-C", shQuote(out_dir),
      if (!is.null(model)) c("-m", shQuote(model)), "-c", shQuote(paste0("model_reasoning_effort=\"", agent$effort, "\"")),
      "--output-schema", shQuote(p$schema), "-o", shQuote(file.path(out_dir, "final.json")), "-")))
  if (agent$backend == "gemini")
    return(list(command = "gemini", stdin = full, args = c(         # public CLI reference: -p text is appended to stdin
      if (!is.null(model)) c("-m", shQuote(model)), "--output-format", "json", "--approval-mode", "default",
      "-p", shQuote("Follow the instructions given on standard input. Answer with the JSON object only."))))
  stop("No command line for backend ", agent$backend)
}

#' Read the files a backend call left in \code{out_dir} into one result
#'
#' claude: \code{response_raw.json} = one JSON object (\code{structured_output} or \code{result}, \code{total_cost_usd},
#' \code{usage}). codex: \code{final.json} = the answer, \code{response_raw.json} = JSON lines (usage of the last
#' \code{turn.completed}, error messages). gemini: \code{response_raw.json} = \code{{"response": text, "stats": ...}}.
#' Markdown code fences around the answer are removed.
#' @param backend backend name
#' @param out_dir folder of the call
#' @return list(text = JSON answer or NA, cost_usd, usage, exit = NA, error)
#' @export
agent_backend_parse <- function(backend, out_dir) {
  res <- list(text = NA_character_, cost_usd = 0, usage = NULL, exit = NA_integer_, error = "")
  raw <- file.path(out_dir, "response_raw.json")
  lines <- if (file.exists(raw)) readLines(raw, warn = FALSE) else character()
  one <- function() tryCatch(jsonlite::fromJSON(paste(lines, collapse = "\n"), simplifyVector = FALSE), error = function(e) NULL)
  unfence <- function(x) if (is.na(x)) x else trimws(sub("\\s*```\\s*$", "", sub("^\\s*```(json)?", "", x)))
  if (backend == "claude") {
    d <- one()
    if (is.null(d)) { res$error <- "backend returned no JSON"; return(res) }
    if (is.numeric(d$total_cost_usd)) res$cost_usd <- d$total_cost_usd
    res$usage <- d$usage
    res$text <- if (!is.null(d$structured_output)) as.character(jsonlite::toJSON(d$structured_output, auto_unbox = TRUE)) else
      if (is.character(d$result)) unfence(d$result) else NA_character_
    if (isTRUE(d$is_error)) res$error <- paste("backend error:", substr(paste(d$result), 1, 200))
  } else if (backend == "codex") {
    ev <- Filter(Negate(is.null), lapply(lines[startsWith(lines, "{")], function(l)
      tryCatch(jsonlite::fromJSON(l, simplifyVector = FALSE), error = function(e) NULL)))
    done <- Filter(function(e) identical(e$type, "turn.completed") && !is.null(e$usage), ev)
    if (length(done)) res$usage <- done[[length(done)]]$usage
    final <- file.path(out_dir, "final.json")
    if (file.exists(final) && file.size(final) > 0) res$text <- unfence(paste(readLines(final, warn = FALSE), collapse = "\n")) else {
      err <- Filter(function(e) identical(e$type, "error") || identical(e$type, "turn.failed"), ev)
      msg <- if (length(err)) { e <- err[[length(err)]]; if (is.character(e$message)) e$message else paste(unlist(e$error), collapse = " ") } else ""
      res$error <- trimws(paste("codex wrote no answer.", substr(msg, 1, 200)))
    }
  } else if (backend == "gemini") {
    d <- one()
    if (is.null(d)) { res$error <- "backend returned no JSON"; return(res) }
    res$usage <- d$stats
    if (is.character(d$response)) res$text <- unfence(d$response)
    if (!is.null(d$error)) res$error <- paste("backend error:", substr(paste(unlist(d$error), collapse = " "), 1, 200))
  } else stop("No parser for backend ", backend)
  res
}

#' Parse and validate an agent answer into a fixes table
#'
#' The answer is untrusted. Each (Run, column) fix gets a status:\cr
#' proposed (passes all checks), review (low confidence, or the evidence words are not in the packet; values with
#' source rule, study_consistency or previous_decision are exempt from the packet check),
#' needs_data_verification (an existing CELL_LINE would change identity: never from names alone),
#' needs_read_comparison (KEEP FALSE as a duplicate), or rejected_* (unknown run or column, no evidence, bad
#' format, conflicting values, KEEP FALSE without a COMMENT). Unchanged values are dropped.
#' @param text JSON answer
#' @param rows the sheet rows of the study that were in the packet
#' @param packet the packet text (to check that evidence comes from it)
#' @return list(fixes = data.table(Run, column, old, new, reason, source, confidence, status), review = data.table,
#'  design, unique_after = logical, error)
#' @export
agent_output_validate <- function(text, rows, packet = "") {
  empty <- data.table(Run = character(), column = character(), old = character(), new = character(), reason = character(),
                      source = character(), confidence = character(), status = character())
  bad <- function(msg) list(fixes = empty, review = data.table(), design = "", unique_after = NA, error = msg)
  if (is.na(text)) return(bad("no answer"))
  text <- sub("^\\s*```(json)?", "", sub("```\\s*$", "", text))
  out <- tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(out) || is.null(out$fixes)) return(bad("answer is not the expected JSON object"))
  str1 <- function(x) if (is.null(x) || length(x) != 1 || is.list(x)) "" else trimws(as.character(x))
  fx <- rbindlist(lapply(out$fixes, function(f) {
    runs <- as.character(unlist(f$runs))
    if (!length(runs)) return(NULL)
    data.table(Run = runs, column = str1(f$column), new = str1(f$new), evidence = str1(f$evidence),
               source = str1(f$source), confidence = str1(f$confidence))
  }))
  review <- rbindlist(lapply(out$review, function(r) data.table(
    Run = paste(as.character(unlist(r$runs)), collapse = ";"), question = str1(r$question), evidence = str1(r$evidence))))
  if (!nrow(fx)) return(list(fixes = empty, review = review, design = str1(out$design), unique_after = NA, error = ""))
  norm <- function(x) { x <- trimws(as.character(x)); x[is.na(x)] <- ""; x }
  rows <- as.data.table(rows)
  i <- match(fx$Run, as.character(rows$Run))
  fx[, old := vapply(seq_len(.N), function(k) if (is.na(i[k]) || !column[k] %in% names(rows)) "" else norm(rows[[column[k]]][i[k]]), "")]
  fx[, status := "proposed"]
  words <- function(x) { w <- unlist(strsplit(tolower(x), "[^a-z0-9]+")); w[nchar(w) >= 4] }
  pk <- tolower(packet)
  supported <- vapply(fx$evidence, function(e) { w <- words(e); !length(w) || mean(vapply(w, grepl, logical(1), x = pk, fixed = TRUE)) >= 0.6 }, logical(1))
  derived <- fx$source %in% c("rule", "study_consistency", "previous_decision")   # these quote a rule, not packet text
  fx[confidence == "low" | (nzchar(packet) & !supported & !derived), status := "review"]
  fx[column == "CELL_LINE" & nzchar(old) & tolower(gsub("[^A-Za-z0-9]", "", old)) != tolower(gsub("[^A-Za-z0-9]", "", new)),
     status := "needs_data_verification"]
  dup_keep <- fx$column == "KEEP" & toupper(fx$new) == "FALSE"
  comment_for <- function(run) any(fx$Run == run & fx$column == "COMMENT" & nzchar(fx$new)) ||
    ("COMMENT" %in% names(rows) && any(nzchar(norm(rows$COMMENT[as.character(rows$Run) == run]))))
  fx[dup_keep, status := "needs_read_comparison"]
  fx[dup_keep & !vapply(Run, comment_for, logical(1)), status := "rejected_keep_false_without_comment"]
  fx[column == "KEEP" & !toupper(new) %in% c("TRUE", "FALSE"), status := "rejected_format"]
  label <- !fx$column %in% c("COMMENT", "KEEP")
  fx[label & (nchar(new) > 60 | grepl("[\\s,;\"']|https?:", new, perl = TRUE) | grepl("^[0-9]*\\.[0-9]+$", new)), status := "rejected_format"]
  fx[column == "COMMENT" & (nchar(new) > 200 | grepl("https?:|[\r\n]", new)), status := "rejected_format"]
  fx[!nzchar(evidence), status := "rejected_no_evidence"]
  fx[, conflict := uniqueN(new) > 1, by = .(Run, column)]
  fx[conflict == TRUE, status := "rejected_conflict"]
  fx[!column %in% agent_label_columns(), status := "rejected_column"]
  fx[is.na(i), status := "rejected_unknown_run"]
  fx <- unique(fx[!(old == new & !grepl("^rejected_(unknown|column)", status))], by = c("Run", "column", "new"))
  fx[, reason := paste0("[", source, "] ", evidence)]
  # uniqueness of the study after the proposed fixes
  after <- copy(rows)
  ok <- fx[status == "proposed"]
  for (k in seq_len(nrow(ok))) {
    col <- ok$column[k]
    if (!is.character(after[[col]])) set(after, j = col, value = as.character(after[[col]]))
    set(after, i = which(as.character(after$Run) == ok$Run[k]), j = col, value = ok$new[k])
  }
  ucols <- intersect(c(metadata_unique_columns(), "ScientificName"), names(after))
  kept <- if ("KEEP" %in% names(after)) after[toupper(as.character(KEEP)) != "FALSE" | is.na(KEEP)] else after
  list(fixes = fx[, .(Run, column, old, new, reason, source, confidence, status)], review = review,
       design = str1(out$design), unique_after = !anyDuplicated(kept[, ucols, with = FALSE]), error = "")
}
