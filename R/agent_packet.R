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
#' Backends: \code{mock} (offline: \code{getOption("massiveNGSpipe.agent_mock")}, a function(prompt) returning the
#' JSON text), \code{claude} (\code{claude -p}; with \code{tools: none} it gets no tools, no user settings, hooks,
#' skills or MCP servers and a replaced system prompt, so one call is one model request), \code{codex}
#' (\code{codex exec} in the read-only sandbox; experimental).
#' @param p list from \code{agent_prompt()}
#' @param agent agent config
#' @param out_dir folder for prompt.md, response.json, stderr.log
#' @param budget_usd cost cap of this call
#' @return list(text = JSON answer or NA, cost_usd, exit, error)
#' @export
agent_backend_run <- function(p, agent, out_dir, budget_usd = agent$limits$max_cost_usd_per_study) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pf <- file.path(out_dir, "prompt.md"); writeLines(p$prompt, pf)
  res <- list(text = NA_character_, cost_usd = 0, exit = 0L, error = "")
  if (agent$backend == "mock") {
    mock <- getOption("massiveNGSpipe.agent_mock")
    if (!is.function(mock)) stop("Mock backend needs options(massiveNGSpipe.agent_mock = function(prompt) <json text>)")
    res$text <- mock(p$prompt)
    writeLines(res$text, file.path(out_dir, "response.json"))
    return(res)
  }
  if (agent$tools != "none") stop("tools: read_cache is not implemented in this prototype")
  schema <- paste(readLines(p$schema, warn = FALSE), collapse = " ")
  outf <- file.path(out_dir, "response_raw.json"); errf <- file.path(out_dir, "stderr.log")
  if (agent$backend == "claude") {
    args <- c("-p", "--model", agent$model, "--output-format", "json", "--tools", shQuote(""),
              "--system-prompt", shQuote(p$system), "--json-schema", shQuote(schema),
              "--max-budget-usd", budget_usd, "--no-session-persistence", "--setting-sources", shQuote(""),
              "--disable-slash-commands", "--strict-mcp-config")
    res$exit <- suppressWarnings(system2("claude", args, stdin = pf, stdout = outf, stderr = errf, timeout = agent$timeout_sec))
    d <- tryCatch(jsonlite::fromJSON(outf, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(d)) { res$error <- "backend returned no JSON"; return(res) }
    res$cost_usd <- if (is.null(d$total_cost_usd)) 0 else d$total_cost_usd
    res$usage <- d$usage
    res$text <- if (!is.null(d$structured_output)) as.character(jsonlite::toJSON(d$structured_output, auto_unbox = TRUE)) else
      if (is.character(d$result)) d$result else NA_character_
    if (isTRUE(d$is_error)) res$error <- paste("backend error:", substr(paste(d$result), 1, 200))
  } else if (agent$backend == "codex") {
    final <- file.path(out_dir, "final.json")
    sys_pf <- file.path(out_dir, "prompt_full.md"); writeLines(c(p$system, "", p$prompt), sys_pf)
    args <- c("-s", "read-only", "exec", "--skip-git-repo-check", "-C", shQuote(out_dir), "-m", agent$model,
              "-c", shQuote(paste0("model_reasoning_effort=\"", agent$effort, "\"")),
              "--output-schema", shQuote(p$schema), "-o", shQuote(final), "-")
    res$exit <- suppressWarnings(system2("codex", args, stdin = sys_pf, stdout = outf, stderr = errf, timeout = agent$timeout_sec))
    if (file.exists(final)) res$text <- paste(readLines(final, warn = FALSE), collapse = "\n") else res$error <- "codex wrote no answer"
  }
  if (!is.na(res$text)) writeLines(res$text, file.path(out_dir, "response.json"))
  res
}

#' Parse and validate an agent answer into a fixes table
#'
#' The answer is untrusted. Each (Run, column) fix gets a status:\cr
#' proposed (passes all checks), review (low confidence, or the evidence words are not in the packet),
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
  fx[confidence == "low" | (nzchar(packet) & !supported), status := "review"]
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
