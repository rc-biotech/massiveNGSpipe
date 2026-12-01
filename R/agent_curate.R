#' Agent curation of study metadata (opt-in; called by \code{curate_metadata(agent = TRUE)})
#'
#' Checks the labels of the given studies with an agent and returns a reviewable fixes table. It never writes a
#' sheet, a FINAL list or Google: apply accepted fixes with \code{\link{sheet_apply_fixes}} (dry run first).\cr
#' Flow per study: rows of the sheet (the regex draft or the curated labels) -> fill the study cache
#' (\code{\link{agent_cache_fill}}) -> compact packet (\code{\link{agent_packet_build}}) -> one agent call per
#' \code{limits$max_runs_per_call} runs (\code{\link{agent_backend_run}}) -> validated fixes
#' (\code{\link{agent_output_validate}}) -> \code{fixes.csv}, \code{review.csv}, \code{report.md} in the session
#' folder. The session stops calling agents when \code{limits$max_cost_usd_per_session} is reached.\cr
#' Requires an agent config file (\code{\link{agent_config_path}}) with \code{enabled: true}; local (private)
#' projects additionally need \code{private$allow_local_mode: true}.
#' @param accessions study accessions as in the sheet column \code{BioProject} (or \code{study_accession})
#' @param config list from \code{pipeline_config()}
#' @param mode "review" (labels are curated, propose corrections) or "fill" (labels are a draft, propose values)
#' @param sheet data.table of sheet rows; default the local \code{config$temp_metadata} (no Google access)
#' @param agent agent config, default read from \code{config$agent_config}
#' @param session name of the output folder below \code{agent$output_dir}
#' @param dry_run logical, default FALSE. TRUE: build cache and packets, call no agent (shows the packet sizes)
#' @return list(fixes, review, summary, dir)
#' @keywords internal
metadata_curate <- function(accessions, config, mode = c("review", "fill"), sheet = NULL, agent = NULL,
                            session = format(Sys.time(), "%Y%m%d_%H%M%S", tz = "UTC"), dry_run = FALSE) {
  mode <- match.arg(mode)
  if (is.null(agent)) {
    if (is.null(config$agent_config)) stop("Agent curation is not configured: no agent config file (see agent_config_path())")
    agent <- agent_config_read(config$agent_config, config$project)
  }
  if (!isTRUE(agent$enabled)) stop("Agent curation is switched off (enabled: false in ", agent$file, ")")
  if (identical(config$mode, "local")) {
    if (!isTRUE(agent$private$allow_local_mode))
      stop("Local (private) projects are not sent to an agent unless private$allow_local_mode is true")
    study_store_check_private(agent$cache$dir, config)
  }
  if (!is.null(config$study_store) && !identical(config$mode, "local")) agent$cache$dir <- config$study_store
  accessions <- unique(trimws(accessions))
  if (length(accessions) > agent$limits$max_studies_per_session)
    stop(length(accessions), " studies exceed limits$max_studies_per_session (", agent$limits$max_studies_per_session, ")")
  if (is.null(sheet)) sheet <- fread(config$temp_metadata, colClasses = "character")
  sheet <- as.data.table(sheet)
  in_study <- function(acc) Reduce(`|`, lapply(intersect(c("BioProject", "study_accession"), names(sheet)),
                                              function(k) !is.na(sheet[[k]]) & sheet[[k]] == acc))
  out_dir <- file.path(agent$output_dir, session); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  spent <- 0
  one <- function(acc) {
    rows <- sheet[in_study(acc)]
    s <- data.table(study = acc, runs = nrow(rows), calls = 0L, packet_chars = 0L, cost_usd = 0, fixes = 0L,
                    proposed = 0L, review_questions = 0L, unique_after = NA, error = "")
    if (!nrow(rows)) { s$error <- "no rows in sheet"; return(list(summary = s)) }
    sdir <- agent_cache_fill(acc, agent)
    ext_dec <- file.path(agent$extensions, "decisions", paste0(acc, ".md"))
    decisions <- unlist(lapply(ext_dec[file.exists(ext_dec)], readLines, warn = FALSE))
    chunks <- split(seq_len(nrow(rows)), ceiling(seq_len(nrow(rows)) / agent$limits$max_runs_per_call))
    fixes <- list(); review <- list()
    for (ci in seq_along(chunks)) {
      part <- rows[chunks[[ci]]]
      packet <- agent_packet_build(part, sdir, agent, decisions)
      cdir <- file.path(out_dir, acc, if (length(chunks) > 1) paste0("part", ci) else ".")
      dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
      writeLines(packet, file.path(cdir, "packet.md"))
      s$packet_chars <- s$packet_chars + nchar(packet)
      if (dry_run) next
      if (spent + s$cost_usd >= agent$limits$max_cost_usd_per_session) { s$error <- "session cost limit reached"; break }
      r <- agent_backend_run(agent_prompt(packet, agent, mode), agent, cdir,
                             budget_usd = agent$limits$max_cost_usd_per_study / length(chunks))
      s$calls <- s$calls + 1L; s$cost_usd <- s$cost_usd + r$cost_usd
      v <- agent_output_validate(r$text, part, packet)
      if (nzchar(v$error) || nzchar(r$error)) s$error <- trimws(paste(s$error, r$error, v$error))
      fixes[[ci]] <- v$fixes; review[[ci]] <- v$review
      s$unique_after <- if (is.na(s$unique_after)) v$unique_after else s$unique_after && v$unique_after
    }
    fixes <- rbindlist(fixes, fill = TRUE); review <- rbindlist(review, fill = TRUE)
    if (nrow(fixes)) fixes[, study := acc]
    if (nrow(review)) review[, study := acc]
    s$fixes <- nrow(fixes); s$proposed <- if (nrow(fixes)) sum(fixes$status == "proposed") else 0L
    s$review_questions <- nrow(review)
    list(summary = s, fixes = fixes, review = review)
  }
  res <- list()
  for (acc in accessions) {            # serial here; limits$max_parallel is for the job-queue runner (see DESIGN)
    res[[acc]] <- one(acc)
    spent <- spent + res[[acc]]$summary$cost_usd
  }
  fixes <- rbindlist(lapply(res, `[[`, "fixes"), fill = TRUE)
  review <- rbindlist(lapply(res, `[[`, "review"), fill = TRUE)
  summary <- rbindlist(lapply(res, `[[`, "summary"))
  if (!ncol(fixes)) fixes <- data.table(Run = character(), column = character(), old = character(), new = character(),
                                        reason = character(), source = character(), confidence = character(),
                                        status = character(), study = character())
  if (!ncol(review)) review <- data.table(Run = character(), question = character(), evidence = character(), study = character())
  fwrite(fixes, file.path(out_dir, "fixes.csv")); fwrite(review, file.path(out_dir, "review.csv"))
  fwrite(summary, file.path(out_dir, "summary.csv"))
  writeLines(c(paste0("# Agent curation session ", session, " (", mode, ", backend ", agent$backend, " ", agent$model, ")"),
               paste0("Studies: ", nrow(summary), "; agent calls: ", sum(summary$calls), "; cost USD: ", round(sum(summary$cost_usd), 3)),
               paste0("Fixes: ", nrow(fixes), if (nrow(fixes)) paste0(" (", paste(names(table(fixes$status)), table(fixes$status), collapse = ", "), ")")),
               "Nothing was written to a sheet. Review fixes.csv, then apply the accepted rows (status proposed) with",
               "sheet_apply_fixes(fixes, dry_run = TRUE) and, with permission for the sheet, dry_run = FALSE."),
             file.path(out_dir, "report.md"))
  list(fixes = fixes, review = review, summary = summary, dir = out_dir)
}

#' Score agent fixes against curated labels (gold set)
#'
#' For evaluation: \code{draft} are the rows given to the agent (e.g. curated rows with the label columns blanked),
#' \code{gold} the curated rows. Applies the fixes (status in \code{use}) to the draft and compares cell by cell,
#' ignoring case and punctuation.
#' @param fixes fixes table
#' @param draft,gold data.tables with Run and the label columns
#' @param columns columns to score
#' @param use statuses that count as the agent's answer
#' @return data.table per column: cells, gold_filled, correct, wrong, missed, extra (agent filled, gold empty), agree
#' @export
agent_score <- function(fixes, draft, gold, columns = setdiff(agent_label_columns(), c("KEEP", "COMMENT", "LIBRARYTYPE")),
                        use = c("proposed", "review", "needs_data_verification")) {
  norm <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; tolower(gsub("[^A-Za-z0-9]", "", x)) }
  draft <- copy(as.data.table(draft)); gold <- as.data.table(gold)[match(draft$Run, Run)]
  fx <- as.data.table(fixes)[status %in% use & column %in% columns]
  for (col in columns) set(draft, j = col, value = { x <- as.character(draft[[col]]); x[is.na(x)] <- ""; x })
  for (k in seq_len(nrow(fx))) set(draft, i = which(draft$Run == fx$Run[k]), j = fx$column[k], value = fx$new[k])
  rbindlist(lapply(columns, function(col) {
    a <- norm(draft[[col]]); g <- norm(gold[[col]])
    data.table(column = col, cells = length(g), gold_filled = sum(g != ""), correct = sum(g != "" & a == g),
               wrong = sum(g != "" & a != "" & a != g), missed = sum(g != "" & a == ""), extra = sum(g == "" & a != ""),
               agree = round(mean(a == g), 3))
  }))
}
