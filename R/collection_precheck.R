# The release collector and precheck must agree on which study tables it reads.
collection_count_regions <- function() c("mrna", "cds", "leaders", "trailers")

collection_precheck_config <- function(lib_type, data_root) {
  preset <- libtype_short_to_long(lib_type)
  project_name <- c(RFP = "NGS_pipeline", RNA = "NGS_pipeline_RNA",
                    disome = "NGS_pipeline_disome", SSU = "NGS_pipeline_SSU")[[lib_type]]
  project <- file.path(data_root, project_name)
  list(project = project, complete_metadata = catalog_file("FINAL_LIST.csv", project),
       mode = "online", preset = preset,
       config = c(bam = file.path(data_root, "processed_data"),
                  exp = file.path(data_root, "ORFik_experiments_local"),
                  ref = file.path(data_root, "references")),
       flag = pipeline_flags(project, preset = preset, create_dirs = FALSE))
}

#' Validate study inputs before a collection step
#'
#' Uses the local FINAL_LIST KEEP rows as the expected Run inventory. Flags are
#' study-level and are reported for each expected Run. OFST checks read FST
#' metadata and the final score block. Count and coverage headers are checked
#' for every input. For up to 20 studies all studies are sampled. Larger inputs
#' sample every fifth study. The sample decodes one coverage file and one count
#' region per mapper, rotating the region by study. Unsampled payload corruption
#' and count-label mismatches can remain.
#'
#' @param inputs Experiment names, a data frame with an `experiment` column and
#'   optional `organism` column, or the path to an inputs_snapshot.csv. NULL
#'   selects all curated studies for the given organism(s).
#' @param organism Optional scientific name(s) to select.
#' @param lib_type Pipeline library type, e.g. RFP, RNA, disome or SSU.
#' @param mappers Mapper branches to check (`all` and/or `unique`).
#' @param stop_on_fail Signal a `collection_precheck_failed` error after writing
#'   the report if any row fails. The error carries the table in `result`.
#' @param config Optional existing pipeline config. When NULL, use the standard
#'   online paths under `data_root` without initializing a pipeline.
#' @param data_root Root of the standard online pipeline directories.
#' @param workers Number of parallel study checks on Unix.
#' @param report File for the tab-separated result, or NULL to skip writing it.
#' @param require_bigwig Also require valid bigWig headers for both strands (or
#'   the single unstranded track) for steps that consume per-Run bigWigs.
#' @return A data.table with study, Run, check, status, path and fix_hint.
#'   Attributes `summary`, `selection` and `exclusions` give check totals, the
#'   selected studies and one row per failed study/Run/check/path, respectively.
#' @export
collection_precheck <- function(inputs = NULL, organism = NULL, lib_type = "RFP",
                                mappers = c("all", "unique"), stop_on_fail = TRUE,
                                config = NULL,
                                data_root = Sys.getenv("MNGSP_DATA_ROOT", "~/livemount/Bio_data"),
                                workers = 4L, report = "precheck.tsv", require_bigwig = FALSE) {
  lib_type <- match.arg(libtype_long_to_short(lib_type), c("RFP", "RNA", "disome", "SSU"))
  mappers <- match.arg(mappers, c("all", "unique"), several.ok = TRUE)
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L, workers == as.integer(workers))
  if (is.null(config)) config <- collection_precheck_config(lib_type, path.expand(data_root))
  if (!identical(libtype_long_to_short(config$preset), lib_type) || !"pcounts" %in% names(config$flag))
    stop("Use a pipeline config for ", lib_type, " with all stage flags configured through pcounts")
  final_path <- path.expand(config$complete_metadata)
  final <- precheck_read_columns(final_path, c("study_accession", "ScientificName", "Run", "KEEP"),
                                  c("CONDITION", "LIBRARYTYPE"))
  if ("LIBRARYTYPE" %in% names(final)) final <- final[libtype_long_to_short(LIBRARYTYPE) == lib_type]
  suffix <- if (lib_type == "RFP") "" else paste0("_", libtype_short_to_long(lib_type))
  final[, experiment := paste0(study_accession, "-", reference_folder_name(ScientificName), suffix)]
  keep <- final[toupper(KEEP) == "TRUE" & !is.na(Run) & nzchar(Run)]

  selection <- if (is.null(inputs)) {
    if (!length(organism)) stop("Supply an organism, experiment list or inputs snapshot")
    unique(keep[, .(experiment, organism = ScientificName)])
  } else if (is.data.frame(inputs)) {
    copy(as.data.table(inputs))
  } else if (length(inputs) == 1L && grepl("\\.csv$", inputs, ignore.case = TRUE)) {
    fread(path.expand(inputs), colClasses = "character")
  } else {
    data.table(experiment = as.character(inputs))
  }
  if (!"experiment" %in% names(selection)) stop("Inputs require an experiment column")
  if (!"organism" %in% names(selection))
    selection[, organism := final$ScientificName[match(experiment, final$experiment)]]
  if (length(organism)) {
    requested <- reference_folder_name(organism)
    selected <- reference_folder_name(selection$organism)
    missing <- setdiff(requested, selected)
    if (length(missing)) stop("No matching inputs for: ", paste(missing, collapse = ", "))
    selection <- selection[selected %in% requested]
  }
  selection <- unique(selection[, intersect(c("experiment", "organism", "pool_all"), names(selection)), with = FALSE])
  if (!nrow(selection) || anyNA(selection$experiment) || anyDuplicated(selection$experiment) ||
      any(!grepl("^[[:alnum:]_][[:alnum:]_. -]*$", selection$experiment)))
    stop("Inputs must contain a nonempty selection with one row per valid experiment name")
  # Runs left out by an input overlay (off by default, ?input_overlay_build): exactly these are not expected
  selection <- selection[experiment %in% overlay_keep_studies(experiment)]
  if (!nrow(selection)) stop("The input overlay excludes every selected study")
  keep <- keep[!overlay_excluded(), on = c("experiment", "Run")]
  setkey(keep, experiment)
  expected <- lapply(selection$experiment, function(study) keep[.(study), nomatch = NULL])

  # Reuse the freshness gate's sources and CONDITION comparison. The all-species
  # experiment CSV can legitimately lag until after swap, so it is not an input here.
  catalogs <- c(done_metadata = done_samples_metadata_path(config),
                done_metadata_extended = catalog_file("metadata_done_samples_extended.csv", config$project))
  if (lib_type == "RFP")
    catalogs <- c(catalogs, shifts_per_sample = catalog_file("shifts_per_sample.csv", config$project,
      file.path(config$config[["bam"]], "all_samples-all_species", "shifts_per_sample.csv")))
  catalog <- lapply(catalogs, function(path) tryCatch(
    {
      is_shifts <- endsWith(path, "/shifts_per_sample.csv")
      required <- c("Run", if (is_shifts) c("fraction", "offsets_start"))
      data <- precheck_read_columns(path, required, "CONDITION")
      if (is_shifts)
        data <- data[!is.na(fraction) & nzchar(fraction) & !is.na(offsets_start) & nzchar(offsets_start)]
      data
    }, error = identity))

  check_study <- function(i) {
    row <- selection[i]
    sample_payloads <- nrow(selection) <= 20L || (i - 1L) %% 5L == 0L
    tryCatch(precheck_study(row, expected[[i]], lib_type, mappers, config, catalogs, catalog,
                            i, require_bigwig, sample_payloads),
             error = function(e) precheck_rows(row$experiment, expected[[i]]$Run, "study_validation", FALSE,
                                              file.path(config$config[["exp"]], paste0(row$experiment, ".csv")),
                                              conditionMessage(e)))
  }
  old_fst_threads <- fst::threads_fst(1L)
  on.exit(fst::threads_fst(old_fst_threads), add = TRUE)
  indices <- seq_len(nrow(selection))
  checked <- if (workers > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(indices, check_study, mc.cores = min(workers, length(indices)))
  } else lapply(indices, check_study)
  for (i in indices) {
    if (!is.data.table(checked[[i]]))
      checked[[i]] <- precheck_rows(selection$experiment[i], expected[[i]]$Run, "study_validation", FALSE,
                                    config$config[["exp"]], "Precheck worker failed. Retry with fewer workers.")
  }
  result <- rbindlist(checked)
  all_runs <- unlist(lapply(expected, function(x) unique(x$Run)), use.names = FALSE)
  duplicate_runs <- unique(all_runs[duplicated(all_runs)])
  if (length(duplicate_runs)) {
    overlaps <- keep[experiment %in% selection$experiment & Run %in% duplicate_runs, .(experiment, Run)]
    result <- rbind(result, precheck_rows(overlaps$experiment, overlaps$Run, "run_unique_across_studies", FALSE,
                                          final_path, "Resolve the Run assigned to multiple studies in FINAL_LIST."))
  }
  summary <- result[, .(passed = sum(status == "PASS"), failed = sum(status == "FAIL")), by = check]
  setorder(summary, check)
  exclusions <- unique(result[status == "FAIL", .(study, Run, check, path, reason = fix_hint)])
  setattr(result, "summary", summary)
  setattr(result, "selection", selection)
  setattr(result, "exclusions", exclusions)
  if (!is.null(report)) fwrite(result, report, sep = "\t")
  if (stop_on_fail && nrow(exclusions)) {
    detail <- paste0(length(unique(exclusions$study)), " study/studies failed collection precheck",
                     if (!is.null(report)) paste0(". See ", report))
    stop(structure(list(message = detail, call = NULL, result = result),
                   class = c("collection_precheck_failed", "error", "condition")))
  }
  result
}

precheck_read_columns <- function(path, required, optional = character()) {
  path <- path.expand(path)
  header <- names(fread(path, nrows = 0L, showProgress = FALSE))
  if (!all(required %in% header)) stop("Missing required columns in ", path)
  fread(path, select = intersect(c(required, optional), header), colClasses = "character", showProgress = FALSE)
}

precheck_rows <- function(study, runs, check, pass, path, hint) {
  if (!length(runs)) runs <- NA_character_
  data.table(study = study, Run = runs, check = check, status = ifelse(pass, "PASS", "FAIL"),
             path = path, fix_hint = ifelse(pass, "", hint))
}

precheck_local_path <- function(paths, root) {
  # Check the final component of symlinks too. Nonexistent files are checked by
  # the individual product test, after rejecting their literal foreign paths.
  paths <- path.expand(paths)
  root <- sub("/+$", "", normalizePath(path.expand(root), mustWork = FALSE))
  canonical <- normalizePath(paths, mustWork = FALSE)
  valen <- "(^|/)valen([/_-]|$)"
  !is.na(paths) & startsWith(paths, "/") & !grepl("(^|/)\\.\\.(/|$)", paths) &
    !grepl(valen, paths, ignore.case = TRUE) & !grepl(valen, canonical, ignore.case = TRUE) &
    (canonical == root | startsWith(canonical, paste0(root, "/")))
}

precheck_nonempty <- function(paths) {
  info <- file.info(paths, extra_cols = FALSE)
  !is.na(info$size) & !info$isdir & info$size > 0 & file.access(paths, 4L) == 0L
}

precheck_header <- function(path, type) {
  if (type == "serialized" && grepl("rds$", path)) {
    infoRDS(path)
    return(TRUE)
  }
  con <- file(path, "rb")
  on.exit(close(con))
  if (type == "bigwig") {
    header <- readBin(con, "raw", n = 64L)
    magic <- as.raw(c(0x26, 0xfc, 0x8f, 0x88))
    return(length(header) == 64L && (identical(header[1:4], magic) || identical(header[1:4], rev(magic))))
  }
  # qs2 object header. ORFik's .qs and .covqs loader uses qs2::qs_read.
  header <- readBin(con, "raw", n = 24L)
  length(header) == 24L && identical(header[1:4], as.raw(c(0x0b, 0x0e, 0x0a, 0xc1)))
}

precheck_probe <- function(expr) {
  tryCatch(if (isTRUE(force(expr))) "" else "Invalid file header or content.",
           error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
}

precheck_ofst <- function(path) {
  meta <- fst::metadata_fst(path)
  columns <- c("seqnames", "start", "strand", "score")
  if (!all(columns %in% meta$columnNames) || meta$nrOfRows < 1) return(FALSE)
  # The score is the last stored column of pipeline OFSTs. Reading its
  # final row decodes that block without random reads of every other column.
  last <- fst::read_fst(path, columns = "score", from = meta$nrOfRows, to = meta$nrOfRows)
  nrow(last) == 1L && is.numeric(last$score) && is.finite(last$score)
}

precheck_first_file <- function(candidates) {
  chosen <- candidates[[1L]]
  for (candidate in rev(candidates)) {
    hit <- file.exists(candidate)
    chosen[hit] <- candidate[hit]
  }
  chosen
}

precheck_study <- function(input, keep, lib_type, mappers, config, catalogs, catalog, index, bigwig, sample_payloads) {
  study <- input$experiment
  runs <- unique(keep$Run)
  studies_root <- path.expand(config$config[["bam"]])
  study_root <- gsub("/+", "/", dirExp(study, "processed", config = config$config))
  exp_root <- path.expand(config$config[["exp"]])
  csv <- overlay_csv(study, file.path(exp_root, paste0(study, ".csv")))
  filtered <- !is.null(input_overlay_dir()) && startsWith(csv, paste0(input_overlay_dir(), "/"))
  overlay_root <- if (filtered) file.path(input_overlay_dir(), "studies", study)
  checks <- list()
  add <- function(check, pass, path, hint, ids = runs) {
    checks[[length(checks) + 1L]] <<- precheck_rows(study, ids, check, pass, path, hint)
  }
  for (step in names(config$flag)) {
    done <- step_is_done(config, step, study)
    if (step == "contam" && "aligned" %in% names(config$flag)) done <- done || step_is_done(config, "aligned", study)
    add(paste0("flag:", step), done, file.path(config$flag[[step]], paste0(study, ".rds")),
        paste("Resume the pipeline at", step, "and verify completion."))
  }
  accession_ok <- length(runs) > 0L && !anyDuplicated(keep$Run) && !is.na(input$organism) &&
    all(reference_folder_name(keep$ScientificName) == reference_folder_name(input$organism))
  add("keep_inventory", accession_ok, config$complete_metadata, "Check study, organism and unique KEEP Runs in FINAL_LIST.")
  if ("pool_all" %in% names(input))
    add("path:pool", precheck_local_path(input$pool_all, study_root), input$pool_all, "Use the local study pool in the snapshot.")
  for (check in names(catalogs)) {
    data <- catalog[[check]]
    covered <- rep(FALSE, max(1L, length(runs)))
    if (!inherits(data, "error") && length(runs)) {
      covered <- runs %in% data$Run
      if (check != "shifts_per_sample" && "CONDITION" %in% names(keep) && "CONDITION" %in% names(data)) {
        a <- keep$CONDITION[match(runs, keep$Run)]
        b <- data$CONDITION[match(runs, data$Run)]
        covered <- covered & (is.na(a) | is.na(b) | a == b)
      }
    }
    hint <- if (check == "shifts_per_sample") "Refresh the local shifts_per_sample catalog from completed studies." else
      "Refresh done-sample metadata for missing Runs or CONDITION mismatches with FINAL_LIST."
    if (inherits(data, "error")) hint <- paste(hint, conditionMessage(data))
    add(check, covered, catalogs[[check]], hint)
  }

  csv_local <- (filtered || precheck_local_path(csv, exp_root)) && precheck_local_path(study_root, studies_root)
  add("path:experiment", csv_local, csv, "Restore local experiment and study paths under the configured roots.")
  df <- if (csv_local && precheck_nonempty(csv)) tryCatch(
    ORFik::read.experiment(csv, in.dir = dirname(csv), validate = FALSE, output.env = new.env()), error = identity) else NULL
  csv_ok <- methods::is(df, "experiment") && nrow(df) > 0L
  add("experiment_csv", csv_ok, csv, paste("Recreate the readable study experiment CSV.",
      if (inherits(df, "error")) conditionMessage(df) else ""))
  if (!csv_ok) return(rbindlist(checks))

  ids <- as.character(ORFik::runIDs(df))
  seen <- unique(c(runs, ids))
  actual <- table(ids)
  add("experiment_runs", !is.na(seen) & nzchar(seen) & seen %in% runs & seen %in% names(actual)[actual == 1L],
      csv, "Regenerate the CSV with exactly one row per current KEEP Run.", seen)
  headers_ok <- identical(as.character(ORFik::name(df)), study) &&
    identical(as.character(ORFik::libraryTypes(df)), lib_type) &&
    isTRUE(reference_folder_name(ORFik::organism(df)) == reference_folder_name(input$organism))
  add("experiment_identity", headers_ok, csv, "Correct name, organism or library type in the experiment CSV.")
  ref <- c(df@txdb, df@fafile)
  add("path:reference", all(precheck_local_path(ref, config$config[["ref"]]) & precheck_nonempty(ref)),
      paste(ref, collapse = " | "), "Use readable local annotation and FASTA paths in the experiment header.")
  raw_local <- precheck_local_path(df$filepath, study_root)
  add("path:library", raw_local, df$filepath, "Restore the library paths to this local study folder.", ids)
  if ("reverse" %in% names(df)) {
    reverse <- !is.na(df$reverse) & nzchar(df$reverse)
    reverse_local <- precheck_local_path(df$reverse[reverse], study_root)
    if (any(reverse)) add("path:reverse_library", reverse_local, df$reverse[reverse],
                          "Restore the reverse library paths to this local study folder.", ids[reverse])
    raw_local[reverse] <- raw_local[reverse] & reverse_local
  }
  result_path <- ORFik::resFolder(df)
  result_ok <- precheck_local_path(result_path, study_root)
  add("path:results", result_ok, result_path, "Set the experiment result folder inside this local study.")
  if (!all(raw_local) || !result_ok || !headers_ok) return(rbindlist(checks))

  product <- function(paths, check, type, ids, hint) {
    local <- precheck_local_path(paths, study_root)
    if (filtered) local <- local | precheck_local_path(paths, overlay_root)
    present <- local & precheck_nonempty(paths)
    problems <- ifelse(local, "Missing, unreadable or empty file.", "Foreign path or symlink target.")
    problems[present] <- vapply(paths[present], function(path) precheck_probe(
      if (type == "ofst") precheck_ofst(path) else precheck_header(path, type)), character(1))
    add(check, !nzchar(problems), paths, paste(hint, problems), ids)
    !nzchar(problems)
  }
  stem <- tools::file_path_sans_ext(basename(df$filepath))
  for (mapper in mappers) {
    d <- df
    uniqueMappers(d) <- mapper == "unique"
    branch <- ORFik::libFolder(d, mode = "all")
    shifted <- lib_type == "RFP"
    stems <- if (shifted) list(paste0(stem, "_pshifted"), stem) else list(stem)
    ofst <- precheck_first_file(lapply(stems, function(s) file.path(branch, if (shifted) "pshifted" else "ofst", paste0(s, ".ofst"))))
    product(ofst, paste0(if (shifted) "pshifted_ofst:" else "ofst:", mapper), "ofst", ids,
            "Finish or regenerate pipeline OFST output.")
    cov_candidates <- function(stems) unlist(lapply(c("covqs", "covrds"), function(ext)
      lapply(stems, function(s) file.path(branch, "cov_RLE", paste0(s, ".", ext)))), recursive = FALSE)
    cov <- precheck_first_file(cov_candidates(stems))
    cov_hint <- "Regenerate covRle with the pipeline conversion stage."
    cov_ok <- product(cov, paste0("covRle:", mapper), "serialized", ids, cov_hint)
    if (shifted) {
      # MegaFST and motif processing prefer opposite suffix orders. Audit both
      # selected files where both conventions exist in the same study.
      megafst_cov <- precheck_first_file(cov_candidates(rev(stems)))
      different <- file.exists(megafst_cov) & megafst_cov != cov
      if (any(different)) product(megafst_cov[different], paste0("covRle_megafst:", mapper),
                                  "serialized", ids[different], cov_hint)
    }
    good <- which(cov_ok)
    if (sample_payloads && length(good)) {
      j <- good[(index - 1L) %% length(good) + 1L]
      problem <- precheck_probe({
        x <- ORFik::read_RDSQS(cov[j], nthread = 1L)
        (methods::is(x, "covRle") || methods::is(x, "RleList")) && length(x) > 0L
      })
      add(paste0("covRle_load:", mapper), !nzchar(problem), cov[j], paste("Regenerate covRle.", problem), ids[j])
    }
    if (bigwig) {
      big_paths <- lapply(stems, function(s) file.path(branch, "bigwig", s))
      single <- precheck_first_file(lapply(big_paths, paste0, ".bigWig"))
      first <- ifelse(file.exists(single), single, paste0(big_paths[[1L]], "_forward.bigWig"))
      for (stem_path in rev(big_paths)) {
        paired <- file.exists(paste0(stem_path, "_forward.bigWig")) & file.exists(paste0(stem_path, "_reverse.bigWig"))
        first[paired] <- paste0(stem_path[paired], "_forward.bigWig")
      }
      has_pair <- grepl("_forward\\.bigWig$", first)
      reverse <- sub("_forward\\.bigWig$", "_reverse.bigWig", first[has_pair])
      product(c(first, reverse), paste0("bigwig:", mapper), "bigwig", c(ids, ids[has_pair]), "Regenerate bigWigs for this mapper.")
    }
    if (shifted) {
      tables <- file.path(dirname(ofst), "shifting_table.rds")
      for (table_path in unique(tables)) {
        j <- which(tables == table_path)
        marker <- pshift_pass_marker_path(dirname(table_path))
        add(paste0("pshift_in_progress:", mapper), !file.exists(marker), marker, "Finish or recover the interrupted P-shift pass.", ids[j])
        problem <- ""
        tab <- tryCatch({
          if (!precheck_local_path(table_path, study_root)) stop("Foreign path or symlink target.")
          x <- readRDS(table_path)
          if (!is.list(x) || !length(x) || is.null(names(x))) stop("Missing named shift entries.")
          if (!all(precheck_local_path(names(x), study_root))) stop("Foreign path in shift table keys.")
          x
        }, error = function(e) { problem <<- conditionMessage(e); NULL })
        keys <- tools::file_path_sans_ext(basename(names(tab)))
        matched <- match(stem[j], keys)
        valid <- vapply(matched, function(k) !is.na(k) && sum(keys == keys[k]) == 1L &&
                          is.data.frame(tab[[k]]) && nrow(tab[[k]]) > 0L &&
                          all(c("fraction", "offsets_start") %in% names(tab[[k]])) &&
                          any(stats::complete.cases(tab[[k]][, c("fraction", "offsets_start")])), logical(1))
        add(paste0("shifting_table:", mapper), valid, table_path,
            paste("Restore the local shift-table rows for this mapper and Run.", problem), ids[j])
      }
    }
    if (filtered) d@resultFolder <- overlay_branch(input_overlay_dir(), study, mapper)
    qc <- sub("/+$", "", ORFik::QCfolder(d))
    regions <- collection_count_regions()
    sampled_region <- regions[(index - 1L) %% length(regions) + 1L]
    for (region in regions) {
      check <- paste("count_table", mapper, region, sep = ":")
      # Let ORFik resolve .qs/.rds and reject ambiguous paths as the collector does.
      count <- tryCatch(suppressMessages(getFromNamespace("countTablePath", "ORFik")(d, region)), error = identity)
      if (inherits(count, "error") || length(count) != 1L) {
        add(check, FALSE, file.path(qc, paste0("countTable_", region, ".qs")),
            "Generate one unambiguous count table for the region with the pcounts stage.", ids)
        next
      }
      path <- gsub("/+", "/", as.character(count))
      ok <- product(path, check, "serialized", ids, "Regenerate this region with the pcounts stage.")
      if (ok && sample_payloads && region == sampled_region) {
        problem <- precheck_probe({
          se <- ORFik::read_RDSQS(path, nthread = 1L)
          # an annotation without UTRs (many bacteria) has valid leader and trailer tables without rows
          if (!methods::is(se, "SummarizedExperiment") || (nrow(se) < 1L && !region %in% c("leaders", "trailers")))
            stop("Expected a nonempty SummarizedExperiment.")
          if (ncol(se) != nrow(d)) se <- getFromNamespace("subset_count_table", "ORFik")(se, d)
          check_counts_match_labels(se, ORFik::bamVarName(d), study)
          drop_counts_run_key(se, ids, study)
          TRUE
        })
        add(paste("count_load", mapper, region, sep = ":"), !nzchar(problem), path,
            paste("Refresh study count labels or rerun pcounts.", problem), ids)
      }
    }
  }
  rbindlist(checks)
}
