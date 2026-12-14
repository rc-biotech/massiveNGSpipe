#' Report summary of current progress
#'
#' How many studies have finished etc
#' @inheritParams run_pipeline
#' @param show_stats logical, default FALSE, if TRUE output trim/alignment stats
#' + plots, FALSE if you only want progress report and save some time.
#' @param show_done logical, default TRUE. If FALSE, display only status
#' of projects that are not done. Stats will still show for all.
#' @param status_plot plot an  interactive plot of total status
#' @param return_progress_vector logical, default FALSE. If true,
#' return integer of current flag step per experiment, set
#' named_progress_vector to TRUE, to get experiment names as names.
#' @param check_merged_org logical, default FALSE. Check status for merged organisms file
#' relative to pipeline.
#' @param named_progress_vector logical, default FALSE. Add experiment names as names
#' to progress_vector if returned, ignored otherwise.
#' @param system_usage_stats logical, default TRUE. Show system usage stats.
#' @param show_status_per_exp logical, default TRUE.
#'  Show a message per experiment with progression status.
#' @return invisible(NULL) / or progress vector
#' @importFrom plotly plot_ly layout
#' @export
progress_report <- function(pipelines, config,
                            show_status_per_exp = TRUE,
                            show_done = TRUE, status_plot = FALSE,
                            show_stats = FALSE,
                            return_progress_vector = FALSE,
                            check_merged_org = FALSE,
                            named_progress_vector = FALSE,
                            system_usage_stats = TRUE) {
  message("- Progress report:")

  status_per_study_list <- status_per_study(pipelines, config,
                                            show_status_per_exp, show_done,
                                            show_stats)
  progress_index <- status_per_study_list$progress_index
  n_bioprojects <- status_per_study_list$n_bioprojects
  if (check_merged_org) {
    organism_report(status_per_study_list$all_organism, config, progress_index)
  }
  if (system_usage_stats) {
    get_system_usage(detect_drive(path.expand(config$config["ref"])),
                     one_liner = TRUE)
  }
  cat(status_per_study_list$message, "\n")

  ret <- invisible(NULL)
  if (return_progress_vector) {
    ret <- progress_index
    if (named_progress_vector) {
      names(ret) <- pipelines_names(pipelines)
    }
  }
  if (status_plot) {
    ret <- status_plot(status_per_study_list)
  }
  if (show_stats) {
    save_report(status_per_study_list)
  } else return(ret)
}

#' Get running processes
#'
#' Nice to get an overview or kill a processes group by pgid
#' @param pgid_subset numeric, default NULL, else subset to process group
#' @param fields "pid,pgid,user,pcpu,pmem,nice,priority,time,command"
#' @param as.data.table logical, default T If FALSE, capture as character vector, else
#' convert to data.table.
#' @return either NULL or captured output
#' @export
get_running_processes <- function(pgid_subset = NULL,
                                  as.data.table = TRUE,
                                  fields = "pid,pgid,user,pcpu,pmem,nice,priority,time,command") {
  res <- system(paste("ps xo ", fields, "--sort=pcpu,size"), intern = TRUE)
  if (as.data.table) {
    extract_script <- function(x) {
      m <- regexpr("(?<=script~\\+~=~\\+~')[^']+(?=',~\\+~encoding)", x, perl = TRUE)
      out <- ifelse(m > 0, regmatches(x, m), NA_character_)
      basename(out)
    }
    dt <- fread(text = res, header = T, fill = T, sep = " ")
    dt_command <- dt[, 10:ncol(dt), with = F]
    dt_command[, arguments := do.call(paste, c(.SD, sep = " "))]
    dt_command[, Rscript := extract_script(arguments)]
    dt <- dt[, 1:9, with = FALSE]
    command_path <- dt[,9][[1]]
    dt[, COMMAND := gsub(".*/", "", COMMAND)]
    res <- cbind(dt, dt_command[, .(Rscript, arguments)], COMMAND_PATH = command_path)
    res <- res[order(`%CPU`, decreasing = TRUE)]
    if (length(unique(res$USER)) == 1) res[, USER := NULL]
    if (length(unique(res$NI)) == 1) res[, NI := NULL]
    if (length(unique(res$PRI)) == 1) res[, PRI := NULL]
  }
  if (!is.null(pgid_subset)) res <- res[PGID %in% pgid_subset,]
  return(res)
}
#' @inherit get_running_processes
#' @title Call View on get_running_processes
ps <- function(pgid_subset = NULL) View(get_running_processes(pgid_subset))

#' This process's own process group id
#' @return integer, length 1
#' @noRd
get_pgid <- function() as.integer(system("ps -o pgid= -p $$", intern = TRUE))

#' All currently-running process group ids
#'
#' Used to check whether a previous session's recorded pgid
#' (\code{session_info.rds}) is still alive, e.g. by
#' \code{\link{last_session_stil_active}}.
#' @return integer vector of unique pgids currently running on this machine
get_pgid_all <- function() {
  unique(as.integer(get_running_processes()$PGID))
}

#' Write this session's info file (pgid, init_time, status="started")
#' @param config the mNGSp config object, with an active `session_dir`
#' @param pipelines the pipelines list this session is running
#' @return invisible(NULL)
#' @noRd
session_info_save <- function(config, pipelines) {
  if (is.null(config$session_dir)) stop("Can only save session info for active session!")
  info <- list(pipeline_names = names(pipelines),
               pgid = get_pgid(),
               init_time = config$init_time,
               status = "started")

  saveRDS(info, file.path(config$session_dir, "session_info.rds"))
  return(invisible(NULL))
}

#' Read a session's info file
#' @param config a list with a `session_dir` pointing at an existing
#' session directory (does not need to be a full mNGSp config -- callers
#' like `abort_session_when_next_study_done_per_step()` pass a minimal
#' `list(session_dir = ...)`)
#' @return the session info list (see `session_info_save()`)
#' @noRd
session_info_read <- function(config) {
  if (is.null(config$session_dir)) stop("Can only read session info for actived sessions!")
  session_info <- file.path(config$session_dir, "session_info.rds")
  stopifnot(!is.null(config$session_dir) && dir.exists(config$session_dir))
  stopifnot(file.exists(session_info))
  return(readRDS(session_info))
}

#' Read the info file of the `session_index`-th most recent session
#' @param config the mNGSp config object
#' @param session_index integer, 1 = most recent (default)
#' @return the session info list (see `session_info_save()`)
#' @noRd
session_info_read_specific <- function(config, session_index = 1) {
  info <- session_info_table(config)
  if (session_index > nrow(info)) stop("There are ", nrow(info), "session,
                                       you gave index ", session_index)
  return(session_info_read(list(session_dir = info$path[session_index])))
}

#' List a project's session directories, newest first
#' @param config the mNGSp config object
#' @return a data.frame/data.table (see `dir_info()`) with a `path` column,
#' sorted by modification time descending
#' @noRd
session_info_table <- function(config) {
  session_dir <- file.path(config$project, "session_logs")
  info <- dir_info(session_dir)
  info <- info[info$type == "directory",]
  info <- info[order(info$modification_time, decreasing = TRUE),]
  return(info)
}

#' Is the last call to run_pipeline still running / zombie process
#' @param config a pipeline config
#' @return logical, TRUE / FALSE
#' @export
last_session_stil_active <- function(config) {
  session_info_path <- list.files(sort(list.dirs(file.path(config$project, "session_logs")), decreasing = TRUE)[1],
                                  full.names = TRUE)
  if (length(session_info_path) == 0) stop("Last session has no valid info file")
  session_info <- readRDS(session_info_path)

  return(session_info$pgid %in% get_pgid_all())
}

#' Status per study
#' @inheritParams progress_report
#' @return a list structured as: list(done, progress_index, projects,
#'  alignment.stats.all, trimmed.out.all, n_bioprojects,
#'  report_dir = config$project, message, steps, all_organism)
#' @export
status_per_study <- function(pipelines, config, show_status_per_exp, show_done,
                             show_stats) {
  n_bioprojects <- sum(unlist(lapply(pipelines, function(p) length(p$organisms))))
  steps <- names(config[["flag"]])
  negative_message <- steps; names(negative_message) <- steps
  negative_message[c("start","fetch","trim")] <- c("started","downloaded", "trimmed")
  negative_message <- paste(" - Not", negative_message);
  names(negative_message) <- steps
  index <- 1; done <- 0
  progress_index <- projects <- all_organism <- c()
  alignment.stats.all <- trimmed.out.all <- c()
  for (pipeline in pipelines) {
    for (organism in names(pipeline$organisms)) {
      all_organism <- c(all_organism, organism)
      conf <- pipeline$organisms[[organism]]$conf
      project <- conf["exp"]
      projects <- c(projects, project)
      bio.index <- paste0("(", index, "/",n_bioprojects,") ")
      index <- index + 1
      go_to_next <- FALSE
      progress_index_this <- 0
      for (step in steps) {
        if (!step_is_done(config, step, project)) {
          if (show_status_per_exp) message(bio.index, project, negative_message[step])
          go_to_next <- TRUE
          break
        }
        progress_index_this <- progress_index_this + 1
      }
      progress_index <- c(progress_index, progress_index_this)
      if (go_to_next) next
      if (show_done & show_status_per_exp) message(bio.index, project, " - Done")
      if (show_stats) {
        out.aligned <- conf["bam"] #TODO, fix when it works to subset by name!
        trimmed.out <- file.path(out.aligned, "trim")
        alignment.stats <- file.path(out.aligned, "full_process_SINGLE.csv")

        if (!file.exists(alignment.stats))
          alignment.stats <- file.path(out.aligned, "full_process.csv")
        alignment.stats.all <- c(alignment.stats.all, alignment.stats)
        trimmed.out.all <- c(trimmed.out.all, trimmed.out)
      }
      done <- done + 1
    }
  }
  message <- paste(capture.output({
    cat("Number of studies completed\n")
    percentage_done <- round(100*(done / n_bioprojects), 2)
    percentage_done <- paste0(" (", percentage_done, "%)")
    cat(done, " / ", n_bioprojects, percentage_done, "\n")
    print(current_step_table(progress_index, steps))
    last_update_message(config)
  }), collapse = "\n")

  return(list(done = done, progress_index = progress_index,
              projects = projects, alignment.stats.all = alignment.stats.all,
              trimmed.out.all = trimmed.out.all, n_bioprojects = n_bioprojects,
              report_dir = config$project, message= message, steps = names(config$flag),
              all_organism = all_organism))
}

# Resolve within one study, before renaming mate stems or joining adapter data.
# A literal Run (including a local ID ending in _1) wins over any stale mate reports.
resolve_trim_reports <- function(stats, runs) {
  if (!"raw_library" %in% names(stats)) return(stats)
  stems <- stats$raw_library
  ids <- output_run_id(stems, runs)
  # Without metadata, retain distinct local IDs such as sample_1 and sample_2.
  if (is.null(runs)) return(stats[which(stems == ids | !(ids %in% stems))])
  unique_id <- !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
  rows <- which(stems == ids | unique_id)
  out <- stats[rows]
  out[, raw_library := ids[rows]]
  out
}

#' Store total trimming and alignment stats for pipeline
#' @param status_per_study_list a list, the output of \link{status_per_study}
#' @return invisible(NULL)
#' @noRd
save_report <- function(status_per_study_list) {

  alignment.stats.all <- status_per_study_list$alignment.stats.all
  trimmed.out.all <- status_per_study_list$trimmed.out.all
  done <- status_per_study_list$done
  total <- status_per_study_list$n_bioprojects
  report_dir <- status_per_study_list$report_dir
  summary_stats_dir <- file.path(report_dir, "summary_statistics")
  dir.create(summary_stats_dir, showWarnings = FALSE, recursive = TRUE)

  message("- Loading alignment stats for all studies..")
  dt <- pipeline_summary_alignment(alignment.stats.all, summary_stats_dir)

  message("- Loading trimming stats for all studies..")
  valid_path <- file.path(report_dir, "FINAL_LIST.csv")
  valid_runs <- if (file.exists(valid_path)) fread(valid_path, integer64 = "double") else NULL
  dt.trim <- rbindlist(lapply(trimmed.out.all, function(f) {
    dt.trim.single <- try(ORFik::trimming.table(f), silent = TRUE)
    if (is(dt.trim.single, "try-error")) return(data.table())
    resolve_trim_reports(dt.trim.single, valid_runs$Run)
  }), fill = TRUE)

  # Enrich with each study's own adapter_barcode_table.csv (written by
  # pipeline_trim() for RFP libraries, see check_adapter_barcode_quality()
  # in R/pshift_diagnostics.R) -- trimming.table() alone only reports
  # whether reads were trimmed, not WHY a given sample's post-adapter
  # length looks off: a sample with a real but undetected barcode shows
  # up here as barcode_detected == FALSE with an anomalously long
  # mean_length_adapter_filtered relative to its own study's other
  # samples (the adapter itself is still found/removed correctly; only
  # the barcode step is skipped). Columns kept distinct (not renamed into
  # trimming.table()'s own naming) so a missing adapter_barcode_table.csv
  # for an older study just leaves these columns NA, not an error.
  message("- Loading adapter/barcode detection stats for all studies..")
  dt.barcode <- rbindlist(lapply(trimmed.out.all, function(f) {
    bc_path <- file.path(f, "adapter_barcode_table.csv")
    if (!file.exists(bc_path)) return(data.table())
    dt.bc.single <- try(fread(bc_path), silent = TRUE)
    if (is(dt.bc.single, "try-error")) dt.bc.single <- data.table()
    return(dt.bc.single)
  }), fill = TRUE)
  if (nrow(dt.trim) > 0 && nrow(dt.barcode) > 0 && "raw_library" %in% colnames(dt.trim) &&
      "id" %in% colnames(dt.barcode)) {
    dt.barcode <- unique(dt.barcode, by = "id") # one row per Run, in case of any upstream duplication
    dt.trim <- merge(dt.trim, dt.barcode, by.x = "raw_library", by.y = "id", all.x = TRUE, sort = FALSE)
  }

  if (nrow(dt.trim)) {
    trimming_file <- file.path(summary_stats_dir, "raw_trimmed_reads_stats.csv")
    message("-- Saving trimming statistics to: ", trimming_file)
    fwrite(dt.trim, trimming_file)
  }

  if (!is.null(valid_runs)) {
    # dt has no 'sample' column when no alignment stats were found (empty data.table): 'sample' then resolved to
    # base::sample and gsub() failed with "cannot coerce type 'closure' to vector of type 'character'"
    # (rna-strand-rebuild-b1/b2/b3-20261201, after every finished study session).
    dt_temp <- if ("sample" %in% colnames(dt)) dt[output_run_id(dt$sample, valid_runs$Run) %in% valid_runs$Run] else dt
    if (nrow(dt.trim) > 0) {
      if (nrow(dt_temp) > 0) dt <- dt_temp
      dt_temp <- dt.trim[raw_library %in% valid_runs$Run]
      if (nrow(dt_temp) > 0) dt.trim <- dt_temp
    }
  }

  no_tables_made <- (nrow(dt) == 0 & nrow(dt.trim) == 0)
  if (done == 0) {
    cat("Nothing done, Returning without creating summary")
    return(invisible(NULL))
  }
  if (no_tables_made) {
    cat("No tables to plot, Returning without creating summary")
    return(invisible(NULL))
  }
  cat("Number of samples (total)", "\n")
  cat(nrow(dt), "\n")
  cat("-- Total Raw reads (in Billions):", "\n")
  cat(round(sum(dt.trim$raw_reads) / 1e9, 2), "\n")
  cat("-- Total Trimmed reads (in Billions):", "\n")
  cat(round(sum(dt.trim$trim_reads) / 1e9, 2), "\n")
  cat("-- Total mapped reads (in Billions):", "\n")
  cat("Read length distribution: ")
  print(summary(dt.trim$trim_mean_length))

  total_mapped_reads <- if (!is.null(dt$`total mapped reads #-genome`)) {
    dt$`total mapped reads #-genome`
  } else {dt$`total mapped reads #`}
  cat(round(sum(total_mapped_reads) / 1e9, 2), "\n")
  read.dist <- table(dt.trim$trim_mean_length)
  cat("-- Total read length usage (in percentages (bottom))", "\n")
  suppressWarnings(print(round((read.dist / sum(read.dist)) * 100, 1)))

  # Save
  mapping_rate_plot(dt, dt.trim, summary_stats_dir)

  return(invisible(NULL))
}

pipeline_summary_alignment <- function(paths, output_dir) {
  dt <- rbindlist(lapply(paths, function(f) {
    alignment.stats.dt <- try(fread(f, header = TRUE), silent = TRUE)
    if (is(alignment.stats.dt, "try-error")) alignment.stats.dt <- data.table()
    return(alignment.stats.dt)
  }), fill = TRUE)
  if (nrow(dt)) {
    aligned_file <- file.path(output_dir, "aligned_reads_stats.csv")
    message("-- Saving alignment statistics to: ", aligned_file)
    fwrite(dt, aligned_file)
  }
  return(dt)
}

#' How many experiments are at each progress step
#' @param progress_index integer vector, one entry per experiment (see
#' `status_per_study()`'s return value)
#' @param steps character vector of step names, in pipeline order
#' @return a named `table`, labeled `"<step>(<index>)"`, with a final
#' `"complete(<n>)"` bucket for experiments that finished every step
#' @noRd
current_step_table <- function(progress_index, steps) {
  all_flag_steps <- c(steps, "complete")

  tab <- table(progress_index)
  old_index <- names(tab)
  cat("Current steps active: name(flag_index):\n")
  names(tab) <- paste0(all_flag_steps[as.numeric(old_index) + 1], "(", old_index, ")")
  return(tab)
}

#' Mapping rate plot
#'
#' @param dt a data.table of alignment stats
#' @param dt.trim a data.table of trim stats
#' @param report_dir character path to directory
#' @return invisible(NULL)
#' @noRd
#' @import ggplot2 scales
mapping_rate_plot <- function(dt, dt.trim, report_dir) {
  mapping_rates_all <- dt$`total mapped reads %-genome`
  if (is.null(mapping_rates_all)) mapping_rates_all <- dt$`total mapped reads %`
  if (!is.null(mapping_rates_all) & nrow(dt) > 0) {
    dt[, mapping_rates := mapping_rates_all]

    stats_all_libraries_plot(ggplot(dt, aes(x = mapping_rates)),
                             file.path(report_dir, "genome_alignment_rates.png"),
                             xlab = "% mapped reads",
                             title = "Genome alignment rate % (all libraries)")
  }
  if (nrow(dt.trim) > 0) {
    stats_all_libraries_plot(ggplot(dt.trim, aes(x = `% trimmed`)),
                             file.path(report_dir, "trim_rates.png"))
    stats_all_libraries_plot(ggplot(dt.trim, aes(x = `trim_mean_length`)),
                             file.path(report_dir, "read_lengths_processed.png"),
                             xlab = "Read length",
                             title = "Processed read lengths (all libraries)")
  }



  return(invisible(NULL))
}

stats_all_libraries_plot <- function(ggplot, filename, xlab = "% reads removed by trimming",
                                                     n.breaks = 10, title = "Raw reads trimmed out % (all libraries)",
                                                     subtitle = "With flipped box-plot for quantiles",
                                                     ylim = c(0, 0.5), width = 7, height = 5) {
  plot <- ggplot +
    geom_histogram(bins = 20,
                   aes(y = after_stat(width*density))) +
    geom_boxplot(alpha = 0.1, color = "darkblue", outliers = FALSE) +
    ylab("% of libraries") + xlab(xlab) +
    scale_y_continuous(labels = percent_format()) +
    ggtitle(title, subtitle) +
    coord_cartesian(ylim = ylim) + theme_classic()
  if (!is.null(n.breaks)) {
    plot <- plot + scale_x_continuous(n.breaks = n.breaks)
  }
  plot(plot)
  ggsave(filename = filename, plot, width = width, height = height)
}

#' Status plot of pipeline
#'
#' Given all studies, report how far they have come as a heatmap (y-axis
#' is steps, x-axis is studies)
status_plot <- function(status_per_study_list, show_done = TRUE) {

  steps <- status_per_study_list$steps
  progress_index <- status_per_study_list$progress_index
  projects <- status_per_study_list$projects
  n_bioprojects <- status_per_study_list$n_bioprojects
  done <- status_per_study_list$done
  is_not_done <- progress_index != length(steps)
  if (!show_done & any(is_not_done)) {
    projects <- projects[is_not_done]
    progress_index <- progress_index[is_not_done]
  }

  status_matrix <- lapply(seq(length(steps)) - 1, function(x) as.data.table(matrix(as.integer(x <= progress_index), nrow = 1, byrow = TRUE)))
  status_matrix <- as.matrix(rbindlist(status_matrix))
  order <- order(colSums(status_matrix))
  z <- status_matrix[,order, drop = FALSE]
  x <- factor(projects[order], ordered = TRUE)
  y <- factor(steps, ordered = TRUE)
  color <- c("green", "red")[unique(as.vector(status_matrix)) + 1]
  fig1 <- plot_ly(z = z, x = x, y = y,
                  type = "heatmap", colors = color,
                  showscale=FALSE, ygap = 2, xgap = 2) %>%
    layout(title = list(text = paste0('NGS Processing Status',
                                      '<br>',
                                      '<sup>',
                                      paste0("Completed: ", done, " / ", n_bioprojects),
                                      '</sup>')),
           margin=list(t = 40))
  return(fig1)
}

#' Print a per-organism done/total summary, plus whether each organism's
#' merged track exists on disk
#' @param all_organism character vector, one entry per experiment (see
#' `status_per_study()`'s return value)
#' @param config the mNGSp config object
#' @param progress_index integer vector, parallel to `all_organism`
#' @return invisible(NULL) (prints via `cat()`)
#' @noRd
organism_report <- function(all_organism, config, progress_index) {
  all_organism_unique <- sort(unique(all_organism))
  cat("--------------------\n")
  cat("Processed organisms (Number of studies done/total, merged files done or not)\n")
  file_name <- sapply(all_organism_unique, organism_merged_exp_name)
  progress_index_done <- progress_index == length(config$flag)
  studies_per_org <- table(all_organism)
  studies_per_org_done <- table(all_organism[progress_index_done])
  studies_per_org_done <- studies_per_org_done[all_organism_unique]
  studies_per_org_done[is.na(studies_per_org_done)] <- 0
  names(studies_per_org_done) <- all_organism_unique
  merged_org_exists <-
    file.exists(file.path(config$config["exp"], paste0(file_name, ".csv")))
  names(merged_org_exists) <- all_organism_unique
  print(paste0(names(merged_org_exists), " (",studies_per_org_done,
               "/", studies_per_org,
               ",", merged_org_exists, ")"))
  return(invisible(NULL))
}

