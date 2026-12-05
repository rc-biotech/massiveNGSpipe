# Keep the Run-level manifest used by the release tools. Signatures certify only
# completed builds, including the per-group columns of the family count tables.
build_group_tracks <- function(groups, column, min_runs, exp_name, out_dir, only = character(),
                               exp_dir = ORFik::config()["exp"], parallel = TRUE, previous_dir = NULL) {
  stopifnot(all(c(column, "Run", "experiment") %in% names(groups)),
            length(min_runs) == 1L, !is.na(min_runs), min_runs > 0L)
  groups <- data.table::copy(groups)
  groups[, grp := as.character(get(column))]
  groups <- groups[!is.na(grp) & nzchar(grp) & !grepl("^_|_$", grp)]
  terms <- groups[, .N, by = grp][N >= min_runs][order(-N)]$grp
  if (length(only)) {
    terms <- terms[terms %in% only]
    if (!length(terms)) return(invisible(character()))
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- filelock::lock(file.path(out_dir, ".group_merge.lock"), timeout = 0)
  if (is.null(lock)) stop("A group build is already running in ", out_dir)
  on.exit(filelock::unlock(lock), add = TRUE)
  scratch <- file.path(out_dir, "group_build_staging")
  if (unlink(scratch, recursive = TRUE) != 0L) stop("Could not clean group staging directory ", scratch)
  mf <- file.path(out_dir, "group_manifest.csv")
  csv <- file.path(exp_dir, paste0(exp_name, ".csv"))
  empty <- data.table(group = character(), file_label = character(), experiment = character(),
                      Run = character(), input = character(), input_signature = character(),
                      reference_signature = character())
  # An unreadable manifest certifies nothing: rebuild instead of stopping.
  old <- group_read_manifest(mf, empty)
  for (field in setdiff(names(empty), names(old))) old[, (field) := NA_character_]
  previous <- empty
  if (!length(only) && !file.exists(mf) && length(previous_dir) && dir.exists(previous_dir) &&
      !identical(normalizePath(previous_dir), normalizePath(out_dir))) {
    prior <- group_read_manifest(file.path(previous_dir, "group_manifest.csv"), empty)
    if (all(names(empty) %in% names(prior))) previous <- prior
  }
  kept <- if (length(only)) old[!group %in% terms] else empty
  groups <- groups[grp %in% terms]
  experiments <- lapply(stats::setNames(unique(groups$experiment), unique(groups$experiment)), function(e) {
    d <- ORFik::read.experiment(e, in.dir = exp_dir, validate = FALSE, output.env = new.env())
    d[d$libtype == "RFP", ]
  })
  input <- stats::setNames(lapply(terms, function(term) group_track_inputs(groups[grp == term], experiments)), terms)
  labels <- vapply(input, function(x) x$rows$file_label[1L], character(1))
  track_index <- unique(rbindlist(list(kept[, .(group, file_label)],
                                     data.table(group = terms, file_label = unname(labels)))))
  if (anyNA(track_index$file_label) || any(!grepl("^[A-Za-z0-9._-]+$", track_index$file_label)) ||
      anyDuplicated(track_index$file_label) || anyDuplicated(track_index$group)) {
    stop("Group labels must map to distinct, nonempty filenames")
  }
  folders <- c(out_dir, file.path(out_dir, "unique_mappers"))
  stale <- character()
  if (!length(only)) {
    existing <- unlist(lapply(folders, group_existing_labels), use.names = FALSE)
    stale <- setdiff(c(old$file_label, existing), track_index$file_label)
  }
  stale <- stale[!is.na(stale) & grepl("^[A-Za-z0-9._-]+$", stale)]
  counts <- unlist(lapply(folders, group_family_count_paths), use.names = FALSE)
  if (!nrow(track_index)) {
    group_remove_tracks(folders, stale)
    unlink(c(csv, counts))
    group_write_manifest(empty, mf)
    return(invisible(character()))
  }

  ref <- input[[1L]]$df[1L, ]
  ref_sig <- group_reference_signature(ref)
  # Include the ORFik version for merge defaults and derived file formats.
  merge_args <- list(mode = "all", type = "default", keep_all_scores = FALSE, filter_chunk_rows = 5e8)
  params <- list(version = 1L, merge = merge_args, orfik = as.character(utils::packageVersion("ORFik")),
                 derive = getOption("massiveNGSpipe.ofst_derive", TRUE),
                 point_derive = getOption("ORFik.ofst_derive", TRUE),
                 bigwig_writer = getOption("ORFik.bigwig_writer", "ORFik"), reference = ref_sig)
  current <- rbindlist(lapply(input, function(x) {
    x$rows[, `:=`(input_signature = group_input_signature(x, params), reference_signature = ref_sig)]
  }))
  reusable <- function(term, manifest, dirs, certified_at) {
    group_track_reusable(manifest[group == term], dirs, labels[[term]],
                         current[group == term, input_signature][1L], certified_at)
  }
  skipped <- terms[vapply(terms, reusable, logical(1), manifest = old, dirs = folders,
                          certified_at = file.mtime(mf))]
  candidates <- intersect(terms, previous$group)
  prior_folders <- c(previous_dir, file.path(previous_dir, "unique_mappers"))
  adopted <- candidates[vapply(candidates, reusable, logical(1), manifest = previous, dirs = prior_folders,
                               certified_at = file.mtime(file.path(previous_dir, "group_manifest.csv")))]
  rebuild <- setdiff(terms, c(skipped, adopted))
  for (term in skipped) message("- ", term, ": skipped (unchanged inputs)")

  # Partial builds retain the other manifest rows. Backfill derived products for
  # older manifests from the retained OFSTs, with no claim about their inputs.
  refresh <- unique(kept$file_label[is.na(kept$reference_signature) | kept$reference_signature != ref_sig])
  retained <- setdiff(unique(kept$file_label), refresh)
  refresh <- c(refresh, retained[!vapply(retained, function(label) {
    all(vapply(folders, group_track_ready, logical(1), label = label))
  }, logical(1))])
  old_order <- unique(old$file_label)
  labels_in_order <- track_index$file_label
  if (!length(c(rebuild, adopted, refresh, stale)) && identical(old_order, labels_in_order) &&
      all(group_files_ready(c(csv, counts)))) return(invisible(rebuild))

  # Invalidate before replacing any outputs. An interrupted or reverted build
  # must never match an older signature against partly replaced files.
  dirty <- old$group %in% rebuild | old$file_label %in% c(refresh, stale)
  if (any(dirty)) {
    old[dirty, c("input_signature", "reference_signature") := NA_character_]
    group_write_manifest(old, mf)
  }
  for (term in adopted) {
    ok <- tryCatch({
      group_seed_track(prior_folders, folders, labels[[term]])
      TRUE
    }, error = function(e) {
      message("- ", term, ": could not reuse from previous release (", conditionMessage(e), "), rebuilding")
      FALSE
    })
    if (ok) message("- ", term, ": reused from previous release") else rebuild <- c(rebuild, term)
  }
  adopted <- setdiff(adopted, rebuild)
  for (term in rebuild) {
    x <- input[[term]]
    group_build_track(folders, labels[[term]], ref, exp_name, parallel, x, merge_args,
                      expected = current[group == term, input_signature][1L], params = params)
    message("- ", term, ": rebuilt (", nrow(x$rows), " runs)")
  }
  for (label in refresh) group_build_track(folders, label, ref, exp_name, parallel)
  if (length(refresh)) kept[file_label %in% refresh, `:=`(input_signature = NA_character_, reference_signature = ref_sig)]

  experiment <- group_experiment(ref, exp_name, out_dir, labels_in_order)
  df <- ORFik::read.experiment(experiment, in.dir = exp_dir, output.env = new.env())
  group_write_family_counts(df, folders, labels_in_order)
  group_remove_tracks(folders, stale)
  group_atomic_write(csv, function(tmp) ORFik::save.experiment(experiment, tmp))
  group_write_manifest(rbindlist(list(kept, current), use.names = TRUE, fill = TRUE), mf)
  invisible(rebuild)
}

group_track_inputs <- function(runs, experiments) {
  term <- runs$grp[1L]
  label <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9.-]+", "_", term))
  parts <- lapply(unique(runs$experiment), function(e) {
    d <- experiments[[e]]
    in_group <- ORFik::runIDs(d) %in% runs[experiment == e, Run]
    if (!any(in_group)) return(NULL)
    pool <- all(in_group)
    r <- if (pool) d[1L, ] else d[in_group, ]
    paths <- lapply(c(FALSE, TRUE), function(unique_only) {
      folders <- ORFik::libFolder(r, mode = "all", unique_mappers = unique_only)
      if (pool) file.path(folders, "pshifted_merged", "RFP.ofst") else {
        ORFik::uniqueMappers(r) <- unique_only
        ORFik::filepath(r, "pshifted", base_folders = folders)
      }
    })
    rows <- data.table(group = term, file_label = label, experiment = e,
                       Run = ORFik::runIDs(d)[in_group], input = if (pool) "study_pool" else "per_sample")
    list(df = r, paths = paths, rows = rows)
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) stop(term, ": no matching RFP inputs")
  df <- do.call(rbind, lapply(parts, `[[`, "df"))
  df@listData$rep <- seq_len(nrow(df))
  paths <- lapply(seq_len(2L), function(i) {
    paths <- unlist(lapply(parts, function(p) p$paths[[i]]), use.names = FALSE)
    sort(paths, method = "radix", na.last = TRUE)
  })
  if (!all(lengths(paths) == nrow(df))) stop(term, ": expected one OFST per library and mapper mode")
  if (!all(grepl("/unique_mappers/", paths[[2L]], fixed = TRUE))) {
    stop(term, ": a unique-mapper library resolved outside unique_mappers")
  }
  list(df = df, paths = paths, rows = rbindlist(lapply(parts, `[[`, "rows")))
}

group_stat <- function(paths) {
  if (anyNA(paths) || any(!nzchar(paths))) stop("Empty group input path")
  paths <- sort(paths, method = "radix")
  missing <- !file.exists(paths) | dir.exists(paths)
  if (any(missing)) stop("Missing group input: ", paste(head(paths[missing], 5L), collapse = ", "))
  stats <- file_sig(paths)
  list(paths = paths, stat = as.list(stats))
}

group_input_signature <- function(x, params) {
  rows <- x$rows[order(experiment, Run, input), .(experiment, Run, input)]
  digest::digest(list(inputs = lapply(x$paths, group_stat), members = as.list(rows), params = params), algo = "sha256")
}

group_reference_signature <- function(ref) {
  extra <- paste0(ref@fafile, c(".fai", ".gzi"))
  prefix <- ORFik:::optimized_txdb_path(ref@txdb, stop.error = FALSE)
  if (length(prefix)) {
    paths <- list.files(dirname(prefix), full.names = TRUE)
    extra <- c(extra, paths[startsWith(basename(paths), paste0(basename(prefix), "_"))])
  }
  digest::digest(group_stat(c(ref@txdb, ref@fafile, extra[file.exists(extra)])), algo = "sha256")
}

group_regions <- function() c("mrna", "leaders", "cds", "trailers")

group_family_count_paths <- function(folder) {
  file.path(folder, "QC_STATS", paste0("countTable_", group_regions(), ".qs"))
}

group_track_paths <- function(folder, label) {
  c(ofst = file.path(folder, paste0(label, ".ofst")),
    counts = file.path(folder, ".group_counts", paste0(label, ".qs")),
    file.path(folder, c("cov_RLE", "cov_RLE_List"), paste0(label, ".covqs")),
    file.path(folder, "bigwig", paste0(label, c("_forward", "_reverse"), ".bigWig")))
}

group_existing_labels <- function(folder) {
  files <- c(list.files(folder, "\\.ofst$", all.files = TRUE),
             list.files(file.path(folder, "cov_RLE"), "\\.covqs$", all.files = TRUE),
             list.files(file.path(folder, "cov_RLE_List"), "\\.covqs$", all.files = TRUE),
             list.files(file.path(folder, ".group_counts"), "\\.qs$", all.files = TRUE),
             list.files(file.path(folder, "bigwig"), "_(forward|reverse)\\.bigWig$", all.files = TRUE))
  sub("(\\.(ofst|covqs|qs)|_(forward|reverse)\\.bigWig)$", "", files)
}

group_files_ready <- function(paths) {
  info <- file.info(paths)
  !is.na(info$size) & info$size > 0 & !info$isdir
}

group_track_ready <- function(folder, label) {
  all(group_files_ready(group_track_paths(folder, label)))
}

# Outputs modified after the manifest was written (by any other tool) are not
# certified by it. Publication renames preserve mtimes, so certified outputs are
# never newer than the manifest that lists them.
group_track_reusable <- function(rows, folders, label, signature, certified_at = Inf) {
  nrow(rows) > 0L && isTRUE(all(rows$file_label == label & rows$input_signature == signature)) &&
    all(vapply(folders, group_track_ready, logical(1), label = label)) &&
    isTRUE(all(file.mtime(unlist(lapply(folders, group_track_paths, label = label))) <= certified_at))
}

group_read_manifest <- function(path, empty) {
  if (!file.exists(path)) return(data.table::copy(empty))
  tryCatch(fread(path, colClasses = "character"), error = function(e) {
    message("Ignoring unreadable group manifest ", path, ": ", conditionMessage(e))
    data.table::copy(empty)
  })
}

# The swapped-in release is an immutable source of completed files. Future
# rebuilds replace destinations by rename, so hard links do not change it.
group_seed_track <- function(source, target, label) {
  for (i in seq_along(target)) {
    from <- group_track_paths(source[i], label)
    to <- group_track_paths(target[i], label)
    for (j in seq_along(to)) {
      group_atomic_write(to[j], function(tmp) {
        if (!suppressWarnings(file.link(from[j], tmp)) && !file.copy(from[j], tmp)) {
          stop("Could not reuse group output ", from[j])
        }
      })
    }
  }
}

group_experiment <- function(ref, exp_name, folder, labels) {
  ORFik::create.experiment(folder, exper = exp_name, saveDir = NULL, txdb = ref@txdb, fa = ref@fafile,
                           organism = "Homo sapiens", libtype = rep("RFP", length(labels)), condition = labels,
                           files = file.path(folder, paste0(labels, ".ofst")), result_folder = folder)
}

group_build_track <- function(folders, label, ref, exp_name, parallel, input = NULL, merge_args = NULL,
                              expected = NULL, params = NULL) {
  # ORFik's pasteDir strips '/.' from paths, including count-table paths.
  scratch <- file.path(folders[1L], "group_build_staging")
  stage <- c(scratch, file.path(scratch, "unique_mappers"))
  if (!dir.create(stage[2L], recursive = TRUE)) stop("Could not create group staging directory ", scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  for (i in seq_along(stage)) {
    folder <- stage[i]
    ofst <- file.path(folder, paste0(label, ".ofst"))
    if (is.null(input)) {
      existing <- normalizePath(file.path(folders[i], basename(ofst)), mustWork = TRUE)
      stopifnot(file.symlink(existing, ofst))
    } else {
      do.call(ORFik::mergeLibs, c(list(df = input$df, out_dir = folder, paths = input$paths[[i]],
                                      lib_names_full = paste0("input_", seq_len(nrow(input$df)))), merge_args))
      stopifnot(file.rename(file.path(folder, "all.ofst"), ofst))
    }
    df <- ORFik::read.experiment(group_experiment(ref, exp_name, folder, label), output.env = new.env())
    make_additional_formats_internal(df, parallel = parallel)
    columns <- lapply(group_family_count_paths(folder), function(path) {
      unname(SummarizedExperiment::assay(ORFik::read_RDSQS(path))[, 1L])
    })
    cache <- group_track_paths(folder, label)[["counts"]]
    dir.create(dirname(cache))
    qs2::qs_save(columns, cache)
    if (!group_track_ready(folder, label)) stop("Incomplete group outputs for ", label, " in ", folder)
  }
  if (!is.null(input) && (!identical(expected, group_input_signature(input, params)) ||
                         !identical(params$reference, group_reference_signature(ref)))) {
    stop("Inputs changed while building group ", label)
  }
  for (i in seq_along(stage)) {
    from <- group_track_paths(stage[i], label)
    dest <- group_track_paths(folders[i], label)
    if (is.null(input)) {
      from <- from[names(from) != "ofst"]
      dest <- dest[names(dest) != "ofst"]
    }
    for (d in unique(dirname(dest))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    if (!all(file.rename(from, dest))) {
      stop("Could not publish outputs for group ", label)
    }
  }
}

group_write_family_counts <- function(df, folders, labels) {
  txdb <- ORFik::loadTxdb(df)
  regions <- lapply(group_regions(), function(region) ORFik::loadRegion(txdb, region))
  for (folder in folders) {
    columns <- lapply(labels, function(label) qs2::qs_read(group_track_paths(folder, label)[["counts"]]))
    paths <- group_family_count_paths(folder)
    for (i in seq_along(paths)) {
      values <- lapply(columns, `[[`, i)
      stopifnot(all(lengths(values) == length(regions[[i]])))
      se <- ORFik:::SummarizedExperimentExp(df, do.call(cbind, values), regions[[i]])
      group_atomic_write(paths[i], function(tmp) ORFik::save_RDSQS(se, tmp))
    }
  }
}

group_remove_tracks <- function(folders, labels) {
  for (folder in folders) for (label in labels) {
    if (unlink(group_track_paths(folder, label)) != 0L) stop("Could not remove retired group ", label)
  }
}

group_write_manifest <- function(manifest, path) {
  group_atomic_write(path, function(tmp) fwrite(manifest, tmp))
}

group_atomic_write <- function(path, write) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".group-write-", tmpdir = dirname(path), fileext = paste0(".", tools::file_ext(path)))
  on.exit(unlink(tmp), add = TRUE)
  write(tmp)
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}
