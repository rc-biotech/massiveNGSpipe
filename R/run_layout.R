# A Run can itself contain underscores or end in a number. Only interpret
# pipeline prefixes and mate suffixes when the literal ID isn't known.
output_run_id <- function(stem, runs) {
  plain <- sub("^(collapsed_)?trimmed2?_|^collapsed_", "", stem)
  id <- sub("(_[12]|_R[12](_001)?)$", "", plain)
  id[plain %in% runs] <- plain[plain %in% runs]
  id[stem %in% runs] <- stem[stem %in% runs]
  id
}

# Literal matches only, including the selected RNA mate and fastp's R1 stem.
run_output_files <- function(files, run, suffix, prefixes = c("", "trimmed_", "trimmed2_",
                                                             "collapsed_", "collapsed_trimmed_", "collapsed_trimmed2_"),
                             paired = TRUE) {
  mates <- if (paired) c("_1", "_2", "_R1_001", "_R2_001", "_R1", "_R2")
  ids <- paste0(run, c("", mates), suffix)
  files[basename(files) %in% as.vector(outer(prefixes, ids, paste0))]
}

run_report_files <- function(dir, run, suffix) {
  # A mate override can leave the original paired fastp report alongside its replacement.
  exact <- file.path(dir, paste0("report_", run, suffix))
  if (file.exists(exact)) return(exact)
  hits <- run_output_files(list.files(dir, full.names = TRUE), run, suffix, c("report_", "trimmed_", ""))
  if (length(hits) == 1L) hits else character()
}

# Return an index into each run's own input vector. Only intact pairs
# require a strand probe. Collapsed R1 and footprint overrides have one input.
alignment_mates <- function(pairs, mixed, raw_input, output_dir, index, star.path) {
  mate <- rep(1L, length(pairs))
  pe <- which(vapply(pairs, function(x) length(x) == 2L && !is.na(x[2]), logical(1)))
  if (!length(pe)) return(mate)

  probe <- function(i, short_insert) {
    mode <- detect_strand_mode(pairs[[i]][1], pairs[[i]][2], file.path(index, "genomeDir"),
                               star = star.path, keepGenomeLoaded = "LoadAndKeep",
                               short_insert = short_insert)
    stopifnot(length(mode) == 1L, mode %in% 1:2)
    mode
  }
  if (mixed) {
    # Never borrow the first sample's adapter or a study-wide mate on resume.
    for (i in pe) {
      short <- raw_input && !is.na(short_insert_adapter(pairs[[i]][1]))
      mate[i] <- probe(i, short)
    }
  } else {
    # Preserve the shared probe and existing caches for uniform PE studies.
    cache <- file.path(output_dir, "strandMode.rds")
    if (file.exists(cache)) {
      mode <- readRDS(cache)
    } else {
      adapter <- file.path(output_dir, "inline_trim_adapter.rds")
      short <- raw_input && !is.na(if (file.exists(adapter)) readRDS(adapter) else short_insert_adapter(pairs[[pe[1]]][1]))
      mode <- probe(pe[1], short)
      saveRDS(mode, cache)
    }
    mate[pe] <- mode
  }
  mate
}

native_run_bams <- function(files, run, layout) {
  run_output_files(files, run, "_Aligned.sortedByCoord.out.bam", paired = !identical(layout, "SINGLE"))
}

collapsed_run_fastas <- function(dirs, runs) {
  files <- list.files(dirs, full.names = TRUE)
  paths <- vapply(runs, function(run) {
    hit <- c(run_output_files(files, run, ".fasta"), run_output_files(files, run, ".fasta.gz"))
    if (length(hit) != 1L) stop("Expected one collapsed FASTA for ", run, ", found ", length(hit))
    hit
  }, character(1), USE.NAMES = FALSE)
  stopifnot(!anyDuplicated(paths))
  paths
}
