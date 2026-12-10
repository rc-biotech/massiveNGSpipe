# Splice junction tables from STAR's own junction output (SJ.out.tab), Håkon 2026-12-10.
#
# STAR already separates annotated / novel junctions (column 6, against the sjdb of the index), the intron
# motif, unique / multi-mapping support and the maximum spliced overhang, so nothing is parsed from CIGARs.
# Products:
#   per library  <study>/aligned/junctions/<Run>.fst                    (junction_library_tables())
#   per study    <study>/aligned/junctions/merged/junctions{,_index}.fst (junction_study_merge())
#   collection   <collection>/app_products/junctions/junctions{,_index}.fst (registered collection product
#                "junctions", built by collection_products_update())
# Merged tables are sorted by seqnames, start and carry a small binned index (junction_write_indexed()) so a
# region is read with fst from / to rows only (junction_region()).
# Counts: Ribo-seq is aligned from collapsed reads (collapsed_trimmed_*), so unique_reads / multi_reads count
# distinct sequences, not molecules.

JUNCTION_FORMAT_VERSION <- 1L

#' STAR intron motif codes (SJ.out.tab column 5)
#' @return named character, names are the codes 0..6
#' @export
junction_motif_names <- function() {
  c(`0` = "non-canonical", `1` = "GT/AG", `2` = "CT/AC", `3` = "GC/AG", `4` = "CT/GC", `5` = "AT/AC", `6` = "GT/AT")
}

#' Read one STAR SJ.out.tab into the standard junction columns
#'
#' @param file path to a STAR \code{SJ.out.tab}
#' @return data.table(seqnames, start, end, strand, motif, annotated, unique_reads, multi_reads, max_overhang);
#'   start / end are the first / last intron base (1-based), strand is "+", "-" or "*" (undefined, motif 0)
#' @export
junction_read_sj <- function(file) {
  cols <- c("seqnames", "start", "end", "strand", "motif", "annotated", "unique_reads", "multi_reads", "max_overhang")
  if (!file.exists(file)) stop("SJ file does not exist: ", file)
  if (file.size(file) == 0) {
    x <- data.table::data.table(seqnames = character(), start = integer(), end = integer(), strand = character(),
                                motif = integer(), annotated = logical(), unique_reads = integer(),
                                multi_reads = integer(), max_overhang = integer())
    return(x)
  }
  x <- data.table::fread(file, header = FALSE, sep = "\t", col.names = cols,
                         colClasses = list(character = 1L, integer = 2:9))
  x[, strand := c("*", "+", "-")[strand + 1L]]
  x[, annotated := annotated == 1L]
  x[]
}

#' Annotated donor and acceptor sites of the STAR index
#'
#' @param sjdb path to the index's \code{sjdbList.out.tab} (chr, first and last intron base, strand), or a
#'   STAR genome directory containing it, or a data.table with columns seqnames, start, end, strand
#' @return list(donor, acceptor): character keys "chr:pos:strand" of the annotated intron 5' / 3' ends
#' @export
junction_annotated_sites <- function(sjdb) {
  if (is.character(sjdb)) {
    if (dir.exists(sjdb)) sjdb <- file.path(sjdb, "sjdbList.out.tab")
    sjdb <- data.table::fread(sjdb, header = FALSE, sep = "\t", col.names = c("seqnames", "start", "end", "strand"),
                              colClasses = list(character = c(1L, 4L), integer = 2:3))
  }
  s <- data.table::as.data.table(sjdb)
  plus <- s$strand == "+"
  donor <- paste(s$seqnames, ifelse(plus, s$start, s$end), s$strand, sep = ":")
  acceptor <- paste(s$seqnames, ifelse(plus, s$end, s$start), s$strand, sep = ":")
  list(donor = unique(donor), acceptor = unique(acceptor))
}

#' Add the derived junction columns: type, donor_annotated, acceptor_annotated
#'
#' type is "annotated" (STAR column 6), "novel_canonical" (motif 1-6) or "novel_noncanonical" (motif 0).
#' Donor / acceptor follow the strand (donor = intron 5' end); junctions with undefined strand are tested on
#' both strands.
#' @param x standard junction table (\code{junction_read_sj()})
#' @param sites \code{junction_annotated_sites()} or NULL (sites then only from STAR's annotated flag)
#' @return x with the derived columns (by reference)
#' @export
junction_add_type <- function(x, sites = NULL) {
  x[, type := factor(ifelse(annotated, "annotated", ifelse(motif > 0L, "novel_canonical", "novel_noncanonical")),
                     levels = c("annotated", "novel_canonical", "novel_noncanonical"))]
  if (is.null(sites)) {
    x[, `:=`(donor_annotated = annotated, acceptor_annotated = annotated)]
    return(x[])
  }
  key5 <- function(pos, strand) paste(x$seqnames, pos, strand, sep = ":")
  d_plus <- key5(x$start, "+") %in% sites$donor; d_minus <- key5(x$end, "-") %in% sites$donor
  a_plus <- key5(x$end, "+") %in% sites$acceptor; a_minus <- key5(x$start, "-") %in% sites$acceptor
  x[, donor_annotated := annotated | data.table::fifelse(strand == "+", d_plus, data.table::fifelse(strand == "-", d_minus, d_plus | d_minus))]
  x[, acceptor_annotated := annotated | data.table::fifelse(strand == "+", a_plus, data.table::fifelse(strand == "-", a_minus, a_plus | a_minus))]
  x[]
}

#' Find the STAR SJ.out.tab of one library
#'
#' Looks in \code{aligned/LOGS*} of the study for \code{*<run>_SJ.out.tab}. When several exist (old LOGS and
#' LOGS_SINGLE alignments), the one written closest to the library's BAM is taken (STAR writes both within
#' seconds); with no BAM the newest.
#' @param study_dir study folder (contains \code{aligned/})
#' @param run character, Run id
#' @param bam character or NULL, the library's BAM
#' @param max_delta_hours numeric, an SJ file further than this from the BAM is reported stale (NA returned)
#' @return path or NA_character_
#' @export
junction_find_sj <- function(study_dir, run, bam = NULL, max_delta_hours = 24) {
  dirs <- list.dirs(file.path(study_dir, "aligned"), recursive = FALSE)
  dirs <- dirs[grepl("^LOGS", basename(dirs))]
  cand <- unlist(lapply(dirs, list.files, pattern = paste0("(^|_)", run, "(_[12])?_SJ\\.out\\.tab$"), full.names = TRUE))
  if (!length(cand)) return(NA_character_)
  mt <- file.mtime(cand)
  if (is.null(bam)) bam <- junction_find_bam(study_dir, run)
  if (length(bam) && !is.na(bam[1]) && all(file.exists(bam))) {
    delta <- abs(as.numeric(difftime(max(file.mtime(bam)), mt, units = "hours")))
    i <- which.min(delta)
    if (delta[i] > max_delta_hours) return(NA_character_)
    return(cand[i])
  }
  cand[which.max(mt)]
}

junction_find_bam <- function(study_dir, run) {
  b <- list.files(file.path(study_dir, "aligned"), pattern = paste0("(^|_)", run, "(_.*)?\\.bam$"), full.names = TRUE)
  if (!length(b)) NA_character_ else b
}

junction_library_columns <- function() {
  c("seqnames", "start", "end", "strand", "motif", "annotated", "unique_reads", "multi_reads", "max_overhang",
    "type", "donor_annotated", "acceptor_annotated")
}

#' Write the standard per-library junction tables of a study
#'
#' One fst per Run in \code{out_dir} (default \code{<study>/aligned/junctions/<Run>.fst}). A table newer than its
#' SJ file is kept. Libraries without an SJ file are reported (backfill from the BAM is a separate step).
#' @param study_dir study folder
#' @param runs character, Run ids
#' @param sjdb see \code{junction_annotated_sites()}; default the human-style STAR index next to the txdb is
#'   not guessed, pass it (e.g. \code{<reference>/STAR_index/genomeDir})
#' @param out_dir output folder
#' @param force logical, rewrite existing tables
#' @return data.table(Run, sj_file, table, status) invisibly
#' @export
junction_library_tables <- function(study_dir, runs, sjdb, out_dir = file.path(study_dir, "aligned", "junctions"),
                                    force = FALSE) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sites <- if (is.null(sjdb)) NULL else junction_annotated_sites(sjdb)
  res <- lapply(runs, function(run) {
    sj <- junction_find_sj(study_dir, run)
    out <- file.path(out_dir, paste0(run, ".fst"))
    if (is.na(sj)) return(data.table::data.table(Run = run, sj_file = NA_character_, table = out, status = "no_sj"))
    if (!force && file.exists(out) && file.mtime(out) >= file.mtime(sj))
      return(data.table::data.table(Run = run, sj_file = sj, table = out, status = "up_to_date"))
    x <- junction_add_type(junction_read_sj(sj), sites)
    x[, seqnames := factor(seqnames)]; x[, strand := factor(strand, levels = c("+", "-", "*"))]
    junction_write_fst_atomic(x[, junction_library_columns(), with = FALSE], out)
    data.table::data.table(Run = run, sj_file = sj, table = out, status = "written")
  })
  invisible(data.table::rbindlist(res))
}

junction_write_fst_atomic <- function(x, path, compress = 50) {
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  fst::write_fst(x, tmp, compress = compress)
  if (!file.rename(tmp, path)) { unlink(tmp); stop("Could not move ", tmp, " to ", path) }
  invisible(path)
}

#' Merge junction tables (sum of reads, number of supporting libraries)
#'
#' @param tables list of per-library tables (\code{junction_library_columns()}) or of merged tables (then
#'   n_libraries / n_libraries_unique are summed), or a character vector of fst paths
#' @param chunk integer, tables reduced per step (memory)
#' @param sum_studies logical, TRUE when each table is one study (n_studies is summed), FALSE within a study
#' @return data.table sorted by seqnames, start, end, strand with unique_reads, multi_reads (sums), max_overhang
#'   (max), n_libraries (tables with the junction), n_libraries_unique (tables with >= 1 unique read), n_studies
#'   (tables, or the sum of n_studies of merged tables; within one study merge it is 1)
#' @export
junction_merge <- function(tables, chunk = 50L, sum_studies = FALSE) {
  read1 <- function(t) {
    if (is.character(t)) t <- fst::read_fst(t, as.data.table = TRUE)
    t <- data.table::as.data.table(t)
    t[, seqnames := as.character(seqnames)]; t[, strand := as.character(strand)]
    if (!"n_libraries" %in% names(t)) {
      t[, n_libraries := 1L]; t[, n_libraries_unique := as.integer(unique_reads > 0L)]
    }
    if (!"n_studies" %in% names(t)) t[, n_studies := 1L]
    t
  }
  agg <- function(x) {
    if (!nrow(x)) x[, n_studies := integer()]
    x[, .(motif = motif[1], annotated = any(annotated), donor_annotated = any(donor_annotated),
          acceptor_annotated = any(acceptor_annotated), unique_reads = sum(as.numeric(unique_reads)),
          multi_reads = sum(as.numeric(multi_reads)), max_overhang = max(max_overhang),
          n_libraries = sum(n_libraries), n_libraries_unique = sum(n_libraries_unique),
          n_studies = if (sum_studies) sum(n_studies) else max(n_studies)),
      by = .(seqnames, start, end, strand)]
  }
  acc <- NULL
  idx <- split(seq_along(tables), ceiling(seq_along(tables) / chunk))
  for (i in idx) {
    part <- data.table::rbindlist(c(list(acc), lapply(tables[i], read1)), use.names = TRUE, fill = TRUE)
    acc <- agg(part)
  }
  if (is.null(acc)) acc <- agg(read1(data.table::data.table(seqnames = character(), start = integer(),
    end = integer(), strand = character(), motif = integer(), annotated = logical(), unique_reads = integer(),
    multi_reads = integer(), max_overhang = integer(), donor_annotated = logical(), acceptor_annotated = logical())))
  for (j in c("unique_reads", "multi_reads"))
    if (all(acc[[j]] < .Machine$integer.max)) data.table::set(acc, j = j, value = as.integer(acc[[j]]))
  acc[, type := factor(ifelse(annotated, "annotated", ifelse(motif > 0L, "novel_canonical", "novel_noncanonical")),
                       levels = c("annotated", "novel_canonical", "novel_noncanonical"))]
  data.table::setorderv(acc, c("seqnames", "start", "end", "strand"))
  acc[]
}

#' Write a merged junction table with its region index
#'
#' Writes \code{<dir>/junctions.fst} (sorted by seqnames, start) and \code{<dir>/junctions_index.fst}: one row per
#' chromosome bin of \code{bin_size} bp of junction starts with the table rows (row_from, row_to) and the largest
#' junction end up to and including the bin (cummax_end), so the rows overlapping a region are a contiguous
#' row range (\code{junction_region()}). Both files are written to temporary names and renamed.
#' @param x merged table (\code{junction_merge()})
#' @param dir output folder
#' @param bin_size integer, index bin width (bp)
#' @param meta list, extra fields stored in \code{junctions_meta.rds}
#' @return dir invisibly
#' @export
junction_write_indexed <- function(x, dir, bin_size = 100000L, meta = list()) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  x <- data.table::as.data.table(x)
  x[, seqnames := as.character(seqnames)]
  data.table::setorderv(x, c("seqnames", "start", "end", "strand"))
  x[, seqnames := factor(seqnames, levels = unique(seqnames))]
  x[, strand := factor(as.character(strand), levels = c("+", "-", "*"))]
  index <- junction_build_index(x, bin_size)
  junction_write_fst_atomic(x, file.path(dir, "junctions.fst"))
  junction_write_fst_atomic(index, file.path(dir, "junctions_index.fst"), compress = 0)
  meta <- c(list(format_version = JUNCTION_FORMAT_VERSION, bin_size = bin_size, n = nrow(x),
                 written_at = format(Sys.time(), tz = "UTC", usetz = TRUE)), meta)
  tmp <- file.path(dir, paste0("junctions_meta.rds.tmp-", Sys.getpid()))
  saveRDS(meta, tmp); file.rename(tmp, file.path(dir, "junctions_meta.rds"))
  invisible(dir)
}

junction_build_index <- function(x, bin_size) {
  if (!nrow(x)) return(data.table::data.table(seqnames = character(), bin = integer(), row_from = integer(),
                                              row_to = integer(), cummax_end = integer()))
  d <- data.table::data.table(seqnames = as.character(x$seqnames), bin = as.integer((x$start - 1L) %/% bin_size),
                              row = seq_len(nrow(x)), end = x$end)
  idx <- d[, .(row_from = min(row), row_to = max(row), max_end = max(end)), by = .(seqnames, bin)]
  idx[, cummax_end := cummax(max_end), by = seqnames]
  idx[, max_end := NULL]
  idx[]
}

#' Junctions overlapping a region from an indexed junction table
#'
#' @param dir folder with \code{junctions.fst} and \code{junctions_index.fst}
#' @param seqnames character(1)
#' @param start,end integer(1), region (1-based, inclusive); a junction overlaps when its intron overlaps
#' @param strand NULL (all) or "+" / "-" (junctions on that strand and undefined-strand ones)
#' @param index the index table, if already loaded (cache it per session)
#' @return data.table
#' @export
junction_region <- function(dir, seqnames, start, end, strand = NULL,
                            index = fst::read_fst(file.path(dir, "junctions_index.fst"), as.data.table = TRUE)) {
  q_chr <- as.character(seqnames)
  ix <- index[as.character(index$seqnames) == q_chr, ]
  file <- file.path(dir, "junctions.fst")
  empty <- function() fst::read_fst(file, from = 1L, to = 1L, as.data.table = TRUE)[0L]
  if (!nrow(ix)) return(empty())
  first <- which(ix$cummax_end >= start)[1]
  last <- utils::tail(which(ix$bin <= (end - 1L) %/% junction_bin_size(dir)), 1L)
  if (is.na(first) || !length(last) || last < first) return(empty())
  x <- fst::read_fst(file, from = ix$row_from[first], to = ix$row_to[last], as.data.table = TRUE)
  q_start <- start; q_end <- end; q_strand <- strand  # not column names inside data.table
  x <- x[x$start <= q_end & x$end >= q_start]
  if (!is.null(q_strand) && q_strand %in% c("+", "-")) x <- x[x$strand %in% c(q_strand, "*")]
  x
}

junction_bin_size <- function(dir) {
  m <- file.path(dir, "junctions_meta.rds")
  if (file.exists(m)) readRDS(m)$bin_size else 100000L
}

#' Merged junction table of one study
#'
#' Merges the per-library tables of \code{runs} into \code{<study>/aligned/junctions/merged/}.
#' @inheritParams junction_library_tables
#' @param tables_dir folder of the per-library tables
#' @param out_dir output folder
#' @return out_dir invisibly, or NULL when no library table exists
#' @export
junction_study_merge <- function(study_dir, runs, tables_dir = file.path(study_dir, "aligned", "junctions"),
                                 out_dir = file.path(tables_dir, "merged")) {
  files <- file.path(tables_dir, paste0(runs, ".fst"))
  have <- file.exists(files)
  if (!any(have)) return(invisible(NULL))
  x <- junction_merge(files[have])
  junction_write_indexed(x, out_dir, meta = list(runs = runs[have], study = basename(study_dir)))
}

#' Junction tables of ORFik experiments (pipeline step)
#'
#' Per-library tables and the study merge for every experiment; libraries without SJ.out.tab are skipped.
#' Enabled by \code{options(massiveNGSpipe.junctions = TRUE)} (default TRUE); errors are turned into warnings so
#' the counts step is never blocked.
#' @param df_list list of ORFik experiments of one study
#' @return invisible list of status tables
#' @export
pipeline_junctions <- function(df_list) {
  if (!isTRUE(getOption("massiveNGSpipe.junctions", TRUE))) return(invisible(NULL))
  if (methods::is(df_list, "experiment")) df_list <- list(df_list)
  out <- lapply(df_list, function(df) tryCatch({
    study_dir <- junction_study_dir(df)
    sjdb <- junction_default_sjdb(df)
    st <- junction_library_tables(study_dir, as.character(ORFik::runIDs(df)), sjdb = sjdb)
    junction_study_merge(study_dir, st[status != "no_sj"]$Run)
    st
  }, error = function(e) { warning("pipeline_junctions(", ORFik::name(df), "): ", conditionMessage(e)); NULL }))
  invisible(out)
}

junction_study_dir <- function(df) {
  unique(dirname(ORFik::libFolder(df, mode = "all", unique_mappers = FALSE)))[1]
}

#' STAR sjdb list of an experiment's organism (reference folder of the txdb, STAR_index/genomeDir)
#' @param df ORFik experiment
#' @return path or NULL
#' @noRd
junction_default_sjdb <- function(df) {
  f <- file.path(dirname(df@txdb), "STAR_index", "genomeDir", "sjdbList.out.tab")
  if (file.exists(f)) f else NULL
}

# ---------------------------------------------------------------------------------------------------
# Collection product: merged junctions of all libraries of an organism collection

junction_collection_library_files <- function(ctx) {
  file.path(dirname(ctx$dir), ctx$study, "aligned", "junctions", paste0(ctx$runs, ".fst"))
}

#' Build the collection junction table (builder of the registered product "junctions")
#'
#' Per study, the study merge is reused when it was made from exactly the collection's Runs of that study,
#' else the study's library tables are merged; studies are then merged (n_studies = studies with the junction).
#' @param ctx collection product context
#' @param outputs output folder (temporary path from the registry)
#' @return outputs invisibly
#' @noRd
junction_collection_build <- function(ctx, outputs) {
  files <- junction_collection_library_files(ctx)
  have <- file.exists(files)
  by_study <- split(seq_along(ctx$runs)[have], ctx$study[have])
  message("-- junctions: ", sum(have), " / ", length(files), " libraries with tables, ", length(by_study), " studies")
  t0 <- Sys.time()
  studies <- lapply(seq_along(by_study), function(k) {
    i <- by_study[[k]]
    st <- names(by_study)[k]
    mdir <- file.path(dirname(files[i[1]]), "merged")
    meta <- file.path(mdir, "junctions_meta.rds")
    lib_mt <- max(file.mtime(files[i]))
    if (file.exists(meta) && setequal(readRDS(meta)$runs, ctx$runs[i]) &&
        file.mtime(file.path(mdir, "junctions.fst")) >= lib_mt) {
      x <- fst::read_fst(file.path(mdir, "junctions.fst"), as.data.table = TRUE)
    } else x <- junction_merge(files[i])
    x[, n_studies := 1L]
    if (k %% 50 == 0) message("   ", k, " studies, ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
    x
  })
  x <- junction_merge(studies, chunk = 40L, sum_studies = TRUE)
  junction_write_indexed(x, outputs[[1L]], meta = list(collection = ctx$name, runs = ctx$runs[have],
                                                       n_runs_missing = sum(!have)))
  invisible(outputs)
}

collection_product_register("junctions", overwrite = TRUE, version = JUNCTION_FORMAT_VERSION,
  description = "Splice junctions (STAR SJ.out.tab) summed over the collection's libraries, indexed by region",
  outputs = function(ctx) app_product_file("junctions"),
  inputs = function(ctx) junction_collection_library_files(ctx),
  enabled = function(ctx) any(file.exists(junction_collection_library_files(ctx))),
  builder = junction_collection_build)
