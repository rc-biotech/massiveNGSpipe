#' Library, alignment and reference cache of the depletion oligo tables
#'
#' \code{\link{oligo_candidates_update}(cache_dir = )} and the collection product \code{depletion_oligos} reuse three
#' things. All are kept outside the collection folder, so a rebuild and swap of the collection keeps them:
#' \itemize{
#'   \item \code{libraries/<study>.qs2}: per Run the fastp statistics and the top sequences, keyed by size and
#'     modification time of the collapsed file and of the fastp report (and \code{top_n}). A new or changed library
#'     is the only one that is read again. When a collapsed file was deleted (disk space) and the report is unchanged,
#'     the stored sequences are still valid and are kept (\code{libraries_kept_after_file_removal} in the manifest).
#'   \item \code{alignments/<organism>/<reference digest>.fst}: the rRNA hit (or no hit) of every sequence seen so far;
#'     only unknown sequences are aligned. A changed reference has another digest.
#'   \item \code{reference/<organism>/}: rRNA / tRNA copies and their small STAR index when the references folder has none.
#'   \item \code{collapsed_check/<study>.csv}: number of sequences of the collapsed files that had to be counted (see below).
#' }
#' Runs left out on purpose: \code{options(massiveNGSpipe.oligo_exclude_runs = <Run accessions>)} (argument
#' \code{exclude_runs} of \code{oligo_candidates_update()}). Such a Run is not a library of the tables: nothing is read
#' for it and nothing is taken from the cache, also when its collapsed file is gone. The manifest names it
#' (\code{runs_excluded}). Its cache entry stays, so it comes back at no cost when it is no longer excluded. An entry that
#' is neither a Run accession nor a Run of the collection is an error: a study or a comment would exclude nothing.
#'
#' Collapsed files of another trim: a Run that was trimmed and aligned again on another server can still have the old
#' collapsed file here. A file written after the trim report and before the newest STAR log is taken as the aligned one.
#' For the others the number of sequences is compared with "Number of input reads" of that log; more than 1\%
#' difference means another trim. \code{options(massiveNGSpipe.oligo_old_collapsed = )}: \code{"report"} (default, named in
#' the manifest as \code{runs_old_collapsed}, still used), \code{"exclude"} (left out of all tables) or \code{"off"} (no check).
#' \code{"report"} counts only files older than their trim report; files that are only newer than the STAR log are given as
#' \code{not_counted} in \code{collapsed_check}. \code{"exclude"} counts them all (about 2 s per file, once).
#' A trim that gives nearly the same number of different sequences is not seen.
#'
#' Folder: \code{options(massiveNGSpipe.oligo_cache_dir = )}, else \code{<project>/qc_cache/depletion_oligos} (project =
#' folder of the per-sample QC table, else \code{NGS_pipeline} next to the processed data), else a hidden folder in the
#' collection's \code{QC} (local data).
#' @name oligo_cache
NULL

# Bump when the content of a cached library changes (oligo_fastp_stats, oligo_top_sequences) / an alignment changes
OLIGO_LIBRARY_VERSION <- 1L
OLIGO_ALIGN_VERSION <- 1L

#' Stop with a condition that the product driver reports as "skipped" (with the reason), not as a failure
#' @noRd
oligo_skip <- function(reason) {
  stop(structure(class = c("collection_product_skip", "error", "condition"), list(message = reason, call = NULL)))
}

oligo_organism_folder <- function(organism) gsub(" +", "_", tolower(trimws(organism)))

oligo_reference_root <- function() path.expand(unname(getOption("massiveNGSpipe.oligo_ref_dir", ORFik::config()["ref"])))

oligo_reference_dir <- function(organism) file.path(oligo_reference_root(), oligo_organism_folder(organism))

#' Organism whose rRNA is in the libraries: the host for host x construct sets ("Homo sapiens x Rozman 2025 ivt")
#' @noRd
oligo_reference_organism <- function(organism) {
  host <- sub("[ _]x[ _].*$", "", organism)
  if (host != organism && dir.exists(oligo_reference_dir(host))) host else organism
}

oligo_contaminant_index <- function(organism) {
  ci <- file.path(oligo_reference_dir(oligo_reference_organism(organism)), "STAR_index", "contaminants_genomeDir")
  if (file.exists(file.path(ci, "SA"))) ci else NA_character_
}

#' Libraries (one row per Run) and study folders of a collection experiment
#' @noRd
oligo_libraries <- function(df) {
  lib <- data.table(Run = as.character(ORFik::runIDs(df)),
                    study_dir = dirname(ORFik::libFolder(df, mode = "all", unique_mappers = FALSE)))
  lib[, study := basename(study_dir)]
  unique(lib, by = "Run")
}

# ---------------------------------------------------------------------------------------------------
# Libraries

#' Files of the Runs of one study with size and modification time (missing: NA)
#' @noRd
oligo_library_files <- function(study_dir, runs) {
  tdir <- file.path(study_dir, "trim")
  col <- oligo_collapsed_file(tdir, runs)
  js <- file.path(tdir, paste0("report_", runs, ".json"))
  ci <- file.info(col, extra_cols = FALSE); ji <- file.info(js, extra_cols = FALSE)
  data.table(Run = runs, collapsed = col, collapsed_size = as.numeric(ci$size), collapsed_mtime = round(as.numeric(ci$mtime), 3),
             report = js, report_size = as.numeric(ji$size), report_mtime = round(as.numeric(ji$mtime), 3))
}

#' Fastp statistics and top sequences of the libraries of one study, from the cache where the files are unchanged
#' @param lib data.table(Run, study_dir, study) of one study
#' @param check_collapsed "report", "exclude" or "off", see oligo_collapsed_check()
#' @return list(libs = list per Run of list(tech, top), read, kept, check = data.table or NULL)
#' @noRd
oligo_study_libraries <- function(lib, top_n = 5000L, cache_dir = NULL, check_collapsed = "off") {
  files <- oligo_library_files(lib$study_dir[1L], lib$Run)
  path <- if (!is.null(cache_dir)) file.path(cache_dir, "libraries", paste0(lib$study[1L], ".qs2"))
  store <- if (!is.null(path) && file.exists(path)) tryCatch(qs2::qs_read(path), error = function(e) NULL)
  if (is.null(store)) store <- list()
  read <- kept <- 0
  signature <- function(x) c(list(version = OLIGO_LIBRARY_VERSION, top_n = as.integer(top_n), file = basename(x$collapsed)),
                             as.list(x[, .(collapsed_size, collapsed_mtime, report_size, report_mtime)]))
  libs <- lapply(seq_len(nrow(files)), function(i) {
    x <- files[i]; run <- x$Run
    sig <- signature(x)
    old <- store[[run]]
    if (!is.null(old) && identical(old$sig, sig)) return(old[c("tech", "top")])
    fixed <- c("version", "top_n", "report_size", "report_mtime")
    if (!is.null(old$top) && is.na(x$collapsed) && !is.na(x$report_size) && identical(old$sig[fixed], sig[fixed])) {
      kept <<- kept + 1
      # the check below is about the file these sequences came from
      data.table::set(files, i, c("collapsed_size", "collapsed_mtime"), old$sig[c("collapsed_size", "collapsed_mtime")])
      return(old[c("tech", "top")])
    }
    read <<- read + 1
    ok <- TRUE
    failed <- function(value) function(e) { ok <<- FALSE; value }
    tech <- if (!is.na(x$report_size)) tryCatch(oligo_fastp_stats(x$report), error = failed(oligo_fastp_stats(NULL))) else
      oligo_fastp_stats(NULL)
    top <- if (!is.na(x$collapsed)) tryCatch(oligo_top_sequences(x$collapsed, top_n), error = failed(NULL))
    new <- list(tech = cbind(data.table(Run = run, collapsed_file = !is.null(top)), tech), top = top)
    # an unreadable file, or one written while it was read, is not stored
    if (ok && !is.null(path) && identical(signature(oligo_library_files(lib$study_dir[1L], run)), sig))
      store[[run]] <<- c(list(sig = sig), new)
    new
  })
  if (read > 0 && !is.null(path)) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    tmp <- paste0(path, ".tmp-", Sys.getpid())
    qs2::qs_save(store, tmp)
    if (!file.rename(tmp, path)) stop("Could not write ", path)
  }
  libs <- lapply(libs, function(x) list(tech = as.data.table(x$tech), top = if (!is.null(x$top)) as.data.table(x$top)))
  check <- if (check_collapsed != "off") oligo_collapsed_check(lib$study_dir[1L], files,
    if (!is.null(cache_dir)) file.path(cache_dir, "collapsed_check", paste0(lib$study[1L], ".csv")), count_all = check_collapsed == "exclude")
  list(libs = libs, read = read, kept = kept, check = check)
}

# ---------------------------------------------------------------------------------------------------
# Runs left out on purpose, and collapsed files that are not the aligned ones

#' Runs of a collection that are left out of the tables
#' @param exclude Run accessions (other Runs than those of the collection are allowed: one list for all collections)
#' @param runs Runs of the collection
#' @noRd
oligo_excluded_runs <- function(exclude, runs) {
  exclude <- unique(trimws(as.character(exclude)))
  bad <- exclude[is.na(exclude) | !(exclude %in% runs | grepl("^[SED]RR[0-9]+$", exclude))]
  if (length(bad)) stop("oligo_exclude_runs: not a Run accession: ", paste(utils::head(bad, 5), collapse = "; "))
  sort(intersect(exclude, runs))
}

oligo_old_collapsed_mode <- function(mode = getOption("massiveNGSpipe.oligo_old_collapsed", "report")) {
  match.arg(mode, c("report", "exclude", "off"))
}

#' Newest STAR log (Log.final.out) of each Run of a study (missing: NA)
#' @noRd
oligo_star_logs <- function(study_dir, runs) {
  dirs <- list.dirs(file.path(study_dir, "aligned"), recursive = FALSE)
  dirs <- dirs[grepl("^LOGS", basename(dirs))]
  f <- if (length(dirs)) list.files(dirs, pattern = "_Log\\.final\\.out$", full.names = TRUE) else character()
  id <- sub("^(collapsed_)?(trimmed2?_)?", "", sub("_Log\\.final\\.out$", "", basename(f)))
  hit <- match(id, runs)
  hit[is.na(hit)] <- match(sub("_(1|2|R1|R2|R1_001|R2_001)$", "", id[is.na(hit)]), runs)
  mt <- as.numeric(file.info(f, extra_cols = FALSE)$mtime)
  o <- order(-mt); f <- f[o]; mt <- mt[o]; use <- match(seq_along(runs), hit[o])
  data.table(Run = runs, star_log = f[use], star_mtime = mt[use])
}

oligo_star_input_reads <- function(log) {
  l <- grep("Number of input reads", readLines(log, warn = FALSE), value = TRUE, fixed = TRUE)
  if (length(l)) suppressWarnings(as.numeric(trimws(sub(".*\\|", "", l[1L])))) else NA_real_
}

#' Number of sequences of a fasta file; NA when it cannot be read to its end
#' @noRd
oligo_count_sequences <- function(collapsed_fasta) {
  # gzip -cdf also passes plain text on; its exit code is added as last line, so a damaged file gives no count
  x <- suppressWarnings(system(paste0("{ gzip -cdf ", shQuote(collapsed_fasta), " 2>/dev/null; echo \"#$?\"; } | ",
    "LC_ALL=C grep '^[>#]' | LC_ALL=C awk '/^#/ {s = $0; next} {n++} END {print n + 0, s}'"), intern = TRUE))
  x <- strsplit(x[1L], " ", fixed = TRUE)[[1L]]
  if (identical(x[2L], "#0")) as.numeric(x[1L]) else NA_real_
}

#' Does the collapsed file belong to the present alignment?
#' @param files oligo_library_files() of one study; for a Run whose file was removed, size and time of the file that was read
#' @param count_all also count the files that are only newer than the STAR log. Three of four are (backups that were copied
#'   back, for example), few of them differ, and counting takes about 2 s per file
#' @param count_file csv with the counts of earlier calls, or NULL
#' @return data.table(Run, state, sequences, star_input). state: by_date (written between trim report and STAR log, not
#'   counted), same, other_trim, not_counted (count_all = FALSE), unknown (no STAR log, or a file that cannot be counted), no_file
#' @noRd
oligo_collapsed_check <- function(study_dir, files, count_file = NULL, tolerance = 0.01, count_all = TRUE) {
  star <- oligo_star_logs(study_dir, files$Run)
  has <- !is.na(files$collapsed_mtime)
  dated <- has & !is.na(files$report_mtime) & !is.na(star$star_mtime) & files$report_mtime <= files$collapsed_mtime + 60 &
    files$collapsed_mtime <= star$star_mtime
  out <- data.table(Run = files$Run, state = fifelse(dated, "by_date", fifelse(has, "unknown", "no_file")),
                    sequences = NA_real_, star_input = NA_real_)
  todo <- which(has & !dated & !is.na(star$star_log))
  if (!count_all) {
    later <- todo[files$report_mtime[todo] <= files$collapsed_mtime[todo] + 60]
    later <- later[!is.na(later)]
    data.table::set(out, later, "state", "not_counted")
    todo <- setdiff(todo, later)
  }
  if (!length(todo)) return(out)
  known <- if (!is.null(count_file) && file.exists(count_file))
    tryCatch(fread(count_file, colClasses = list(character = "Run", numeric = c("size", "mtime", "sequences"))), error = function(e) NULL)
  if (is.null(known)) known <- data.table(Run = character(), size = numeric(), mtime = numeric(), sequences = numeric())
  new <- list()
  for (i in todo) {
    old <- which(known$Run == files$Run[i] & known$size == files$collapsed_size[i] & abs(known$mtime - files$collapsed_mtime[i]) < 0.01)
    n <- if (length(old)) known$sequences[old[1L]] else
      if (!is.na(files$collapsed[i])) oligo_count_sequences(files$collapsed[i]) else NA_real_
    if (!length(old) && !is.na(n))
      new <- c(new, list(data.table(Run = files$Run[i], size = files$collapsed_size[i], mtime = files$collapsed_mtime[i], sequences = n)))
    input <- oligo_star_input_reads(star$star_log[i])
    data.table::set(out, i, c("sequences", "star_input"), list(n, input))
    if (!is.na(n) && !is.na(input))
      data.table::set(out, i, "state", if (abs(n - input) <= tolerance * input) "same" else "other_trim")
  }
  if (length(new) && !is.null(count_file)) {
    new <- rbindlist(new)
    dir.create(dirname(count_file), showWarnings = FALSE, recursive = TRUE)
    oligo_fwrite_atomic(rbind(known[!(Run %in% new$Run)], new), count_file)
  }
  out
}

# ---------------------------------------------------------------------------------------------------
# rRNA alignments of known sequences

#' oligo_align_unique() against the rRNA reference, aligning only sequences that were not seen before
#' @return as oligo_align_unique(), attribute "aligned" = number of sequences given to STAR
#' @noRd
oligo_align_cached <- function(seqs, index_dir, tmp_dir, threads, star, ref, organism, cache_dir = NULL) {
  if (is.null(cache_dir)) {
    hits <- oligo_align_unique(seqs, index_dir, tmp_dir, threads, star, record_order = ref$records)
    data.table::setattr(hits, "aligned", length(seqs))
    return(hits)
  }
  key <- digest::digest(list(OLIGO_ALIGN_VERSION, ref$records, unname(ref$seqs)), algo = "xxhash64")
  path <- file.path(cache_dir, "alignments", oligo_organism_folder(organism), paste0(key, ".fst"))
  known <- if (file.exists(path)) tryCatch(fst::read_fst(path, as.data.table = TRUE), error = function(e) NULL)
  new <- if (is.null(known)) seqs else setdiff(seqs, known$seq)
  if (length(new)) {
    hits <- oligo_align_unique(new, index_dir, tmp_dir, threads, star, record_order = ref$records)
    none <- setdiff(new, hits$seq)
    all <- rbindlist(list(known, hits, data.table(seq = none)), fill = TRUE)
    # sequences of removed libraries are dropped once they are the majority
    if (nrow(all) > 2 * length(seqs)) all <- all[seq %in% seqs]
    known <- all
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    tmp <- paste0(path, ".tmp-", Sys.getpid())
    fst::write_fst(known, tmp, compress = 50)
    if (!file.rename(tmp, path)) stop("Could not write ", path)
    others <- setdiff(list.files(dirname(path), "\\.fst$", full.names = TRUE), path)   # alignments to older references
    unlink(others)
  }
  hits <- known[!is.na(record) & seq %in% seqs]
  data.table::setattr(hits, "aligned", length(new))
  hits
}

# ---------------------------------------------------------------------------------------------------
# rRNA reference: which one, and which rRNAs it contains

OLIGO_MAIN_CLASSES <- c("18S", "25S/28S", "16S", "23S", "pre-rRNA", "LSU, partial or organelle")

#' Class of rRNA records: from the name or product, else from the length (marked "(by length)")
#' @noRd
oligo_rrna_class <- function(nm, width, product = NULL, prokaryote = FALSE) {
  txt <- if (is.null(product)) nm else ifelse(is.na(product) | !nzchar(product), nm, product)
  if (prokaryote) {
    out <- rep("rRNA", length(nm))
    rx <- c("23S" = "23S|large subunit", "16S" = "16S|small subunit", "5S" = "(^|[^.0-9])5S")
    for (k in names(rx)) out[out == "rRNA" & grepl(rx[[k]], txt, ignore.case = TRUE)] <- k
    by <- cut(width, c(0, 99, 135, 1299, 1650, 2649, 3300, Inf),
              labels = make.unique(c("", "5S", "", "16S", "", "23S", ""), sep = "#"))
  } else {
    out <- oligo_guess_class(txt, width)
    out[grepl("RDN37|45S|47S|35S", txt, ignore.case = TRUE)] <- "pre-rRNA"
    organelle <- grepl("^AT[MC]G|mitochond|chloroplast|plastid|23S|l-rRNA|s-rRNA", txt, ignore.case = TRUE)
    out[organelle] <- "mt"
    big26 <- out == "rRNA" & grepl("26S|large subunit", txt, ignore.case = TRUE); out[big26] <- "25S/28S"
    out[out == "rRNA" & grepl("small subunit", txt, ignore.case = TRUE)] <- "18S"
    by <- cut(width, c(0, 99, 135, 139, 175, 899, 1100, 1399, 1699, 2260, 2999, 5599, Inf),
              labels = make.unique(c("", "5S", "", "5.8S", "", "mt", "", "mt", "18S", "LSU, partial or organelle", "25S/28S",
                                     "pre-rRNA"), sep = "#"))
  }
  by <- sub("#.*$", "", as.character(by))
  use <- out == "rRNA" & !is.na(by) & nzchar(by)
  out[use] <- paste0(by[use], " (by length)")
  out
}

#' rRNA features (type rRNA) of a GFF / GTF annotation
#' @return data.table(record, seqnames, start, end, strand, product), NULL when there are none
#' @noRd
oligo_annotation_rrna <- function(gff) {
  if (!file.exists(gff)) return(NULL)
  x <- tryCatch(suppressWarnings(fread(cmd = paste("awk -F'\\t' '$3==\"rRNA\"'", shQuote(gff)), sep = "\t", header = FALSE,
                                       quote = "", select = c(1L, 4L, 5L, 7L, 9L), colClasses = list(character = c(1L, 7L, 9L)),
                                       col.names = c("seqnames", "start", "end", "strand", "attr"))), error = function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  field <- function(k) { m <- regmatches(x$attr, regexec(paste0("(^|;)[ ]*", k, "[= ]\"?([^;\"]+)"), x$attr))
    vapply(m, function(v) if (length(v) >= 3L) v[3L] else NA_character_, "") }
  id <- field("ID"); id[is.na(id)] <- field("transcript_id")[is.na(id)]
  x[, record := gsub("[^A-Za-z0-9_.|-]", "_", sub("^(rna-|transcript:)", "", id))]
  x[, product := field("product")]
  x[is.na(record), record := paste0("rRNA_", .I[is.na(record)])]
  x <- x[end - start + 1L >= 50L & !duplicated(record)]
  if (nrow(x)) x[, .(record, seqnames, start, end, strand, product)] else NULL
}

oligo_annotation_sequences <- function(features, genome) {
  gr <- GenomicRanges::GRanges(features$seqnames, IRanges::IRanges(features$start, features$end))
  s <- Rsamtools::getSeq(Rsamtools::FaFile(genome), gr)
  minus <- features$strand == "-"
  s[minus] <- Biostrings::reverseComplement(s[minus])
  names(s) <- features$record
  s
}

#' Which rRNA reference the depletion oligos of an organism use
#'
#' In this order: \code{rrna_fasta} if given; the rRNA QC fasta (\code{rrna_qc_reference()}); the GTF-derived
#' \code{rRNA.fasta}; the rRNA features of the annotation (GFF of the txdb, else a GFF in the reference folder), cut out
#' of the genome: \code{rRNA.fasta} is empty for most RefSeq annotations although the GFF lists the rRNAs. A reference
#' without any large rRNA (18S / 28S or 16S / 23S) is not used: most rRNA reads would be reported as non-rRNA.
#' @return list(kind, source (file), files (inputs for the staleness check), organism, classes, features, genome,
#'   contains (named counts), missing, reason ("" when usable))
#' @noRd
oligo_rrna_spec <- function(organism, rrna_fasta = NULL, txdb = NULL, genome = NULL) {
  org <- oligo_reference_organism(organism)
  prok <- pathway_is_prokaryote(gsub("_", " ", org))
  dir <- oligo_reference_dir(org)
  empty <- list(kind = NA_character_, source = NA_character_, files = character(), organism = org, classes = NULL, features = NULL,
                genome = NULL, contains = list(), missing = character(), reason = "")
  describe <- function(x, check = TRUE) {
    k <- sub(" \\(by length\\)$", "", x$classes$class)
    x$contains <- as.list(table(k))
    want <- if (any(k %in% c("16S", "23S"))) c("16S", "23S") else c("18S", "25S/28S")
    x$missing <- if ("pre-rRNA" %in% k) character() else setdiff(want, k)
    if (check && !any(k %in% OLIGO_MAIN_CLASSES))
      x$reason <- paste0("the rRNA reference has no ", if (prok) "16S or 23S" else "nuclear 18S or 25S/28S", " (only ",
                         paste(unique(k), collapse = ", "), "): ", x$source)
    x
  }
  from_fasta <- function(fa, kind) {
    w <- Biostrings::fasta.seqlengths(fa); nm <- sub(" .*", "", names(w))
    cls_file <- file.path(dirname(fa), "classes.tsv")
    cls <- if (kind != "gtf_rRNA_fasta" && file.exists(cls_file)) {
      cl <- fread(cls_file); as.character(cl$class)[match(nm, as.character(cl$seqname))]
    } else oligo_rrna_class(nm, unname(w), prokaryote = prok)
    utils::modifyList(empty, list(kind = kind, source = fa, files = c(fa, if (kind != "gtf_rRNA_fasta") cls_file),
                                  classes = data.table(record = nm, class = cls)))
  }
  if (!is.null(rrna_fasta)) return(describe(from_fasta(rrna_fasta, "given"), check = FALSE))
  qc <- rrna_qc_reference(org, ref_dir = oligo_reference_root(), must_exist = FALSE)
  if (!is.na(qc)) return(describe(from_fasta(qc, "rrna_qc")))
  qc_expected <- file.path(dir, "rrna_qc", "v1", paste0(oligo_organism_folder(org), "_rRNA_qc_v1.fa"))
  gtf <- file.path(dir, "rRNA.fasta")
  best <- empty
  if (isTRUE(file.size(gtf) > 0)) best <- describe(from_fasta(gtf, "gtf_rRNA_fasta"))
  tried <- gtf
  if (is.na(best$kind) || nzchar(best$reason)) {
    ann <- if (!is.null(txdb) && length(txdb) == 1L && !is.na(txdb)) sub("\\.db$", "", path.expand(txdb))
    ann <- unique(c(ann, list.files(dir, "\\.gff3?$", full.names = TRUE)))
    fa <- if (is.null(genome) || !length(genome) || is.na(genome) || !nzchar(genome)) NULL else path.expand(genome)
    if (!is.null(fa) && file.exists(paste0(fa, ".fai"))) {
      chrom <- fread(paste0(fa, ".fai"), header = FALSE, select = 1L, colClasses = "character", sep = "\t")[[1L]]
      for (g in ann) {
        tried <- c(tried, g)
        feat <- oligo_annotation_rrna(g)
        if (!is.null(feat)) feat <- feat[seqnames %in% chrom]
        if (is.null(feat) || !nrow(feat)) next
        x <- describe(utils::modifyList(empty, list(kind = "annotation_rRNA", source = g, genome = fa, features = feat,
          classes = data.table(record = feat$record,
                               class = oligo_rrna_class(feat$record, feat$end - feat$start + 1L, feat$product, prok)))))
        if (!nzchar(x$reason)) { best <- x; break }
        if (is.na(best$kind)) best <- x
      }
    }
  }
  if (is.na(best$kind)) best$reason <- paste0("no rRNA is annotated in the reference (", oligo_organism_folder(org), ")")
  # a better reference that appears later makes the product stale
  best$files <- unique(c(qc_expected, tried, best$files))
  best
}
