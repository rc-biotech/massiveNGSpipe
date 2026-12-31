#' Depletion oligo candidates of an organism collection (QC only)
#'
#' Lists what a lab could deplete or block in the next Ribo-seq library of an organism, from STORED products only
#' (no realignment of libraries, no change to any pipeline output; reads are never removed from the data):
#' \itemize{
#'   \item technical candidates per library from the fastp JSON (\code{trim/report_<Run>.json}) and the adapter
#'     table (\code{trim/adapter_barcode_table.csv}): adapter, adapter-dimer %, too-short %, too-long %, reads
#'     without a removed adapter, and the most abundant trimmed sequences (the head of the collapsed reads
#'     \code{trim/*\/collapsed_trimmed_<Run>.fasta.gz}, which ORFik writes sorted by count);
#'   \item an organism ranking of adapters and of recurrent overrepresented non-rRNA sequences (annotated against
#'     the contaminant STAR index when given, labelled with gene symbol and biotype; nuclear tRNAs are not in the
#'     Ensembl contaminant fasta, so tRNA fragments may be labelled with a tRNA-derived lncRNA or left unannotated);
#'   \item biological candidates: the most abundant rRNA fragments in the RPF length window, clustered into peaks,
#'     with the antisense (reverse-complement) oligo of the dominant fragment, its position on the rRNA, its share of
#'     the reads and the number of libraries and studies that support it.
#' }
#' The rRNA hits come from ONE small STAR run of the pooled unique top sequences of all libraries against the rRNA
#' reference (\code{\link{rrna_qc_reference}}, else the GTF-derived \code{rRNA.fasta}, which lacks 18S/28S in human
#' and mouse). Shares are of all trimmed reads (fastp passed reads) and count only the \code{top_n} most abundant
#' unique sequences of each library, so they are lower bounds; \code{top_n_share} gives the covered fraction.
#' @name qc_oligos
NULL

#' Write the depletion oligo candidate tables of a collection
#'
#' Output (\code{out_dir}, default \code{<collection result folder>/QC}):
#' \itemize{
#'   \item \code{oligo_technical_by_library.csv}: one row per Run (fastp counts, adapter, top-sequence shares)
#'   \item \code{oligo_overrepresented_by_library.csv}: the \code{n_overrepresented} most abundant sequences per Run
#'   \item \code{oligo_technical_organism.csv}: adapters and recurrent non-rRNA sequences ranked over the collection
#'   \item \code{oligo_rrna_peaks.csv}: biological candidates (rRNA fragment peaks in the RPF window, ranked by the
#'     mean share per library) with \code{oligo_antisense}
#'   \item \code{oligo_rrna_peaks_by_study.csv}: share of the top \code{n_peaks_by_study} peaks per study
#'   \item \code{oligo_candidates_manifest.json}: parameters, references, counts, date
#' }
#' @param collection collection name (e.g. "all_samples-Homo_sapiens") or its ORFik experiment (RFP)
#' @param organism organism name, default \code{ORFik::organism(df)}
#' @param out_dir output folder, default \code{file.path(ORFik::resFolder(df), "QC")}
#' @param top_n most abundant unique trimmed sequences read per library (default 5000)
#' @param rpf_lengths fragment widths that count as RPF-sized (default 25:35)
#' @param min_share share of a library's reads above which a library supports a peak or sequence (default 0.001)
#' @param n_overrepresented sequences per library in the overrepresented table (default 10)
#' @param n_peaks_by_study peaks in the per-study table (default 100)
#' @param rrna_fasta rRNA reference fasta (a classes.tsv with seqname, class, source next to it is used); NULL resolves \code{rrna_qc_reference(organism, must_exist = FALSE)},
#'   else \code{<ref>/<organism>/rRNA.fasta}
#' @param trna_fasta tRNA reference used first to classify non-rRNA sequences (NULL: \code{trna_qc_reference(organism)},
#'   else \code{<ref>/<organism>/tRNA.fasta}; NA: skip)
#' @param contaminant_index STAR index used to annotate the remaining non-rRNA sequences (NULL: the organism's
#'   \code{STAR_index/contaminants_genomeDir} if it exists; NA: skip)
#' @param threads STAR threads
#' @param star path to STAR
#' @param BPPARAM BiocParallel param over studies (reading the JSON and collapsed reads)
#' @param cache_dir folder of the library and alignment cache (see \code{\link{oligo_cache}}); NULL (default): no cache,
#'   every library is read and every sequence is aligned. The tables are the same with and without a cache.
#' @param exclude_runs Run accessions to leave out: they are not read, not taken from the cache, and named in the manifest
#' @param old_collapsed collapsed files of an earlier trim: "report", "exclude" or "off", see \code{\link{oligo_cache}}
#' @return list of the written tables, invisibly
#' @export
oligo_candidates_update <- function(collection, organism = NULL, out_dir = NULL, top_n = 5000L, rpf_lengths = 25:35,
                                    min_share = 1e-3, n_overrepresented = 10L, n_peaks_by_study = 100L,
                                    rrna_fasta = NULL, trna_fasta = NULL, contaminant_index = NULL, threads = 4L,
                                    star = getOption("massiveNGSpipe.star_binary", ORFik::STAR.install()),
                                    BPPARAM = BiocParallel::SerialParam(), cache_dir = NULL,
                                    exclude_runs = getOption("massiveNGSpipe.oligo_exclude_runs"),
                                    old_collapsed = getOption("massiveNGSpipe.oligo_old_collapsed", "report")) {
  df <- if (is.character(collection)) ORFik::read.experiment(collection, validate = FALSE, output.env = new.env()) else collection
  stopifnot(all(df$libtype == "RFP"))
  if (is.null(organism)) organism <- ORFik::organism(df)
  if (is.null(out_dir)) out_dir <- file.path(ORFik::resFolder(df), "QC")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  lib <- oligo_libraries(df)
  excluded <- oligo_excluded_runs(exclude_runs, lib$Run)
  out <- oligo_candidates_build(lib[!(Run %in% excluded)], collection = if (is.character(collection)) collection else ORFik::name(df),
    organism = organism, txdb = df@txdb, genome = df@fafile, work_dir = file.path(out_dir, "oligo_reference"),
    tmp_dir = file.path(out_dir, "tmp_oligo"), top_n = top_n, rpf_lengths = rpf_lengths, min_share = min_share,
    n_overrepresented = n_overrepresented, n_peaks_by_study = n_peaks_by_study, rrna_fasta = rrna_fasta,
    trna_fasta = trna_fasta, contaminant_index = contaminant_index, threads = threads, star = star, BPPARAM = BPPARAM,
    cache_dir = cache_dir, excluded = excluded, old_collapsed = old_collapsed)
  oligo_write_tables(out, stats::setNames(file.path(out_dir, OLIGO_FILES), names(OLIGO_FILES)))
  message("- Depletion oligos: ", nrow(out$tables$oligo_rrna_peaks), " rRNA peaks, ",
          nrow(out$tables$oligo_technical_organism), " technical rows -> ", out_dir)
  invisible(out$tables)
}

# Output files (names and columns are read by RiboCrypt, R/qc_depletion_oligos.R)
OLIGO_FILES <- c(oligo_technical_by_library = "oligo_technical_by_library.csv",
                 oligo_overrepresented_by_library = "oligo_overrepresented_by_library.csv",
                 oligo_technical_organism = "oligo_technical_organism.csv", oligo_rrna_peaks = "oligo_rrna_peaks.csv",
                 oligo_rrna_peaks_by_study = "oligo_rrna_peaks_by_study.csv", manifest = "oligo_candidates_manifest.json")

oligo_write_tables <- function(out, paths) {
  for (n in names(out$tables)) oligo_fwrite_atomic(out$tables[[n]], paths[[n]])
  tmp <- paste0(paths[["manifest"]], ".tmp", Sys.getpid())
  jsonlite::write_json(out$manifest, tmp, auto_unbox = TRUE, pretty = TRUE)
  if (!file.rename(tmp, paths[["manifest"]])) stop("Could not write ", paths[["manifest"]])
  invisible(paths)
}

#' Compute the depletion oligo tables of a set of libraries (nothing is written outside tmp_dir, work_dir, cache_dir)
#' @param lib data.table(Run, study_dir, study), one row per Run, without the excluded Runs
#' @param excluded Runs of the collection that were left out, for the manifest
#' @return list(tables, manifest)
#' @noRd
oligo_candidates_build <- function(lib, collection, organism, txdb = NULL, genome = NULL, work_dir, tmp_dir, top_n = 5000L,
                                   rpf_lengths = 25:35, min_share = 1e-3, n_overrepresented = 10L, n_peaks_by_study = 100L,
                                   rrna_fasta = NULL, trna_fasta = NULL, contaminant_index = NULL, threads = 4L,
                                   star = getOption("massiveNGSpipe.star_binary", ORFik::STAR.install()),
                                   BPPARAM = BiocParallel::SerialParam(), cache_dir = NULL, excluded = character(),
                                   old_collapsed = "report") {
  old_collapsed <- oligo_old_collapsed_mode(old_collapsed)
  stopifnot(!any(excluded %in% lib$Run))
  if (!nrow(lib)) oligo_skip("every library is excluded")
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  dt_threads <- data.table::setDTthreads(threads)   # the default is half of all cores
  on.exit(data.table::setDTthreads(dt_threads), add = TRUE)
  if (!is.null(cache_dir)) work_dir <- file.path(cache_dir, "reference", oligo_organism_folder(organism))
  spec <- oligo_rrna_spec(organism, rrna_fasta, txdb, genome)
  if (nzchar(spec$reason)) oligo_skip(spec$reason)
  ref <- oligo_rrna_reference(organism, rrna_fasta, work_dir, spec = spec)
  idx <- rrna_qc_index(ref$fasta, ref$index_dir, star = star)
  if (is.null(contaminant_index)) contaminant_index <- oligo_contaminant_index(organism)
  message("- Depletion oligos: reading fastp JSON and top ", top_n, " sequences of ", nrow(lib), " libraries")
  per_study <- BiocParallel::bplapply(split(lib, factor(lib$study_dir, unique(lib$study_dir))), oligo_study_libraries,
                                      top_n = top_n, cache_dir = cache_dir, check_collapsed = old_collapsed, BPPARAM = BPPARAM)
  libs_read <- sum(vapply(per_study, `[[`, 0, "read")); libs_kept <- sum(vapply(per_study, `[[`, 0, "kept"))
  if (!is.null(cache_dir)) message("- Depletion oligos: ", libs_read, " libraries read, ", nrow(lib) - libs_read, " from the cache")
  per_lib <- unlist(lapply(per_study, `[[`, "libs"), recursive = FALSE, use.names = FALSE)
  per_lib <- per_lib[match(lib$Run, vapply(per_lib, function(x) x$tech$Run, ""))]
  check <- rbindlist(lapply(per_study, `[[`, "check"))
  rm(per_study)
  other_trim <- if (nrow(check)) check[state == "other_trim"] else data.table(Run = character(), sequences = numeric(), star_input = numeric())
  if (nrow(other_trim)) message("- Depletion oligos: ", nrow(other_trim), " collapsed files are not from the aligned trim",
                                if (old_collapsed == "exclude") ", left out" else " (reported in the manifest)")
  if (old_collapsed == "exclude" && nrow(other_trim)) {
    keep <- !(lib$Run %in% other_trim$Run)
    lib <- lib[keep]; per_lib <- per_lib[keep]
    if (!nrow(lib)) oligo_skip("every library is excluded")
  }
  tech <- rbindlist(lapply(per_lib, `[[`, "tech"), fill = TRUE)
  tech <- merge(lib[, .(Run, study)], tech, by = "Run", all.x = TRUE, sort = FALSE)
  ab <- oligo_adapter_tables(unique(lib$study_dir))
  if (nrow(ab)) tech <- merge(tech, ab, by = "Run", all.x = TRUE, sort = FALSE)
  top <- rbindlist(lapply(seq_along(per_lib), function(i) {
    x <- per_lib[[i]]$top; if (is.null(x) || !nrow(x)) return(NULL); x[, Run := lib$Run[i]]; x }))
  rm(per_lib)
  if (!nrow(top)) oligo_skip("no library has collapsed reads")
  tech[, topN_reads := top[, .(n = sum(count)), by = Run][tech, on = "Run", n]]
  tech[, total_reads := as.numeric(passed_reads)]
  # no JSON, or the collapsed reads hold more reads than fastp passed (collapsed from another trim): no denominator
  tech[, used_for_shares := collapsed_file == TRUE & !is.na(total_reads) & total_reads > 0 & total_reads >= topN_reads]
  tech[, top_n_share := fifelse(used_for_shares, topN_reads / total_reads, NA_real_)]
  top <- top[Run %in% tech[(used_for_shares), Run]]
  if (!nrow(top)) oligo_skip("no library has collapsed reads and a matching fastp report")
  # one STAR run of the pooled unique sequences
  useq <- unique(top$seq)
  message("- Depletion oligos: aligning ", length(useq), " unique sequences to ", basename(ref$fasta))
  hits <- oligo_align_cached(useq, idx, tmp_dir, threads, star, ref, organism, cache_dir)
  seqs_aligned <- attr(hits, "aligned")
  hits <- merge(hits, ref$classes, by = "record", all.x = TRUE, sort = FALSE)
  top[, totals := tech$total_reads[match(Run, tech$Run)]]
  top[, share := count / totals]
  top <- merge(top, hits, by = "seq", all.x = TRUE, sort = FALSE)
  top[, width := nchar(seq)]
  # contaminant annotation of recurrent non-rRNA sequences
  cand <- unique(top[is.na(record) & share >= min_share, seq])
  tref <- oligo_trna_reference(organism, trna_fasta, work_dir)
  trh <- NULL
  if (!is.null(tref) && length(cand)) {
    tidx <- rrna_qc_index(tref$fasta, tref$index_dir, star = star)
    trh <- tryCatch(oligo_align_unique(cand, tidx, tmp_dir, threads, star, record_order = tref$records, mismatches = 2L),
                    error = function(e) { message("  tRNA annotation skipped: ", conditionMessage(e)); NULL })
    if (!is.null(trh) && nrow(trh)) {
      trh[, label := oligo_trna_labels(record, tref$classes)]
      cand <- setdiff(cand, trh$seq)
    }
  }
  cont <- if (!is.na(contaminant_index) && length(cand))
    tryCatch(oligo_align_unique(cand, contaminant_index, tmp_dir, threads, star, record_order = NULL, mismatches = 1L),
             error = function(e) { message("  contaminant annotation skipped: ", conditionMessage(e)); NULL }) else NULL
  top[, class_label := fifelse(!is.na(record), paste0("rRNA:", class), "unannotated")]
  if (!is.null(cont) && nrow(cont)) {
    cont[, label := oligo_contaminant_labels(record, organism)]
    top[cont, `:=`(class_label = paste0("contaminant:", i.label), c_record = i.record, c_strand = i.strand,
                   c_start = i.start, c_end = i.end), on = "seq"]
  }
  if (!is.null(trh) && nrow(trh)) {
    top[trh, `:=`(class_label = i.label, c_record = i.record, c_strand = i.strand, c_start = i.start, c_end = i.end), on = "seq"]
  }
  top[class_label == "unannotated" & grepl("^A{10,}$|^(.)\\1{9,}$", seq), class_label := "homopolymer"]
  # per-library summaries
  rr <- top[!is.na(record), .(rRNA_share_topN = sum(count)), by = Run]
  rrp <- top[!is.na(record) & width %in% rpf_lengths, .(rRNA_rpf_share_topN = sum(count)), by = Run]
  tech[rr, rRNA_share_topN := i.rRNA_share_topN / total_reads, on = "Run"]
  tech[rrp, rRNA_rpf_share_topN := i.rRNA_rpf_share_topN / total_reads, on = "Run"]
  tech[(used_for_shares) & is.na(rRNA_share_topN), rRNA_share_topN := 0]
  tech[(used_for_shares) & is.na(rRNA_rpf_share_topN), rRNA_rpf_share_topN := 0]
  setorder(top, Run, -count)
  ov <- top[, .SD[seq_len(min(.N, n_overrepresented))], by = Run,
            .SDcols = c("seq", "width", "count", "share", "class_label", "record", "start")]
  ov[, rank := seq_len(.N), by = Run]
  ov <- merge(lib[, .(Run, study)], ov, by = "Run", sort = FALSE)
  t1 <- ov[rank == 1L, .(Run, top1_seq = seq, top1_share = share, top1_class = class_label)]
  tech <- merge(tech, t1, by = "Run", all.x = TRUE, sort = FALSE)
  # organism tables
  top[, study := lib$study[match(Run, lib$Run)]]
  org_tech <- oligo_technical_ranking(tech, top, min_share)
  peaks <- oligo_rrna_peaks(top[!is.na(record) & width %in% rpf_lengths], ref, tech[(used_for_shares), .(Run, study)],
                            min_share = min_share)
  by_study <- oligo_peaks_by_study(peaks, n_peaks_by_study)
  peaks$by_study <- NULL
  setcolorder(tech, c("Run", "study"))
  out <- list(oligo_technical_by_library = tech, oligo_overrepresented_by_library = ov,
              oligo_technical_organism = org_tech, oligo_rrna_peaks = peaks$peaks,
              oligo_rrna_peaks_by_study = by_study)
  man <- list(product = "depletion oligo candidates", function_name = "massiveNGSpipe::oligo_candidates_update",
              version = as.character(utils::packageVersion("massiveNGSpipe")), date_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
              collection = collection, organism = organism,
              rrna_fasta = ref$fasta, rrna_reference_kind = ref$kind, rrna_reference_source = spec$source,
              rrna_reference_organism = spec$organism, rrna_classes = as.list(spec$contains),
              rrna_missing = I(spec$missing), rrna_records = length(ref$records),
              trna_fasta = if (is.null(tref)) NA_character_ else tref$fasta, trna_reference_kind = if (is.null(tref)) NA_character_ else tref$kind,
              contaminant_index = contaminant_index,
              top_n = top_n, rpf_lengths = range(rpf_lengths), min_share = min_share,
              libraries = nrow(lib), libraries_with_collapsed = sum(tech$collapsed_file %in% TRUE),
              libraries_used_for_shares = sum(tech$used_for_shares %in% TRUE),
              libraries_with_fastp_json = sum(!is.na(tech$raw_reads)), unique_sequences = length(useq),
              rrna_peaks = nrow(out$oligo_rrna_peaks),
              cache_dir = if (is.null(cache_dir)) NA_character_ else cache_dir, libraries_read = libs_read,
              libraries_kept_after_file_removal = libs_kept, sequences_aligned = seqs_aligned,
              runs_excluded = I(as.character(excluded)), old_collapsed = old_collapsed,
              collapsed_check = if (nrow(check)) as.list(table(check$state)),
              runs_old_collapsed = other_trim[, .(run = Run, sequences_in_file = sequences, star_input_reads = star_input)],
              note = "QC only: shares are lower bounds from the top_n unique sequences per library; no read is removed from any pipeline output.")
  list(tables = out, manifest = man)
}

#' Technical counts of one fastp JSON report
#' @param json path of a fastp JSON report (NULL gives a row of NA)
#' @return one-row data.table: raw_reads, passed_reads, adapter, adapter_trimmed_pct, dimer_pct, too_short_pct,
#'   too_long_pct, low_quality_pct, too_many_N_pct, duplication_pct
#' @export
oligo_fastp_stats <- function(json) {
  na <- data.table(raw_reads = NA_real_, passed_reads = NA_real_, adapter = NA_character_, adapter_trimmed_pct = NA_real_,
                   dimer_pct = NA_real_, too_short_pct = NA_real_, too_long_pct = NA_real_, low_quality_pct = NA_real_,
                   too_many_N_pct = NA_real_, duplication_pct = NA_real_)
  if (is.null(json)) return(na)
  j <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  raw <- num(j$summary$before_filtering$total_reads)
  if (!is.na(raw) && !is.null(j$read2_before_filtering)) raw <- raw / 2  # paired: count read pairs
  fr <- j$filtering_result
  pct <- function(x) 100 * num(x) / ifelse(is.na(raw) || raw == 0, NA_real_, if (is.null(j$read2_before_filtering)) raw else 2 * raw)
  ad <- j$adapter_cutting$read1_adapter_sequence
  if (is.null(ad) || identical(ad, "unspecified")) {
    m <- regmatches(j$command %||% "", regexpr("--adapter_sequence[= ]+[ACGTN]+", j$command %||% ""))
    ad <- if (length(m)) sub("--adapter_sequence[= ]+", "", m) else NA_character_
  }
  passed <- num(j$summary$after_filtering$total_reads)
  if (!is.na(passed) && !is.null(j$read2_after_filtering)) passed <- passed / 2
  data.table(raw_reads = raw, passed_reads = passed, adapter = as.character(ad),
             adapter_trimmed_pct = pct(j$adapter_cutting$adapter_trimmed_reads),
             dimer_pct = pct(fr$adapter_dimer_reads), too_short_pct = pct(fr$too_short_reads),
             too_long_pct = pct(fr$too_long_reads), low_quality_pct = pct(fr$low_quality_reads),
             too_many_N_pct = pct(fr$too_many_N_reads), duplication_pct = 100 * num(j$duplication$rate))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Collapsed trimmed reads of Runs of one study (NA if none); the trim folder is listed once
#' @noRd
oligo_collapsed_file <- function(trim_dir, run) {
  f <- list.files(trim_dir, pattern = "^collapsed_trimmed_.*\\.(fasta|fa)(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  f <- f[!grepl("/(old|backup|bak)", f, ignore.case = TRUE)]
  f <- f[order(nchar(dirname(f)))]
  id <- sub("^collapsed_trimmed_", "", sub("\\.(fasta|fa)(\\.gz)?$", "", basename(f)))
  hit <- match(run, id)
  mate1 <- match(paste0(run, "_1"), id)
  # shallowest folder first, as before; <Run> before <Run>_1 in the same folder
  use <- ifelse(is.na(hit) | (!is.na(mate1) & nchar(dirname(f))[mate1] < nchar(dirname(f))[hit]), mate1, hit)
  f[use]
}

#' Most abundant unique sequences of a collapsed read file
#'
#' Reads the first \code{top_n} records of an ORFik collapsed fasta (\code{>seq<i>_x<count>}, written sorted by
#' count) and returns them sorted by count (the file order is not trusted).
#' @param collapsed_fasta collapsed reads (fasta, may be gzipped)
#' @param top_n number of records to read
#' @return data.table(seq, count)
#' @export
oligo_top_sequences <- function(collapsed_fasta, top_n = 5000L) {
  con <- if (grepl("\\.gz$", collapsed_fasta)) gzfile(collapsed_fasta, "r") else file(collapsed_fasta, "r")
  on.exit(close(con))
  l <- readLines(con, n = 2L * top_n, warn = FALSE)
  if (length(l) < 2L) return(data.table(seq = character(), count = numeric()))
  h <- startsWith(l, ">")
  if (!h[1L]) stop("not a fasta file: ", collapsed_fasta)
  # some files wrap long sequences over several lines: read on until top_n records are complete
  while (sum(h) <= top_n && length(more <- readLines(con, n = top_n, warn = FALSE))) {
    l <- c(l, more); h <- c(h, startsWith(more, ">"))
    if (!any(!h[-1L] & !h[-length(h)])) break   # not wrapped: 2 * top_n lines are top_n records
  }
  id <- cumsum(h)
  use <- id <= top_n; l <- l[use]; h <- h[use]; id <- id[use]
  s <- if (all(h == rep_len(c(TRUE, FALSE), length(h)))) l[!h] else
    vapply(split(l[!h], factor(id[!h], seq_len(max(id)))), paste, "", collapse = "", USE.NAMES = FALSE)
  x <- data.table(seq = toupper(s), count = rrna_qc_multiplicity(sub(" .*", "", substring(l[h], 2L))))
  x <- x[nzchar(seq)]
  x <- x[, .(count = sum(count)), by = seq]
  setorder(x, -count)
  x[]
}

#' Adapter tables of the studies (Run, no_adapter_removed_pct, barcode sizes)
#' @noRd
oligo_adapter_tables <- function(study_dirs) {
  a <- rbindlist(lapply(study_dirs, function(d) {
    f <- file.path(d, "trim", "adapter_barcode_table.csv")
    if (!file.exists(f)) return(NULL)
    a <- tryCatch(fread(f, colClasses = "character"), error = function(e) NULL)
    if (is.null(a) || !"id" %in% names(a)) return(NULL)
    g <- function(col) if (col %in% names(a)) suppressWarnings(as.numeric(a[[col]])) else NA_real_
    data.table(Run = a$id, no_adapter_removed_pct = g("reads_no_adapter_removed fastp(%)"),
               barcode5p_size = g("barcode5p_size"), barcode3p_size = g("barcode3p_size"))
  }), fill = TRUE)
  if (nrow(a)) a[!duplicated(Run)] else a
}

#' rRNA reference used for the oligo candidates
#'
#' The reference chosen by \code{oligo_rrna_spec()}. Copies (deduplicated GTF records, records cut out of the genome)
#' and their STAR index are written to \code{work_dir}; the references folder is never modified.
#' @return list(fasta, index_dir, classes = data.table(record, class, source), records, seqs, kind)
#' @noRd
oligo_rrna_reference <- function(organism, rrna_fasta = NULL, work_dir, spec = oligo_rrna_spec(organism, rrna_fasta)) {
  if (nzchar(spec$reason)) oligo_skip(spec$reason)
  s <- if (identical(spec$kind, "annotation_rRNA")) oligo_annotation_sequences(spec$features, spec$genome) else NULL
  oligo_load_reference(spec$source, spec$kind, work_dir, organism, "rRNA",
                       function(nm, w) spec$classes$class[match(nm, spec$classes$record)], seqs = s)
}

#' Load a small QC reference (fasta + classes.tsv next to it, else deduplicated copy with guessed classes in work_dir)
#' @noRd
oligo_load_reference <- function(fasta_in, kind, work_dir, organism, prefix, guess, seqs = NULL) {
  s <- if (is.null(seqs)) Biostrings::readDNAStringSet(fasta_in) else seqs
  names(s) <- sub(" .*", "", names(s))
  cls_file <- file.path(dirname(fasta_in), "classes.tsv")
  sub_dir <- file.path(work_dir, prefix)
  if (kind %in% c("rrna_qc", "trna_qc", "given") && file.exists(cls_file)) {
    cl <- fread(cls_file)
    classes <- data.table(record = as.character(cl$seqname), class = as.character(cl$class),
                          source = if ("source" %in% names(cl)) as.character(cl$source) else NA_character_)
    index_dir <- file.path(dirname(fasta_in), "STAR_index")
    # index in the work folder: named by content, so a changed fasta gets a new index
    if (!file.exists(file.path(index_dir, "SA")))
      index_dir <- file.path(sub_dir, paste0("STAR_index_", digest::digest(as.character(s), algo = "xxhash64")))
    fasta <- fasta_in
  } else {
    s <- s[!duplicated(as.character(s)) & !duplicated(names(s))]
    dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)
    fasta <- file.path(sub_dir, paste0(gsub(" +", "_", tolower(organism)), "_", prefix, "_oligo.fa"))
    old <- if (file.exists(fasta)) Biostrings::readDNAStringSet(fasta) else NULL
    if (is.null(old) || !identical(as.character(old), as.character(s))) {
      Biostrings::writeXStringSet(s, fasta); unlink(file.path(sub_dir, "STAR_index"), recursive = TRUE)
    }
    classes <- data.table(record = names(s), class = guess(names(s), Biostrings::width(s)), source = NA_character_)
    index_dir <- file.path(sub_dir, "STAR_index")
  }
  classes <- classes[record %in% names(s)]
  seqs <- stats::setNames(as.character(s), names(s))
  list(fasta = fasta, index_dir = index_dir, classes = classes, records = names(s), seqs = seqs, kind = kind)
}

#' Versioned tRNA QC fasta of an organism
#'
#' Resolves \code{<ref_dir>/<organism>/trna_qc/<version>/<organism>_tRNA_qc_<version>.fa} (GtRNAdb high-confidence mature
#' nuclear tRNAs + CCA and the Ensembl mitochondrial tRNAs, with \code{classes.tsv}, MANIFEST and README). QC and labels
#' only: the pipeline contaminant reference \code{tRNA.fasta} is separate.
#' @inheritParams rrna_qc_reference
#' @return path of the fasta (character), or NA_character_
#' @export
trna_qc_reference <- function(organism, version = "v1", ref_dir = ORFik::config()["ref"], must_exist = TRUE) {
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism), nzchar(organism),
            is.character(version), length(version) == 1, grepl("^v[0-9]+$", version))
  org <- gsub(" +", "_", tolower(trimws(organism)))
  fa <- file.path(path.expand(unname(ref_dir)), org, "trna_qc", version, paste0(org, "_tRNA_qc_", version, ".fa"))
  if (file.exists(fa)) return(fa)
  if (must_exist) stop("No tRNA QC reference ", version, " for ", org, " (expected ", fa, ")")
  NA_character_
}

#' tRNA reference for the oligo classification: trna_qc v1, else the organism's tRNA.fasta, else NULL
#' @noRd
oligo_trna_reference <- function(organism, trna_fasta = NULL, work_dir) {
  if (identical(trna_fasta, NA) || identical(trna_fasta, NA_character_)) return(NULL)
  kind <- "given"
  if (is.null(trna_fasta)) {
    organism <- oligo_reference_organism(organism)
    trna_fasta <- trna_qc_reference(organism, must_exist = FALSE); kind <- "trna_qc"
    if (is.na(trna_fasta)) {
      trna_fasta <- file.path(oligo_reference_dir(organism), "tRNA.fasta")
      kind <- "tRNA_fasta"
      if (!isTRUE(file.size(trna_fasta) > 0)) return(NULL)   # missing, or no tRNA annotated (empty file)
    }
  }
  oligo_load_reference(trna_fasta, kind, work_dir, organism, "tRNA", function(nm, w) rep("tRNA", length(nm)))
}

oligo_guess_class <- function(nm, width) {
  out <- rep("rRNA", length(nm))
  rx <- c(`5.8S` = "5[._-]?8S|RDN58|Rn5-8s", `5S` = "(^|[^.0-9])5S|RDN5-|Rn5s", `18S` = "18S|RDN18|Rn18s",
          `25S/28S` = "2[58]S|RDN25|Rn28s", spacer = "ETS|ITS", mt = "^mt|MT-RNR|rnl|rns|15S|21S|12S|16S")
  for (k in names(rx)) out[out == "rRNA" & grepl(rx[[k]], nm, ignore.case = TRUE)] <- k
  out
}

#' Align unique sequences once to a small STAR index; best alignment per sequence
#'
#' End-to-end, no splicing, at most \code{mismatches} mismatches; among equally good alignments the record that
#' comes first in \code{record_order} wins (e.g. the 45S-split records before the 18S/28S variant records).
#' @return data.table(seq, record, start, end, strand, mismatches)
#' @noRd
oligo_align_unique <- function(seqs, index_dir, tmp_dir, threads, star, record_order = NULL, mismatches = 2L) {
  empty <- data.table(seq = character(), record = character(), start = integer(), end = integer(),
                      strand = character(), mismatches = integer())
  seqs <- unique(seqs[nchar(seqs) >= 15L])
  if (!length(seqs)) return(empty)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
  pre <- file.path(tmp_dir, paste0("oligo_", basename(index_dir), "_", Sys.getpid(), "_"))
  fa <- paste0(pre, "in.fa")
  writeLines(paste0(">q", seq_along(seqs), "\n", seqs), fa)
  on.exit(unlink(c(fa, paste0(pre, c("Aligned.out.sam", "Log.out", "Log.progress.out", "SJ.out.tab", "Log.final.out")),
                   paste0(pre, "tmp")), recursive = TRUE), add = TRUE)
  args <- c("--genomeDir", index_dir, "--readFilesIn", fa, "--runThreadN", threads, "--alignIntronMax", 1,
            "--alignEndsType", "EndToEnd", "--outFilterMismatchNmax", mismatches, "--outFilterMultimapNmax", 1000,
            "--outSAMmultNmax", -1, "--outSAMattributes", "NM", "--outSAMmode", "NoQS", "--outSAMunmapped", "None",
            "--outSAMtype", "SAM", "--outFilterScoreMinOverLread", 0, "--outFilterMatchNminOverLread", 0,
            "--outFilterMatchNmin", 15, "--outFileNamePrefix", pre, "--outTmpDir", paste0(pre, "tmp"))
  # many rRNA copies (zebrafish: 1968 records): STAR drops seeds with > 50 and reads with > 1000 loci by default
  n_rec <- if (is.null(record_order)) 0L else length(record_order)
  if (n_rec > 25L) args <- c(args, "--winAnchorMultimapNmax", 2L * n_rec)
  if (n_rec > 500L) args[match("--outFilterMultimapNmax", args) + 1L] <- 2L * n_rec
  st <- system2(star, args, stdout = FALSE, stderr = FALSE)
  sam <- paste0(pre, "Aligned.out.sam")
  if (st != 0 || !file.exists(sam)) stop("STAR alignment failed against ", index_dir)
  h <- tryCatch(suppressWarnings(fread(cmd = paste("grep -v '^@'", shQuote(sam)), sep = "\t", header = FALSE,
                                       select = c(1:4, 6, 10, 12), fill = TRUE,
                                       col.names = c("qname", "flag", "record", "pos", "cigar", "read", "nm"))),
                error = function(e) NULL)
  if (is.null(h) || !nrow(h)) return(empty)
  h <- h[grepl("^[0-9]+M$", cigar)]
  h[, mismatches := as.integer(sub("^NM:i:", "", nm))]
  h[, `:=`(seq = seqs[as.integer(sub("^q", "", qname))], strand = fifelse(bitwAnd(flag, 16L) == 0L, "+", "-"),
           start = as.integer(pos), end = as.integer(pos) + as.integer(sub("M$", "", cigar)) - 1L,
           record = as.character(record))]
  h[, prio := if (is.null(record_order)) 0L else match(record, record_order)]
  setorder(h, qname, mismatches, prio)
  h <- h[!duplicated(qname)]
  h[, .(seq, record, start, end, strand, mismatches)]
}

#' Organism ranking of technical candidates
#' @noRd
oligo_technical_ranking <- function(tech, top, min_share) {
  ad <- tech[!is.na(adapter) & nzchar(adapter), .(n_libraries = .N, n_studies = uniqueN(study),
                                                   median_dimer_pct = as.numeric(stats::median(dimer_pct, na.rm = TRUE)),
                                                   median_too_short_pct = as.numeric(stats::median(too_short_pct, na.rm = TRUE)),
                                                   median_adapter_trimmed_pct = as.numeric(stats::median(adapter_trimmed_pct, na.rm = TRUE))),
             by = .(sequence = adapter)]
  ad[, `:=`(kind = "adapter", width = nchar(sequence), label = "3' adapter (fastp)")]
  n_lib <- uniqueN(top$Run)
  # length variants (same first 20 nt) are one candidate; the most abundant variant represents it
  nr <- top[is.na(record)]
  # contaminant hits: overlapping hits on the same record (5' or 3' length variants) are one candidate
  nr[, grp := paste0("u:", substring(seq, 1L, 20L))]
  if ("c_record" %in% names(nr) && any(!is.na(nr$c_record))) {
    h <- unique(nr[!is.na(c_record), .(c_record, c_strand, c_start, c_end, seq)])
    w <- nr[!is.na(c_record), .(w = sum(share)), by = seq]
    h[, w := w$w[match(seq, w$seq)]]
    h[, cl := oligo_greedy_cluster(c_record, c_strand, c_start, c_end, w)]
    nr[h, grp := paste0("c:", i.cl), on = "seq"]
  }
  rep_seq <- nr[, .(n = sum(count)), by = .(grp, seq)][order(-n)][!duplicated(grp), .(grp, sequence = seq)]
  per <- nr[, .(share = sum(share), label = class_label[which.max(count)]), by = .(grp, Run, study)]
  ov <- per[share >= min_share, .(n_libraries = uniqueN(Run), n_studies = uniqueN(study), mean_share_supporting = mean(share),
                                  max_share = max(share), label = label[1]), by = grp]
  ov <- merge(ov, rep_seq, by = "grp")[, grp := NULL]
  ov[, `:=`(kind = "overrepresented_non_rRNA", width = nchar(sequence), frac_libraries = n_libraries / n_lib)]
  ov <- ov[n_studies >= 2L]
  setorder(ov, -n_studies, -n_libraries, -mean_share_supporting)
  setorder(ad, -n_libraries)
  res <- rbind(ad, ov, fill = TRUE)
  res[, rank := seq_len(.N), by = kind]
  setcolorder(res, c("kind", "rank", "sequence", "width", "label", "n_libraries", "n_studies"))
  res[]
}

#' Cluster rRNA fragments into peaks and design the antisense oligo of each peak
#'
#' Fragments (record, strand, start, end) are ordered by their mean share per library; each fragment joins the first
#' peak whose seed fragment it overlaps by at least \code{min_overlap} of the shorter of the two, otherwise it seeds
#' a new peak. The oligo is the reverse complement of the seed fragment's reference sequence.
#' @param frags data.table of rRNA hits per library (Run, study, record, strand, start, end, count, share)
#' @param ref list from oligo_rrna_reference
#' @param libs data.table(Run, study) of the libraries with collapsed reads (the denominators)
#' @return list(peaks, by_study)
#' @noRd
oligo_rrna_peaks <- function(frags, ref, libs, min_share = 1e-3, min_overlap = 0.5, max_peaks = 2000L) {
  n_lib <- nrow(libs)
  if (!nrow(frags)) return(oligo_empty_peaks())
  f <- frags[, .(reads = sum(count), sum_share = sum(share)), by = .(record, strand, start, end)]
  f[, mean_share := sum_share / n_lib]
  setorder(f, -mean_share)
  pk <- oligo_greedy_cluster(f$record, f$strand, f$start, f$end, f$mean_share, min_overlap, max_peaks)
  f[, peak := pk]
  f <- f[!is.na(peak)]
  per_lib <- merge(frags, f[, .(record, strand, start, end, peak)], by = c("record", "strand", "start", "end"))
  pl <- per_lib[, .(share = sum(share), reads = sum(count)), by = .(peak, Run, study)]
  # span: fragments carrying >= 5% of the peak's mean share
  f[, peak_share := sum(mean_share), by = peak]
  span <- f[mean_share >= 0.05 * peak_share, .(span_start = min(start), span_end = max(end)), by = peak]
  seed <- f[f[, .I[1], by = peak]$V1, .(peak, record, strand, seed_start = start, seed_end = end,
                                         seed_share_of_peak = mean_share / peak_share)]
  st <- pl[, .(reads = sum(reads), mean_share = sum(share) / n_lib,
               median_share = stats::median(c(share, rep(0, n_lib - .N))),
               n_libraries = sum(share >= min_share), n_studies = uniqueN(study[share >= min_share])), by = peak]
  st[, `:=`(frac_libraries = n_libraries / n_lib, frac_studies = n_studies / uniqueN(libs$study))]
  p <- merge(seed, st, by = "peak")
  p <- merge(p, span, by = "peak")
  p <- merge(p, ref$classes, by = "record", all.x = TRUE, sort = FALSE)
  p[, seed_width := seed_end - seed_start + 1L]
  p[, fragment_seq := substring(ref$seqs[record], seed_start, seed_end)]
  p[strand == "-", fragment_seq := oligo_revcomp(fragment_seq)]
  p[, oligo_antisense := oligo_revcomp(fragment_seq)]
  p[, oligo_gc_pct := 100 * nchar(gsub("[^GC]", "", oligo_antisense)) / nchar(oligo_antisense)]
  off <- suppressWarnings(as.integer(sub("^.*:([0-9]+)-[0-9]+$", "\\1", p$source)))
  p[, source_start := fifelse(!is.na(off), off + seed_start - 1L, NA_integer_)]
  p[, source_acc := fifelse(!is.na(off), sub(":.*$", "", source), NA_character_)]
  setorder(p, -mean_share)
  p[, rank := seq_len(.N)]
  p[, peak_id := sprintf("P%04d", rank)]
  pl[, peak_id := p$peak_id[match(peak, p$peak)]]
  p <- p[, .(peak_id, rank, record, class, strand, seed_start, seed_end, seed_width, source_acc, source_start,
             span_start, span_end, fragment_seq, oligo_antisense, oligo_gc_pct, mean_share_pct = 100 * mean_share,
             median_share_pct = 100 * median_share, reads, n_libraries, frac_libraries, n_studies, frac_studies,
             seed_share_of_peak)]
  list(peaks = p, by_study = pl)
}

#' Peak tables of a collection without rRNA hits in the RPF window (all columns, no rows)
#' @noRd
oligo_empty_peaks <- function() {
  ch <- character(); nu <- numeric(); int <- integer()
  list(peaks = data.table(peak_id = ch, rank = int, record = ch, class = ch, strand = ch, seed_start = int, seed_end = int,
                          seed_width = int, source_acc = ch, source_start = int, span_start = int, span_end = int,
                          fragment_seq = ch, oligo_antisense = ch, oligo_gc_pct = nu, mean_share_pct = nu,
                          median_share_pct = nu, reads = nu, n_libraries = int, frac_libraries = nu, n_studies = int,
                          frac_studies = nu, seed_share_of_peak = nu),
       by_study = data.table(peak = int, Run = ch, study = ch, share = nu, reads = nu, peak_id = ch))
}

#' Greedy clustering of intervals: in order of decreasing weight, an interval joins the first cluster whose seed it
#' overlaps by >= min_overlap of the shorter one (same record and strand), else seeds a new cluster (max_clusters)
#' @return integer cluster id per interval (NA when max_clusters was reached), ids ordered by seed weight
#' @noRd
oligo_greedy_cluster <- function(record, strand, start, end, weight, min_overlap = 0.5, max_clusters = .Machine$integer.max) {
  n <- length(start); record <- rep_len(as.character(record), n); strand <- rep_len(as.character(strand), n)
  o <- order(-weight)
  s_rec <- character(); s_str <- character(); s_start <- integer(); s_end <- integer()
  pk <- rep(NA_integer_, length(o))
  for (i in o) {
    ov <- pmin(s_end, end[i]) - pmax(s_start, start[i]) + 1L
    w <- pmin(s_end - s_start + 1L, end[i] - start[i] + 1L)
    j <- which(s_rec == record[i] & s_str == strand[i] & ov >= min_overlap * w)
    if (length(j)) pk[i] <- j[1] else if (length(s_rec) < max_clusters) {
      s_rec <- c(s_rec, record[i]); s_str <- c(s_str, strand[i])
      s_start <- c(s_start, start[i]); s_end <- c(s_end, end[i]); pk[i] <- length(s_rec)
    }
  }
  pk
}

oligo_peaks_by_study <- function(peaks, n_peaks) {
  pl <- peaks$by_study
  keep <- peaks$peaks$peak_id[seq_len(min(n_peaks, nrow(peaks$peaks)))]
  pl <- pl[peak_id %in% keep]
  if (!nrow(pl)) return(data.table(peak_id = character(), study = character(), libraries = integer(),
                                   mean_share_pct = numeric(), max_share_pct = numeric()))
  res <- pl[, .(libraries_with_reads = .N, mean_share_pct_with_reads = 100 * mean(share), max_share_pct = 100 * max(share)),
            by = .(peak_id, study)]
  setorder(res, peak_id, -mean_share_pct_with_reads)
  res[]
}

#' Gene symbol and biotype of contaminant transcript records (record name when not found)
#' @noRd
oligo_contaminant_labels <- function(records, organism) {
  d <- oligo_reference_dir(oligo_reference_organism(organism))
  lab <- records
  sym <- file.path(d, "gene_symbol_tx_table.fst"); bt <- file.path(d, "biotype_per_gene.fst")
  if (!file.exists(sym)) return(lab)
  s <- setDT(fst::read_fst(sym, columns = c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name")))
  s <- s[ensembl_tx_name %in% records][!duplicated(ensembl_tx_name)]
  if (file.exists(bt)) {
    b <- setDT(fst::read_fst(bt))[!duplicated(gene_id)]
    s[, biotype := b$biotype[match(ensembl_gene_id, b$gene_id)]]
  } else s[, biotype := NA_character_]
  i <- match(records, s$ensembl_tx_name)
  nm <- fifelse(is.na(s$external_gene_name[i]) | !nzchar(s$external_gene_name[i]), s$ensembl_gene_id[i], s$external_gene_name[i])
  ok <- !is.na(i)
  lab[ok] <- paste0(nm[ok], fifelse(is.na(s$biotype[i][ok]), "", paste0(" (", s$biotype[i][ok], ")")))
  lab
}

#' "tRNA:<isotype-anticodon>" (nuclear, from trna_qc classes), "tRNA:mt:<gene>" or "tRNA:<record>"
#' @noRd
oligo_trna_labels <- function(record, classes) {
  cl <- classes$class[match(record, classes$record)]
  fifelse(!is.na(cl) & startsWith(cl, "tRNA_nuclear:"), paste0("tRNA:", sub("^tRNA_nuclear:", "", cl)),
          fifelse(!is.na(cl) & cl == "tRNA_mt", paste0("tRNA:mt:", record), paste0("tRNA:", record)))
}

oligo_revcomp <- function(x) {
  out <- rep(NA_character_, length(x)); ok <- !is.na(x) & nzchar(x)
  if (any(ok)) out[ok] <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x[ok])))
  out
}

oligo_fwrite_atomic <- function(x, path) {
  tmp <- paste0(path, ".tmp", Sys.getpid())
  fwrite(x, tmp)
  if (!file.rename(tmp, path)) stop("Could not write ", path)
  invisible(path)
}
