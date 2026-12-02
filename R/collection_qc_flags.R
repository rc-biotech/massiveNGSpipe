# Collection QC features v2 and review flags (port of open_workspace/claude-megafst/qc_features_v2_20261130, Håkon
# 2026-12-02 "of course we want all good ideas; review and add what you think is relevant").
# Flags are review triggers only: nothing here changes KEEP, offsets or any pipeline input.

#' Per-library QC features and review flags of an organism collection
#'
#' Computes QC features of every library of a Ribo-seq collection from STORED products only (no reads, BAM or ofst
#' files are opened) and derives review flags from study- and collection-relative scores. The flags are review
#' triggers: no KEEP change, reshift or relabel is made. Output, under the collection result folder:
#' \itemize{
#'   \item \code{QC_STATS/qc_features_v2.fst}: one row per Run (features, scores, \code{flags}, \code{n_flags},
#'     \code{severe})
#'   \item \code{QC_STATS/qc_flags_v2.csv}: long table Run, study, flag, group, severe, detail
#'   \item \code{QC_STATS/qc_flags_v2_summary.csv}: libraries per flag
#' }
#' Inputs per study (all-mapper branch): \code{QC_STATS/Ribo_frames_all.csv} or the per-sample shift QC cache
#' (\code{<Run>_frames.csv}, \code{<Run>_hitmap.rds}), \code{pshifted/shifting_table.rds},
#' \code{ofst/read_length_distribution/<Run>.csv}, \code{LOGS*/00_STAR_LOG_table.csv},
#' \code{QC_STATS/expanded_alignment_metrics.csv}; per collection: \code{QC_STATS/countTable_{cds,leaders,trailers}.qs}
#' and \code{meta_collection_tables/meta_collection_table_{TIS,TTS}.fst} (+ \code{motif_manifest.fst}: metaprofiles of
#' libraries whose coverage changed since are treated as missing). Study features are cached per study in
#' \code{QC_STATS/qc_features_v2_cache/} keyed by the input file mtimes, so a rerun recomputes only changed studies.
#'
#' Flags (thresholds as validated on 20,064 libraries, 30 Nov 2026):
#' periodicity (\code{period_weak}, \code{period_drop_vs_study}), mis-shift (\code{misshift_residue},
#' \code{misshift_lengths}, \code{misshift_offset}, \code{misshift_tis_peak}, \code{misshift_mito_cytosolic_mode}),
#' trimming (\code{trim_modal_length_shift}, \code{trim_mapped_length_vs_study}, \code{trim_mapped_length_short},
#' \code{trim_short_vs_species}), mapping (\code{unique_share_drop_vs_study}: a library whose unique-mapper share
#' collapses vs its study, e.g. rRNA-dominated), mito (\code{mito_enriched_unlabelled}, \code{mito_label_not_enriched}),
#' duplicates (\code{duplicate_identical}, \code{duplicate_technical_split}), RNA-like (\code{rna_like_utr3},
#' \code{rna_like_aperiodic_utr}), \code{low_complexity}, \code{low_uniformity}, \code{peak_ratio_outlier}, inhibitor
#' consistency (\code{inhibitor_unlabelled_start_accumulation}, \code{inhibitor_label_without_signature}),
#' \code{very_low_depth}; informational (not counted as problems): \code{lanes_same_library}, \code{tis_peak_plus12},
#' \code{fig1J_fail}. With \code{extended_qc} also \code{ncRNA_dominated}, \code{antisense}, \code{intron_outlier},
#' \code{trim_end_composition}, \code{trim_softclip} (that table is only as fresh as its last build).
#' @param collection collection name (e.g. "all_samples-Homo_sapiens") or ORFik experiment of it (RFP)
#' @param metadata data.table with at least Run, INHIBITOR, FRACTION; optional TISSUE, CELL_LINE, Experiment,
#'   BioSample (FINAL_LIST.csv); NULL reads \code{pipeline_config()$complete_metadata}
#' @param extended_qc path to metadata_done_samples_extended_qc.csv or NULL (skip those flags)
#' @param force recompute every study (ignore the cache)
#' @param out_dir output folder (default the collection QC_STATS folder; the study cache and transcript map go there too)
#' @param BPPARAM BiocParallel param over studies
#' @return the per-library feature table, invisibly
#' @export
collection_qc_flags_update <- function(collection, metadata = NULL,
                                       extended_qc = NULL, force = FALSE, out_dir = NULL,
                                       BPPARAM = BiocParallel::SerialParam()) {
  df <- if (is.character(collection)) ORFik::read.experiment(collection, validate = FALSE, output.env = new.env()) else collection
  stopifnot(all(df$libtype == "RFP"))
  runs <- as.character(ORFik::runIDs(df))
  col_qc_dir <- file.path(ORFik::resFolder(df), "QC_STATS")
  qc_dir <- if (is.null(out_dir)) col_qc_dir else out_dir; dir.create(qc_dir, FALSE, TRUE)
  cache_dir <- file.path(qc_dir, "qc_features_v2_cache"); dir.create(cache_dir, FALSE, TRUE)
  if (is.null(metadata)) metadata <- data.table::fread(pipeline_config()$complete_metadata)
  metadata <- data.table::as.data.table(metadata)
  for (cl in c("INHIBITOR", "FRACTION", "TISSUE", "CELL_LINE", "Experiment", "BioSample"))
    if (!cl %in% names(metadata)) metadata[, (cl) := NA_character_]
  metadata <- unique(metadata[, .(Run = as.character(Run), INHIBITOR, FRACTION, TISSUE, CELL_LINE, Experiment, BioSample)], by = "Run")
  aligned <- ORFik::libFolder(df, mode = "all", unique_mappers = FALSE)
  lib <- data.table::data.table(Run = runs, aligned = aligned, study = basename(dirname(aligned)))
  # study features (cached per study by input mtimes)
  st <- split(lib, lib$study)
  exp_dir <- ORFik::config()["exp"]   # study experiment CSVs (label -> Run mapping of older frame tables)
  feat <- BiocParallel::bplapply(st, function(s) {
    key <- paste(qcf_study_inputs_key(s$aligned[1], s$Run), as.numeric(file.mtime(file.path(exp_dir, paste0(s$study[1], ".csv")))))
    cf <- file.path(cache_dir, paste0(s$study[1], ".rds"))
    if (!force && file.exists(cf)) { z <- tryCatch(readRDS(cf), error = function(e) NULL)
      if (!is.null(z) && identical(z$key, key) && setequal(z$feat$Run, s$Run)) return(z$feat) }
    f <- tryCatch(qcf_study_features(s$aligned[1], s$Run, exp_file = file.path(exp_dir, paste0(s$study[1], ".csv")), txdb = df@txdb),
                  error = function(e) data.table::data.table(Run = s$Run, status = paste("error:", conditionMessage(e))))
    f[, study := s$study[1]]
    saveRDS(list(key = key, feat = f), cf)
    f
  }, BPPARAM = BPPARAM)
  x <- data.table::rbindlist(feat, fill = TRUE)
  x <- merge(lib[, .(Run, study)], x[, !"study"], by = "Run", all.x = TRUE)
  # collection count tables
  txmap <- qcf_txmap(df, qc_dir)
  cc <- qcf_collection_counts(col_qc_dir, txmap, runs)
  if (!is.null(cc)) x <- merge(x, cc$cf, by = "Run", all.x = TRUE)
  # metaprofiles
  meta <- qcf_collection_meta(file.path(ORFik::resFolder(df), "meta_collection_tables"), runs)
  if (!is.null(meta)) x <- merge(x, meta, by = "Run", all.x = TRUE)
  # duplicates
  if (!is.null(cc)) { dup <- qcf_duplicates(cc$genes, setNames(lib$study, lib$Run)); if (!is.null(dup)) x <- merge(x, dup, by = "Run", all.x = TRUE) }
  if (!is.null(extended_qc) && file.exists(extended_qc)) x <- merge(x, qcf_read_extended_qc(extended_qc), by = "Run", all.x = TRUE)
  x <- merge(x, metadata, by = "Run", all.x = TRUE)
  res <- qcf_flags(x, processed_dir = dirname(ORFik::resFolder(df)))
  x <- res$x; flags <- res$flags
  fst::write_fst(x, file.path(qc_dir, "qc_features_v2.fst"), compress = 50)
  data.table::fwrite(flags, file.path(qc_dir, "qc_flags_v2.csv"))
  summ <- if (nrow(flags)) flags[, .(libraries = data.table::uniqueN(Run), severe = severe[1], group = group[1]), by = flag][order(-libraries)] else
    data.table::data.table(flag = character(), libraries = integer(), severe = logical(), group = character())
  summ <- rbind(summ, data.table::data.table(flag = c("ANY_problem", "ANY_severe", "libraries"), libraries = c(sum(x$n_flags > 0), sum(x$severe), nrow(x)),
                                             severe = NA, group = "total"))
  data.table::fwrite(summ, file.path(qc_dir, "qc_flags_v2_summary.csv"))
  message("- QC flags v2: ", sum(x$n_flags > 0), " of ", nrow(x), " libraries flagged (", sum(x$severe), " severe) -> ",
          file.path(qc_dir, "qc_flags_v2.csv"))
  invisible(x)
}

# ---- inputs ------------------------------------------------------------------------------------------------------
qcf_study_paths <- function(base, runs) {
  qcd <- file.path(base, "QC_STATS"); cache <- file.path(qcd, "per_sample_qc/v2_complete_TIS_windows/all")
  c(file.path(qcd, "Ribo_frames_all.csv"), file.path(base, "pshifted/shifting_table.rds"),
    file.path(qcd, "expanded_alignment_metrics.csv"), Sys.glob(file.path(base, "LOGS*", "00_STAR_LOG_table.csv")),
    file.path(cache, paste0(runs, "_frames.csv")), file.path(cache, paste0(runs, "_hitmap.rds")),
    file.path(base, "ofst/read_length_distribution", paste0(runs, ".csv")))
}
qcf_study_inputs_key <- function(base, runs) {
  p <- qcf_study_paths(base, runs); m <- file.mtime(p)
  paste(basename(p), as.numeric(m), collapse = "|")
}

qcf_frame_features <- function(fr, offs = NULL) {
  if (is.null(fr) || !nrow(fr)) return(NULL)
  fr <- fr[, .(score = sum(as.numeric(score))), by = .(length = as.integer(length), frame = as.integer(frame))]
  w <- data.table::dcast(fr, length ~ frame, value.var = "score", fill = 0)
  for (f in c("0", "1", "2")) if (!f %in% names(w)) w[, (f) := 0]
  data.table::setnames(w, c("0", "1", "2"), c("f0", "f1", "f2"))
  w[, n := f0 + f1 + f2]; w <- w[n > 0]
  if (!nrow(w)) return(NULL)
  w[, mx := pmax(f0, f1, f2) / n][, best := max.col(cbind(f0, f1, f2), ties.method = "first") - 1L]
  tot <- sum(w$n); d <- w[which.max(n)]
  per <- w[mx >= 0.45 & n / tot >= 0.01]
  res <- data.table::data.table(cds_psites = tot, n_lengths = nrow(w), dom_len = d$length, dom_len_share = d$n / tot,
    dom_maxframe = d$mx, dom_f0 = d$f0 / d$n, dom_best = d$best, f0_all = sum(w$f0) / tot,
    period_w = sum(w$n * w$mx) / tot, misframed_frac = sum(per[best != 0L]$n) / tot,
    misframed_lengths = if (nrow(per[best != 0L])) paste(per[best != 0L]$length, collapse = " ") else "")
  if (!is.null(offs) && nrow(offs)) {
    o <- data.table::as.data.table(offs)[, .(length = as.integer(fraction), offset = as.integer(offsets_start))]
    res[, `:=`(offset_dom = o[length == d$length]$offset[1], offsets = paste(paste0(o$length, ":", o$offset), collapse = " "),
               residue_bad = d$best != 0L && d$mx >= 0.45)]
  }
  res
}

qcf_hitmap_features <- function(h) {
  if (is.null(h) || !nrow(h)) return(NULL)
  h <- data.table::as.data.table(h)
  x <- h[, .(score = sum(score)), by = position][, codon := floor(position / 3)]
  cs <- x[, .(s = sum(score), n = .N), by = codon][n == 3L]
  if (nrow(cs) < 4 || sum(cs$s) <= 0) return(NULL)
  pk <- cs[which.max(s)]
  data.table::data.table(tis_peak_codon_all = pk$codon, tis_peak_z_all = pk$s / max(stats::median(cs[codon != pk$codon]$s), 1e-9),
                         hitmap_total = sum(h$score))
}

qcf_study_features <- function(base, runs, exp_file = NULL, txdb = NULL) {
  out <- data.table::data.table(Run = runs)
  qcd <- file.path(base, "QC_STATS"); cache <- file.path(qcd, "per_sample_qc/v2_complete_TIS_windows/all")
  st <- tryCatch(readRDS(file.path(base, "pshifted/shifting_table.rds")), error = function(e) NULL)
  if (!is.null(st)) names(st) <- sub("_pshifted$|\\.ofst$", "", sub("\\.ofst$", "", basename(names(st))))
  fa <- file.path(qcd, "Ribo_frames_all.csv")
  fra <- if (file.exists(fa)) tryCatch(data.table::fread(fa), error = function(e) NULL) else NULL
  if (!is.null(fra) && !"Run" %in% names(fra)) fra <- NULL
  # study table without a Run column: labels mapped to Runs by the collection frame QC helper (NULL if ambiguous/stale)
  fra_map <- if (is.null(fra) && file.exists(fa) && !is.null(exp_file) && file.exists(exp_file) && !is.null(txdb))
    suppressWarnings(collection_frames_study_qc(fa, exp_file, txdb)) else NULL
  feats <- lapply(runs, function(r) {
    p <- file.path(cache, paste0(r, "_frames.csv"))
    fr <- if (file.exists(p)) tryCatch(data.table::fread(p)[, .(length, frame, score)], error = function(e) NULL) else NULL
    if (is.null(fr) && !is.null(fra) && r %in% fra$Run) fr <- fra[Run == r, .(length, frame, score)]
    if (is.null(fr) && !is.null(fra_map[[r]])) fr <- data.table::as.data.table(fra_map[[r]])[, .(length = fraction, frame, score)]
    ff <- qcf_frame_features(fr, st[[r]])
    if (is.null(ff)) ff <- data.table::data.table(cds_psites = NA_real_)
    hp <- file.path(cache, paste0(r, "_hitmap.rds"))
    hf <- if (file.exists(hp)) qcf_hitmap_features(tryCatch(readRDS(hp), error = function(e) NULL)) else NULL
    if (!is.null(hf)) ff <- cbind(ff, hf)
    lp <- file.path(base, "ofst/read_length_distribution", paste0(r, ".csv"))
    ld <- if (file.exists(lp)) tryCatch(data.table::fread(lp), error = function(e) NULL) else NULL
    if (!is.null(ld) && nrow(ld) && sum(ld$count) > 0) {
      ld <- ld[order(read_length)]; p <- ld$count / sum(ld$count)
      ff[, `:=`(mode_len = ld$read_length[which.max(ld$count)], mode_share = max(p),
                len_q50 = ld$read_length[which(cumsum(p) >= 0.5)[1]])]
    }
    ff[, Run := r]
  })
  out <- merge(out, data.table::rbindlist(feats, fill = TRUE), by = "Run", all.x = TRUE)
  sl <- Sys.glob(file.path(base, "LOGS*", "00_STAR_LOG_table.csv"))
  if (length(sl)) {
    s <- data.table::rbindlist(lapply(sl, function(f) tryCatch(data.table::fread(f), error = function(e) NULL)), fill = TRUE)
    need <- c("sample", "Average mapped length", "Uniquely mapped reads %")
    if (nrow(s) && all(need %in% names(s))) {
      s[, Run := sub("_.*$", "", sub("^collapsed_trimmed_|^trimmed_|^trimmed2_", "", sample))]
      s <- unique(s, by = "Run", fromLast = TRUE)
      out <- merge(out, s[, .(Run, star_mapped_len = as.numeric(`Average mapped length`))], by = "Run", all.x = TRUE)
    }
  }
  em <- file.path(qcd, "expanded_alignment_metrics.csv")
  e <- if (file.exists(em)) tryCatch(data.table::fread(em), error = function(e) NULL) else NULL
  if (!is.null(e) && all(c("Run", "total_input_seqs", "total_input_seqs_collapsed", "total_aligned_reads", "unique_aligned_reads") %in% names(e))) {
    e <- unique(e, by = "Run", fromLast = TRUE)
    e <- e[, .(Run, raw_input_reads = as.numeric(total_input_seqs), collapsed_seqs = as.numeric(total_input_seqs_collapsed),
               aligned_reads = as.numeric(total_aligned_reads), unique_aligned_reads = as.numeric(unique_aligned_reads))]
    e[, `:=`(complexity = collapsed_seqs / raw_input_reads, unique_share = unique_aligned_reads / aligned_reads)]
    out <- merge(out, e, by = "Run", all.x = TRUE)
  }
  out[, status := "ok"]
  out
}

qcf_txmap <- function(df, qc_dir) {
  src <- path.expand(df@txdb)
  key <- paste(src, as.numeric(file.mtime(src)))
  p <- file.path(qc_dir, "qc_txmap.rds")
  if (file.exists(p)) { z <- tryCatch(readRDS(p), error = function(e) NULL); if (!is.null(z) && identical(z$key, key)) return(z$map) }
  tl <- data.table::as.data.table(ORFik::optimizedTranscriptLengths(df, TRUE, TRUE))[cds_len > 0]
  cds <- ORFik::loadRegion(df, "cds")
  chr <- data.table::data.table(tx_name = names(cds), chr = vapply(as.list(GenomicRanges::seqnames(cds)), function(z) as.character(z)[1], ""))
  tl <- merge(tl, chr, by = "tx_name")
  tl[is.na(gene_id) | gene_id == "", gene_id := tx_name]
  data.table::setorder(tl, gene_id, -cds_len, tx_name)
  tl[, canonical := !duplicated(gene_id)]
  lc <- tolower(tl$chr)
  tl[, `:=`(is_mito = grepl("^(chr)?(m|mt|mito|mitochondrion|mtdna)$", lc) | grepl("mitochond", lc),
            is_plastid = grepl("^(chr)?(pt|chloroplast|plastid|chrc)$", lc) | grepl("chloroplast", lc))]
  map <- tl[, .(tx_name, gene_id, chr, cds_len, utr5_len, utr3_len, canonical, is_mito, is_plastid)]
  saveRDS(list(key = key, map = map), p)
  map
}

qcf_read_counts <- function(path, rows) {
  if (!file.exists(path)) return(NULL)
  z <- tryCatch(qs2::qs_read(path, nthreads = 1), error = function(e) NULL)
  if (is.null(z)) return(NULL)
  r <- tryCatch(as.character(SummarizedExperiment::colData(z)$Run), error = function(e) NULL)
  m <- SummarizedExperiment::assay(z)
  if (length(r) != ncol(m) || anyNA(r)) return(NULL)
  m <- m[rownames(m) %in% rows, , drop = FALSE]; m <- as.matrix(m); storage.mode(m) <- "double"; colnames(m) <- r
  m[, !duplicated(colnames(m)), drop = FALSE]
}

qcf_collection_counts <- function(qc_dir, txmap, runs) {
  tm <- txmap[canonical == TRUE]
  C <- qcf_read_counts(file.path(qc_dir, "countTable_cds.qs"), tm$tx_name)
  if (is.null(C)) return(NULL)
  rr <- intersect(colnames(C), runs); tm <- tm[tx_name %in% rownames(C)]
  if (nrow(tm) <= 50 || !length(rr)) return(NULL)
  C <- C[tm$tx_name, rr, drop = FALSE]
  get <- function(f) { M <- qcf_read_counts(file.path(qc_dir, f), tm$tx_name); if (is.null(M) || !all(rr %in% colnames(M))) return(NULL)
    M2 <- matrix(0, nrow(tm), length(rr), dimnames = list(tm$tx_name, rr)); ok <- tm$tx_name %in% rownames(M)
    M2[ok, ] <- M[tm$tx_name[ok], rr, drop = FALSE]; M2 }
  L <- get("countTable_leaders.qs"); Tr <- get("countTable_trailers.qs")
  ctot <- colSums(C); nuc <- !tm$is_mito & !tm$is_plastid
  cf <- data.table::data.table(Run = rr, cds_counts = ctot,
    mito_cds_frac = colSums(C[tm$is_mito, , drop = FALSE]) / pmax(ctot, 1))
  Cn <- C[nuc, , drop = FALSE]; tn <- tm[nuc]
  cf[, top10_share := apply(Cn, 2, function(x) sum(sort(x, decreasing = TRUE)[seq_len(min(10, length(x)))])) / pmax(colSums(Cn), 1)]
  if (!is.null(L) && !is.null(Tr)) {
    Ln <- L[nuc, , drop = FALSE]; Tn <- Tr[nuc, , drop = FALSE]
    mrna <- colSums(Ln) + colSums(Cn) + colSums(Tn)
    s3 <- tn$utr3_len >= 50
    cf[, `:=`(cds_frac = colSums(Cn) / pmax(mrna, 1),
              coverage_x = mrna * 30 / sum(as.numeric(tn$cds_len + tn$utr5_len + tn$utr3_len)),
              utr3_cds_density = (colSums(Tn[s3, , drop = FALSE]) / sum(as.numeric(tn$utr3_len[s3]))) /
                pmax(colSums(Cn[s3, , drop = FALSE]) / sum(as.numeric(tn$cds_len[s3])), 1e-12))]
  }
  G <- rowsum(Cn, tn$gene_id); G <- G[rowSums(G) > 0, , drop = FALSE]
  list(cf = cf, genes = G)
}

qcf_collection_meta <- function(dir, runs) {
  p <- file.path(dir, c("meta_collection_table_TIS.fst", "meta_collection_table_TTS.fst"))
  if (!all(file.exists(p))) return(NULL)
  tis <- tryCatch(fst::read_fst(p[1], as.data.table = TRUE), error = function(e) NULL)
  tts <- tryCatch(fst::read_fst(p[2], as.data.table = TRUE), error = function(e) NULL)
  if (is.null(tis) || is.null(tts) || nrow(tis) != 600 || nrow(tts) != 600) return(NULL)
  rr <- Reduce(intersect, list(names(tis), names(tts), runs))
  if (!length(rr)) return(NULL)
  pos <- seq_len(600) - 301L
  cod <- function(x, p0) sum(x[(301L + p0):(303L + p0)])
  m <- data.table::rbindlist(lapply(rr, function(r) {
    a <- tis[[r]]; b <- tts[[r]]
    mbA <- mean(a[pos >= 60 & pos < 300]) * 3; mbB <- mean(b[pos >= -300 & pos < -60]) * 3
    ka <- -5:20; ca <- vapply(ka, function(k) cod(a, 3L * k), 0)
    data.table::data.table(Run = r, meta_total = sum(a) + sum(b), meta_start_ratio = cod(a, 0L) / max(mbA, 1e-9),
      meta_tis_peak_codon = ka[which.max(ca)], meta_tis_peak_ratio = max(ca) / max(mbA, 1e-9),
      meta_stop_ratio = cod(b, -5L) / max(mbB, 1e-9))
  }))
  man <- file.path(dir, "motif_manifest.fst")
  m[, meta_stale := FALSE]
  if (file.exists(man)) {
    mf <- tryCatch(fst::read_fst(man, as.data.table = TRUE), error = function(e) NULL)
    if (!is.null(mf) && all(c("Run", "cov_path", "cov_mtime") %in% names(mf))) {
      mf <- mf[Run %in% rr][, now := as.numeric(file.mtime(cov_path))][, stale := is.na(now) | abs(now - cov_mtime) > 1]
      m[mf, meta_stale := i.stale, on = "Run"]
    }
  }
  m
}

# Nearest neighbour (log-CPM Pearson over the 5000 most expressed genes) over the collection and the least dispersed of
# the 5 most correlated study siblings; dispersion D = Pearson chi2 / df on genes with >= 5 expected reads in both
# (D ~ 0 identical reads, ~ 1 same library split, >> 1 biological replicates).
qcf_duplicates <- function(M, study_of) {
  if (ncol(M) < 2) return(NULL)
  tot <- colSums(M); cpm <- t(t(M) / pmax(tot, 1)) * 1e6
  top <- order(rowMeans(log1p(cpm)), decreasing = TRUE)[seq_len(min(5000, nrow(M)))]
  X <- scale(log2(cpm[top, , drop = FALSE] + 1)); X[!is.finite(X)] <- 0
  R <- crossprod(X) / (nrow(X) - 1); diag(R) <- NA
  disp <- function(a, b) { na <- sum(a); nb <- sum(b); t <- a + b; ea <- t * na / (na + nb); eb <- t * nb / (na + nb)
    k <- ea >= 5 & eb >= 5; if (sum(k) < 30) return(c(NA, sum(k)))
    c(sum((a[k] - ea[k])^2 / ea[k] + (b[k] - eb[k])^2 / eb[k]) / (sum(k) - 1), sum(k)) }
  so <- unname(study_of[colnames(M)])
  data.table::rbindlist(lapply(seq_len(ncol(M)), function(i) {
    nn <- which.max(R[, i]); dn <- disp(M[, i], M[, nn])
    ws <- which(so == so[i]); ws <- ws[ws != i]; dw <- c(NA, NA); nw <- NA_integer_
    if (length(ws)) { ws <- ws[order(R[ws, i], decreasing = TRUE)][seq_len(min(5L, length(ws)))]
      dd <- vapply(ws, function(j) disp(M[, i], M[, j]), c(0, 0))
      if (any(!is.na(dd[1, ]))) { b <- which.min(dd[1, ]); nw <- ws[b]; dw <- dd[, b] } }
    data.table::data.table(Run = colnames(M)[i], dup_nn_run = colnames(M)[nn], dup_nn_r = R[nn, i], dup_nn_D = dn[1], dup_nn_genes = dn[2],
      dup_ws_run = if (!is.na(nw)) colnames(M)[nw] else NA_character_, dup_ws_r = if (!is.na(nw)) R[nw, i] else NA_real_,
      dup_ws_D = dw[1], dup_ws_genes = dw[2], gene_counts_total = tot[i])
  }))
}

qcf_read_extended_qc <- function(path) {
  want <- c("Run", "rRNA_Pct", "Intron_Pct", "Sense_Mapping_Pct", "Soft_Clipped_Reads_Pct", "A5'", "C5'", "G5'", "T5'", "A3'", "C3'", "G3'", "T3'")
  h <- names(data.table::fread(path, nrows = 0)); eq <- data.table::fread(path, select = intersect(want, h))
  data.table::setnames(eq, gsub("'", "", names(eq)))
  data.table::setnames(eq, setdiff(names(eq), "Run"), paste0("xq_", setdiff(names(eq), "Run")))
  unique(eq, by = "Run")
}

qcf_rz <- function(x) { m <- stats::median(x, na.rm = TRUE); s <- 1.4826 * stats::mad(x, na.rm = TRUE)
  if (!is.finite(s) || s < 1e-9) s <- max(abs(m) * 0.05, 1e-6); (x - m) / s }

#' Severe QC flags v2 (library unusable or mis-processed until reviewed)
#' @return character vector of flag names
#' @export
qc_flags_v2_severe <- function() c("period_weak", "misshift_residue", "misshift_mito_cytosolic_mode", "misshift_lengths", "misshift_tis_peak",
                                   "duplicate_identical", "rna_like_aperiodic_utr", "mito_enriched_unlabelled", "mito_label_not_enriched",
                                   "inhibitor_unlabelled_start_accumulation", "ncRNA_dominated")
qc_flags_v2_info <- function() c("lanes_same_library", "tis_peak_plus12", "fig1J_fail")

# Flag rules: thresholds of qc_features_v2_20261130/REPORT.md (validated on 20,064 libraries); collection = species.
qcf_flags <- function(x, processed_dir = NULL) {
  x <- data.table::copy(x)
  num <- c("cds_psites", "period_w", "dom_maxframe", "misframed_frac", "offset_dom", "tis_peak_codon_all", "tis_peak_z_all", "hitmap_total",
           "mode_len", "star_mapped_len", "complexity", "unique_share", "mito_cds_frac", "top10_share", "cds_frac", "coverage_x",
           "utr3_cds_density", "meta_total", "meta_start_ratio", "meta_tis_peak_codon", "meta_tis_peak_ratio", "meta_stop_ratio",
           "dup_nn_r", "dup_nn_D", "dup_nn_genes", "dup_ws_D", "dup_ws_genes", "gene_counts_total", "xq_rRNA_Pct", "xq_Intron_Pct",
           "xq_Sense_Mapping_Pct", "xq_Soft_Clipped_Reads_Pct")
  for (v in num) if (!v %in% names(x)) x[, (v) := NA_real_]
  for (v in c("residue_bad", "meta_stale")) if (!v %in% names(x)) x[, (v) := NA]
  for (v in c("offsets", "misframed_lengths", "dup_nn_run", "dup_ws_run", "INHIBITOR", "FRACTION", "TISSUE", "CELL_LINE", "Experiment", "BioSample"))
    if (!v %in% names(x)) x[, (v) := NA_character_]
  for (v in c("INHIBITOR", "FRACTION", "TISSUE", "CELL_LINE")) x[is.na(get(v)), (v) := ""]
  x[, n_study := .N, by = study]
  zcol <- function(v) { x[, (paste0("zs_", v)) := if (sum(!is.na(get(v))) >= 4) qcf_rz(get(v)) else NA_real_, by = study]
                        x[, (paste0("zo_", v)) := qcf_rz(get(v))] }
  x[, `:=`(lg_complexity = log10(complexity), lg_top10 = stats::qlogis(pmin(pmax(top10_share, 1e-4), 1 - 1e-4)),
           lg_utr3 = log2(utr3_cds_density + 1e-3), lg_start = log2(meta_start_ratio + 1e-3), lg_stop = log2(meta_stop_ratio + 1e-3),
           lg_unique = stats::qlogis(pmin(pmax(unique_share, 1e-4), 1 - 1e-4)))]
  for (v in c("period_w", "star_mapped_len", "lg_complexity", "lg_top10", "lg_utr3", "lg_start", "lg_stop", "lg_unique",
              "xq_Intron_Pct", "xq_Soft_Clipped_Reads_Pct")) zcol(v)
  x[, `:=`(mode_dev_study = mode_len - stats::median(mode_len, na.rm = TRUE),
           mode_z_study = (mode_len - stats::median(mode_len, na.rm = TRUE)) / pmax(1.4826 * stats::mad(mode_len, na.rm = TRUE), 0.75),
           maplen_dev_study = star_mapped_len - stats::median(star_mapped_len, na.rm = TRUE),
           unique_share_study = stats::median(unique_share, na.rm = TRUE)), by = study]
  x[, `:=`(mode_dev_org = mode_len - stats::median(mode_len, na.rm = TRUE), sp_maplen = stats::median(star_mapped_len, na.rm = TRUE))]
  ec <- list("5" = paste0("xq_", c("A", "C", "G", "T"), "5"), "3" = paste0("xq_", c("A", "C", "G", "T"), "3"))
  for (e in names(ec)) { cl <- ec[[e]]
    if (all(cl %in% names(x))) { med <- x[, lapply(.SD, stats::median, na.rm = TRUE), by = study, .SDcols = cl]
      x[, (paste0("end_dev", e)) := rowSums(abs(as.matrix(x[, cl, with = FALSE]) - as.matrix(med[match(x$study, study), cl, with = FALSE])))]
    } else x[, (paste0("end_dev", e)) := NA_real_] }
  # offsets vs the collection median at the same read length
  xo <- x[!is.na(offsets) & nzchar(offsets), .(Run, offsets)]
  ol <- if (nrow(xo)) xo[, { p <- strsplit(strsplit(offsets[1], " ")[[1]], ":")
    .(length = as.integer(vapply(p, `[`, "", 1)), offset = as.integer(vapply(p, `[`, "", 2))) }, by = Run] else data.table::data.table()
  if (nrow(ol)) {
    ref <- ol[, .(off_ref = as.numeric(stats::median(offset)), n_ref = .N), by = length]
    x[ref, `:=`(off_ref = i.off_ref, n_ref = i.n_ref), on = c(dom_len = "length")]
    od <- merge(ol, ref[n_ref >= 20], by = "length")[, .(len_offset_dev3 = paste(length[abs(offset - off_ref) >= 3], collapse = " ")), by = Run]
    x[od, len_offset_dev3 := i.len_offset_dev3, on = "Run"]
  }
  for (v in c("off_ref", "n_ref")) if (!v %in% names(x)) x[, (v) := NA_real_]
  if (!"len_offset_dev3" %in% names(x)) x[, len_offset_dev3 := NA_character_]
  x[, offset_dev := offset_dom - off_ref]
  # initiation index (collection metaprofile, current coverage only)
  x[, init_label := grepl("harr|ltm|lactim|retapamulin|onc112|ret$", tolower(INHIBITOR))]
  x[, init_index := data.table::fifelse(!is.na(meta_start_ratio) & meta_total >= 2000 & !(meta_stale %in% TRUE), meta_start_ratio, NA_real_)]
  # mito reference: tissue / cell line context with >= 10 non-mito libraries, else collection
  x[, ctx := data.table::fifelse(nzchar(TISSUE), paste0("T:", TISSUE), data.table::fifelse(nzchar(CELL_LINE), paste0("C:", CELL_LINE), ""))]
  nm <- !grepl("mito", tolower(x$FRACTION)) & !is.na(x$mito_cds_frac)
  ms <- stats::median(x$mito_cds_frac[nm])
  mc <- x[nm & nzchar(ctx), .(mito_med_c = stats::median(mito_cds_frac), n_c = .N), by = ctx][n_c >= 10]
  x[, mito_med := ms]; x[mc, mito_med := i.mito_med_c, on = "ctx"]
  x[, mito_mode_shift := FALSE]
  ms_runs <- if (is.null(processed_dir)) character() else unique(unlist(lapply(unique(x[grepl("mito", tolower(FRACTION)) | mito_cds_frac >= 0.05]$study), function(s) {
    f <- Sys.glob(file.path(processed_dir, s, "aligned/pshifted/mito_shifts.csv"))
    if (length(f)) data.table::fread(f[1], select = "Run")$Run else NULL })))
  x[Run %in% ms_runs, mito_mode_shift := TRUE]
  x[, mito_fold := mito_cds_frac / pmax(mito_med, 1e-4)]
  ws_exp <- x$Experiment[match(x$dup_ws_run, x$Run)]; ws_bios <- x$BioSample[match(x$dup_ws_run, x$Run)]
  ws_tot <- x$gene_counts_total[match(x$dup_ws_run, x$Run)]
  ws_power <- pmin(x$gene_counts_total, ws_tot) / pmax(x$dup_ws_genes, 1)
  FL <- list()
  addf <- function(name, cond, detail) { i <- which(cond %in% TRUE)
    if (length(i)) FL[[length(FL) + 1L]] <<- data.table::data.table(Run = x$Run[i], study = x$study[i], flag = name, detail = detail[i]) }
  okf <- x$cds_psites >= 5000
  addf("period_weak", okf & x$period_w < 0.42, sprintf("period_w=%.2f (dom %s nt maxframe %.2f)", x$period_w, x$dom_len, x$dom_maxframe))
  addf("period_drop_vs_study", okf & x$zs_period_w <= -3.5 & x$period_w < 0.6, sprintf("period_w=%.2f study z=%.1f", x$period_w, x$zs_period_w))
  addf("misshift_residue", okf & x$residue_bad, sprintf("dominant %s nt best frame %s (share %.2f), offset %s", x$dom_len, x$dom_best, x$dom_maxframe, x$offset_dom))
  addf("misshift_lengths", x$cds_psites >= 20000 & x$misframed_frac >= 0.25, sprintf("%.0f%% reads in periodic lengths with best frame != 0 (%s)", 100 * x$misframed_frac, x$misframed_lengths))
  addf("misshift_tis_peak", (x$hitmap_total >= 500 & !x$tis_peak_codon_all %in% c(-1, 0, 1, 4) & x$tis_peak_z_all >= 4) |
         (x$meta_total >= 5000 & !(x$meta_stale %in% TRUE) & !x$meta_tis_peak_codon %in% c(-1, 0, 1, 4) & x$meta_tis_peak_ratio >= 4 & x$meta_start_ratio < 1.5),
       sprintf("TIS P-site peak at codon %s (hitmap z %.1f) / meta codon %s", x$tis_peak_codon_all, x$tis_peak_z_all, x$meta_tis_peak_codon))
  addf("tis_peak_plus12", (x$hitmap_total >= 500 & x$tis_peak_codon_all == 4 & x$tis_peak_z_all >= 3) |
         (x$meta_total >= 5000 & !(x$meta_stale %in% TRUE) & x$meta_tis_peak_codon == 4 & x$meta_tis_peak_ratio >= 3),
       sprintf("P-site peak 12 nt downstream of the start codon (hitmap z %.1f, meta codon %s)", x$tis_peak_z_all, x$meta_tis_peak_codon))
  addf("misshift_offset", !is.na(x$offset_dev) & x$n_ref >= 20 & abs(x$offset_dev) >= 3,
       sprintf("offset %s at %s nt vs collection median %s; lengths off by >= 3: %s", x$offset_dom, x$dom_len, x$off_ref, x$len_offset_dev3))
  addf("misshift_mito_cytosolic_mode", (grepl("mito", tolower(x$FRACTION)) | (x$mito_fold >= 10 & x$mito_cds_frac >= 0.1)) & !x$mito_mode_shift,
       sprintf("mt-CDS %.1f%%, FRACTION '%s', no pshifted/mito_shifts.csv entry", 100 * x$mito_cds_frac, x$FRACTION))
  addf("trim_modal_length_shift", x$n_study >= 4 & abs(x$mode_dev_study) >= 3 & abs(x$mode_z_study) >= 3.5,
       sprintf("mode %s nt vs study median %+d (z %.1f)", x$mode_len, as.integer(x$mode_dev_study), x$mode_z_study))
  addf("trim_mapped_length_vs_study", x$n_study >= 3 & abs(x$maplen_dev_study) >= 3,
       sprintf("STAR mapped length %.1f vs study median %+.1f (collection median %.1f)", x$star_mapped_len, x$maplen_dev_study, x$sp_maplen))
  addf("trim_mapped_length_short", x$zo_star_mapped_len <= -3.5, sprintf("STAR mapped length %.1f (collection z %.1f)", x$star_mapped_len, x$zo_star_mapped_len))
  addf("trim_short_vs_species", x$mode_dev_org <= -4 & x$zo_star_mapped_len <= -2,
       sprintf("mode %s nt (%+d vs collection median), mapped length %.1f", x$mode_len, as.integer(x$mode_dev_org), x$star_mapped_len))
  addf("trim_end_composition", (x$end_dev5 >= 0.5 | x$end_dev3 >= 0.5) & x$n_study >= 4, sprintf("5' L1 %.2f, 3' L1 %.2f vs study median", x$end_dev5, x$end_dev3))
  addf("trim_softclip", x$zs_xq_Soft_Clipped_Reads_Pct >= 3.5 & x$xq_Soft_Clipped_Reads_Pct >= 30,
       sprintf("soft-clipped %.0f%% (study z %.1f)", x$xq_Soft_Clipped_Reads_Pct, x$zs_xq_Soft_Clipped_Reads_Pct))
  addf("unique_share_drop_vs_study", x$n_study >= 3 & x$zs_lg_unique <= -3.5 & x$unique_share < 0.5 * x$unique_share_study,
       sprintf("unique mappers %.1f%% of aligned reads vs study median %.1f%% (z %.1f): multi-mapper dominated (rRNA/repeats?)",
               100 * x$unique_share, 100 * x$unique_share_study, x$zs_lg_unique))
  addf("ncRNA_dominated", x$xq_rRNA_Pct >= 95, sprintf("rRNA %.1f%% of aligned (extended QC)", x$xq_rRNA_Pct))
  addf("mito_enriched_unlabelled", x$mito_fold >= 10 & x$mito_cds_frac >= 0.05 & !grepl("mito", tolower(x$FRACTION)),
       sprintf("mt-CDS %.1f%% of CDS (%.0fx reference), FRACTION '%s'", 100 * x$mito_cds_frac, x$mito_fold, x$FRACTION))
  addf("mito_label_not_enriched", grepl("mito", tolower(x$FRACTION)) & x$mito_fold < 3, sprintf("FRACTION mito but mt-CDS %.2f%% (%.1fx)", 100 * x$mito_cds_frac, x$mito_fold))
  addf("duplicate_identical", x$dup_nn_r >= 0.999 & x$dup_nn_D < 0.2 & x$dup_nn_genes >= 30,
       sprintf("vs %s: r=%.4f D=%.2f (%s genes): compare reads, then duplicate-upload rule", x$dup_nn_run, x$dup_nn_r, x$dup_nn_D, x$dup_nn_genes))
  addf("duplicate_technical_split", x$dup_ws_D < 1.3 & x$dup_ws_genes >= 100 & ws_power >= 20 & !(x$dup_nn_D < 0.2) &
         (ws_exp != x$Experiment) & (ws_bios != x$BioSample | is.na(ws_bios)),
       sprintf("vs %s: D=%.2f (%s genes): different SRX and BioSample but no biological variance (same library split?)", x$dup_ws_run, x$dup_ws_D, x$dup_ws_genes))
  addf("lanes_same_library", x$dup_ws_D < 1.3 & x$dup_ws_genes >= 100 & ws_exp == x$Experiment,
       sprintf("vs %s (same SRX %s): D=%.2f; lane split", x$dup_ws_run, x$Experiment, x$dup_ws_D))
  addf("rna_like_utr3", x$zs_lg_utr3 >= 3.5 & x$utr3_cds_density >= 0.3, sprintf("3'UTR/CDS density %.2f (study z %.1f)", x$utr3_cds_density, x$zs_lg_utr3))
  addf("rna_like_aperiodic_utr", x$utr3_cds_density >= 0.5 & x$period_w < 0.45 & okf, sprintf("3'UTR/CDS density %.2f and period_w %.2f", x$utr3_cds_density, x$period_w))
  addf("antisense", x$xq_Sense_Mapping_Pct < 70, sprintf("sense %.0f%% (extended QC)", x$xq_Sense_Mapping_Pct))
  addf("intron_outlier", x$zs_xq_Intron_Pct >= 3.5 & x$xq_Intron_Pct >= 5, sprintf("intron %.1f%% (study z %.1f)", x$xq_Intron_Pct, x$zs_xq_Intron_Pct))
  addf("low_complexity", x$zs_lg_complexity <= -3.5 | x$complexity < 0.01, sprintf("collapsed/raw %.3f (study z %.1f)", x$complexity, x$zs_lg_complexity))
  addf("low_uniformity", x$zs_lg_top10 >= 3.5 & x$top10_share >= 0.3, sprintf("top-10 genes %.0f%% of CDS reads (study z %.1f)", 100 * x$top10_share, x$zs_lg_top10))
  addf("peak_ratio_outlier", (abs(x$zs_lg_start) >= 4 | abs(x$zs_lg_stop) >= 4) & x$meta_total >= 5000 & !(x$meta_stale %in% TRUE),
       sprintf("start/CDS %.1f (z %.1f), stop/CDS %.1f (z %.1f)", x$meta_start_ratio, x$zs_lg_start, x$meta_stop_ratio, x$zs_lg_stop))
  addf("inhibitor_unlabelled_start_accumulation", !x$init_label & x$init_index >= 40 & x$meta_total >= 5000,
       sprintf("start/CDS %.1f but INHIBITOR '%s'", x$init_index, x$INHIBITOR))
  addf("inhibitor_label_without_signature", x$init_label & x$init_index < 8 & x$meta_total >= 5000,
       sprintf("INHIBITOR '%s' but start/CDS %.1f", x$INHIBITOR, x$init_index))
  addf("fig1J_fail", !is.na(x$cds_frac) & (x$cds_frac < 0.7 | x$coverage_x < 0.1), sprintf("CDS %.0f%%, coverage %.2fx", 100 * x$cds_frac, x$coverage_x))
  addf("very_low_depth", x$cds_psites < 5000, sprintf("%s CDS P-sites", x$cds_psites))
  flags <- if (length(FL)) data.table::rbindlist(FL) else
    data.table::data.table(Run = character(), study = character(), flag = character(), detail = character())
  flags[, `:=`(group = sub("_.*", "", flag), severe = flag %in% qc_flags_v2_severe())]
  fs <- flags[!flag %in% qc_flags_v2_info(), .(flags = paste(sort(unique(flag)), collapse = ";"), n_flags = data.table::uniqueN(flag),
                                               severe = any(severe)), by = Run]
  fi <- flags[flag %in% qc_flags_v2_info(), .(info_flags = paste(sort(unique(flag)), collapse = ";")), by = Run]
  x <- merge(x, fs, by = "Run", all.x = TRUE); x <- merge(x, fi, by = "Run", all.x = TRUE)
  x[is.na(flags), `:=`(flags = "", n_flags = 0L, severe = FALSE)]; x[is.na(info_flags), info_flags := ""]
  list(x = x, flags = flags)
}
