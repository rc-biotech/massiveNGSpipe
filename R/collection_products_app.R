# Collection products read by the RiboCrypt app (Observatory selector and the single-locus, meta-loci and
# global / differential levels). All are registered in the collection product registry
# (collection_products.R, group "app") and written to <collection>/app_products/. They read stored products
# only (motif tables, region totals, count tables, the QC table, manifests); nothing is computed from reads.
# The column definitions follow the app's on-the-fly code, so the app can read the file or compute the same
# values itself.

COLLECTION_APP_DIR <- "app_products"

app_product_file <- function(...) file.path(COLLECTION_APP_DIR, ...)

app_motif_files <- function(ctx, anchors) {
  stats::setNames(file.path(ctx$dir, "meta_collection_tables", paste0("meta_collection_table_", anchors, ".fst")), anchors)
}

app_total_files <- function(ctx, regions = c("cds", "leaders", "trailers")) {
  stats::setNames(file.path(ctx$dir, "QC_STATS", paste0("totalCounts_", regions, ".rds")), regions)
}

# The QC table is rewritten by every pipeline completion; products depend only on the rows of the
# collection Runs and the columns they read (content fingerprint, see collection_product_register())
app_qc_content <- function(ctx, cols) {
  if (is.null(ctx$qc_file)) return(list())
  list(list(path = ctx$qc_file, key_col = "Run", keys = ctx$runs, cols = cols))
}

app_write_fst <- function(x, path) {
  fst::write_fst(x, path, compress = 50)
}

# ---------------------------------------------------------------------------------------------------
# Library metrics (global level): QC columns + motif pause scores + region ratios + gene-set scores

#' Pause windows of the library metrics (positions relative to the motif table anchor row)
#' @noRd
app_pause_windows <- function() {
  list(PP = list(win = c(0, 5), flank = c(90, 300)),
       TTS = list(win = c(-8, -2), flank = c(-150, -60)))
}

#' QC table columns kept as library metrics (new name = QC column)
#' @noRd
app_qc_metric_columns <- function() {
  c(frame0 = "Frame_usage_0", frame1 = "Frame_usage_1", frame2 = "Frame_usage_2",
    tis_peak = "tis_peak_strength", tts_peak = "tts_peak_strength", pp_peak = "pp_peak_strength",
    drop_in = "drop_in", drop_off = "drop_off", cds_vs_15nt = "cds_strength_vs_15ntpluss",
    leader_pct = "Leader_Pct_mRNA", cds_pct = "CDS_Pct_mRNA", trailer_pct = "Trailer_Pct_mRNA",
    unique_pct = "Uniquely mapped reads %", rRNA_pct = "rRNA_Pct", protein_coding_pct = "ProteinCoding_Pct",
    read_length_mode = "Read_Length_Mode", active_genes = "Active_PC_Genes_min10")
}

app_metrics_qc <- function(qc_file, runs) {
  if (is.null(qc_file) || !file.exists(qc_file)) return(NULL)
  cols <- app_qc_metric_columns()
  have <- names(data.table::fread(qc_file, nrows = 0L))
  cols <- cols[cols %in% have]
  if (!"Run" %in% have || !length(cols)) return(NULL)
  qc <- data.table::fread(qc_file, select = c("Run", unname(cols)))
  qc <- qc[Run %in% runs & !duplicated(Run)]
  data.table::setnames(qc, c("Run", names(cols)))
  for (j in names(cols)) data.table::set(qc, j = j, value = suppressWarnings(as.numeric(qc[[j]])))
  qc
}

app_metrics_motif <- function(ctx) {
  w <- app_pause_windows()
  files <- app_motif_files(ctx, names(w))
  if (!all(file.exists(files))) return(NULL)
  mats <- lapply(files, function(f) as.matrix(fst::read_fst(f)))
  runs <- Reduce(intersect, lapply(mats, colnames))
  pos <- seq_len(nrow(mats[[1]])) - 1L - nrow(mats[[1]]) %/% 2L
  score <- function(M, x) {
    p <- colMeans(M[pos >= x$win[1] & pos <= x$win[2], runs, drop = FALSE])
    f <- colMeans(M[pos >= x$flank[1] & pos <= x$flank[2], runs, drop = FALSE])
    unname(log2((p + 0.5) / (f + 0.5)))
  }
  data.table::data.table(Run = runs, pause_PP = score(mats$PP, w$PP), pause_TTS = score(mats$TTS, w$TTS),
                         motif_depth = unname(colSums(mats$PP[, runs, drop = FALSE])))
}

# Region totals are stored in collection order (names are library labels), so they are matched by position.
app_metrics_regions <- function(ctx) {
  f <- app_total_files(ctx)
  if (!all(file.exists(f))) return(NULL)
  tot <- lapply(f, readRDS)
  if (!all(lengths(tot) == length(ctx$runs))) {
    warning(ctx$name, ": region totals do not match the collection libraries; region metrics left out", call. = FALSE)
    return(NULL)
  }
  ratio <- function(a, b) log2((a + 1) / (b + 1))
  data.table::data.table(Run = ctx$runs, cds_reads = unname(as.numeric(tot$cds)),
                         log2_leader_cds = unname(ratio(tot$leaders, tot$cds)),
                         log2_trailer_cds = unname(ratio(tot$trailers, tot$cds)))
}

app_library_metrics_build <- function(ctx, outputs) {
  parts <- list(app_metrics_qc(ctx$qc_file, ctx$runs), app_metrics_motif(ctx), app_metrics_regions(ctx))
  gs <- collection_product_path(ctx, app_product_file("library_geneset_scores.fst"))
  if (file.exists(gs)) parts <- c(parts, list(fst::read_fst(gs, as.data.table = TRUE)))
  out <- data.table::data.table(Run = ctx$runs)
  for (p in parts[!vapply(parts, is.null, logical(1))]) {
    p <- p[!duplicated(Run)]
    out <- merge(out, p, by = "Run", all.x = TRUE, sort = FALSE)
  }
  out <- out[match(ctx$runs, Run)]
  app_write_fst(out, outputs[[1L]])
}

collection_product_register("library_metrics", overwrite = TRUE, version = 1L,
  description = "One row per Run: QC columns, Pro-Pro / stop pause scores, leader:CDS and trailer:CDS, gene-set scores",
  depends = "library_geneset_scores",
  outputs = function(ctx) app_product_file(paste0("library_metrics_", ctx$name, ".fst")),
  inputs = function(ctx) c(app_motif_files(ctx, names(app_pause_windows())), app_total_files(ctx), ctx$qc_file,
                           collection_product_path(ctx, app_product_file("library_geneset_scores.fst"))),
  params = function(ctx) list(windows = app_pause_windows(), qc_columns = app_qc_metric_columns()),
  content = function(ctx) app_qc_content(ctx, c("Run", unname(app_qc_metric_columns()))),
  enabled = function(ctx) all(file.exists(app_motif_files(ctx, names(app_pause_windows())))) ||
    all(file.exists(app_total_files(ctx))) || (!is.null(ctx$qc_file) && file.exists(ctx$qc_file)),
  builder = app_library_metrics_build)

# ---------------------------------------------------------------------------------------------------
# Gene-set scores (5'TOP, ISR) from the collection CDS count table: the expensive part of the metrics

#' Gene sets scored per library (upper-case gene symbols)
#' @noRd
app_gene_sets <- function() {
  top_extra <- c("EEF1A1", "EEF1B2", "EEF1D", "EEF1G", "EEF2", "TPT1", "PABPC1", "NACA", "BTF3", "EIF3E",
                 "EIF3F", "EIF3H", "EIF4B", "HNRNPA1", "NPM1", "UBA52", "FAU", "RACK1", "VIM")
  isr <- c("ATF4", "ATF5", "PPP1R15A", "DDIT3", "SLC35A4", "ASNS", "CHAC1", "TRIB3")
  list(TOP = function(g) grepl("^RP[SL][0-9]+[AXY]?$|^RPLP[0-2]$|^RPSA$", g) | g %in% top_extra,
       ISR = function(g) g %in% isr)
}

app_symbol_file <- function(ctx) {
  if (is.null(ctx$reference_dir)) return(NA_character_)
  file.path(ctx$reference_dir, "gene_symbol_tx_table.fst")
}

# Count matrix with Run columns from a stored count table (SummarizedExperiment or matrix)
app_read_counts <- function(path, runs) {
  x <- ORFik::read_RDSQS(path, nthread = 2)
  if (methods::is(x, "SummarizedExperiment")) {
    m <- SummarizedExperiment::assay(x)
    cd <- SummarizedExperiment::colData(x)
    if ("Run" %in% names(cd)) colnames(m) <- as.character(cd$Run)
  } else m <- as.matrix(x)
  if (!all(colnames(m) %in% runs) && ncol(m) == length(runs)) colnames(m) <- runs
  m
}

#' Gene-set scores: mean log2 CPM of the set (library size = all CDS counts), centred within study
#' @noRd
app_geneset_scores <- function(counts, tx_symbol, study, sets = app_gene_sets()) {
  g <- toupper(tx_symbol[rownames(counts)])
  lib_size <- pmax(colSums(counts), 1)
  in_set <- Reduce(`|`, lapply(sets, function(f) !is.na(g) & f(g)))
  sub <- counts[which(in_set), , drop = FALSE]; g <- g[which(in_set)]
  best <- order(g, -rowSums(sub)); keep <- best[!duplicated(g[best])]   # highest-count transcript per gene
  sub <- sub[keep, , drop = FALSE]; g <- g[keep]
  lc <- log2(sweep(sub, 2L, lib_size / 1e6, "/") + 1)
  out <- data.table::data.table(Run = colnames(counts))
  for (s in names(sets)) {
    rows <- sets[[s]](g)
    v <- if (any(rows)) colMeans(lc[rows, , drop = FALSE]) else rep(NA_real_, ncol(lc))
    v <- v - stats::ave(v, study)
    data.table::set(out, j = paste0("score_", s), value = unname(v))
  }
  out
}

# Study of each Run for within-study centring: BioProject from the QC table when present (as the app does),
# else the study folder of the collection
app_study_of_runs <- function(ctx, runs) {
  study <- ctx$study[match(runs, ctx$runs)]
  if (!is.null(ctx$qc_file) && file.exists(ctx$qc_file) &&
      all(c("Run", "BioProject") %in% names(data.table::fread(ctx$qc_file, nrows = 0L)))) {
    qc <- data.table::fread(ctx$qc_file, select = c("Run", "BioProject"))
    bp <- as.character(qc$BioProject[match(runs, qc$Run)])
    study <- ifelse(is.na(bp) | !nzchar(bp), "unknown", bp)
  }
  study[is.na(study)] <- "unknown"
  study
}

collection_product_register("library_geneset_scores", overwrite = TRUE, version = 1L,
  description = "5'TOP and ISR scores per Run (study-centred mean log2 CPM) from QC_STATS/countTable_cds.qs",
  outputs = function(ctx) app_product_file("library_geneset_scores.fst"),
  inputs = function(ctx) c(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs"), app_symbol_file(ctx), ctx$qc_file),
  params = function(ctx) list(sets = lapply(app_gene_sets(), deparse)),
  content = function(ctx) app_qc_content(ctx, c("Run", "BioProject")),
  enabled = function(ctx) file.exists(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs")) &&
    isTRUE(file.exists(app_symbol_file(ctx))),
  builder = function(ctx, outputs) {
    counts <- app_read_counts(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs"), ctx$runs)
    sym <- fst::read_fst(app_symbol_file(ctx), columns = c("ensembl_tx_name", "external_gene_name"),
                         as.data.table = TRUE)
    tx_symbol <- stats::setNames(sym$external_gene_name, sym$ensembl_tx_name)
    study <- app_study_of_runs(ctx, colnames(counts))
    app_write_fst(app_geneset_scores(counts, tx_symbol, study), outputs[[1L]])
  })

# ---------------------------------------------------------------------------------------------------
# Meta-loci library summary: per Run x anchor depth, frame shares and anchor peak from the motif tables

#' Positions of a motif table (nt from the first nt of the anchor codon; TTS tables are anchored on the
#' last stop codon nt, so they are shifted by +2)
#' @noRd
app_motif_positions <- function(n_rows, anchor) {
  seq.int(-(n_rows %/% 2L), length.out = n_rows) + if (identical(anchor, "TTS")) 2L else 0L
}

app_motif_anchors <- function(ctx) {
  f <- list.files(file.path(ctx$dir, "meta_collection_tables"), "^meta_collection_table_.*\\.fst$")
  sub("^meta_collection_table_(.*)\\.fst$", "\\1", f)
}

#' Summary of one motif table: depth over the table and the default window, frame shares on the coding
#' side of the anchor (positions 15..90 for TIS, -60..-15 for TTS, else the window) and the anchor codon peak
#' relative to the mean codon of the window
#' @noRd
app_metaloci_summary <- function(M, anchor, window = c(-60L, 90L), flank = 15L) {
  pos <- app_motif_positions(nrow(M), anchor)
  in_win <- pos >= window[1] & pos <= window[2]
  region <- switch(anchor, TIS = c(flank, window[2]), TTS = c(window[1], -flank), window)
  in_reg <- pos >= region[1] & pos <= region[2]
  fr <- vapply(0:2, function(f) colSums(M[in_reg & pos %% 3L == f, , drop = FALSE]), numeric(ncol(M)))
  fr <- matrix(fr, ncol = 3L)
  tot <- rowSums(fr)
  share <- fr / ifelse(tot > 0, tot, NA_real_)
  win_sum <- colSums(M[in_win, , drop = FALSE])
  peak <- colSums(M[pos >= 0 & pos <= 2, , drop = FALSE])
  data.table::data.table(Run = colnames(M), anchor = anchor, depth_total = unname(colSums(M)),
                         depth_window = unname(win_sum), frame0 = share[, 1], frame1 = share[, 2],
                         frame2 = share[, 3],
                         anchor_peak = unname(log2((peak + 0.5) / (3 * win_sum / sum(in_win) + 0.5))))
}

collection_product_register("metaloci_library_summary", overwrite = TRUE, version = 1L,
  description = "Per Run x motif anchor: depth, frame shares on the coding side, anchor codon peak (meta-loci filters)",
  outputs = function(ctx) app_product_file("metaloci_library_summary.fst"),
  inputs = function(ctx) app_motif_files(ctx, app_motif_anchors(ctx)),
  enabled = function(ctx) length(app_motif_anchors(ctx)) > 0L,
  builder = function(ctx, outputs) {
    out <- data.table::rbindlist(lapply(app_motif_anchors(ctx), function(a) {
      M <- as.matrix(fst::read_fst(app_motif_files(ctx, a)[[1L]]))
      app_metaloci_summary(M[, colnames(M) %in% ctx$runs, drop = FALSE], a)
    }))
    app_write_fst(out, outputs[[1L]])
  })

# ---------------------------------------------------------------------------------------------------
# Subset index: one row per Run, its study, position and which stored product has a column for it

app_index_inputs <- function(ctx) {
  c(megafst = file.path(ctx$dir, "collection_tables_indexed", "megafst_manifest.fst"),
    motif = file.path(ctx$dir, "meta_collection_tables", "motif_manifest.fst"),
    frames = file.path(ctx$dir, "QC_STATS", "frames_per_library_length.fst"),
    counts = file.path(ctx$dir, "QC_STATS", "totalCounts_cds.rds"))
}

collection_product_register("subset_index", overwrite = TRUE, version = 1L,
  description = "Per Run: collection index, study, study size and availability in megafst / motif / frames / count tables",
  outputs = function(ctx) app_product_file("subset_index.fst"),
  inputs = function(ctx) app_index_inputs(ctx),
  builder = function(ctx, outputs) {
    f <- app_index_inputs(ctx)
    runs_of <- function(path) if (file.exists(path)) fst::read_fst(path, columns = "Run")$Run else character()
    out <- data.table::data.table(Run = ctx$runs, collection_index = seq_along(ctx$runs), study = ctx$study)
    out[, study_libraries := .N, by = study]
    out[, in_megafst := Run %in% runs_of(f[["megafst"]])]
    out[, in_motif := Run %in% runs_of(f[["motif"]])]
    out[, in_frames := Run %in% unique(runs_of(f[["frames"]]))]
    out[, in_counts := file.exists(f[["counts"]]) && length(readRDS(f[["counts"]])) == length(ctx$runs)]
    app_write_fst(out, outputs[[1L]])
  })

# ---------------------------------------------------------------------------------------------------
# Codon dwell coefficients of the collection's libraries (differential level)

#' Source of per-library codon dwell coefficients for an organism
#'
#' options(massiveNGSpipe.dwell_sources = c("Homo sapiens" = "<file.fst>", "Mus musculus" = "<dir>")):
#' an fst/csv table with columns Run, window, offset, codon, beta, se, or a directory of per-Run
#' \code{coef_<Run>.csv} files (columns Run, window, feature = "<offset>:<codon>", beta, se).
#' @noRd
app_dwell_source <- function(ctx) {
  src <- getOption("massiveNGSpipe.dwell_sources")
  if (is.null(src) || is.null(ctx$organism)) return(NA_character_)
  hit <- src[names(src) %in% c(ctx$organism, gsub(" ", "_", tolower(ctx$organism)))]
  if (length(hit) != 1L) return(NA_character_)
  path.expand(unname(hit))
}

app_dwell_columns <- c("Run", "window", "offset", "codon", "beta", "se")

app_dwell_read_run_csv <- function(path) {
  x <- data.table::fread(path)
  if (!"offset" %in% names(x)) {
    x[, offset := as.integer(sub(":.*$", "", feature))]
    x[, codon := sub("^.*:", "", feature)]
  }
  x[grepl("^[ACGTU]{3}$", codon), ..app_dwell_columns]
}

collection_product_register("codon_dwell", overwrite = TRUE, version = 1L,
  description = "Per-library codon dwell coefficients (Run, window, offset, codon, beta, se) of the collection's Runs",
  cache_dir = file.path(COLLECTION_APP_DIR, "cache", "codon_dwell"),
  outputs = function(ctx) app_product_file("codon_dwell.fst"),
  inputs = function(ctx) {
    src <- app_dwell_source(ctx)
    if (isTRUE(dir.exists(src))) file.path(src, paste0("coef_", ctx$runs, ".csv")) else src
  },
  params = function(ctx) list(source = app_dwell_source(ctx)),
  enabled = function(ctx) isTRUE(file.exists(app_dwell_source(ctx))),
  builder = function(ctx, outputs) {
    src <- app_dwell_source(ctx)
    out <- if (dir.exists(src)) {
      # per-study cache keyed by the signatures of that study's coefficient files
      data.table::rbindlist(lapply(split(ctx$runs, ctx$study), function(runs) {
        files <- file.path(src, paste0("coef_", runs, ".csv"))
        files <- files[file.exists(files)]
        study <- ctx$study[match(runs[1L], ctx$runs)]
        collection_product_study_cache(ctx$cache_dir, study, collection_product_input_sig(files),
          function() data.table::rbindlist(lapply(files, app_dwell_read_run_csv)))
      }))
    } else {
      x <- if (grepl("\\.fst$", src)) {
        have <- fst::metadata_fst(src)$columnNames
        fst::read_fst(src, columns = intersect(app_dwell_columns, have), as.data.table = TRUE)
      } else data.table::fread(src)
      x[Run %in% ctx$runs, ..app_dwell_columns]
    }
    app_write_fst(out, outputs[[1L]])
  })

# ---------------------------------------------------------------------------------------------------
# Ortholog table: this organism's genes x other collection organisms (single-locus ortholog view)

#' Other organisms for the ortholog table: options(massiveNGSpipe.ortholog_organisms =) or every other
#' collection in the experiment folder; value = named character of reference folders
#' @noRd
app_ortholog_partners <- function(ctx) {
  csv <- list.files(ctx$exp_dir, "^all_samples-.+\\.csv$", full.names = TRUE)
  # gff line: "gff",<gff path>,"","","organism",<organism>,""
  gff <- vapply(csv, function(f) {
    h <- tryCatch(readLines(f, n = 3L, warn = FALSE), error = function(e) character())
    gff <- grep('^"gff"', h, value = TRUE)
    if (length(gff)) gff[1] else NA_character_
  }, character(1))
  field <- function(i) vapply(strsplit(gsub('"', "", gff), ",", fixed = TRUE),
                              function(x) if (length(x) >= i) x[i] else NA_character_, character(1))
  ref <- dirname(field(2L)); ref[is.na(gff)] <- NA_character_
  org <- field(6L)
  # canonical organism collections only (name == all_samples-<organism>): not modality (_RNA/_SSU), dated
  # snapshot, cell line (HEK293) or host x construct sets; names may hold digits, hyphens, extra words (t1210)
  canonical <- !is.na(org) & nzchar(org) &
    sub("\\.csv$", "", basename(csv)) == organism_collection_exp_name(org) & !grepl("_x_", basename(csv), fixed = TRUE)
  keep <- !is.na(ref) & canonical & org != ctx$organism & org != "all_species"
  keep[keep] <- !duplicated(org[keep])
  out <- stats::setNames(ref[keep], org[keep])
  wanted <- getOption("massiveNGSpipe.ortholog_organisms")
  if (!is.null(wanted)) out <- out[names(out) %in% wanted]
  out[file.exists(file.path(out, "gene_symbol_tx_table.fst"))]
}

app_gene_symbols <- function(ref_dir) {
  x <- fst::read_fst(file.path(ref_dir, "gene_symbol_tx_table.fst"),
                     columns = c("ensembl_gene_id", "external_gene_name"), as.data.table = TRUE)
  x <- unique(x[!is.na(external_gene_name) & nzchar(external_gene_name)])
  x[, symbol := toupper(external_gene_name)]
  # one gene per symbol only (ambiguous symbols are not used)
  x[!symbol %in% symbol[duplicated(symbol)] & !duplicated(ensembl_gene_id)]
}

collection_product_register("ortholog_table", overwrite = TRUE, version = 1L,
  description = "organism_1, gene_1, organism_2, gene_2, type: same-symbol gene pairs (+ optional curated source)",
  outputs = function(ctx) app_product_file("ortholog_table.fst"),
  inputs = function(ctx) c(app_symbol_file(ctx), file.path(app_ortholog_partners(ctx), "gene_symbol_tx_table.fst"),
                           getOption("massiveNGSpipe.ortholog_source")),
  params = function(ctx) list(partners = names(app_ortholog_partners(ctx)),
                              source = getOption("massiveNGSpipe.ortholog_source")),
  enabled = function(ctx) isTRUE(file.exists(app_symbol_file(ctx))) && length(app_ortholog_partners(ctx)) > 0L,
  builder = function(ctx, outputs) {
    own <- app_gene_symbols(ctx$reference_dir)
    partners <- app_ortholog_partners(ctx)
    pairs <- data.table::rbindlist(lapply(names(partners), function(org) {
      other <- app_gene_symbols(partners[[org]])
      m <- merge(own[, .(symbol, gene_1 = ensembl_gene_id)], other[, .(symbol, gene_2 = ensembl_gene_id)], by = "symbol")
      if (nrow(m)) m[, `:=`(organism_1 = ctx$organism, organism_2 = org, type = "same_symbol")]
      m
    }), fill = TRUE)
    src <- getOption("massiveNGSpipe.ortholog_source")
    if (!is.null(src) && file.exists(src)) {   # curated pairs first; they are kept where both exist
      cur <- data.table::fread(src)
      cur <- cur[organism_1 == ctx$organism | organism_2 == ctx$organism]
      if (!"type" %in% names(cur)) cur[, type := "curated"]
      pairs <- data.table::rbindlist(list(cur, pairs), fill = TRUE)
    }
    cols <- c("organism_1", "gene_1", "organism_2", "gene_2", "type")
    out <- if (nrow(pairs)) unique(pairs[, ..cols], by = cols[1:4]) else
      data.table::data.table(organism_1 = character(), gene_1 = character(), organism_2 = character(),
                             gene_2 = character(), type = character())
    app_write_fst(out, outputs[[1L]])
  })

# ---------------------------------------------------------------------------------------------------
# Example: an existing step wrapped as a registry product (group "existing", not run by default).
# The builder calls collection_frames_update() unchanged; that function keeps its own per-library
# cache and publishes its output itself, so the registry only adds the staleness check on its inputs.

collection_frames_inputs <- function(ctx) {
  if (is.null(ctx$df)) return(character())
  aligned <- ORFik::libFolder(ctx$df, mode = "all", unique_mappers = FALSE)
  stem <- tools::file_path_sans_ext(basename(ctx$df$filepath))
  unlist(lapply(c("", "unique_mappers"), function(u) {
    b <- if (nzchar(u)) file.path(aligned, u) else aligned
    c(file.path(b, "pshifted", paste0(stem, "_pshifted.ofst")), unique(file.path(b, "pshifted", "shifting_table.rds")))
  }))
}

collection_product_register("collection_frames", overwrite = TRUE, version = COLLECTION_FRAMES_VERSION,
  group = "existing",
  description = "Existing step collection_frames_update() through the registry (QC_STATS/frames_per_library_length.fst)",
  outputs = function(ctx) file.path("QC_STATS", "frames_per_library_length.fst"),
  inputs = collection_frames_inputs,
  enabled = function(ctx) !is.null(ctx$df) && all(ctx$df$libtype == "RFP"),
  builder = function(ctx, outputs) {
    collection_frames_update(ctx$df)
    # The step publishes its own file; hand the registry a copy to rename over it (same content).
    file.copy(file.path(ctx$dir, "QC_STATS", "frames_per_library_length.fst"), outputs[[1L]], overwrite = TRUE)
  })
