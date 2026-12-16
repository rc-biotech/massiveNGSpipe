# Collection product "go_enrichment" (feat/go-enrichment-20261216): GO enrichment of every stored differential
# study product of a collection, for the RiboCrypt Differential page. Reads only stored products:
#   <collection>/app_products/differential/<study>.{results,index}.fst   (RiboCrypt differential products)
#   <reference>/gene_sets/go/{gene_go,terms,mapping}.fst                  (GO store, go_annotation_build)
#   <reference>/gene_symbol_tx_table.fst                                  (transcript -> gene)
# Writes:
#   app_products/go_enrichment/<study>.go.fst         results (contrast x axis x group x analysis x term, padj < 0.25)
#   app_products/go_enrichment/<study>.go_groups.fst  one row per tested group (sizes, n significant terms)
#   app_products/go_enrichment_catalog.fst            the groups of all studies (picker), = the registered output
#   app_products/go_term_rho.fst                       inter-gene correlation per term and axis (ranked test)
#   app_products/go_enrichment_recurrence.fst          per axis x group x analysis x term: share of the collection's
#                                                      tested queries where the term is significant (ubiquitous terms)
# A study is recomputed only when its differential results, the GO store or the parameters changed (per-study
# signature in app_products/go_enrichment/.<study>.sig.rds).

#' GO store directory of a collection's organism
#'
#' \code{options(massiveNGSpipe.go_store = <dir>)} (one organism, e.g. staging) or
#' \code{<reference_dir>/gene_sets/go} (a symlink to the current snapshot directory).
#' @param ctx collection product context
#' @return character(1)
#' @export
go_store_dir <- function(ctx) {
  o <- getOption("massiveNGSpipe.go_store")
  if (!is.null(o)) return(o)
  if (is.null(ctx$reference_dir)) return(NA_character_)
  file.path(ctx$reference_dir, "gene_sets", "go")
}

#' Parameters of the GO enrichment product
#' @return list
#' @export
go_enrichment_params <- function() {
  list(alpha = 0.05, min_lfc = 0, min_group = 5L, min_size = 10L, max_size = 1000L, max_size_rank = 2000L, keep_padj = 0.25,
       ora = "expression-stratified (10 deciles; exact convolution for candidates)",
       rank = "camera_pr, rho per term from the collection compendium (shrunk, floor 0.01; rot_forwarded: max of rna and ribo rho, rot_translational: te rho)", min_rho_studies = 15L,
       propagation = "is_a+part_of", correction = "BH per contrast x axis x group x analysis x ontology; q_contrast = BH per contrast",
       redundancy = "greedy, overlap coefficient >= 0.5 of the driver genes (hits / leading edge)",
       universe = "annotated tested genes of the axis (2D: tested on rna, ribo and te)", version = 3L)
}

#' Transcript -> gene table of a reference for the GO enrichment product
#'
#' \code{gene_symbol_tx_table.fst} (canonical-first row order) when it has the gene id columns; otherwise (22 reference
#' folders have none or an empty one) the newest ORFik txLengths cache (\code{ORFik_optimized/*txLengths.fst}), with the
#' gene id as symbol.
#' @param reference_dir reference folder of the organism
#' @return data.table(id, gene_id, symbol), unique by id
#' @export
go_tx2gene <- function(reference_dir) {
  f <- file.path(reference_dir, "gene_symbol_tx_table.fst")
  need <- c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name")
  if (file.exists(f) && all(need %in% fst::metadata_fst(f)$columnNames)) {
    g <- fst::read_fst(f, columns = need, as.data.table = TRUE)
    if (nrow(g)) return(unique(g[, .(id = ensembl_tx_name, gene_id = ensembl_gene_id, symbol = external_gene_name)], by = "id"))
  }
  tl <- Sys.glob(file.path(reference_dir, "ORFik_optimized", "*txLengths.fst"))
  if (!length(tl)) stop("No gene_symbol_tx_table.fst with gene ids and no txLengths cache in ", reference_dir)
  tl <- tl[order(file.mtime(tl), decreasing = TRUE)][1L]
  g <- fst::read_fst(tl, columns = c("tx_name", "gene_id"), as.data.table = TRUE)
  unique(g[, .(id = as.character(tx_name), gene_id = as.character(gene_id), symbol = as.character(gene_id))], by = "id")
}

go_differential_dir <- function(ctx) file.path(ctx$dir, COLLECTION_APP_DIR, "differential")

go_differential_studies <- function(ctx) {
  f <- list.files(go_differential_dir(ctx), "\\.results\\.fst$")
  sub("\\.results\\.fst$", "", f)
}

go_store_files <- function(ctx) file.path(go_store_dir(ctx), c("gene_go.fst", "terms.fst", "mapping.fst"))

#' Build the GO enrichment product of a collection
#' @param ctx collection product context
#' @param outputs output paths (temporary) from the registry
#' @param studies character or NULL (all studies with differential results)
#' @return outputs, invisibly
#' @export
go_enrichment_build <- function(ctx, outputs, studies = NULL) {
  params <- go_enrichment_params()
  store <- go_annotation_read(go_store_dir(ctx))
  t2g <- go_tx2gene(ctx$reference_dir)
  od <- collection_product_path(ctx, app_product_file("go_enrichment"))
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  all_studies <- go_differential_studies(ctx)
  partial <- !is.null(studies)
  if (!partial) studies <- all_studies
  rho <- go_enrichment_rho(ctx, all_studies, store, t2g, params)
  store_sig <- collection_product_input_sig(go_store_files(ctx))
  groups <- list()
  for (st in studies) {
    rf <- file.path(go_differential_dir(ctx), paste0(st, c(".results.fst", ".index.fst")))
    sig <- list(inputs = collection_product_input_sig(rf), store = store_sig, params = params,
                rho = if (is.null(rho)) NULL else digest::digest(rho))
    sf <- file.path(od, paste0(".", st, ".sig.rds")); gf <- file.path(od, paste0(st, ".go_groups.fst"))
    old <- if (file.exists(sf)) tryCatch(readRDS(sf), error = function(e) NULL) else NULL
    if (!is.null(old) && file.exists(gf) && collection_product_same_sig(old$inputs, sig$inputs) &&
        collection_product_same_sig(old$store, sig$store) && identical(old$params, sig$params) && identical(old$rho, sig$rho)) {
      groups[[st]] <- fst::read_fst(gf, as.data.table = TRUE)[, study := st]
      next
    }
    res <- fst::read_fst(rf[1], as.data.table = TRUE)
    idx <- fst::read_fst(rf[2], as.data.table = TRUE)
    out <- go_enrich_study(res, idx, store, t2g, alpha = params$alpha, min_lfc = params$min_lfc,
                           min_group = params$min_group, min_size = params$min_size, max_size = params$max_size,
                           max_size_rank = params$max_size_rank, keep_padj = params$keep_padj, rho = rho)
    for (part in c("results", "groups")) {
      dest <- file.path(od, paste0(st, if (part == "results") ".go.fst" else ".go_groups.fst"))
      tmp <- paste0(dest, ".tmp-", Sys.getpid())
      fst::write_fst(out[[part]], tmp, compress = 80)
      file.rename(tmp, dest)
    }
    saveRDS(sig, sf)
    groups[[st]] <- data.table::copy(out$groups)[, study := st]
  }
  if (!partial) {
    # studies whose differential product disappeared: remove their GO files
    have <- sub("\\.go_groups\\.fst$", "", list.files(od, "\\.go_groups\\.fst$"))
    for (st in setdiff(have, all_studies)) unlink(file.path(od, paste0(c("", "", "."), st, c(".go.fst", ".go_groups.fst", ".sig.rds"))))
  }
  cat_tab <- data.table::rbindlist(groups, fill = TRUE)
  if (nrow(cat_tab)) data.table::setcolorder(cat_tab, "study")
  fst::write_fst(cat_tab, outputs[[1L]], compress = 80)
  # recurrence of every term over the collection's tested queries (same axis, group, analysis)
  rec_file <- file.path(dirname(outputs[[1L]]), "go_enrichment_recurrence.fst")
  if (nrow(cat_tab) && "tested" %in% names(cat_tab)) {   # no study with a GO-testable axis: no recurrence table
    sig_rows <- data.table::rbindlist(lapply(unique(cat_tab$study), function(st) {
      f <- file.path(od, paste0(st, ".go.fst"))
      cols <- c("contrast_id", "axis", "group", "analysis", "term_id", "padj")
      # a study without any kept term writes a column-less table
      if (!file.exists(f) || !all(cols %in% fst::metadata_fst(f)$columnNames)) return(NULL)
      x <- fst::read_fst(f, columns = cols, as.data.table = TRUE)
      x[padj < 0.05, .(study = st, contrast_id, axis, group, analysis, term_id)]
    }))
    nq <- cat_tab[(tested), .(n_queries = .N), by = .(axis, group, analysis)]
    rec <- if (nrow(sig_rows)) sig_rows[, .(n_significant = .N), by = .(axis, group, analysis, term_id)] else
      data.table::data.table(axis = character(), group = character(), analysis = character(), term_id = character(), n_significant = integer())
    rec[nq, n_queries := i.n_queries, on = c("axis", "group", "analysis")]
    rec[, recurrence := n_significant / n_queries]
    fst::write_fst(rec, rec_file, compress = 80)
  }
  invisible(outputs)
}

#' Inter-gene correlation per GO term and axis from a collection's stored differential products
#'
#' One contrast per study (the first tested one per measure), gene statistics standardised across studies,
#' \code{go_term_correlation()} per axis (rna, ribo, te). Collections with fewer than \code{min_rho_studies} studies use
#' \code{options(massiveNGSpipe.go_rho_fallback = <go_term_rho.fst of another collection, e.g. human>)} by term id, else
#' NULL (rho 0.01). Written to \code{app_products/go_term_rho.fst}.
#' @param ctx,all_studies,store,t2g,params see \code{go_enrichment_build}
#' @return data.table(axis, term_id, rho, rho_raw, n_contrasts, m) or NULL
#' @export
go_enrichment_rho <- function(ctx, all_studies, store, t2g, params = go_enrichment_params()) {
  f <- collection_product_path(ctx, app_product_file("go_term_rho.fst"))
  if (length(all_studies) < params$min_rho_studies) {
    fb <- getOption("massiveNGSpipe.go_rho_fallback")
    return(if (!is.null(fb) && file.exists(fb)) fst::read_fst(fb, as.data.table = TRUE) else NULL)
  }
  t2 <- data.table::copy(t2g)[, tx_rank := seq_len(.N)]
  cols <- list()
  for (st in all_studies) {
    x <- tryCatch(fst::read_fst(file.path(go_differential_dir(ctx), paste0(st, ".results.fst")),
                                columns = c("contrast_id", "measure", "id", "stat", "padj"), as.data.table = TRUE), error = function(e) NULL)
    if (is.null(x)) next
    x <- x[measure %chin% c("rna", "ribo", "te") & !is.na(stat) & !is.na(padj)]
    x[t2, `:=`(gene_id = i.gene_id, tx_rank = i.tx_rank), on = "id"]
    x <- x[!is.na(gene_id)]
    first <- x[, .(cid = contrast_id[1]), by = measure]
    x <- x[first, on = .(measure, contrast_id = cid)]
    data.table::setorder(x, measure, gene_id, tx_rank)
    x <- unique(x, by = c("measure", "gene_id"))
    cols[[st]] <- x[, .(study = st, axis = measure, gene_id, stat)]
  }
  z <- data.table::rbindlist(cols)
  if (!nrow(z)) return(NULL)
  sets <- unique(store$gene_go[, .(term_id, gene_id)])
  out <- data.table::rbindlist(lapply(unique(z$axis), function(ax) {
    w <- data.table::dcast(z[axis == ax], gene_id ~ study, value.var = "stat")
    if (ncol(w) - 1L < params$min_rho_studies) return(NULL)
    m <- as.matrix(w[, -1]); rownames(m) <- w$gene_id
    go_term_correlation(m, sets)[, axis := ax]
  }))
  if (!nrow(out)) return(NULL)
  data.table::setcolorder(out, "axis")
  tmp <- paste0(f, ".tmp-", Sys.getpid()); fst::write_fst(out, tmp, compress = 80); file.rename(tmp, f)
  out
}

collection_product_register("go_enrichment", overwrite = TRUE, version = 1L,
  description = "GO enrichment of the stored differential contrasts (1D RNA/Ribo/TE up, down, ranked; 2D regulation classes)",
  outputs = function(ctx) app_product_file("go_enrichment_catalog.fst"),
  inputs = function(ctx) c(file.path(go_differential_dir(ctx), list.files(go_differential_dir(ctx), "\\.(results|index)\\.fst$")),
                           go_store_files(ctx)),
  params = function(ctx) go_enrichment_params(),
  enabled = function(ctx) !is.na(go_store_dir(ctx)) && all(file.exists(go_store_files(ctx))) && length(go_differential_studies(ctx)) > 0L,
  builder = function(ctx, outputs) go_enrichment_build(ctx, outputs))
