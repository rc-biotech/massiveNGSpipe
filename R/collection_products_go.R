# Collection product "go_enrichment" (feat/go-enrichment-20261216): GO enrichment of every stored differential
# study product of a collection, for the RiboCrypt Differential page. Reads only stored products:
#   <collection>/app_products/differential/<study>.{results,index}.fst   (RiboCrypt differential products)
#   <reference>/gene_sets/go/{gene_go,terms,mapping}.fst                  (GO store, go_annotation_build)
#   <reference>/gene_symbol_tx_table.fst                                  (transcript -> gene)
# Writes:
#   app_products/go_enrichment/<study>.go.fst         results (contrast x axis x group x analysis x term, padj < 0.25)
#   app_products/go_enrichment/<study>.go_groups.fst  one row per tested group (sizes, n significant terms)
#   app_products/go_enrichment_catalog.fst            the groups of all studies (picker), = the registered output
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
  list(alpha = 0.05, min_lfc = 0, min_group = 5L, min_size = 10L, max_size = 500L, keep_padj = 0.25, rank = "camera_pr_rho0.01",
       propagation = "is_a+part_of", correction = "BH per contrast x axis x group x analysis x ontology; q_contrast = BH per contrast",
       redundancy = "greedy Jaccard >= 0.5 on in-universe members", universe = "tested genes of the axis (2D: tested on rna, ribo and te)")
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
  g <- fst::read_fst(file.path(ctx$reference_dir, "gene_symbol_tx_table.fst"),
                     columns = c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name"), as.data.table = TRUE)
  t2g <- unique(g[, .(id = ensembl_tx_name, gene_id = ensembl_gene_id, symbol = external_gene_name)], by = "id")
  od <- collection_product_path(ctx, app_product_file("go_enrichment"))
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  if (is.null(studies)) studies <- go_differential_studies(ctx)
  store_sig <- collection_product_input_sig(go_store_files(ctx))
  groups <- list()
  for (st in studies) {
    rf <- file.path(go_differential_dir(ctx), paste0(st, c(".results.fst", ".index.fst")))
    sig <- list(inputs = collection_product_input_sig(rf), store = store_sig, params = params)
    sf <- file.path(od, paste0(".", st, ".sig.rds")); gf <- file.path(od, paste0(st, ".go_groups.fst"))
    old <- if (file.exists(sf)) tryCatch(readRDS(sf), error = function(e) NULL) else NULL
    if (!is.null(old) && file.exists(gf) && collection_product_same_sig(old$inputs, sig$inputs) &&
        collection_product_same_sig(old$store, sig$store) && identical(old$params, sig$params)) {
      groups[[st]] <- fst::read_fst(gf, as.data.table = TRUE)[, study := st]
      next
    }
    res <- fst::read_fst(rf[1], as.data.table = TRUE)
    idx <- fst::read_fst(rf[2], as.data.table = TRUE)
    out <- go_enrich_study(res, idx, store, t2g, alpha = params$alpha, min_lfc = params$min_lfc,
                           min_group = params$min_group, min_size = params$min_size, max_size = params$max_size,
                           keep_padj = params$keep_padj)
    for (part in c("results", "groups")) {
      dest <- file.path(od, paste0(st, if (part == "results") ".go.fst" else ".go_groups.fst"))
      tmp <- paste0(dest, ".tmp-", Sys.getpid())
      fst::write_fst(out[[part]], tmp, compress = 80)
      file.rename(tmp, dest)
    }
    saveRDS(sig, sf)
    groups[[st]] <- data.table::copy(out$groups)[, study := st]
  }
  cat_tab <- data.table::rbindlist(groups, fill = TRUE)
  if (nrow(cat_tab)) data.table::setcolorder(cat_tab, "study")
  fst::write_fst(cat_tab, outputs[[1L]], compress = 80)
  invisible(outputs)
}

collection_product_register("go_enrichment", overwrite = TRUE, version = 1L,
  description = "GO enrichment of the stored differential contrasts (1D RNA/Ribo/TE up, down, ranked; 2D regulation classes)",
  outputs = function(ctx) app_product_file("go_enrichment_catalog.fst"),
  inputs = function(ctx) c(file.path(go_differential_dir(ctx), list.files(go_differential_dir(ctx), "\\.(results|index)\\.fst$")),
                           go_store_files(ctx)),
  params = function(ctx) go_enrichment_params(),
  enabled = function(ctx) !is.na(go_store_dir(ctx)) && all(file.exists(go_store_files(ctx))) && length(go_differential_studies(ctx)) > 0L,
  builder = function(ctx, outputs) go_enrichment_build(ctx, outputs))
