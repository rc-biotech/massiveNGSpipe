#' Find gene symbols for a reference: coverage-gated sources with fallbacks
#'
#' Builds \code{gene_symbol_tx_table.fst} (one row per txdb transcript, same columns as
#' \code{ORFik::makeSymbols()}: ensembl_gene_id, external_gene_name, ensembl_tx_name, uniprot_id,
#' symbol_source). Sources are tried in the order of \code{sources}. After each source the coverage
#' (fraction of ALL txdb genes with a symbol: protein coding and ncRNA alike) is computed; when it reaches
#' \code{accept_coverage} no further source is queried. Otherwise the next source is queried and merged per
#' gene: it only fills genes that have no symbol yet, so earlier (higher priority) names always win.
#' The per-gene source is stored in column symbol_source ("none" = no symbol), and a coverage report per
#' biotype is written next to the table (\code{gene_symbol_coverage.csv}). A warning is given when the final
#' coverage is below \code{warn_coverage}.
#'
#' Default cut-offs (census of 158 annotated references, 2026-12-04): coverage is bimodal. Complete
#' annotations name >= 95\% of genes (mouse Ensembl 97\%, E. coli / B. subtilis 96\%); the next tier is
#' 50-71\% (S. cerevisiae 71\%, human Ensembl 60\% because of unnamed lncRNA / novel genes, C. albicans 50\%);
#' 58 references name <= 10\% (most plants, fungi, locus-tag bacteria). \code{accept_coverage = 0.9} stops only
#' for near-complete sources (a further source cannot add much there); every other reference also queries the
#' next sources. \code{warn_coverage = 0.5} flags references where symbol-based search and ortholog matching
#' will miss most genes.
#' @param txdb a TxDb or path to one (the reference's annotation)
#' @param path output fst path
#' @param org scientific name (for biomaRt)
#' @param force logical, rebuild when \code{path} exists. With "existing" in \code{sources}, the old table is
#'  then the first source, so no name is lost.
#' @param sources character, ordered: "existing" (current table at \code{path}), "gtf" (names in the
#'  annotation file, including symbol-like gene ids of NCBI annotations), "biomart" (Ensembl / Ensembl Genomes
#'  BioMart by gene id), or names of \code{extra}.
#' @param extra named list of data.frames (gene_id, symbol), e.g. names transferred from an ortholog hub.
#' @param accept_coverage numeric 0-1, stop querying sources at this fraction of named genes.
#' @param warn_coverage numeric 0-1, warn below this final fraction.
#' @param write logical, write table and report (FALSE: return them only).
#' @return invisible list(table, coverage), or NULL when \code{path} exists and \code{force = FALSE}
#' @import fst biomartr
#' @export
get_symbols <- function(txdb, path = file.path(dirname(ORFik:::getGtfPathFromTxdb(loadTxdb(txdb))), "gene_symbol_tx_table.fst"),
                        org = organism(loadTxdb(txdb)), force = FALSE, verbose = FALSE,
                        uniprot_id = FALSE,
                        sources = getOption("massiveNGSpipe.symbol_sources", c("existing", "gtf", "biomart")),
                        extra = NULL,
                        accept_coverage = getOption("massiveNGSpipe.symbol_accept_coverage", 0.9),
                        warn_coverage = getOption("massiveNGSpipe.symbol_warn_coverage", 0.5),
                        write = TRUE) {
  if (file.exists(path) && !force) {
    if (verbose) message("Loading pre-existing symbols from file")
    return(invisible(NULL))
  }
  txdb <- loadTxdb(txdb)
  gtf <- tryCatch(ORFik:::getGtfPathFromTxdb(txdb), error = function(e) NA_character_)
  t <- GenomicFeatures::transcripts(txdb, columns = c("tx_name", "gene_id"))
  gid <- vapply(t$gene_id, function(x) if (length(x)) as.character(x[1]) else NA_character_, "")
  gid[is.na(gid)] <- t$tx_name[is.na(gid)]
  base <- data.table(ensembl_gene_id = gid, ensembl_tx_name = t$tx_name)
  genes <- data.table(gene_id = unique(gid), symbol = NA_character_, source = NA_character_, uniprot_id = NA_character_)
  biotype <- tryCatch(gene_biotypes_from_annotation(gtf, genes$gene_id), error = function(e) rep("unknown", nrow(genes)))
  cov <- function() mean(!is.na(genes$symbol))
  tried <- character()
  for (src in sources) {
    if (length(tried) && cov() >= accept_coverage) break
    s <- tryCatch(symbol_source_table(src, txdb, gtf, path, org, extra, uniprot_id, force),
                  error = function(e) { message("symbol source '", src, "' failed: ", conditionMessage(e)); NULL })
    tried <- c(tried, src)
    if (is.null(s) || !nrow(s)) next
    filled <- symbols_merge_into(genes, s, src)
    genes <- filled
    if (verbose) message(src, ": coverage ", round(100 * cov(), 1), "%")
  }
  genes[is.na(symbol), source := "none"]
  dt <- base[, .(ensembl_gene_id, external_gene_name = genes$symbol[match(ensembl_gene_id, genes$gene_id)],
                 ensembl_tx_name)]
  dt[, uniprot_id := genes$uniprot_id[match(ensembl_gene_id, genes$gene_id)]]
  dt[, symbol_source := genes$source[match(ensembl_gene_id, genes$gene_id)]]
  coverage <- symbol_coverage_report(genes, biotype, tried, accept_coverage)
  final <- coverage[biotype == "ALL", pct_named]
  if (final < 100 * warn_coverage)
    warning("Low gene symbol coverage (", final, "% of ", nrow(genes), " genes) for: ", path,
            "; sources tried: ", paste(tried, collapse = ", "), call. = FALSE)
  if (write && nrow(dt) && any(!is.na(dt$external_gene_name))) {
    fst::write_fst(dt, paste0(path, ".tmp"))
    file.rename(paste0(path, ".tmp"), path)
    fwrite(coverage, file.path(dirname(path), "gene_symbol_coverage.csv"))
  }
  invisible(list(table = dt, coverage = coverage))
}

#' Merge a source into the gene table: fill genes without a symbol only (earlier sources win)
#' @param genes data.table(gene_id, symbol, source, uniprot_id)
#' @param s data.table(gene_id, symbol[, uniprot_id])
#' @noRd
symbols_merge_into <- function(genes, s, src) {
  genes <- copy(genes)
  s <- as.data.table(s)[!is.na(symbol) & symbol != ""]
  if (!"uniprot_id" %in% names(s)) s[, uniprot_id := NA_character_]
  s <- unique(s, by = "gene_id")
  i <- match(genes$gene_id, s$gene_id)
  # ids may differ by the GFF "gene-" prefix
  miss <- is.na(i); i[miss] <- match(sub("^gene[:-]", "", genes$gene_id[miss]), sub("^gene[:-]", "", s$gene_id))
  fill <- is.na(genes$symbol) & !is.na(i)
  genes[fill, `:=`(symbol = s$symbol[i[fill]], source = src)]
  up <- is.na(genes$uniprot_id) & !is.na(i)
  genes[up, uniprot_id := s$uniprot_id[i[up]]]
  genes
}

#' One symbol source as data.table(gene_id, symbol, uniprot_id)
#' @noRd
symbol_source_table <- function(src, txdb, gtf, path, org, extra, uniprot_id, force) {
  if (src %in% names(extra)) {
    e <- as.data.table(extra[[src]])
    return(e[, .(gene_id = as.character(gene_id), symbol = as.character(symbol))])
  }
  per_gene <- function(dt) {
    if (!is(dt, "data.frame") || !nrow(dt)) return(NULL)
    dt <- as.data.table(dt)
    d <- data.table(gene_id = as.character(dt$ensembl_gene_id), symbol = as.character(dt$external_gene_name),
                    uniprot_id = if ("uniprot_id" %in% names(dt)) as.character(dt$uniprot_id) else NA_character_)
    d[symbol == "" | grepl("^LOC[0-9]+$", symbol), symbol := NA]
    d[order(is.na(symbol))]
  }
  switch(src,
         existing = if (file.exists(path)) {
           old <- fst::read_fst(path, as.data.table = TRUE)
           if (all(c("ensembl_gene_id", "external_gene_name") %in% names(old))) per_gene(old) else NULL
         },
         gtf = if (!is.na(gtf) && file.exists(gtf)) per_gene(symbols_from_gtf(gtf)),
         biomart = per_gene(symbols_from_biomart(txdb, org, path, uniprot_id, force)),
         stop("Unknown symbol source: ", src))
}

#' Symbols from Ensembl / Ensembl Genomes BioMart (by the reference's gene ids)
#' @noRd
symbols_from_biomart <- function(txdb, org, path, uniprot_id = FALSE, force = FALSE) {
  if (file.exists(file.path(dirname(path), "no_symbols_found.rds"))) return(NULL)
  gtf <- tryCatch(ORFik:::getGtfPathFromTxdb(txdb), error = function(e) "")
  if (grepl("refseq|GCF_|genbank", basename(gtf), ignore.case = TRUE)) {
    message("BioMart skipped: NCBI annotation (gene ids are not Ensembl ids)"); return(NULL)
  }
  name <- paste0(tolower(substr(org, 1, 1)), gsub(".* ", replacement = "", org), "_gene_ensembl")
  if (name %in% biomartr::getDatasets("ENSEMBL_MART_ENSEMBL")$dataset)
    return(geneToSymbol(txdb, include_tx_ids = TRUE, force = TRUE, uniprot_id = uniprot_id))
  marts <- setDT(biomartr::getMarts())[grep("_mart", mart)]
  name <- paste0(tolower(substr(org, 1, 1)), gsub(".* ", replacement = "", org), "_eg_gene")
  for (mart in marts$mart) {
    test <- try(biomartr::getDatasets(mart, TRUE), silent = TRUE)
    if (!is(test, "try-error") && name %in% test$dataset) {
      m <- biomaRt::useEnsemblGenomes(mart, name)
      return(geneToSymbol(txdb, include_tx_ids = TRUE, ensembl = m, force = TRUE, uniprot_id = uniprot_id))
    }
  }
  NULL
}

#' Gene biotype per gene id from the annotation (gene_biotype / gene_type / biotype), "unknown" if absent
#' @noRd
gene_biotypes_from_annotation <- function(gtf, gene_ids) {
  m <- data.table::as.data.table(rtracklayer::readGFF(gtf, columns = "type",
         tags = c("gene_id", "ID", "gene_biotype", "gene_type", "biotype"), filter = list(type = "gene")))
  pick <- function(cl) if (cl %in% names(m)) as.character(m[[cl]]) else rep(NA_character_, nrow(m))
  id <- sub("^gene[:-]", "", data.table::fcoalesce(pick("gene_id"), pick("ID")))
  bt <- data.table::fcoalesce(pick("gene_biotype"), pick("gene_type"), pick("biotype"))
  res <- bt[match(sub("^gene[:-]", "", gene_ids), id)]
  res[is.na(res)] <- "unknown"
  res
}

#' Coverage report: per biotype and ALL, named genes and the source that named them
#' @noRd
symbol_coverage_report <- function(genes, biotype, tried, accept_coverage) {
  g <- data.table(biotype = biotype, named = !is.na(genes$symbol), source = genes$source)
  one <- function(d, label) {
    r <- data.table(biotype = label, n_genes = nrow(d), n_named = sum(d$named),
                    pct_named = round(100 * mean(d$named), 2))
    for (s in tried) r[, (paste0("n_", s)) := sum(d$source == s, na.rm = TRUE)]
    r
  }
  rbind(one(g, "ALL"), rbindlist(lapply(split(g, g$biotype), function(d) one(d, d$biotype[1]))))[
    , `:=`(sources_tried = paste(tried, collapse = ";"), accept_coverage = accept_coverage,
           date = format(Sys.time(), "%Y-%m-%d %H:%M"))][]
}
