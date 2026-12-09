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
#' Row order: per gene the canonical transcript comes first (GTF tag MANE_Select > Ensembl_canonical >
#'  \code{primary_isoforms.csv} next to \code{path} > existing table order), as the first row of a gene is the
#'  default isoform in RiboCrypt.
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
  if ("existing" %in% tried) dt <- symbols_keep_existing_order(symbols_keep_existing_rows(dt, path), path)
  dt <- symbols_canonical_first(dt, gtf, file.path(dirname(path), "primary_isoforms.csv"))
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
         gtf = if (!is.na(gtf) && file.exists(gtf)) symbols_from_gtf_genes(gtf),
         biomart = symbols_from_biomart(txdb, org, path, uniprot_id, force),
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
  short <- paste0(tolower(substr(org, 1, 1)), tolower(gsub(".* ", replacement = "", org)))
  # Direct martservice queries (the biomaRt / biomartr registry lookups hang or fail on this server):
  # Ensembl (vertebrates) first, then the Ensembl Genomes divisions
  hosts <- list(c("www.ensembl.org", "default", "_gene_ensembl"), c("plants.ensembl.org", "plants_mart", "_eg_gene"),
                c("fungi.ensembl.org", "fungi_mart", "_eg_gene"), c("protists.ensembl.org", "protists_mart", "_eg_gene"),
                c("metazoa.ensembl.org", "metazoa_mart", "_eg_gene"))
  for (h in hosts) {
    d <- biomart_gene_names(h[1], h[2], paste0(short, h[3]))
    if (!is.null(d)) return(d)
  }
  message("BioMart: no data set for ", org)
  NULL
}

#' One BioMart martservice query: gene id + external gene name, NULL if the data set does not exist
#' @noRd
biomart_gene_names <- function(host, schema, dataset, timeout = 300) {
  q <- paste0('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="', schema,
              '" formatter="TSV" header="0" uniqueRows="1"><Dataset name="', dataset,
              '" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/></Dataset></Query>')
  f <- tempfile(fileext = ".tsv"); on.exit(unlink(f))
  old <- options(timeout = timeout); on.exit(options(old), add = TRUE)
  ok <- tryCatch(utils::download.file(paste0("https://", host, "/biomart/martservice?query=", utils::URLencode(q, reserved = TRUE)),
                                      f, quiet = TRUE, method = "libcurl"), error = function(e) 1L)
  if (ok != 0 || !file.exists(f) || !file.size(f)) return(NULL)
  first <- readLines(f, n = 1, warn = FALSE)
  if (!length(first) || grepl("ERROR|Exception|<html", first, ignore.case = TRUE)) return(NULL)
  d <- data.table::fread(f, header = FALSE, sep = "\t", col.names = c("gene_id", "symbol"), colClasses = "character", fill = TRUE)
  d[!is.na(symbol) & symbol != "" & symbol != gene_id]
}

#' Gene-level names from the annotation file (gene records; transcript / mRNA records if there are none)
#' Same rules as symbols_from_gtf(), but needs no transcript_id (NCBI bacterial GFF3: gene -> CDS only).
#' @return data.table(gene_id, symbol)
#' @noRd
symbols_from_gtf_genes <- function(gtf_path) {
  tags <- c("gene_id", "gene_name", "gene_symbol", "gene", "Name", "locus_tag", "old_locus_tag", "ID")
  m <- data.table::as.data.table(rtracklayer::readGFF(gtf_path, columns = "type", tags = tags, filter = list(type = "gene")))
  if (!nrow(m)) m <- data.table::as.data.table(rtracklayer::readGFF(gtf_path, columns = "type", tags = tags,
                                                                   filter = list(type = c("transcript", "mRNA"))))
  pick <- function(cl) if (cl %in% names(m)) as.character(m[[cl]]) else rep(NA_character_, nrow(m))
  id <- sub("^gene[:-]", "", data.table::fcoalesce(pick("gene_id"), pick("ID")))
  locus <- data.table::fcoalesce(pick("locus_tag"), pick("old_locus_tag"))
  name <- data.table::fcoalesce(pick("gene_name"), pick("gene_symbol"), pick("gene"), pick("Name"))
  name[symbol_is_placeholder(name, locus) | (!is.na(name) & name == id & symbol_is_stable_id(id))] <- NA
  self <- is.na(name) & !symbol_is_placeholder(id, locus) & grepl("^[A-Za-z][A-Za-z0-9.-]{1,15}$", id) &
    !symbol_is_stable_id(id)
  name[self] <- id[self]
  unique(data.table(gene_id = id, symbol = name)[!is.na(gene_id)], by = "gene_id")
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

#' Rebuild keeps the row order of the existing table
#' @noRd
symbols_keep_existing_order <- function(dt, path) {
  # Row order is data: the first row of a gene is the app's default isoform (RiboCrypt gene list), e.g. the
  # canonical one in the human table (symbols_canonical_first() then moves the canonical transcript first; this order
  # is the tie-break). Genes and transcripts of the existing table keep its order; new transcripts
  # follow their gene's old rows, new genes come last (both in txdb order).
  if (!file.exists(path)) return(dt)
  old <- fst::read_fst(path, as.data.table = TRUE)
  if (!all(c("ensembl_gene_id", "ensembl_tx_name") %in% names(old)) || !nrow(old)) return(dt)
  gene_rank <- match(dt$ensembl_gene_id, unique(old$ensembl_gene_id))
  tx_rank <- match(dt$ensembl_tx_name, old$ensembl_tx_name)
  dt[order(is.na(gene_rank), gene_rank, is.na(tx_rank), tx_rank, seq_len(nrow(dt)))]
}

#' Canonical transcript first per gene (the app's default isoform)
#'
#' The first row of a gene is the default isoform of the RiboCrypt gene list. Per gene the canonical transcript is
#' moved to the front, chosen by GTF tag MANE_Select > tag Ensembl_canonical > the pick in the species'
#' \code{primary_isoforms.csv} > existing order. Rows are only reordered: genes keep the order of their first row,
#' the other transcripts of a gene keep their order (a gene's rows become contiguous).
#' @param dt data.table with ensembl_gene_id, ensembl_tx_name (a gene_symbol_tx_table)
#' @param annotation_file GTF / GFF3 with the tags (NA or missing file: no tags)
#' @param primary_file primary_isoforms.csv (gene_id, tx_name), or NA / missing file
#' @return dt reordered; attribute "canonical_source": per gene the rule used (mane, ensembl_canonical,
#'  primary_isoforms, none)
#' @noRd
symbols_canonical_first <- function(dt, annotation_file = NA_character_, primary_file = NA_character_) {
  dt <- as.data.table(dt)
  if (!nrow(dt)) return(dt)
  ok <- function(f) length(f) == 1 && !is.na(f) && file.exists(f)
  tags <- if (ok(annotation_file)) tryCatch(primary_isoform_tags(annotation_file), error = function(e) NULL)
  prim <- if (ok(primary_file)) tryCatch(fread(primary_file, select = c("gene_id", "tx_name"), colClasses = "character"),
                                         error = function(e) NULL)
  tx <- dt$ensembl_tx_name
  prio <- rep(4L, nrow(dt))
  if (!is.null(prim) && nrow(prim)) prio[tx %in% prim$tx_name] <- 3L
  if (!is.null(tags) && nrow(tags)) {
    prio[tx %in% tags[ensembl_canonical == TRUE, id]] <- 2L
    prio[tx %in% tags[mane == TRUE, id]] <- 1L
  }
  row <- seq_len(nrow(dt))
  gene_rank <- match(dt$ensembl_gene_id, unique(dt$ensembl_gene_id))
  # best row per gene: lowest priority, ties by existing order
  best <- data.table(g = gene_rank, p = prio, r = row)[order(g, p, r)][!duplicated(g)]
  first <- row %in% best$r
  src <- c("mane", "ensembl_canonical", "primary_isoforms", "none")[best$p[order(best$g)]]
  res <- dt[order(gene_rank, !first, row)]
  setattr(res, "canonical_source", src)
  res
}

#' Transcripts named by the existing table keep its exact row (name, uniprot_id, original symbol_source)
#' @noRd
symbols_keep_existing_rows <- function(dt, path) {
  if (!file.exists(path)) return(dt)
  old <- fst::read_fst(path, as.data.table = TRUE)
  need <- c("ensembl_gene_id", "external_gene_name", "ensembl_tx_name", "uniprot_id", "symbol_source")
  if (!all(need %in% names(old))) return(dt)
  i <- match(dt$ensembl_tx_name, old$ensembl_tx_name)
  use <- dt$symbol_source == "existing" & !is.na(i)
  dt[use, `:=`(external_gene_name = old$external_gene_name[i[use]], uniprot_id = old$uniprot_id[i[use]],
               symbol_source = old$symbol_source[i[use]])]
  dt
}
