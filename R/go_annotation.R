# Offline GO annotation store per organism (gene set enrichment, feat/go-enrichment-20261216).
#
# One store per organism and GO snapshot: <reference_dir>/gene_sets/go_<snapshot>/
#   gene_go.fst   gene_id, term_id          (annotations propagated over is_a + part_of, NOT-qualified removed)
#   terms.fst     term_id, name, ontology (BP/MF/CC), n_genes, depth
#   mapping.fst   gene_id, n_direct, sources, match ("id", "geneid", "symbol", "ortholog")
#   SOURCE.txt    versions, checksums and gene coverage
# Gene ids are the reference's own gene ids (gene_symbol_tx_table.fst ensembl_gene_id), so the store joins
# directly to every count table and differential product of that organism.
#
# Sources (all offline after download, no gene list leaves the server):
#   - UniProt-GOA through UniProtKB reference proteomes (gene names, ordered locus / ORF names, GeneID and
#     Ensembl cross references, GO ids): every species with a UniProt reference proteome.
#   - NCBI gene2go + gene_info (GeneID, symbol, locus tag, Ensembl dbXrefs): the eukaryotes NCBI annotates.
#   - Ortholog transfer (go_annotation_transfer) for genes without a direct annotation.
# Ontology: go-basic.obo (acyclic, only is_a / part_of / regulates relations).

#' Read a GO OBO file (go-basic.obo)
#'
#' @param obo path to go-basic.obo (plain or .gz)
#' @return list(terms = data.table(term_id, name, ontology, obsolete, replaced_by, alt_ids),
#'   edges = data.table(child, parent, rel), version = character)
#' @export
go_obo_read <- function(obo) {
  stopifnot(file.exists(obo))
  l <- readLines(obo, warn = FALSE)
  version <- sub("^data-version: *", "", grep("^data-version:", l, value = TRUE)[1])
  stanza <- cumsum(grepl("^\\[", l))
  is_term <- l[match(seq_len(max(stanza)), stanza)] == "[Term]"
  keep <- stanza > 0 & is_term[pmax(stanza, 1L)] & grepl(": ", l, fixed = TRUE)
  kv <- data.table::data.table(s = stanza[keep], k = sub(": .*$", "", l[keep]), v = sub("^[^:]*: ", "", l[keep]))
  kv <- kv[k %chin% c("id", "name", "namespace", "is_obsolete", "replaced_by", "alt_id", "is_a", "relationship")]
  ids <- kv[k == "id", .(s, term_id = v)]
  one <- function(key) kv[k == key, .(v = v[1]), by = s]
  terms <- data.table::copy(ids)
  terms[one("name"), name := i.v, on = "s"]
  terms[one("namespace"), ontology := c(biological_process = "BP", molecular_function = "MF",
                                         cellular_component = "CC")[i.v], on = "s"]
  terms[, obsolete := s %in% kv[k == "is_obsolete" & trimws(v) == "true", s]]
  terms[one("replaced_by"), replaced_by := trimws(i.v), on = "s"]
  alt <- kv[k == "alt_id", .(alt_ids = paste(trimws(v), collapse = ";")), by = s]
  terms[alt, alt_ids := i.alt_ids, on = "s"]
  isa <- kv[k == "is_a", .(s, parent = sub(" .*$", "", v), rel = "is_a")]
  rl <- kv[k == "relationship", .(s, rel = sub(" .*$", "", v), parent = sub("^\\S+ (\\S+).*$", "\\1", v))]
  edges <- rbind(isa, rl[, .(s, parent, rel)])
  edges[ids, child := i.term_id, on = "s"]
  terms[, s := NULL]
  list(terms = terms[], edges = edges[, .(child, parent, rel)][], version = version)
}

#' Ancestor closure of the GO graph
#'
#' Reflexive transitive closure over the given relations (default is_a and part_of: the GO
#' "true path" relations used to propagate annotations; regulates is deliberately excluded).
#' @param edges data.table(child, parent, rel) from \code{go_obo_read}
#' @param rels character, relations to follow
#' @return data.table(term_id, ancestor)
#' @export
go_ancestors <- function(edges, rels = c("is_a", "part_of")) {
  e <- unique(edges[rel %chin% rels, .(term_id = child, ancestor = parent)])
  ids <- unique(c(e$term_id, e$ancestor))
  cl <- unique(rbind(data.table::data.table(term_id = ids, ancestor = ids), e))
  frontier <- e
  repeat {
    step <- e[frontier, on = .(term_id = ancestor), nomatch = NULL, allow.cartesian = TRUE][, .(term_id = i.term_id, ancestor)]
    step <- unique(step)
    new <- data.table::fsetdiff(step, cl)
    if (!nrow(new)) break
    cl <- rbind(cl, new)
    frontier <- new
  }
  cl[]
}

#' Propagate direct gene - term annotations to all ancestors
#'
#' @param direct data.table(gene_id, term_id)
#' @param anc closure from \code{go_ancestors}
#' @param terms optional terms table; obsolete terms are replaced by replaced_by or dropped, alt ids mapped
#' @return data.table(gene_id, term_id), unique
#' @export
go_propagate <- function(direct, anc, terms = NULL) {
  d <- unique(direct[, .(gene_id, term_id)])
  if (!is.null(terms)) {
    a0 <- if ("alt_ids" %in% names(terms)) terms[!is.na(alt_ids) & alt_ids != ""] else terms[0]
    sp <- strsplit(if (nrow(a0)) a0$alt_ids else character(), ";", fixed = TRUE)
    alt <- data.table::data.table(term_id = rep(a0$term_id, lengths(sp)), alt = as.character(unlist(sp)))
    d[alt, term_id := i.term_id, on = .(term_id = alt)]
    obs <- terms[(obsolete)]
    d[obs, term_id := data.table::fifelse(is.na(i.replaced_by) | i.replaced_by == "", NA_character_, i.replaced_by),
      on = "term_id"]
    d <- unique(d[!is.na(term_id)])
  }
  out <- anc[d, on = "term_id", nomatch = NULL, allow.cartesian = TRUE][, .(gene_id, term_id = ancestor)]
  unique(rbind(out, d[!term_id %chin% anc$term_id]))
}

# Split "a b; c/d" style multi-value cells into a long table (one key per row).
go_split_keys <- function(id, x, split = "[;[:space:]/,]+") {
  x[is.na(x)] <- ""
  s <- strsplit(x, split)
  n <- lengths(s)
  out <- data.table::data.table(id = rep(id, n), key_value = as.character(unlist(s, use.names = FALSE)))
  out[key_value != "" & key_value != "-"]
}

# Normalise identifier keys for matching: upper case, underscores removed (locus tags appear as BSU_40500 and
# BSU40500 in different sources) and a version suffix removed ONLY for id families that carry versions (Ensembl,
# RefSeq, GenBank / EMBL accessions). Systematic names with dots (Tb927.8.1234, SPAC1952.02, C34E10.1) are kept whole.
go_norm_key <- function(x) {
  x <- toupper(x)
  ver <- grepl("^(ENS[A-Z]*[GTPE][0-9]{6,}|[NXWYA][MRP]_[0-9]+|[A-Z]{3}[0-9]{5,7}|[A-Z]{1,2}[0-9]{5,6}|[A-Z]{4}[0-9]{8,})\\.[0-9]+$", x)
  x[ver] <- sub("\\.[0-9]+$", "", x[ver])
  gsub("_", "", x, fixed = TRUE)
}

# Keys that name exactly one gene / source entry (ambiguous keys are never used for matching)
go_unique_keys <- function(tab, idcol, max_ids = 1L) {
  u <- unique(tab, by = c("key_value", idcol))
  n <- u[, .N, by = key_value]
  u[key_value %chin% n[N <= max_ids, key_value]]
}

#' Gene keys of a reference for annotation matching
#'
#' @param genes data.table with ensembl_gene_id, ensembl_tx_name, external_gene_name and optional uniprot_id
#'   (the organism's gene_symbol_tx_table.fst)
#' @return list(ids = data.table(gene_id, key_value) of identifier keys (gene id, transcript ids, UniProt,
#'   GeneID from LOC/GeneID_ ids), symbols = data.table(gene_id, key_value) of unique gene symbols)
#' @export
go_gene_keys <- function(genes) {
  g <- data.table::as.data.table(genes)
  ids <- rbind(g[, .(gene_id = ensembl_gene_id, key_value = ensembl_gene_id)],
               g[, .(gene_id = ensembl_gene_id, key_value = ensembl_tx_name)],
               if ("uniprot_id" %in% names(g)) g[, .(gene_id = ensembl_gene_id, key_value = uniprot_id)])
  ids <- ids[!is.na(key_value) & key_value != ""]
  ids[, key_value := go_norm_key(key_value)]
  geneid <- unique(ids[grepl("^(LOC|GENEID)[0-9]+$", key_value), .(gene_id, key_value = paste0("GID:", sub("^(LOC|GENEID)", "", key_value)))])
  # locus tag after a strain / assembly prefix (ZMO1_ZMO0374 -> ZMO0374): letters + digits only
  raw <- g[!is.na(ensembl_gene_id) & grepl("_", ensembl_gene_id), .(gene_id = ensembl_gene_id, key_value = toupper(sub("^.*_", "", ensembl_gene_id)))]
  raw <- raw[grepl("^[A-Z]{2,}[0-9]{3,}[A-Z]?$", key_value)]
  ids <- rbind(ids, raw)
  ids <- unique(rbind(ids, geneid))
  sym <- unique(g[!is.na(external_gene_name) & external_gene_name != "",
                  .(gene_id = ensembl_gene_id, key_value = toupper(external_gene_name))])
  # RefSeq / GenBank references name genes by their symbol (gene-ACTB -> ACTB): a symbol-like gene id without a
  # symbol counts as the symbol (not accession-like ids: ENS*, LOC*, long digit runs, locus tags with "_")
  nosym <- unique(g[!ensembl_gene_id %chin% sym$gene_id, ensembl_gene_id])
  symlike <- nosym[grepl("^[A-Za-z][A-Za-z0-9.-]{0,14}$", nosym) & !grepl("^(ENS|LOC|GENEID|TRNA)", toupper(nosym)) &
                     !grepl("[0-9]{5,}", nosym)]
  sym <- rbind(sym, data.table::data.table(gene_id = symlike, key_value = toupper(symlike)))
  sym <- sym[!key_value %chin% key_value[duplicated(key_value)]]
  sym <- sym[!gene_id %chin% gene_id[duplicated(gene_id)]]
  list(ids = ids, symbols = sym)
}

#' Add the reference annotation aliases of our genes to their keys
#'
#' Old locus tags, RefSeq protein ids and GeneIDs of the annotation file, attached to our gene through the
#' annotation's gene id (never through names, which can be shared).
#' @param keys from \code{go_gene_keys}
#' @param gff from \code{go_source_gff} or NULL
#' @return keys with extended \code{ids}
#' @export
go_gene_keys_extend <- function(keys, gff) {
  if (is.null(gff) || !nrow(gff$aliases)) return(keys)
  # only keys that name one of our genes, and annotation genes that match one of ours
  ki <- go_unique_keys(keys$ids, "gene_id", 1L)
  own <- unique(ki[unique(gff$aliases[key_value == go_norm_key(gene)]), on = "key_value", nomatch = NULL][, .(gene_id, gene)])
  own <- own[!gene %chin% gene[duplicated(gene)]]
  al <- unique(gff$aliases[own, on = "gene", nomatch = NULL, allow.cartesian = TRUE][, .(gene_id, key_value)])
  keys$ids <- unique(rbind(keys$ids, al))
  keys
}

#' Read a UniProtKB TSV (reference proteome) into annotation keys and GO terms
#'
#' Columns as returned by the UniProt REST stream with fields accession, reviewed, gene_primary, gene_oln,
#' gene_orf, gene_synonym, xref_geneid, xref_ensembl, go_id.
#' @param files character, .tsv or .tsv.gz
#' @return list(ids = data.table(id, key_value), symbols = data.table(id, key_value),
#'   go = data.table(id, term_id), geneid = data.table(id, key_value))
#' @export
go_source_uniprot <- function(files) {
  u <- data.table::rbindlist(lapply(files, function(f) data.table::fread(f, sep = "\t", quote = "", colClasses = "character",
                                                                      na.strings = "", showProgress = FALSE)), fill = TRUE)
  data.table::setnames(u, c("Entry", "Gene Names (primary)", "Gene Names (ordered locus)", "Gene Names (ORF)",
                            "Gene Names (synonym)", "GeneID", "Ensembl", "Gene Ontology IDs"),
                       c("id", "primary", "oln", "orf", "synonym", "geneid", "ensembl", "go"), skip_absent = TRUE)
  # gene / transcript / protein cross references: Ensembl divisions, VEuPathDB, KEGG gene, RefSeq protein,
  # WormBase / FlyBase / model organism ids (prefixes like "VectorBase:" or "aag:" removed; isoform tags dropped)
  xcols <- intersect(c("ensembl", "EnsemblMetazoa", "EnsemblPlants", "EnsemblFungi", "EnsemblProtists", "EnsemblBacteria",
                       "VEuPathDB", "KEGG", "RefSeq", "WormBase", "FlyBase", "SGD", "PomBase", "TAIR", "CGD", "dictyBase"), names(u))
  xr <- data.table::rbindlist(lapply(xcols, function(cl) go_split_keys(u$id, gsub("[][]", " ", u[[cl]]), split = "[;[:space:],]+")))
  if (nrow(xr)) xr[, key_value := sub("^[A-Za-z]+:", "", key_value)]
  ids <- rbind(data.table::data.table(id = u$id, key_value = u$id), go_split_keys(u$id, u$oln), go_split_keys(u$id, u$orf), xr)
  ids[, key_value := go_norm_key(key_value)]
  gid <- go_split_keys(u$id, u$geneid)[, key_value := paste0("GID:", key_value)]
  sym <- rbind(go_split_keys(u$id, u$primary)[, primary := TRUE], go_split_keys(u$id, u$synonym)[, primary := FALSE])[, key_value := toupper(key_value)]
  go <- go_split_keys(u$id, u$go)[grepl("^GO:", key_value), .(id, term_id = key_value)]
  list(ids = unique(rbind(ids, gid)), symbols = unique(sym), go = unique(go))
}

#' Gene aliases and embedded GO terms of a reference annotation (GFF3 or GTF)
#'
#' Reads the attributes of gene, mRNA/transcript and CDS lines: the gene id (ID=gene-X / gene_id), locus_tag,
#' old_locus_tag, protein_id, Dbxref GeneID and the GO ids of Ontology_term / go_* attributes (NCBI PGAP
#' annotation of RefSeq prokaryotes carries GO terms on its CDS lines).
#' @param file annotation file (.gff, .gff3, .gtf)
#' @return list(aliases = data.table(gene, key_value) (normalised keys; "GID:<GeneID>" for GeneIDs),
#'   go = data.table(gene, term_id))
#' @export
go_source_gff <- function(file) {
  # awk keeps only the attributes used below and sort -u collapses the repeated CDS lines of a transcript, so
  # large Ensembl GTFs reduce to one short line per gene / transcript / protein
  keys <- "ID|Parent|gene_id|locus_tag|old_locus_tag|protein_id|Dbxref|db_xref|Ontology_term|go_function|go_process|go_component"
  awk <- paste0("awk -F'\\t' 'BEGIN{OFS=\"\\t\"} $3==\"gene\" || $3==\"mRNA\" || $3==\"transcript\" || $3==\"CDS\" {",
                "n = split($9, a, /; */); out = \"\"; for (i = 1; i <= n; i++) { k = a[i]; sub(/[ =].*/, \"\", k); ",
                "if (k ~ /^(", keys, ")$/) out = out (out == \"\" ? \"\" : \";\") a[i] } ",
                "if ($3 == \"CDS\" && out !~ /(protein_id|Ontology_term|go_)/) next; print $3, out}' ")
  cmd <- paste0(awk, shQuote(file), " | sort -u")
  a <- data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", col.names = c("type", "attr"), showProgress = FALSE)
  empty <- list(aliases = data.table::data.table(gene = character(), key_value = character()),
                go = data.table::data.table(gene = character(), term_id = character()))
  if (!nrow(a)) return(empty)
  gtf <- grepl('^[A-Za-z_]+ "', a$attr[1])
  get <- function(key) {
    re <- if (gtf) sprintf('(^|;)%s "([^"]*)"', key) else sprintf("(^|;)%s=([^;]*)", key)
    m <- regmatches(a$attr, regexec(re, a$attr))
    vapply(m, function(x) if (length(x)) x[3] else NA_character_, "")
  }
  a[, id := get("ID")]
  a[, parent := get("Parent")]
  a[, gid := get("gene_id")]
  a[, gene := data.table::fifelse(!is.na(gid), gid, data.table::fifelse(type == "gene", id, NA_character_))]
  if (!gtf) {
    rna <- a[type %chin% c("mRNA", "transcript") & !is.na(id), .(rid = id, g = parent)]
    a[type %chin% c("mRNA", "transcript") & is.na(gene), gene := parent]
    a[type == "CDS" & is.na(gene), gene := rna$g[match(parent, rna$rid)]]
    a[type == "CDS" & is.na(gene), gene := parent]
  }
  a <- a[!is.na(gene)]
  a[, gene := sub("^gene[-:]", "", gene)]
  vals <- function(key, split = ",") go_split_keys(a$gene, get(key), split = split)
  dbx <- vals(if (gtf) "db_xref" else "Dbxref")
  gid <- dbx[grepl("^GeneID:", key_value), .(id, key_value = paste0("GID:", sub("^GeneID:", "", key_value)))]
  al <- rbind(data.table::data.table(id = a$gene, key_value = a$gene), vals("locus_tag"), vals("old_locus_tag"),
              vals("protein_id"))
  al[, key_value := go_norm_key(key_value)]
  al <- unique(rbind(al, gid))
  goa <- rbind(vals("Ontology_term"), vals("go_function", ","), vals("go_process", ","), vals("go_component", ","))
  goa[, key_value := data.table::fifelse(grepl("^GO:", key_value), key_value, sub("^.*\\|([0-9]{7})\\|.*$", "GO:\\1", key_value))]
  goa <- unique(goa[grepl("^GO:[0-9]{7}$", key_value), .(gene = id, term_id = key_value)])
  list(aliases = unique(al[, .(gene = id, key_value)]), go = goa)
}

#' Read NCBI gene_info + gene2go rows of one taxon into annotation keys and GO terms
#'
#' @param gene_info data.table of gene_info rows (columns as in the NCBI file) of the taxon(s)
#' @param gene2go data.table of gene2go rows of the taxon(s) or NULL
#' @param weak_evidence evidence codes that alone do not make an annotation: a gene-term pair whose only gene2go
#'   evidence is one of these is left out and returned as \code{weak} (default NAS and ND: e.g. three NAS papers
#'   annotate ~45 RPL/RPS genes each with myoblast fusion, striated muscle contraction and spermatogenesis; UniProt-GOA
#'   carries the same rows without evidence codes, \code{go_annotation_build} drops them there too)
#' @return list(ids, symbols, go, primary, weak) as \code{go_source_uniprot}, id = "GID:<GeneID>"
#' @export
go_source_ncbi <- function(gene_info, gene2go = NULL, weak_evidence = c("NAS", "ND")) {
  gi <- data.table::as.data.table(gene_info)
  data.table::setnames(gi, sub("^#", "", names(gi)))
  gi <- gi[type_of_gene != "biological-region" & Symbol != "NEWENTRY"]
  gi[, id := paste0("GID:", GeneID)]
  xr <- go_split_keys(gi$id, gi$dbXrefs, split = "\\|")
  xr <- xr[grepl("^(Ensembl|EnsemblGenomes-Gn|EnsemblGenomes-Tr|UniProtKB/Swiss-Prot|UniProtKB/TrEMBL|FLYBASE|WormBase|SGD|TAIR|MGI|ZFIN|RGD|PomBase|dictyBase):", key_value)]
  xr[, key_value := sub("^(MGI:|SGD:|ZFIN:|RGD:|PomBase:)", "", sub("^[^:]+:", "", key_value))]
  ids <- rbind(gi[, .(id, key_value = id)], go_split_keys(gi$id, gi$LocusTag), xr)
  ids[!grepl("^GID:", key_value), key_value := go_norm_key(key_value)]
  primary <- unique(gi[Symbol != "" & Symbol != "-", .(id, key_value = toupper(Symbol))])
  sym <- rbind(gi[, .(id, key_value = Symbol, primary = TRUE)], go_split_keys(gi$id, gi$Synonyms, split = "\\|")[, primary := FALSE])[, key_value := toupper(key_value)]
  go <- weak <- data.table::data.table(id = character(), term_id = character())
  if (!is.null(gene2go) && nrow(gene2go)) {
    g2 <- data.table::as.data.table(gene2go)
    data.table::setnames(g2, sub("^#", "", names(g2)))
    g2 <- g2[!grepl("^NOT", Qualifier)]
    if (!"Evidence" %in% names(g2)) g2[, Evidence := NA_character_]
    pairs <- g2[, .(only_weak = all(Evidence %chin% weak_evidence)), by = .(id = paste0("GID:", GeneID), term_id = GO_ID)]
    go <- pairs[only_weak == FALSE, .(id, term_id)]
    weak <- pairs[only_weak == TRUE, .(id, term_id)]
  }
  list(ids = unique(ids), symbols = unique(sym), go = go, primary = primary, weak = weak)
}

#' Map source annotations to the reference genes
#'
#' Identifier keys first (gene id, transcript id, UniProt accession, GeneID, locus tag; also two-hop through
#' an NCBI GeneID when \code{bridge} is given), gene symbols only for genes still unmatched and only for
#' symbols unique on both sides.
#' @param keys from \code{go_gene_keys}
#' @param source list from \code{go_source_uniprot} / \code{go_source_ncbi}
#' @param bridge optional data.table(gene_id, key_value = "GID:<GeneID>") mapping reference genes to GeneIDs
#' @return data.table(gene_id, term_id, match) of direct annotations
#' @export
go_map_source <- function(keys, source, bridge = NULL) {
  annotated <- unique(source$go$id)
  # identifier keys: unambiguous on our side (one gene) and nearly so on the source side (isoform / fragment
  # entries of one gene may share a key; a key shared by many entries is a prefix or a family name, not an id)
  kid <- go_unique_keys(keys$ids, "gene_id", 1L)
  sid <- go_unique_keys(source$ids, "id", 3L)[id %chin% annotated]
  hit <- unique(kid[sid, on = "key_value", nomatch = NULL][, .(gene_id, id, match = "id")])
  if (!is.null(bridge) && nrow(bridge)) {
    br <- go_unique_keys(bridge, "gene_id", 1L)
    b <- unique(br[sid[grepl("^GID:", key_value)], on = "key_value", nomatch = NULL][, .(gene_id, id, match = "geneid")])
    hit <- rbind(hit, b[!gene_id %chin% hit$gene_id])
  }
  # symbols: primary symbols first, synonyms only for symbols that are nobody's primary symbol; uniqueness is
  # checked over ALL source entries (not only the annotated ones) so a synonym cannot capture another gene
  sy <- source$symbols
  if (!"primary" %in% names(sy)) sy <- data.table::copy(sy)[, primary := TRUE]
  prim <- go_unique_keys(sy[(primary)], "id", 1L)
  syn <- go_unique_keys(sy[!(primary) & !key_value %chin% sy[(primary), key_value]], "id", 1L)
  ss <- rbind(prim, syn)[id %chin% annotated]
  sh <- unique(keys$symbols[!gene_id %chin% hit$gene_id][ss, on = "key_value", nomatch = NULL][, .(gene_id, id, match = "symbol")])
  hit <- rbind(hit, sh)
  out <- source$go[hit, on = "id", allow.cartesian = TRUE, nomatch = NULL][, .(gene_id, term_id, match)]
  unique(out, by = c("gene_id", "term_id"))
}

#' Build the GO annotation store of one organism
#'
#' @param genes gene_symbol_tx_table of the organism (data.frame / data.table)
#' @param obo parsed ontology (\code{go_obo_read})
#' @param uniprot list from \code{go_source_uniprot} or NULL
#' @param ncbi list from \code{go_source_ncbi} or NULL
#' @param gff list from \code{go_source_gff} (aliases + embedded GO of the reference annotation) or NULL
#' @param gene_ids character, genes to annotate (default all genes of \code{genes}; give the protein coding ones)
#' @param anc optional precomputed closure (\code{go_ancestors(obo$edges)})
#' @return list(gene_go = data.table(gene_id, term_id), terms = data.table(term_id, name, ontology, n_genes),
#'   mapping = data.table(gene_id, n_direct, sources, match), coverage = list)
#' @export
go_annotation_build <- function(genes, obo, uniprot = NULL, ncbi = NULL, gff = NULL, gene_ids = NULL, anc = NULL) {
  keys <- go_gene_keys_extend(go_gene_keys(genes), gff)
  if (is.null(gene_ids)) gene_ids <- unique(data.table::as.data.table(genes)$ensembl_gene_id)
  bridge <- NULL
  direct <- list()
  if (!is.null(ncbi)) {
    bridge <- unique(keys$ids[ncbi$ids[!grepl("^GID:", key_value)], on = "key_value", nomatch = NULL, allow.cartesian = TRUE][, .(gene_id, key_value = id)])
    gsym <- unique(keys$symbols[!gene_id %chin% bridge$gene_id][
      ncbi$symbols[!key_value %chin% ncbi$symbols[, .N, by = key_value][N > 1L, key_value]], on = "key_value", nomatch = NULL][, .(gene_id, key_value = id)])
    bridge <- unique(rbind(bridge, gsym, keys$ids[grepl("^GID:", key_value)]))
    # genes without a symbol in our table get the NCBI symbol of their GeneID (e.g. RefSeq LOC genes)
    if (!is.null(ncbi$primary)) {
      add <- unique(ncbi$primary[bridge[!gene_id %chin% keys$symbols$gene_id], on = .(id = key_value), nomatch = NULL][, .(gene_id, key_value)])
      add <- add[!grepl("^LOC[0-9]+$", key_value)]
      sy <- unique(rbind(keys$symbols, add))
      keys$symbols <- sy[!key_value %chin% key_value[duplicated(key_value)]][!gene_id %chin% gene_id[duplicated(gene_id)]]
    }
    if (nrow(ncbi$go)) direct$ncbi <- go_map_source(keys, ncbi)[, source := "ncbi"]
  }
  if (!is.null(uniprot)) direct$uniprot <- go_map_source(keys, uniprot, bridge = bridge)[, source := "uniprot"]
  if (!is.null(gff) && nrow(gff$go)) {
    src <- list(ids = unique(gff$aliases[gene %chin% gff$go$gene, .(id = gene, key_value)])[key_value == go_norm_key(id)],
                symbols = data.table::data.table(id = character(), key_value = character()),
                go = unique(gff$go[, .(id = gene, term_id)]))
    direct$gff <- go_map_source(keys, src)[, source := "annotation"]
  }
  d <- data.table::rbindlist(direct)
  if (!nrow(d)) d <- data.table::data.table(gene_id = character(), term_id = character(), match = character(), source = character())
  d <- d[gene_id %chin% gene_ids]
  n_weak_dropped <- 0L
  if (!is.null(ncbi) && !is.null(ncbi$weak) && nrow(ncbi$weak) && nrow(d)) {
    # gene-term pairs with only NAS / ND evidence in gene2go: drop them from every source (UniProt-GOA re-exports them)
    w <- unique(go_map_source(keys, list(ids = ncbi$ids, symbols = ncbi$symbols, go = ncbi$weak))[, .(gene_id, term_id)])
    if (nrow(w)) {
      drop <- d[w, on = c("gene_id", "term_id"), which = TRUE, nomatch = NULL]
      n_weak_dropped <- length(unique(drop))
      if (n_weak_dropped) d <- d[-unique(drop)]
    }
  }
  if (is.null(anc)) anc <- go_ancestors(obo$edges)
  gg <- go_propagate(d, anc, obo$terms)
  roots <- c("GO:0008150", "GO:0003674", "GO:0005575")
  gg <- gg[!term_id %chin% roots]
  terms <- gg[, .(n_genes = .N), by = term_id]
  terms[obo$terms, `:=`(name = i.name, ontology = i.ontology), on = "term_id"]
  terms <- terms[!is.na(ontology)]
  gg <- gg[term_id %chin% terms$term_id]
  data.table::setcolorder(terms, c("term_id", "name", "ontology", "n_genes"))
  mrank <- c(id = 1L, geneid = 2L, symbol = 3L, ortholog = 4L)
  mapping <- d[, .(n_direct = data.table::uniqueN(term_id), sources = paste(sort(unique(source)), collapse = "+"),
                   match = names(mrank)[min(mrank[match], 4L)]), by = gene_id]
  data.table::setorder(gg, gene_id, term_id); data.table::setorder(terms, term_id)
  # plausibility guard (a key collision gives many genes the same huge term set)
  tps <- gg[, .(sig = paste(term_id, collapse = ","), n = .N), by = gene_id]
  # share of genes in the largest identical term set with >= 30 terms (small generic sets such as
  # {membrane} are legitimately shared by many genes)
  big <- if (nrow(tps)) { b <- tps[n >= 30L, .N, by = sig]$N; if (length(b)) max(b) / nrow(tps) else 0 } else 0
  med <- if (nrow(tps)) stats::median(tps$n) else 0
  if (nrow(tps) > 200L && (big > 0.10 || med > 300)) warning(sprintf(
    "GO store implausible: %.1f%% of annotated genes share one term set of >= 30 terms, median %s terms per gene (id collision?)", 100 * big, med), call. = FALSE)
  list(gene_go = gg[], terms = terms[], mapping = mapping[],
       coverage = list(n_genes = length(gene_ids), n_annotated = data.table::uniqueN(gg$gene_id),
                       pct_annotated = round(100 * data.table::uniqueN(gg$gene_id) / max(1L, length(gene_ids)), 1),
                       by_source = d[, .(genes = data.table::uniqueN(gene_id)), by = source],
                       by_match = mapping[, .N, by = match], obo_version = obo$version,
                       largest_identical_share = round(big, 4), median_terms_per_gene = med,
                       weak_rows_dropped = n_weak_dropped))
}

#' Transfer GO annotations to unannotated genes through orthologs
#'
#' Genes of the target without any direct annotation get the (propagated) terms of their ortholog(s) in an
#' annotated hub organism. Only one-to-one or high-confidence pairs are used by default; the transferred rows are
#' flagged so that enrichment can be run with or without them.
#' @param store target store (\code{go_annotation_build} output)
#' @param hub_store annotated hub store (e.g. human, S. cerevisiae, A. thaliana, E. coli)
#' @param pairs data.table(gene, hub_gene) of ortholog pairs (target gene id, hub gene id)
#' @param gene_ids target genes eligible for transfer (default all genes in pairs)
#' @return the store with transferred rows added (gene_go gains column \code{transferred})
#' @export
go_annotation_transfer <- function(store, hub_store, pairs, gene_ids = NULL) {
  p <- unique(data.table::as.data.table(pairs)[, .(gene_id = gene, hub_gene)])
  if (!is.null(gene_ids)) p <- p[gene_id %chin% gene_ids]
  p <- p[!gene_id %chin% store$gene_go$gene_id]
  tr <- unique(hub_store$gene_go[p, on = .(gene_id = hub_gene), nomatch = NULL, allow.cartesian = TRUE][, .(gene_id = i.gene_id, term_id)])
  gg <- data.table::copy(store$gene_go)
  if (!"transferred" %in% names(gg)) gg[, transferred := FALSE]
  gg <- rbind(gg, tr[, transferred := TRUE])
  terms <- gg[, .(n_genes = .N), by = term_id]
  terms[hub_store$terms, `:=`(name = i.name, ontology = i.ontology), on = "term_id"]
  terms[store$terms, `:=`(name = i.name, ontology = i.ontology), on = "term_id"]
  mapping <- rbind(store$mapping, tr[, .(n_direct = .N, sources = "ortholog", match = "ortholog"), by = gene_id])
  store$gene_go <- gg[]; store$terms <- terms[, .(term_id, name, ontology, n_genes)][order(term_id)]; store$mapping <- mapping[]
  store$coverage$n_transferred <- data.table::uniqueN(tr$gene_id)
  store
}

#' Write / read an annotation store
#'
#' @param store from \code{go_annotation_build}
#' @param dir output directory (created); files gene_go.fst, terms.fst, mapping.fst, SOURCE.txt
#' @param provenance character lines for SOURCE.txt (sources, versions, checksums)
#' @return dir, invisibly
#' @export
go_annotation_write <- function(store, dir, provenance = character()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- function(f) file.path(dir, paste0(".", f, ".tmp"))
  for (f in c("gene_go", "terms", "mapping")) {
    fst::write_fst(store[[f]], tmp(paste0(f, ".fst")), compress = 80)
    file.rename(tmp(paste0(f, ".fst")), file.path(dir, paste0(f, ".fst")))
  }
  cv <- store$coverage
  writeLines(c(provenance, sprintf("GO ontology: %s", cv$obo_version),
               sprintf("genes: %d, annotated: %d (%.1f%%)", cv$n_genes, cv$n_annotated, cv$pct_annotated),
               paste("by source:", paste(cv$by_source$source, cv$by_source$genes, sep = "=", collapse = ", ")),
               paste("by match:", paste(cv$by_match$match, cv$by_match$N, sep = "=", collapse = ", ")),
               sprintf("guard: largest identical term set (>= 30 terms) %.2f%% of annotated genes, median %s terms per gene",
                       100 * cv$largest_identical_share, cv$median_terms_per_gene),
               sprintf("written: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))),
             file.path(dir, "SOURCE.txt"))
  invisible(dir)
}

#' @rdname go_annotation_write
#' @export
go_annotation_read <- function(dir) {
  rd <- function(f) fst::read_fst(file.path(dir, f), as.data.table = TRUE)
  list(gene_go = rd("gene_go.fst"), terms = rd("terms.fst"), mapping = rd("mapping.fst"))
}
