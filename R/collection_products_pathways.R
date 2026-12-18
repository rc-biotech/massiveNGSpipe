# Pathway modules per collection (collection product "library_geneset_scores", version 2, group "app") and
# the cross-species pathway atlas (pathway_atlas_build()). Port of the RiboCrypt paper Fig. 6 pipeline
# (scripts 06g_fig6_pathways_data.R, code v8, ortholog rule "family", min identity 20; 06i state rules), so
# the paper numbers and the RiboCrypt "Pathways" tab come from one implementation (parity per species:
# identical coupling, members and library scores to 1e-12).
#
# Version 2 of library_geneset_scores (Håkon 2026-12-16, w224): version 1 scored two gene sets (5'TOP, ISR;
# study-centred mean log2 CPM). Version 2 scores the 16 modules; one ISR definition (module ISR, 8 ATF4
# targets). Deprecated aliases for one release, so Library metrics keeps its two columns:
# score_TOP = ctr_RP and score_ISR = ctr_ISR (study-relative scores of the ribosomal-protein and ISR modules).
#
# Inputs (stored products only, nothing recounted): QC_STATS/countTable_cds.qs of the collection, the
# per-sample QC table (BioProject, INHIBITOR), the organism's gene_symbol_tx_table.fst (or txdb), and for
# non-human species the ortholog table (processed_data/ortholog_tables/ortholog_table_*.fst) plus the
# human gene symbol table. The 16 pathway modules are fixed human gene lists (inst/extdata/
# pathway_modules_human.tsv, 705 genes) and are transferred to other species through orthologs.
#
# Per collection (app_products/):
#   library_geneset_scores.fst  one row per Run of the collection: study, libtype, cds_reads, flags (elongation,
#                               low_depth, eligible, fig6_set), n_study, bg_d1..bg_d10, and per module abs_<m>,
#                               rel_<m>, ctr_<m>, fig6_<m> (definitions at the score block of
#                               pathway_collection_compute(); DESIGN.md of ribocrypt_pathways_20261215);
#                               rel is the score for selections; fig6 only reproduces the paper's Fig. 6;
#                               deprecated aliases score_TOP, score_ISR (pathway_score_aliases())
#   pathway_coupling.fst        one row per module: coverage, evaluated, rho_bar, null, excess, z, p_emp ...
#   pathway_members.fst         member genes per module (species gene, symbol, human gene, identity, r_loo)
#   pathway_gene_coupling.fst   per expressed gene: correlation r_<m> with each evaluated module score
#   pathway_per_study.fst       per study x module: within-study coupling rho_bar (studies with >= 6 libraries)
#   pathway_pairs.fst           module x module correlation of the module scores with its null
#   pathway_filter.fst          one row: libraries / studies / genes used and the pass flag
# Across species: pathway_atlas_build() -> pathway_atlas.fst (species x module state, Fig. 6A).

#' Human pathway modules of the pathway scores
#'
#' @param file tab-separated table with columns module, symbol, hgene (Ensembl gene id), label, group
#' @return data.table(module, symbol, hgene, label, group), modules in display order
#' @export
pathway_modules_human <- function(file = system.file("extdata", "pathway_modules_human.tsv", package = "massiveNGSpipe")) {
  x <- data.table::fread(file, sep = "\t")
  stopifnot(all(c("module", "symbol", "hgene", "label", "group") %in% names(x)), !anyDuplicated(x$symbol))
  x[]
}

#' Parameters of the pathway scores (Fig. 6 code v8)
#'
#' Override single values with options(massiveNGSpipe.pathway_params = list(...)).
#' family_max_tier: highest ortholog evidence tier (ortholog_tier()) the "family" rule admits; 3 (default) =
#' curated orthologs and strict reciprocal best hits only, the edge types of the ortholog table before 2026-12-18,
#' so the scores stay as before; 5 adds rbh_domain and paralog_inparalog edges, 6 also besthit_oneway (w250).
#' @return named list
#' @export
pathway_params <- function() {
  p <- list(min_cds_reads = 1e5, min_libs_study = 4L, min_libs = 30L, min_studies = 3L,
            expr_cpm = 5, expr_frac = 0.25, min_cov = 1 / 3, min_genes = 5L, min_genes_prok_rp = 10L,
            n_null = 1000L, n_null_keep = 20L, n_dec = 10L, study_cap = 50L,
            drop_inhibitor = "harr|ltm|lactim|retapamulin|onc112|apidaecin|puro", seed = 20261208L,
            axis = "decile", orth_rule = "family", min_identity_family = 20, family_max_tier = 3L, libtypes = "RFP",
            min_libs_per_study_coupling = 6L, code_version = "v8")
  over <- getOption("massiveNGSpipe.pathway_params")
  if (length(over)) p[names(over)] <- over
  p
}

# ---------------------------------------------------------------------------------------------------
# numerical helpers (identical to 06g)

# standardised within-study ranks, unit norm per gene: dot products = weighted mean of the within-study
# Spearman correlations, weight = min(libraries of the study, cap)
pathway_rank_standardise <- function(lc, study, cap) {
  z <- matrix(0, nrow(lc), ncol(lc), dimnames = dimnames(lc))
  for (s in unique(study)) {
    j <- which(study == s)
    r <- matrixStats::rowRanks(lc[, j, drop = FALSE], ties.method = "average")
    r <- r - rowMeans(r); sdv <- sqrt(rowSums(r^2) / length(j))
    r[sdv > 0, ] <- r[sdv > 0, , drop = FALSE] / sdv[sdv > 0]; r[sdv == 0, ] <- 0
    z[, j] <- r * sqrt(min(length(j), cap) / length(j))
  }
  nrm <- sqrt(rowSums(z^2)); nrm[nrm == 0] <- 1
  z / nrm
}
pathway_mean_pairwise <- function(S, k) (sum(S^2) - k) / (k * (k - 1))
pathway_proj_out <- function(z, Q) {
  Q <- qr.Q(qr(Q)); r <- z - (z %*% Q) %*% t(Q); nrm <- sqrt(rowSums(r^2)); nrm[nrm == 0] <- 1; r / nrm
}

#' Human ortholog pairs of one species from the ortholog table
#'
#' @param orth data.table with organism_1, gene_1, organism_2, gene_2, type, identity_1, identity_2, score,
#'   high_confidence (processed_data/ortholog_tables/ortholog_table_*.fst)
#' @param organism scientific name of the species
#' @param human_symbols data.table(hgene, symbol) of human genes (symbols in the table are mapped to ids)
#' @return data.table(hgene, gene, type, identity, score, hc, tier); tier from the table's tier column, else
#'   ortholog_tier(type, high_confidence)
#' @export
pathway_human_orthologs <- function(orth, organism, human_symbols) {
  orth <- data.table::as.data.table(orth)
  tiers <- if ("tier" %in% names(orth)) as.integer(orth$tier) else ortholog_tier(orth$type, orth$high_confidence)
  sp <- tolower(organism); sp0 <- sub(" zm4$", "", sp)
  ia <- which(orth$organism_1 == "Homo sapiens" & (tolower(orth$organism_2) == sp | sub(" zm4$", "", tolower(orth$organism_2)) == sp0))
  ib <- which(orth$organism_2 == "Homo sapiens" & orth$organism_1 != "Homo sapiens" &
                (tolower(orth$organism_1) == sp | sub(" zm4$", "", tolower(orth$organism_1)) == sp0))
  a <- orth[ia, .(hgene = gene_1, gene = gene_2, type, identity = pmin(identity_1, identity_2, na.rm = TRUE), score, hc = high_confidence)]
  b <- orth[ib, .(hgene = gene_2, gene = gene_1, type, identity = pmin(identity_1, identity_2, na.rm = TRUE), score, hc = high_confidence)]
  a[, tier := tiers[ia]]; b[, tier := tiers[ib]]
  o <- data.table::rbindlist(list(a, b))
  o[!grepl("^ENSG", hgene), hgene := human_symbols$hgene[match(hgene, human_symbols$symbol)]]
  o[!is.na(hgene)]
}

#' Evidence tier of ortholog table edges (1 = best)
#'
#' The ordered confidence of an edge of the ortholog table (processed_data/ortholog_tables, column tier since
#' 2026-12-18): 1 high-confidence one-to-one (Compara / Ensembl Genomes one2one or DIAMOND reciprocal best hit,
#' high_confidence 1); 2 high-confidence one-to-many / many-to-many; 3 the same edge types with
#' high_confidence 0; 4 rbh_domain (reciprocal best hit with partial coverage); 5 paralog_inparalog (co-ortholog of
#' a lineage-specific duplication); 6 besthit_oneway (one-way best hit). NA for unknown types.
#' @param type character, column type of the table
#' @param high_confidence integer / logical, column high_confidence
#' @return integer vector
#' @export
ortholog_tier <- function(type, high_confidence) {
  one <- c("ortholog_one2one", "rbh"); many <- c("ortholog_one2many", "ortholog_many2many")
  hc <- !is.na(high_confidence) & as.integer(high_confidence) == 1L
  data.table::fcase(hc & type %in% one, 1L, hc & type %in% many, 2L, type %in% c(one, many), 3L,
                    type == "rbh_domain", 4L, type == "paralog_inparalog", 5L, type == "besthit_oneway", 6L,
                    default = NA_integer_)
}

#' Ortholog pairs the pathway rule admits
#'
#' "family" (default): evidence tier <= family_max_tier (default 3: curated orthologs and strict reciprocal best
#' hits) and high-confidence or >= min_identity_family percent identity; "any": all pairs; else high-confidence
#' (prokaryotes: or reciprocal best hit).
#' @param o pathway_human_orthologs() output (a tier column is derived from type / hc when missing)
#' @param P pathway_params()
#' @param prokaryote logical
#' @return the admitted rows of o
#' @noRd
pathway_ortholog_filter <- function(o, P, prokaryote = FALSE) {
  if (!"tier" %in% names(o)) o <- data.table::copy(o)[, tier := ortholog_tier(type, hc)]
  max_tier <- P$family_max_tier %||% 3L
  if (P$orth_rule == "any") o else if (P$orth_rule == "family") o[!is.na(tier) & tier <= max_tier & (hc == 1L | identity >= P$min_identity_family)] else
    if (prokaryote) o[hc == 1L | type == "rbh"] else o[hc == 1L]
}

#' Pathway module scores and coupling of one collection
#'
#' The computation of the paper's Fig. 6 (06g, code v7) on one count matrix, plus level / score /
#' percentile per library for every library of the collection.
#' @param counts numeric matrix, CDS counts (rows transcripts, columns Run ids)
#' @param genes data.table(tx, gene, symbol) for the rows of counts (gene NA = not used)
#' @param runs data.table(Run, study, libtype, inhibitor) for the columns of counts (same order)
#' @param organism scientific name
#' @param orthologs NULL for human, else pathway_human_orthologs() of the species
#' @param modules pathway_modules_human()
#' @param prokaryote logical, bacteria / archaea: the ribosome module is the union of the orthologs of
#'   human cytoplasmic and mitochondrial ribosomal proteins and the mitoribosome is not evaluated
#' @param params pathway_params()
#' @return list(filter, coupling, members, library_scores, gene_coupling, per_study, pairs)
#' @export
pathway_collection_compute <- function(counts, genes, runs, organism, orthologs = NULL,
                                       modules = pathway_modules_human(), prokaryote = FALSE,
                                       params = pathway_params()) {
  P <- params
  stopifnot(nrow(genes) == nrow(counts), nrow(runs) == ncol(counts), P$axis %in% c("decile", "none"),
            P$orth_rule %in% c("hc", "any", "family"))
  runs <- data.table::copy(data.table::as.data.table(runs)); genes <- data.table::as.data.table(genes)
  colnames(counts) <- runs$Run
  human <- identical(organism, "Homo sapiens")
  ok <- !is.na(genes$gene)
  ord <- order(genes$gene[ok], -rowSums(counts[ok, , drop = FALSE]))
  keep <- which(ok)[ord][!duplicated(genes$gene[ok][ord])]            # one CDS isoform per gene: the most counted
  m <- counts[keep, , drop = FALSE]; g <- genes[keep]; rownames(m) <- g$gene
  lib <- colSums(m)
  inh <- !is.na(runs$inhibitor) & grepl(P$drop_inhibitor, runs$inhibitor, ignore.case = TRUE)
  study <- runs$study
  eligible <- runs$libtype %in% P$libtypes & !inh & lib >= P$min_cds_reads & !is.na(study)
  tab <- table(study[eligible])
  libkeep <- eligible & study %in% names(tab)[tab >= P$min_libs_study]
  filt <- data.table::data.table(sp = organism, libs_collection = ncol(m), libs_inhibitor_dropped = sum(inh),
                                 libs_low_depth = sum(!inh & lib < P$min_cds_reads), libs = sum(libkeep),
                                 studies = data.table::uniqueN(study[libkeep]), genes = nrow(m), pass = FALSE,
                                 genes_expressed = NA_integer_, ortholog_pairs = NA_integer_, ortholog_rule = NA_character_,
                                 code_version = P$code_version)
  mod_dt <- modules[!is.na(hgene)]
  minfo <- unique(modules[, .(module, label, group)])
  empty_scores <- function() {
    data.table::data.table(Run = runs$Run, study = study, libtype = runs$libtype, cds_reads = lib,
                           elongation = !inh, low_depth = lib < P$min_cds_reads, eligible = eligible, fig6_set = libkeep)
  }
  if (filt$libs < P$min_libs || filt$studies < P$min_studies) {
    return(list(filter = filt, coupling = NULL, members = NULL, library_scores = empty_scores(),
                gene_coupling = NULL, per_study = NULL, pairs = NULL))
  }
  # coupling set: study-centred, rank-standardised log2 CPM of expressed genes
  msub <- m[, libkeep, drop = FALSE]; st <- study[libkeep]; lk <- lib[libkeep]
  cpm <- sweep(msub, 2L, lk / 1e6, "/"); rm(msub)
  expressed <- rowMeans(cpm >= P$expr_cpm) >= P$expr_frac
  lc <- log2(cpm[expressed, , drop = FALSE] + 1); ge <- g[expressed]; rm(cpm)
  mean_lc <- rowMeans(lc)
  z <- pathway_rank_standardise(lc, st, P$study_cap); rm(lc)
  dec <- cut(rank(mean_lc), P$n_dec, labels = FALSE)
  if (P$axis == "decile") z <- pathway_proj_out(z, t(rowsum(z, dec)))    # remove the 10 expression-decile mean scores
  filt[, `:=`(pass = TRUE, genes_expressed = nrow(z))]

  # ortholog transfer
  if (human) {
    o <- data.table::data.table(hgene = ge$gene, gene = ge$gene, hc = 1L, identity = 100, score = NA_real_, type = "self")
  } else {
    stopifnot(!is.null(orthologs))
    o <- data.table::copy(data.table::as.data.table(orthologs))
    by_gene <- sum(o$gene %in% ge$gene); by_sym <- sum(o$gene %in% ge$symbol)
    if (by_sym > by_gene) o[, gene := ge$gene[match(gene, ge$symbol)]]
    o <- o[gene %in% ge$gene]
    o <- pathway_ortholog_filter(o, P, prokaryote)
    data.table::setorder(o, -hc, -identity, -score, na.last = TRUE)
    o <- o[!duplicated(gene)]                                   # a species gene belongs to one human gene (best pair)
  }
  filt[, `:=`(ortholog_pairs = nrow(o), ortholog_rule = if (human) "self" else if (P$orth_rule == "family")
    paste0("evidence tier <= ", P$family_max_tier %||% 3L, ", high-confidence or >= ", P$min_identity_family, "% identity, best human partner, most expressed paralog per human gene") else
      if (P$orth_rule == "any") "all pairs" else if (prokaryote) "high-confidence or reciprocal best hit" else "high-confidence")]
  one2one <- o[, if (.N == 1L) .SD, by = hgene]
  collapse_family <- function(om) {
    om <- data.table::copy(om)[, e_ := mean_lc[match(gene, ge$gene)]]
    data.table::setorder(om, hgene, -e_); om[!duplicated(hgene)][, e_ := NULL][]
  }
  dec_idx <- split(seq_along(dec), dec)
  set.seed(P$seed)
  mods <- list(); members <- list()
  prof <- data.table::data.table(gene = ge$gene, symbol = ge$symbol, mean_log2cpm = mean_lc,
                                 hgene = one2one$hgene[match(ge$gene, one2one$gene)])
  Smat <- list(); Nmat <- list(); member_genes <- list()
  for (mo in unique(modules$module)) {
    union_rp <- prokaryote && mo == "RP"
    hm <- mod_dt[module %in% (if (union_rp) c("RP", "MitoRP") else mo)]
    om <- o[hgene %in% hm$hgene]
    if (P$orth_rule == "family") om <- collapse_family(om)
    idx <- match(om$gene, ge$gene)
    cov <- data.table::uniqueN(om$hgene) / nrow(hm)
    row <- data.table::data.table(sp = organism, module = mo, n_human = nrow(hm), n_human_with_ortholog = data.table::uniqueN(om$hgene),
                                  coverage = cov, n_genes = length(idx),
                                  rule = if (union_rp) "prokaryote: cytoplasmic + mitochondrial RP orthologs" else
                                    if (prokaryote && mo == "MitoRP") "merged into RP" else "standard")
    pass_mod <- if (union_rp) length(idx) >= P$min_genes_prok_rp else if (prokaryote && mo == "MitoRP") FALSE else
      cov >= P$min_cov && length(idx) >= P$min_genes
    if (!pass_mod) { mods[[mo]] <- row[, evaluated := FALSE]; next }
    k <- length(idx); S <- colSums(z[idx, , drop = FALSE])
    rho <- pathway_mean_pairwise(S, k)
    d <- dec[idx]; pools <- lapply(split(seq_along(d), d), function(w) list(w = w, pool = setdiff(dec_idx[[as.character(d[w[1]])]], idx)))
    draw <- function() { pick <- integer(k)
      for (pl in pools) pick[pl$w] <- pl$pool[sample.int(length(pl$pool), length(pl$w), replace = length(pl$pool) < length(pl$w))]
      colSums(z[pick, , drop = FALSE]) }
    null <- numeric(P$n_null); keepN <- matrix(0, P$n_null_keep, ncol(z))
    for (i in seq_len(P$n_null)) { Sn <- draw(); null[i] <- pathway_mean_pairwise(Sn, k); if (i <= P$n_null_keep) keepN[i, ] <- Sn / sqrt(sum(Sn^2)) }
    Nmat[[mo]] <- keepN
    loo <- vapply(seq_len(k), function(i) { v <- S - z[idx[i], ]; sum(z[idx[i], ] * v) / sqrt(sum(v^2)) }, 0)
    r_all <- as.vector(z %*% S) / sqrt(sum(S^2)); r_all[idx] <- loo
    data.table::set(prof, j = paste0("r_", mo), value = r_all)
    Smat[[mo]] <- S / sqrt(sum(S^2))
    member_genes[[mo]] <- ge$gene[idx]
    members[[mo]] <- data.table::data.table(sp = organism, module = mo, gene = ge$gene[idx], symbol = ge$symbol[idx], hgene = om$hgene,
                                            identity = om$identity, type = om$type, mean_log2cpm = mean_lc[idx], r_loo = loo)
    mods[[mo]] <- row[, `:=`(evaluated = TRUE, rho_bar = rho, null_mean = mean(null), null_sd = stats::sd(null), excess = rho - mean(null),
                             z = (rho - mean(null)) / stats::sd(null), p_emp = (1 + sum(null >= rho)) / (1 + P$n_null), mean_loo = mean(loo),
                             frac_loo_pos = mean(loo > 0), null_q99 = unname(stats::quantile(null, 0.99)))]
  }
  mods <- data.table::rbindlist(mods, fill = TRUE)
  mods <- merge(mods, minfo, by = "module", all.x = TRUE, sort = FALSE)
  pairs <- if (length(Smat) > 1L) {
    sm <- do.call(rbind, Smat); cm <- tcrossprod(sm)
    pr <- data.table::data.table(sp = organism, a = rownames(cm)[row(cm)], b = colnames(cm)[col(cm)], r = as.vector(cm))[a < b]
    nl <- t(vapply(seq_len(nrow(pr)), function(i) {
      v <- c(as.vector(Nmat[[pr$b[i]]] %*% Smat[[pr$a[i]]]), as.vector(Nmat[[pr$a[i]]] %*% Smat[[pr$b[i]]]))
      c(mean(v), stats::sd(v), max(v)) }, numeric(3)))
    pr[, `:=`(null_mean = nl[, 1], null_sd = nl[, 2], null_max = nl[, 3], excess = r - nl[, 1])]; pr } else NULL
  per_study <- data.table::rbindlist(lapply(unique(st), function(s) {
    j <- which(st == s); if (length(j) < P$min_libs_per_study_coupling) return(NULL)
    zs <- z[, j, drop = FALSE]; nr <- sqrt(rowSums(zs^2)); nr[nr == 0] <- Inf; zs <- zs / nr
    data.table::rbindlist(lapply(names(Smat), function(mo) {
      idx <- match(member_genes[[mo]], ge$gene); idx <- idx[is.finite(nr[idx])]; k <- length(idx)
      if (k < P$min_genes) return(NULL)
      data.table::data.table(sp = organism, study = s, n = length(j), module = mo, k = k,
                             rho_bar = pathway_mean_pairwise(colSums(zs[idx, , drop = FALSE]), k)) })) }))
  # per-library scores of every library of the collection, on the member genes of the coupling set
  # (DESIGN.md section 3): abs = mean log2(CPM + 1) of the members; rel = abs minus the expression-matched
  # background of the same library (genes of no module, by decile of mean expression in the coupling set;
  # the ten per-library decile means are stored as bg_d1..bg_d10); ctr = rel minus the study median (NA when
  # the study has < min_libs_study scored libraries); fig6 = the paper score (abs centred on the study mean of
  # the coupling set; coupling-set libraries only)
  scores <- empty_scores()
  lcpm <- function(rows) log2(sweep(m[rows, , drop = FALSE], 2L, pmax(lib, 1) / 1e6, "/") + 1)
  bg_genes <- !(ge$gene %in% unlist(member_genes))
  bg <- vapply(seq_len(P$n_dec), function(d) {
    rows <- match(ge$gene[dec == d & bg_genes], rownames(m))
    if (length(rows)) colMeans(lcpm(rows)) else rep(NA_real_, ncol(m))
  }, numeric(ncol(m)))
  bg <- matrix(bg, ncol = P$n_dec)
  for (d in seq_len(P$n_dec)) data.table::set(scores, j = paste0("bg_d", d), value = unname(bg[, d]))
  n_el <- table(study[eligible])
  scores[, n_study := as.integer(n_el[study])]
  scores[is.na(n_study), n_study := 0L]
  ctr_ok <- eligible & scores$n_study >= P$min_libs_study
  for (mo in names(member_genes)) {
    rows <- match(member_genes[[mo]], rownames(m))
    lev <- colMeans(lcpm(rows))
    w <- tabulate(dec[match(member_genes[[mo]], ge$gene)], P$n_dec); w <- w / sum(w)
    rel <- lev - as.vector(bg %*% w)
    med <- stats::ave(ifelse(ctr_ok, rel, NA_real_), ifelse(ctr_ok, study, "__none__"), FUN = function(v) stats::median(v, na.rm = TRUE))
    f6 <- stats::ave(ifelse(libkeep, lev, NA_real_), ifelse(libkeep, study, "__none__"), FUN = function(v) mean(v, na.rm = TRUE))
    data.table::set(scores, j = paste0("abs_", mo), value = unname(lev))
    data.table::set(scores, j = paste0("rel_", mo), value = unname(rel))
    data.table::set(scores, j = paste0("ctr_", mo), value = unname(ifelse(ctr_ok, rel - med, NA_real_)))
    data.table::set(scores, j = paste0("fig6_", mo), value = unname(ifelse(libkeep, lev - f6, NA_real_)))
  }
  list(filter = filt, coupling = mods, members = data.table::rbindlist(members), library_scores = scores,
       gene_coupling = prof, per_study = per_study, pairs = pairs)
}

# ---------------------------------------------------------------------------------------------------
# collection product

pathway_output_names <- function() {
  c(library_scores = "library_geneset_scores.fst", coupling = "pathway_coupling.fst", members = "pathway_members.fst",
    gene_coupling = "pathway_gene_coupling.fst", per_study = "pathway_per_study.fst", pairs = "pathway_pairs.fst",
    filter = "pathway_filter.fst")
}

#' Ortholog table used by the pathway scores of non-human species
#'
#' options(massiveNGSpipe.pathway_ortholog_table = <file>) or the newest
#' \code{<processed_data>/ortholog_tables/ortholog_table_*.fst} next to the collection directory.
#' @noRd
pathway_ortholog_file <- function(ctx) {
  f <- getOption("massiveNGSpipe.pathway_ortholog_table")
  if (!is.null(f)) return(f)
  cand <- sort(list.files(file.path(dirname(ctx$dir), "ortholog_tables"), "^ortholog_table_[0-9]+\\.fst$", full.names = TRUE))
  if (length(cand)) cand[length(cand)] else NA_character_
}

#' Reference folder of human (gene_symbol_tx_table.fst for the human gene ids of ortholog pairs)
#' @noRd
pathway_human_reference <- function(ctx) {
  f <- getOption("massiveNGSpipe.pathway_human_reference")
  if (!is.null(f)) return(f)
  if (identical(ctx$organism, "Homo sapiens")) return(ctx$reference_dir)
  p <- tryCatch(app_ortholog_partners(ctx), error = function(e) character())
  if (!is.na(p["Homo sapiens"])) return(unname(p["Homo sapiens"]))
  if (!is.null(ctx$reference_dir)) file.path(dirname(ctx$reference_dir), "homo_sapiens") else NA_character_
}

pathway_is_prokaryote <- function(organism) {
  over <- getOption("massiveNGSpipe.pathway_prokaryotes")
  if (!is.null(over)) return(organism %in% over)
  cl <- pathway_species_clades()
  x <- cl$clade[match(organism, cl$species)]
  if (!is.na(x)) return(x %in% c("Bacteria", "Archaea"))
  isTRUE(ORFik::shift_is_prokaryote(organism))
}

#' Species to clade table of the pathway atlas
#' @return data.table(species, clade)
#' @export
pathway_species_clades <- function(file = system.file("extdata", "pathway_species_clades.csv", package = "massiveNGSpipe")) {
  data.table::fread(file)
}

# Run metadata of the collection: study (BioProject from the QC table, else the study folder), libtype,
# inhibitor (QC table)
pathway_run_table <- function(ctx, run_ids, libtype) {
  study <- ctx$study[match(run_ids, ctx$runs)]
  inhibitor <- rep(NA_character_, length(run_ids))
  if (!is.null(ctx$qc_file) && file.exists(ctx$qc_file)) {
    have <- names(data.table::fread(ctx$qc_file, nrows = 0L))
    cols <- intersect(c("Run", "BioProject", "INHIBITOR"), have)
    if ("Run" %in% cols) {
      qc <- data.table::fread(ctx$qc_file, select = cols, colClasses = "character")
      qc <- qc[!duplicated(Run)]
      i <- match(run_ids, qc$Run)
      if ("BioProject" %in% cols) { bp <- qc$BioProject[i]; study <- ifelse(is.na(bp) | !nzchar(bp), study, bp) }
      if ("INHIBITOR" %in% cols) inhibitor <- qc$INHIBITOR[i]
    }
  }
  data.table::data.table(Run = run_ids, study = study, libtype = libtype, inhibitor = inhibitor)
}

pathway_gene_table <- function(ctx, tx) {
  sym <- fst::read_fst(app_symbol_file(ctx), as.data.table = TRUE)
  gene <- if (!is.null(ctx$df) && file.exists(paste0(sub("\\.db$", "", ctx$df@txdb), ".db"))) {
    txdb <- ORFik::loadTxdb(ctx$df)
    gt <- suppressMessages(AnnotationDbi::select(txdb, keys = tx, columns = "GENEID", keytype = "TXNAME"))
    gt$GENEID[match(tx, gt$TXNAME)]
  } else sym$ensembl_gene_id[match(tx, sym$ensembl_tx_name)]
  s <- sym$external_gene_name[match(tx, sym$ensembl_tx_name)]
  miss <- is.na(s); s[miss] <- sym$external_gene_name[match(gene[miss], sym$ensembl_gene_id)]
  data.table::data.table(tx = tx, gene = gene, symbol = s)
}

pathway_scores_build <- function(ctx, outputs) {
  P <- pathway_params()
  x <- ORFik::read_RDSQS(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs"), nthread = 2)
  if (methods::is(x, "SummarizedExperiment")) {
    counts <- SummarizedExperiment::assay(x); cd <- SummarizedExperiment::colData(x)
    run_ids <- if ("Run" %in% names(cd)) as.character(cd$Run) else ctx$runs
    libtype <- if ("libtype" %in% names(cd)) as.character(cd$libtype) else rep(sub(",.*", "", ctx$libtype), ncol(counts))
  } else {
    counts <- as.matrix(x); run_ids <- colnames(counts)
    if (!all(run_ids %in% ctx$runs) && ncol(counts) == length(ctx$runs)) run_ids <- ctx$runs
    libtype <- if (!is.null(ctx$df)) as.character(ctx$df$libtype[match(run_ids, ctx$runs)]) else rep(sub(",.*", "", ctx$libtype), ncol(counts))
  }
  rm(x)
  libtype[is.na(libtype) | !nzchar(libtype)] <- P$libtypes[1]   # unknown (synthetic collections): the scored libtype
  colnames(counts) <- run_ids
  genes <- pathway_gene_table(ctx, rownames(counts))
  runs <- pathway_run_table(ctx, run_ids, libtype)
  modules <- pathway_modules_human()
  orth <- NULL
  if (!identical(ctx$organism, "Homo sapiens")) {
    hs <- fst::read_fst(file.path(pathway_human_reference(ctx), "gene_symbol_tx_table.fst"),
                        columns = c("ensembl_gene_id", "external_gene_name"), as.data.table = TRUE)
    hs <- unique(hs[!is.na(external_gene_name) & nzchar(external_gene_name), .(hgene = ensembl_gene_id, symbol = external_gene_name)])
    ot <- fst::read_fst(pathway_ortholog_file(ctx), as.data.table = TRUE)
    orth <- pathway_human_orthologs(ot, ctx$organism, hs); rm(ot)
  }
  res <- pathway_collection_compute(counts, genes, runs, ctx$organism, orth, modules,
                                    prokaryote = pathway_is_prokaryote(ctx$organism), params = P)
  res$library_scores <- pathway_score_aliases(res$library_scores)
  rm(counts); invisible(gc())
  nm <- pathway_output_names()
  empty <- data.table::data.table(sp = character())
  for (i in seq_along(nm)) app_write_fst(if (is.null(res[[names(nm)[i]]])) empty else res[[names(nm)[i]]], outputs[[i]])   # outputs in pathway_output_names() order
  invisible(res$filter)
}

#' Deprecated version-1 columns of library_geneset_scores (kept for one release)
#'
#' score_TOP = ctr_RP, score_ISR = ctr_ISR (NA when the module is not evaluated in the species).
#' @param scores library score table of pathway_collection_compute()
#' @return scores with score_TOP and score_ISR
#' @noRd
pathway_score_aliases <- function(scores) {
  scores <- data.table::copy(scores)
  alias <- c(score_TOP = "ctr_RP", score_ISR = "ctr_ISR")
  for (a in names(alias)) data.table::set(scores, j = a, value = if (alias[[a]] %in% names(scores)) scores[[alias[[a]]]] else NA_real_)
  scores[]
}

collection_product_register("library_geneset_scores", overwrite = TRUE, version = 2L,
  description = "Pathway modules (16 human-defined, ortholog-transferred): per-Run abs / rel / ctr / fig6 scores (+ deprecated score_TOP, score_ISR), module coupling (Fig. 6A), members, per-gene coupling",
  outputs = function(ctx) stats::setNames(app_product_file(pathway_output_names()), names(pathway_output_names())),
  inputs = function(ctx) {
    f <- c(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs"), app_symbol_file(ctx), ctx$qc_file,
           system.file("extdata", "pathway_modules_human.tsv", package = "massiveNGSpipe"))
    if (!identical(ctx$organism, "Homo sapiens"))
      f <- c(f, pathway_ortholog_file(ctx), file.path(pathway_human_reference(ctx), "gene_symbol_tx_table.fst"))
    f[!is.na(f)]
  },
  params = function(ctx) list(params = pathway_params(), prokaryote = pathway_is_prokaryote(ctx$organism)),
  content = function(ctx) app_qc_content(ctx, c("Run", "BioProject", "INHIBITOR")),
  enabled = function(ctx) file.exists(file.path(ctx$dir, "QC_STATS", "countTable_cds.qs")) &&
    isTRUE(file.exists(app_symbol_file(ctx))) &&
    (identical(ctx$organism, "Homo sapiens") || (isTRUE(file.exists(pathway_ortholog_file(ctx))) &&
       isTRUE(file.exists(file.path(pathway_human_reference(ctx), "gene_symbol_tx_table.fst"))))),
  builder = pathway_scores_build)

# ---------------------------------------------------------------------------------------------------
# cross-species atlas (Fig. 6A states)

#' Pathway atlas: species x module state across collections (Fig. 6A)
#'
#' Reads the per-collection pathway products and classifies every species x module cell as in Fig. 6A
#' (06i): significant (evaluated, empirical P < p_sig), underpowered (evaluated, not significant, and
#' fewer than min_studies studies or power < power_min to detect a human-sized effect), not detected,
#' absent (pathway not encoded in the lineage, curated table) or not evaluated (too few expressed orthologs).
#' Species whose collection fails the library filter (< min_libs libraries or < min_studies studies) get one
#' row per module with state "not evaluated" and filter_reason set (Håkon 2026-12-16: all species, with a
#' "not evaluated" row); include_failed = FALSE keeps only the species of the figure.
#' @param product_dirs character, app_products folders (one per collection)
#' @param out_file NULL or output .fst path
#' @param absence curated absences, data.table(scope = "clade:<clade>" | "sp:<species>", module, reason)
#' @param clades data.table(species, clade)
#' @param p_sig,power_min,min_studies,min_modules_species state thresholds; modules evaluated in fewer
#'   than min_modules_species species are dropped (as in the figure)
#' @param include_failed logical, also list species that fail the library filter (state "not evaluated")
#' @return data.table(sp, clade, module, label, group, state, evaluated, coverage, n_genes, n_st, excess,
#'   p_emp, null_sd, power, libs, studies, absent_reason, filter_reason)
#' @export
pathway_atlas_build <- function(product_dirs, out_file = NULL,
                                absence = data.table::fread(system.file("extdata", "pathway_absence.tsv", package = "massiveNGSpipe"), sep = "\t"),
                                clades = pathway_species_clades(), p_sig = 0.01, power_min = 0.8, min_studies = 3L,
                                min_modules_species = 3L, seed = 20261214L, include_failed = TRUE) {
  rd <- function(d, f) { p <- file.path(d, f); if (file.exists(p)) fst::read_fst(p, as.data.table = TRUE) else NULL }
  mc <- data.table::rbindlist(lapply(product_dirs, rd, "pathway_coupling.fst"), fill = TRUE)
  ps <- data.table::rbindlist(lapply(product_dirs, rd, "pathway_per_study.fst"), fill = TRUE)
  fl <- data.table::rbindlist(lapply(product_dirs, rd, "pathway_filter.fst"), fill = TRUE)
  if (!nrow(mc)) stop("No pathway_coupling.fst in the given folders")
  modules <- unique(pathway_modules_human()[, .(module, label, group)])
  keep_mod <- mc[evaluated == TRUE, .N, by = module][N >= min_modules_species, module]
  fl <- unique(fl, by = "sp")
  fl[, filter_reason := data.table::fifelse(pass %in% TRUE, NA_character_, "too few libraries / studies after the depth filter")]
  sp <- unique(if (include_failed) fl$sp else fl[pass == TRUE, sp])
  grid <- data.table::CJ(sp = sp, module = modules$module[modules$module %in% keep_mod], sorted = FALSE)
  grid <- mc[, !c("label", "group")][grid, on = c("sp", "module")]
  grid[is.na(evaluated), evaluated := FALSE]
  grid[, clade := clades$clade[match(sp, clades$species)]]
  absence <- data.table::copy(absence)
  absence[, `:=`(kind = sub(":.*", "", scope), what = sub("^[a-z]+:", "", scope))]
  key_sp <- paste(grid$sp, grid$module); key_cl <- paste(grid$clade, grid$module)
  ab_sp <- absence[kind == "sp"]; ab_cl <- absence[kind == "clade"]
  r_sp <- ab_sp$reason[match(key_sp, paste(ab_sp$what, ab_sp$module))]
  r_cl <- ab_cl$reason[match(key_cl, paste(ab_cl$what, ab_cl$module))]
  grid[, absent_reason := data.table::fcoalesce(r_sp, r_cl)]
  grid[, absent := !is.na(absent_reason)]
  grid[, sig := evaluated & !is.na(p_emp) & p_emp < p_sig]
  if (any(grid$absent & grid$sig)) warning("curated absence overrides a significant cell: ",
                                           grid[(absent) & (sig), paste(sp, module, collapse = "; ")], call. = FALSE)
  grid[(absent) & !(sig), evaluated := FALSE]
  nst <- if (nrow(ps)) ps[, .(n_st = .N), by = .(sp, module)] else data.table::data.table(sp = character(), module = character(), n_st = integer())
  grid <- nst[grid, on = c("sp", "module")]
  hnull <- mc[sp == "Homo sapiens", .(module, hnull = null_mean)]
  pow <- function(m, k, sdv) {
    if (!nrow(ps)) return(NA_real_)
    h <- ps[sp == "Homo sapiens" & module == m, rho_bar] - hnull[module == m, hnull]
    if (!length(h) || is.na(k) || !is.finite(sdv) || sdv <= 0) return(NA_real_)
    set.seed(seed); mean(replicate(4000L, mean(sample(h, k, replace = TRUE)) / sdv > stats::qnorm(1 - p_sig)))
  }
  grid[, power := NA_real_]
  grid[(evaluated) & !(sig), power := mapply(pow, module, n_st, null_sd)]
  grid[, state := data.table::fifelse(sig, "significant",
                  data.table::fifelse(evaluated & (data.table::fcoalesce(n_st, 0L) < min_studies | (!is.na(power) & power < power_min)), "underpowered",
                  data.table::fifelse(evaluated, "not detected", data.table::fifelse(absent, "absent", "not evaluated"))))]
  grid <- merge(grid, modules, by = "module", all.x = TRUE, sort = FALSE)
  grid <- merge(grid, fl[, .(sp, libs, studies, filter_reason)], by = "sp", all.x = TRUE, sort = FALSE)
  grid[!is.na(filter_reason), state := "not evaluated"]
  cols <- c("sp", "clade", "module", "label", "group", "state", "evaluated", "coverage", "n_genes", "n_st", "excess",
            "p_emp", "null_sd", "power", "libs", "studies", "absent_reason", "filter_reason")
  out <- grid[, ..cols]
  data.table::setorderv(out, c("sp", "module"))
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(out_file, ".tmp"); fst::write_fst(out, tmp, compress = 50); file.rename(tmp, out_file)
  }
  out[]
}
