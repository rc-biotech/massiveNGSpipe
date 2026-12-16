# Gene set enrichment on the offline GO store (feat/go-enrichment-20261216).
#
# Tests
#   - go_ora():  over-representation of a gene group against a universe (the genes tested in that contrast and
#                measure). Default: expression-stratified (Cochran-Mantel-Haenszel style over expression deciles,
#                exact by convolving the per-stratum hypergeometric distributions for candidate terms), because
#                the power to call a gene differential rises steeply with its expression (review A2); the plain
#                hypergeometric p is kept as p_hyper.
#   - go_rank(): competitive pre-ranked test on a gene statistic (the CAMERA-PR statistic of limma,
#                Wu & Smyth 2012, re-implemented on data.table), two-sided with a direction (Up / Down); the
#                inter-gene correlation per term can come from the collection's contrast compendium
#                (go_term_correlation(), review A3), floor 0.01.
#   - BH within one (contrast, axis, group, analysis, ontology); q_contrast = BH over the whole contrast.
#   - go_reduce(): redundancy clusters of significant terms, greedy by p value, on the overlap of the genes that
#                drive each term (hits / leading genes; review A4), the best term of each cluster is its representative.
# go_enrich_study() runs the 1D (RNA, Ribo, TE: up, down, ranked) and 2D (regulation classes) analyses of every
# contrast of a stored differential product (RiboCrypt app_products/differential/<study>.results.fst).

#' Prepare gene sets of an annotation store for one universe
#'
#' @param store from \code{go_annotation_build} / \code{go_annotation_read}
#' @param universe character, gene ids (only annotated universe genes count)
#' @param min_size,max_size integer, set size limits within the universe
#' @param ontologies character subset of BP, MF, CC
#' @param transferred logical, include ortholog-transferred rows (when the store has them)
#' @return data.table(term_id, gene_id) with attribute "universe" (annotated universe genes) and "terms"
#' @export
go_sets <- function(store, universe, min_size = 10L, max_size = 500L, ontologies = c("BP", "MF", "CC"),
                    transferred = TRUE) {
  gg <- store$gene_go
  if (!transferred && "transferred" %in% names(gg)) gg <- gg[!(transferred)]
  if (!"ontology" %in% names(gg)) {   # go_enrich_study passes a store with the ontology already joined
    gg <- gg[, .(term_id, gene_id)]
    gg[store$terms, ontology := i.ontology, on = "term_id"]
  }
  gg <- gg[gene_id %chin% universe & ontology %chin% ontologies, .(term_id, gene_id, ontology)]
  # the universe of an ontology = universe genes with at least one term in it
  uni <- gg[, .(gene_id = unique(gene_id)), by = ontology]
  sz <- gg[, .(set_size = .N), by = term_id]
  keep <- sz[set_size >= min_size & set_size <= max_size, term_id]
  gg <- gg[term_id %chin% keep]
  data.table::setattr(gg, "universe", uni)
  data.table::setattr(gg, "terms", store$terms)
  gg[]
}

#' Expression strata of genes (deciles of a covariate)
#'
#' @param cov named numeric (gene id -> covariate, e.g. mean normalised count); NA -> stratum 0
#' @param n integer, number of strata
#' @return named integer
#' @export
go_strata <- function(cov, n = 10L) {
  ok <- !is.na(cov) & is.finite(cov)
  out <- stats::setNames(rep(0L, length(cov)), names(cov))
  if (sum(ok) >= 2L * n) out[ok] <- as.integer(ceiling(n * data.table::frank(cov[ok], ties.method = "average") / sum(ok)))
  out
}

# Upper tail P(X >= k) of a sum of independent hypergeometric variables (one per stratum)
go_phyper_sum <- function(k, K, N, n) {
  pmf <- 1
  for (i in seq_along(K)) {
    if (n[i] == 0L || K[i] == 0L) next
    x <- 0:min(K[i], n[i])
    d <- stats::dhyper(x, K[i], N[i] - K[i], n[i])
    # direct (not FFT) convolution keeps tail probabilities far below 1e-16 accurate
    pmf <- if (length(pmf) == 1L) d * pmf else {
      o <- outer(pmf, d); as.numeric(rowsum(as.vector(o), as.vector(row(o) + col(o) - 1L), reorder = TRUE))
    }
  }
  if (k <= 0) return(1)
  if (k > length(pmf) - 1L) return(0)
  min(1, sum(pmf[(k + 1L):length(pmf)]))
}

#' Over-representation test of one gene group (expression-stratified or plain hypergeometric)
#'
#' @param sets from \code{go_sets}
#' @param hits character, gene ids of the group (genes outside the universe are ignored)
#' @param min_hits integer, report terms with at least this many group genes
#' @param strata named integer (gene id -> stratum, \code{go_strata}) or NULL for the plain hypergeometric test
#' @param exact_p numeric, terms whose normal approximation p is below this get the exact stratified p
#' @return data.table(ontology, term_id, set_size, n_hits, n_group, n_universe, expected, fold, pvalue, p_hyper, padj,
#'   genes); expected / fold / pvalue are stratified when \code{strata} is given; padj = BH within ontology over all
#'   tested terms
#' @export
go_ora <- function(sets, hits, min_hits = 2L, strata = NULL, exact_p = 0.1) {
  uni <- attr(sets, "universe")
  hit <- sets$gene_id %chin% hits
  out <- sets[, .(set_size = .N, n_hits = sum(hit[.I])), by = .(ontology, term_id)]
  nu <- uni[, .(n_universe = .N, n_group = sum(gene_id %chin% hits)), by = ontology]
  out[nu, `:=`(n_universe = i.n_universe, n_group = i.n_group), on = "ontology"]
  out[, p_hyper := stats::phyper(n_hits - 1L, set_size, n_universe - set_size, n_group, lower.tail = FALSE)]
  out[n_group == 0L, p_hyper := 1]
  if (is.null(strata)) {
    out[, expected := set_size * n_group / n_universe]
    out[, pvalue := p_hyper]
  } else {
    sv <- strata[sets$gene_id]; sv[is.na(sv)] <- 0L
    us <- strata[uni$gene_id]; us[is.na(us)] <- 0L
    ns <- uni[, .(N = .N, n = sum(gene_id %chin% hits)), by = .(ontology, s = us)]
    ks <- sets[, .(K = .N, k = sum(hit[.I])), by = .(ontology, term_id, s = sv)]
    ks[ns, `:=`(N = as.numeric(i.N), n = as.numeric(i.n)), on = c("ontology", "s")]
    ks[, K := as.numeric(K)]
    ks[, `:=`(E = K * n / N, V = data.table::fifelse(N > 1, K * n * (N - K) * (N - n) / (N^2 * (N - 1)), 0))]
    agg <- ks[, .(expected = sum(E), V = sum(V)), by = .(ontology, term_id)]
    out[agg, `:=`(expected = i.expected, V = i.V), on = c("ontology", "term_id")]
    out[, pvalue := data.table::fifelse(V > 0, stats::pnorm((n_hits - expected - 0.5) / sqrt(V), lower.tail = FALSE),
                                        data.table::fifelse(n_hits > expected, 0, 1))]
    cand <- out[pvalue < exact_p & n_hits >= min_hits, .(ontology, term_id)]
    if (nrow(cand)) {
      kc <- ks[cand, on = c("ontology", "term_id"), nomatch = NULL]
      ex <- kc[, .(p = go_phyper_sum(sum(k), as.integer(K), as.integer(N), as.integer(n))), by = .(ontology, term_id)]
      out[ex, pvalue := i.p, on = c("ontology", "term_id")]
    }
    out[n_group == 0L, pvalue := 1]
    out[, V := NULL]
  }
  out[, fold := data.table::fifelse(expected > 0, n_hits / expected, NA_real_)]
  out[, padj := stats::p.adjust(pvalue, "BH"), by = ontology]
  out <- out[n_hits >= min_hits]
  hs <- sets[hit][term_id %chin% out$term_id, .(genes = list(gene_id)), by = term_id]
  out[hs, genes := i.genes, on = "term_id"]
  data.table::setcolorder(out, c("ontology", "term_id", "set_size", "n_hits", "n_group", "n_universe", "expected", "fold",
                                 "pvalue", "p_hyper", "padj", "genes"))
  data.table::setorder(out, pvalue)
  out[]
}

#' Inter-gene correlation of every term from a compendium of contrasts
#'
#' For a set of m genes and standardised gene statistics z (genes x contrasts, each gene scaled to mean 0 and
#' variance 1 across contrasts), Var(sum of z over the set) = m + m (m - 1) rho, so
#' rho = (Var(S) / m - 1) / (m - 1). Shrunk towards 0 by n / (n + shrink) and floored at \code{floor}.
#' Correlation across studies mixes shared biology with null correlation, so this is an upper bound (conservative).
#' @param z numeric matrix genes x contrasts (row names gene ids); NA = gene not tested (set to 0 after scaling)
#' @param sets data.table(term_id, gene_id)
#' @param floor,shrink numeric
#' @return data.table(term_id, rho, rho_raw, n_contrasts, m)
#' @export
go_term_correlation <- function(z, sets, floor = 0.01, shrink = 10) {
  z <- z[rowSums(!is.na(z)) >= 3L, , drop = FALSE]
  mu <- rowMeans(z, na.rm = TRUE); sdv <- apply(z, 1, stats::sd, na.rm = TRUE)
  z <- (z - mu) / ifelse(sdv > 0, sdv, 1); z[is.na(z)] <- 0
  s <- unique(sets[gene_id %chin% rownames(z), .(term_id, gene_id)])
  terms <- unique(s$term_id)
  M <- Matrix::sparseMatrix(i = match(s$term_id, terms), j = match(s$gene_id, rownames(z)), x = 1,
                            dims = c(length(terms), nrow(z)))
  S <- as.matrix(M %*% z)
  m <- Matrix::rowSums(M); nc <- ncol(z)
  v <- apply(S, 1, stats::var)
  raw <- ifelse(m > 1, (v / m - 1) / (m - 1), NA_real_)
  w <- nc / (nc + shrink)
  rh <- pmin(0.9, pmax(floor, w * raw)); rh[is.na(rh)] <- floor
  data.table::data.table(term_id = terms, rho = rh, rho_raw = raw, n_contrasts = nc, m = m)
}

#' Per-term inter-gene correlation for one ranked axis
#'
#' rna / ribo / te: the compendium rho of that axis. The rotated axes have no compendium of their own:
#' \code{rot_translational} (Ribo - RNA) takes the TE rho, \code{rot_forwarded} (RNA + Ribo) the larger of the RNA and
#' Ribo rho per term (the forwarded axis carries the transcriptional co-regulation; the TE rho is much smaller and
#' made the forwarded ranked test anti-conservative).
#' @param rho data.table(axis, term_id, rho) or NULL
#' @param ax axis name
#' @return named numeric (term id) or 0.01 when rho is NULL
#' @export
go_axis_rho <- function(rho, ax) {
  if (is.null(rho)) return(0.01)
  if (identical(ax, "rot_forwarded")) {
    x <- rho[axis %chin% c("rna", "ribo"), .(rho = max(rho)), by = term_id]
  } else {
    x <- rho[axis == sub("^rot_.*$", "te", ax)]
  }
  stats::setNames(x$rho, x$term_id)
}

#' Competitive pre-ranked gene set test (CAMERA-PR statistic)
#'
#' Same statistic as \code{limma::cameraPR(statistic, index, inter.gene.cor)}: a two-sample t statistic of
#' the set mean against the rest, with the variance inflated by 1 + (m - 1) * rho for the correlation between
#' genes of a set.
#' @param sets from \code{go_sets}
#' @param stat named numeric, gene statistic (names = gene ids); genes outside the sets' universe are dropped
#' @param rho numeric(1) inter-gene correlation, or a named numeric per term id (missing terms: \code{rho_default})
#' @param rho_default numeric
#' @param n_lead integer, number of leading genes (largest statistic in the set's direction) reported
#' @param lead_p numeric, leading genes are listed for terms with pvalue below this (others: empty)
#' @param lead_min numeric, |stat| of the genes counted as the leading edge (\code{lead_all}, used for clustering)
#' @return data.table(ontology, term_id, set_size, mean_stat, t, direction, rho, pvalue, padj, genes, lead_all)
#' @export
go_rank <- function(sets, stat, rho = 0.01, rho_default = 0.01, n_lead = 10L, lead_p = 0.05, lead_min = 1) {
  stat <- stat[!is.na(stat) & is.finite(stat)]
  uni <- attr(sets, "universe")
  st <- data.table::data.table(gene_id = names(stat), s = as.numeric(stat))
  st <- st[!duplicated(gene_id)]
  out <- list()
  for (o in unique(sets$ontology)) {
    u <- st[gene_id %chin% uni[ontology == o, gene_id]]
    G <- nrow(u); if (G < 3L) next
    meanStat <- mean(u$s); varStat <- stats::var(u$s)
    x <- sets[ontology == o, .(term_id, gene_id)]
    x[, s := u$s[chmatch(gene_id, u$gene_id)]]
    x <- x[!is.na(s)]
    r <- x[, .(set_size = .N, mean_stat = mean(s)), by = term_id]
    r <- r[set_size < G]
    r[, rho := if (length(rho) == 1L && is.null(names(rho))) rho else unname(rho[term_id])]
    r[is.na(rho), rho := rho_default]
    r[, delta := G / (G - set_size) * (mean_stat - meanStat)]
    r[, var_pooled := ((G - 1) * varStat - delta^2 * set_size * (G - set_size) / G) / (G - 2)]
    r[, t := delta / sqrt(var_pooled * ((1 + (set_size - 1) * rho) / set_size + 1 / (G - set_size)))]
    r[, direction := data.table::fifelse(t > 0, "Up", "Down")]
    r[, pvalue := 2 * stats::pt(abs(t), df = G - 2, lower.tail = FALSE)]
    r[, ontology := o]
    out[[o]] <- r
  }
  out <- data.table::rbindlist(out)
  if (!nrow(out)) return(data.table::data.table(ontology = character(), term_id = character(), set_size = integer(),
                                                mean_stat = numeric(), t = numeric(), direction = character(), rho = numeric(),
                                                pvalue = numeric(), padj = numeric(), genes = list(), lead_all = list()))
  out[, padj := stats::p.adjust(pvalue, "BH"), by = ontology]
  # leading genes (largest |stat| in the set's direction), only for terms with pvalue < lead_p
  out[, `:=`(genes = list(character()), lead_all = list(character()))]
  if (any(out$pvalue < lead_p)) {
    lt <- out[pvalue < lead_p, .(term_id, ontology, direction)]
    x <- sets[lt, on = c("term_id", "ontology"), nomatch = NULL][, .(term_id, ontology, gene_id, direction)]
    x[, s := st$s[chmatch(gene_id, st$gene_id)]]
    x <- x[!is.na(s) & ((direction == "Up" & s > 0) | (direction == "Down" & s < 0))]
    x[, s := abs(s)]
    data.table::setorder(x, term_id, -s)
    lg <- x[, .(genes = list(utils::head(gene_id, n_lead)), lead_all = list(gene_id[s >= lead_min])), by = .(term_id, ontology)]
    out[lg, `:=`(genes = i.genes, lead_all = i.lead_all), on = c("term_id", "ontology")]
  }
  out[, c("delta", "var_pooled") := NULL]
  data.table::setcolorder(out, c("ontology", "term_id", "set_size", "mean_stat", "t", "direction", "rho", "pvalue", "padj", "genes"))
  data.table::setorder(out, pvalue)
  out[]
}

#' Redundancy clusters of significant terms
#'
#' Terms are visited by increasing p value; a term joins the cluster of the first representative whose driver
#' genes overlap it by >= \code{threshold} (overlap coefficient |A and B| / min(|A|, |B|)), else it starts a new
#' cluster. Driver genes = the list column \code{members} of \code{res} (ORA: the group genes in the term; ranked:
#' the leading edge) so that terms driven by the same genes (e.g. ribosomal proteins annotated to "muscle
#' contraction") collapse; without it the full in-universe membership and Jaccard are used. Clusters span ontologies.
#' @param res result of \code{go_ora} / \code{go_rank} (one query)
#' @param sets from \code{go_sets}
#' @param padj_max numeric, only terms below are clustered (others get cluster NA)
#' @param threshold numeric similarity threshold
#' @param max_terms integer, at most this many terms (smallest p values) are clustered
#' @param members character or NULL, name of a list column of driver genes
#' @return res with columns cluster (integer) and representative (logical)
#' @export
go_reduce <- function(res, sets, padj_max = 0.05, threshold = 0.5, max_terms = 1000L, members = NULL) {
  res <- data.table::copy(res)
  res[, `:=`(cluster = NA_integer_, representative = FALSE)]
  sig <- res[padj < padj_max]
  if (!nrow(sig)) return(res[])
  data.table::setorder(sig, pvalue)
  sig <- utils::head(sig, max_terms)
  if (!is.null(members) && members %in% names(sig)) {
    mem <- sig[[members]]
    m <- data.table::data.table(i = rep(seq_len(nrow(sig)), lengths(mem)), gene_id = unlist(mem, use.names = FALSE))
    overlap <- TRUE
  } else {
    m <- sets[term_id %chin% sig$term_id, .(term_id, gene_id)]
    m[, i := match(term_id, sig$term_id)]
    overlap <- FALSE
  }
  if (!nrow(m)) { res[term_id %chin% sig$term_id, `:=`(cluster = seq_len(nrow(sig))[match(term_id, sig$term_id)], representative = TRUE)]; return(res[]) }
  gi <- match(m$gene_id, unique(m$gene_id))
  M <- Matrix::sparseMatrix(i = m$i, j = gi, x = 1, dims = c(nrow(sig), max(gi)))
  inter <- as.matrix(Matrix::tcrossprod(M))
  sz <- diag(inter)
  sim <- if (overlap) inter / pmax(1, outer(sz, sz, pmin)) else inter / (outer(sz, sz, "+") - inter)
  cl <- integer(nrow(sig)); reps <- integer()
  for (i in seq_len(nrow(sig))) {
    j <- if (length(reps)) reps[which(sim[i, reps] >= threshold)[1]] else NA_integer_
    if (is.na(j)) { reps <- c(reps, i); cl[i] <- length(reps) } else cl[i] <- cl[j]
  }
  key <- paste(sig$ontology, sig$term_id)
  rk <- paste(res$ontology, res$term_id)
  res[, cluster := cl[match(rk, key)]]
  res[rk %chin% key[reps], representative := TRUE]
  res[]
}

#' Gene groups of one differential contrast (1D per measure, 2D regulation classes and rotated axes)
#'
#' @param results data.table, rows of one contrast_id of a differential results product
#'   (columns measure, id, gene_id, mean, lfc, stat, pvalue, padj, class; optional tx_rank = canonical order)
#' @param alpha numeric FDR threshold, @param min_lfc numeric minimum |lfc| for the 1D groups
#' @return list(groups = data.table(axis, group, gene_id), universe = list(axis -> gene ids),
#'   ranks = list(axis -> named stat), covariate = list(axis -> named expression covariate))
#' @export
go_contrast_groups <- function(results, alpha = 0.05, min_lfc = 0) {
  r <- results[!is.na(gene_id)]
  # one row per gene and measure: the canonical transcript (first in the reference's gene table) when known
  if (!"tx_rank" %in% names(r)) r[, tx_rank := 0L]
  data.table::setorder(r, measure, gene_id, tx_rank, pvalue, na.last = TRUE)
  r <- unique(r, by = c("measure", "gene_id"))
  if (!"mean" %in% names(r)) r[, mean := NA_real_]
  ex <- function(m) { x <- r[measure == m & !is.na(mean)]; stats::setNames(x$mean, x$gene_id) }
  mean_rna <- ex("rna"); mean_ribo <- ex("ribo")
  both <- intersect(names(mean_rna), names(mean_ribo))
  mean_min <- stats::setNames(pmin(mean_rna[both], mean_ribo[both]), both)
  groups <- list(); universe <- list(); ranks <- list(); covariate <- list()
  for (m in intersect(c("rna", "ribo", "te"), unique(r$measure))) {
    x <- r[measure == m & !is.na(padj)]
    if (!nrow(x)) next
    universe[[m]] <- x$gene_id
    ranks[[m]] <- stats::setNames(x$stat, x$gene_id)
    covariate[[m]] <- if (m == "te") mean_min else ex(m)
    groups[[paste(m, "up")]] <- data.table::data.table(axis = m, group = "up", gene_id = x[padj < alpha & lfc > min_lfc, gene_id])
    groups[[paste(m, "down")]] <- data.table::data.table(axis = m, group = "down", gene_id = x[padj < alpha & lfc < -min_lfc, gene_id])
  }
  if (all(c("rna", "ribo") %in% names(ranks))) {
    # rotated RNA x Ribo plane (continuous alternative to classes): forwarded = RNA + Ribo, translational = Ribo - RNA,
    # each measure's statistic scaled to unit MAD first
    g <- intersect(names(ranks$rna), names(ranks$ribo))
    zr <- ranks$rna[g] / stats::mad(ranks$rna[g]); zb <- ranks$ribo[g] / stats::mad(ranks$ribo[g])
    ranks[["rot_forwarded"]] <- (zr + zb) / sqrt(2); ranks[["rot_translational"]] <- (zb - zr) / sqrt(2)
    universe[["rot_forwarded"]] <- universe[["rot_translational"]] <- g
    covariate[["rot_forwarded"]] <- covariate[["rot_translational"]] <- mean_min
  }
  te <- r[measure == "te" & !is.na(class) & !class %chin% c("Not tested")]
  if (nrow(te) && all(c("rna", "ribo") %in% r$measure)) {
    w <- te[, .(gene_id, class, te_lfc = lfc)]
    w[r[measure == "rna"], rna_lfc := i.lfc, on = "gene_id"]
    w[r[measure == "ribo"], ribo_lfc := i.lfc, on = "gene_id"]
    # direction of a class: the measure that defines it (RNA for Forwarded / Intensified / mRNA only,
    # TE for Translation / TE only / Buffered, Ribo for Ribo only)
    w[, dir_lfc := data.table::fcase(class %chin% c("Forwarded", "Intensified", "mRNA only"), rna_lfc,
                                     class %chin% c("Translation", "TE only", "Buffered"), te_lfc,
                                     class == "Ribo only", ribo_lfc, default = NA_real_)]
    w <- w[!is.na(rna_lfc) & !is.na(ribo_lfc)]
    universe[["class"]] <- w$gene_id
    covariate[["class"]] <- mean_min
    cls <- w[class != "No change" & !is.na(dir_lfc)]
    cls[, group := paste(class, data.table::fifelse(dir_lfc > 0, "up", "down"))]
    if (nrow(cls)) groups[["class"]] <- cls[, .(axis = "class", group, gene_id)]
  }
  list(groups = data.table::rbindlist(groups), universe = universe, ranks = ranks, covariate = covariate)
}

#' GO enrichment of every contrast of a stored differential study product
#'
#' @param results data.table, the study's differential results (RiboCrypt <study>.results.fst)
#' @param index data.table, the study's differential index (contrast_id, measure, label, tested, n_cmp, n_ref ...)
#' @param store GO annotation store of the organism
#' @param tx2gene data.table(id = transcript id, gene_id, symbol) of the reference (gene_symbol_tx_table; row order
#'   = canonical first)
#' @param alpha FDR for the gene groups; @param min_lfc minimum |lfc| of 1D groups
#' @param min_group integer, groups with fewer genes are not tested
#' @param min_size,max_size set size limits (ORA); @param max_size_rank upper limit for the ranked test
#' @param keep_padj numeric, store rows with padj below this
#' @param rank logical, run the ranked test per axis
#' @param stratify logical, expression-stratified ORA (default) instead of the plain hypergeometric test
#' @param rho NULL (0.01) or data.table(axis, term_id, rho) from \code{go_term_correlation} per axis
#' @return list(results = data.table, groups = data.table summary per contrast x axis x group)
#' @export
go_enrich_study <- function(results, index, store, tx2gene, alpha = 0.05, min_lfc = 0, min_group = 5L,
                            min_size = 10L, max_size = 1000L, max_size_rank = 2000L, keep_padj = 0.25, rank = TRUE,
                            stratify = TRUE, rho = NULL) {
  res <- data.table::copy(data.table::as.data.table(results))
  t2g <- unique(data.table::as.data.table(tx2gene)[, .(id, gene_id, symbol)], by = "id")
  t2g[, tx_rank := seq_len(.N)]
  res[t2g, `:=`(gene_id = i.gene_id, tx_rank = i.tx_rank), on = "id"]
  sym <- unique(t2g[, .(gene_id, symbol)], by = "gene_id")
  store <- list(gene_go = unique(store$gene_go[, .(term_id, gene_id)]), terms = store$terms)
  store$gene_go[store$terms, ontology := i.ontology, on = "term_id"]
  idx <- data.table::as.data.table(index)
  cids <- unique(idx[(tested) & measure %chin% c("rna", "ribo", "te"), contrast_id])
  out <- list(); summ <- list()
  for (cid in cids) {
    rc <- res[contrast_id == cid]
    matched <- mean(!is.na(rc$gene_id))
    reps <- idx[contrast_id == cid & measure %chin% c("rna", "ribo", "te")]
    min_reps <- if (all(c("n_cmp", "n_ref") %in% names(reps))) suppressWarnings(min(reps$n_cmp, reps$n_ref, na.rm = TRUE)) else NA_integer_
    gr <- go_contrast_groups(rc, alpha = alpha, min_lfc = min_lfc)
    add <- function(ax, g, an, n_group, n_uni, tested, n_tests)
      summ[[length(summ) + 1L]] <<- data.table::data.table(contrast_id = cid, axis = ax, group = g, analysis = an, n_group = n_group,
                                                          n_universe = n_uni, tested = tested, n_tests = n_tests,
                                                          id_matched = round(matched, 4), min_replicates = as.integer(min_reps))
    for (ax in names(gr$universe)) {
      g_ax <- gr$groups[axis == ax]
      if (nrow(g_ax)) {
        sets <- go_sets(store, gr$universe[[ax]], min_size = min_size, max_size = max_size)
        n_terms <- data.table::uniqueN(sets$term_id); n_ann <- data.table::uniqueN(attr(sets, "universe")$gene_id)
        strata <- if (stratify && !is.null(gr$covariate[[ax]])) go_strata(gr$covariate[[ax]]) else NULL
        for (g in unique(g_ax$group)) {
          hits <- intersect(g_ax[group == g, gene_id], attr(sets, "universe")$gene_id)
          ok <- length(hits) >= min_group && nrow(sets) > 0L
          add(ax, g, "ora", length(hits), n_ann, ok, if (ok) n_terms else 0L)
          if (!ok) next
          o <- go_ora(sets, hits, strata = strata)
          o <- go_reduce(o[padj < keep_padj], sets, members = "genes")
          if (nrow(o)) out[[length(out) + 1L]] <- o[, `:=`(contrast_id = cid, axis = ax, group = g, analysis = "ora")]
        }
      }
      if (rank && ax %chin% names(gr$ranks)) {
        sets_r <- go_sets(store, gr$universe[[ax]], min_size = min_size, max_size = max_size_rank)
        if (!nrow(sets_r)) next
        rr <- go_axis_rho(rho, ax)
        rk <- go_rank(sets_r, gr$ranks[[ax]], rho = rr, lead_p = keep_padj)
        n_ann_r <- data.table::uniqueN(attr(sets_r, "universe")$gene_id)
        add(ax, "ranked", "rank", n_ann_r, n_ann_r, TRUE,
            data.table::uniqueN(sets_r$term_id))
        rk <- go_reduce(rk[padj < keep_padj], sets_r, members = "lead_all")
        rk[, lead_all := NULL]
        if (nrow(rk)) out[[length(out) + 1L]] <- rk[, `:=`(contrast_id = cid, axis = ax, group = "ranked", analysis = "rank")]
      }
    }
  }
  r <- data.table::rbindlist(out, fill = TRUE)
  s <- data.table::rbindlist(summ)
  if (nrow(s)) s[, `:=`(n_sig_terms = 0L, n_clusters = 0L)]
  if (nrow(r)) {
    # contrast-wide q: BH over every test of the contrast (all axes, groups, analyses, ontologies); rows with
    # padj >= keep_padj are not stored, which makes this q conservative (never smaller than the exact value)
    tot <- s[, .(n_total = sum(n_tests)), by = contrast_id]
    r[tot, n_total := i.n_total, on = "contrast_id"]
    r[, q_contrast := stats::p.adjust(pvalue, "BH", n = n_total[1]), by = contrast_id]
    r[, n_total := NULL]
    r[store$terms, name := i.name, on = "term_id"]
    # gene ids -> symbols (gene id when no symbol), one vectorised match
    n <- lengths(r$genes); ids <- unlist(r$genes, use.names = FALSE)
    lab <- sym$symbol[match(ids, sym$gene_id)]; miss <- is.na(lab) | lab == ""; lab[miss] <- ids[miss]
    r[, genes := vapply(split(lab, factor(rep(seq_len(.N), n), levels = seq_len(.N))), paste, "", collapse = ",")]
    sig <- r[padj < 0.05, .(n_sig_terms = .N, n_clusters = data.table::uniqueN(cluster)), by = .(contrast_id, axis, group, analysis)]
    s[sig, `:=`(n_sig_terms = i.n_sig_terms, n_clusters = i.n_clusters), on = c("contrast_id", "axis", "group", "analysis")]
    lead <- c("contrast_id", "axis", "group", "analysis", "ontology", "term_id", "name")
    data.table::setcolorder(r, c(lead, setdiff(names(r), lead)))
  }
  list(results = r[], groups = s[])
}
