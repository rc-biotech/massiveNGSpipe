# Gene set enrichment on the offline GO store (feat/go-enrichment-20261216).
#
# Tests
#   - go_ora():  over-representation (one-sided hypergeometric) of a gene group against a universe
#                (default universe: the genes tested in that differential contrast and measure).
#   - go_rank(): competitive pre-ranked test on a gene statistic (the CAMERA-PR statistic of limma,
#                Wu & Smyth 2012, re-implemented on data.table; inter-gene correlation default 0.01), two-sided
#                with a direction (Up / Down).
#   - BH within one (contrast, axis, group, analysis, ontology) = one "query", like g:Profiler / clusterProfiler.
#   - go_reduce(): redundancy clusters of significant terms (greedy by p value, Jaccard of the in-universe members,
#                the best term of each cluster is its representative). Organism independent (no IC needed).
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

#' Over-representation test (hypergeometric) of one gene group
#'
#' @param sets from \code{go_sets}
#' @param hits character, gene ids of the group (genes outside the universe are ignored)
#' @param min_hits integer, report terms with at least this many group genes
#' @return data.table(ontology, term_id, set_size, n_hits, n_group, n_universe, expected, fold, pvalue, padj, genes)
#'   (padj = BH within ontology over all tested terms, also those with fewer hits than min_hits)
#' @export
go_ora <- function(sets, hits, min_hits = 2L) {
  uni <- attr(sets, "universe")
  hit <- sets$gene_id %chin% hits
  out <- sets[, .(set_size = .N, n_hits = sum(hit[.I])), by = .(ontology, term_id)]
  nu <- uni[, .(n_universe = .N, n_group = sum(gene_id %chin% hits)), by = ontology]
  out[nu, `:=`(n_universe = i.n_universe, n_group = i.n_group), on = "ontology"]
  out[, expected := set_size * n_group / n_universe]
  out[, fold := data.table::fifelse(expected > 0, n_hits / expected, NA_real_)]
  out[, pvalue := stats::phyper(n_hits - 1L, set_size, n_universe - set_size, n_group, lower.tail = FALSE)]
  out[n_group == 0L, pvalue := 1]
  out[, padj := stats::p.adjust(pvalue, "BH"), by = ontology]
  out <- out[n_hits >= min_hits]
  hs <- sets[hit][term_id %chin% out$term_id, .(genes = list(gene_id)), by = term_id]
  out[hs, genes := i.genes, on = "term_id"]
  data.table::setorder(out, pvalue)
  out[]
}

#' Competitive pre-ranked gene set test (CAMERA-PR statistic)
#'
#' Same statistic as \code{limma::cameraPR(statistic, index, inter.gene.cor)}: a two-sample t statistic of
#' the set mean against the rest, with the variance inflated by 1 + (m - 1) * rho for the correlation between
#' genes of a set.
#' @param sets from \code{go_sets}
#' @param stat named numeric, gene statistic (names = gene ids); genes outside the sets' universe are dropped
#' @param rho numeric, inter-gene correlation
#' @param n_lead integer, number of leading genes (largest statistic in the set's direction) reported
#' @param lead_p numeric, leading genes are listed for terms with pvalue below this (others: empty)
#' @return data.table(ontology, term_id, set_size, mean_stat, t, direction, pvalue, padj, genes)
#' @export
go_rank <- function(sets, stat, rho = 0.01, n_lead = 10L, lead_p = 0.05) {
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
                                                mean_stat = numeric(), t = numeric(), direction = character(),
                                                pvalue = numeric(), padj = numeric(), genes = list()))
  out[, padj := stats::p.adjust(pvalue, "BH"), by = ontology]
  # leading genes (largest |stat| in the set's direction), only for terms with pvalue < lead_p
  out[, genes := list(list(character()))]
  if (any(out$pvalue < lead_p)) {
    lt <- out[pvalue < lead_p, .(term_id, ontology, direction)]
    x <- sets[lt, on = c("term_id", "ontology"), nomatch = NULL][, .(term_id, ontology, gene_id, direction)]
    x[, s := st$s[chmatch(gene_id, st$gene_id)]]
    x <- x[!is.na(s) & ((direction == "Up" & s > 0) | (direction == "Down" & s < 0))]
    data.table::setorder(x, term_id, -s)
    x[direction == "Down", s := -s]
    data.table::setorder(x, term_id, -s)
    lg <- x[, .(genes = list(utils::head(gene_id, n_lead))), by = .(term_id, ontology)]
    out[lg, genes := i.genes, on = c("term_id", "ontology")]
  }
  out[, c("delta", "var_pooled") := NULL]
  data.table::setcolorder(out, c("ontology", "term_id", "set_size", "mean_stat", "t", "direction", "pvalue", "padj", "genes"))
  data.table::setorder(out, pvalue)
  out[]
}

#' Redundancy clusters of significant terms
#'
#' Terms are visited by increasing p value; a term joins the cluster of the first representative whose member
#' set (in-universe genes) has Jaccard similarity >= \code{threshold} with it, else it starts a new cluster.
#' @param res result of \code{go_ora} / \code{go_rank} (one query: one group and ontology or several ontologies)
#' @param sets from \code{go_sets}
#' @param padj_max numeric, only terms below are clustered (others get cluster NA)
#' @param threshold numeric Jaccard threshold
#' @param max_terms integer, at most this many terms (smallest p values) are clustered
#' @return res with columns cluster (integer) and representative (logical)
#' @export
go_reduce <- function(res, sets, padj_max = 0.05, threshold = 0.5, max_terms = 1000L) {
  res <- data.table::copy(res)
  res[, `:=`(cluster = NA_integer_, representative = FALSE)]
  sig <- res[padj < padj_max, .(term_id, ontology, pvalue)]
  if (!nrow(sig)) return(res[])
  data.table::setorder(sig, pvalue)
  sig <- utils::head(sig, max_terms)
  m <- sets[term_id %chin% sig$term_id, .(term_id, gene_id)]
  ti <- match(m$term_id, sig$term_id); gi <- match(m$gene_id, unique(m$gene_id))
  M <- Matrix::sparseMatrix(i = ti, j = gi, x = 1, dims = c(nrow(sig), max(gi)))
  inter <- as.matrix(Matrix::tcrossprod(M))
  sz <- diag(inter)
  jac <- inter / (outer(sz, sz, "+") - inter)
  cl <- integer(nrow(sig)); reps <- integer()
  for (i in seq_len(nrow(sig))) {
    j <- if (length(reps)) reps[which(jac[i, reps] >= threshold)[1]] else NA_integer_
    if (is.na(j)) { reps <- c(reps, i); cl[i] <- length(reps) } else cl[i] <- cl[j]
  }
  sig[, cluster := cl]
  res[sig, cluster := i.cluster, on = "term_id"]
  res[term_id %chin% sig$term_id[reps], representative := TRUE]
  res[]
}

#' Gene groups of one differential contrast (1D per measure, 2D regulation classes)
#'
#' @param results data.table, rows of one contrast_id of a differential results product
#'   (columns measure, id, gene_id, lfc, stat, padj, class)
#' @param alpha numeric FDR threshold, @param min_lfc numeric minimum |lfc| for the 1D groups
#' @return list(groups = data.table(axis, group, gene_id), universe = list(axis -> gene ids),
#'   ranks = list(axis -> named stat))
#' @export
go_contrast_groups <- function(results, alpha = 0.05, min_lfc = 0) {
  r <- results[!is.na(gene_id)]
  # one row per gene and measure (several tx of a gene: keep the smallest p value)
  data.table::setorder(r, measure, gene_id, pvalue, na.last = TRUE)
  r <- unique(r, by = c("measure", "gene_id"))
  groups <- list(); universe <- list(); ranks <- list()
  for (m in intersect(c("rna", "ribo", "te"), unique(r$measure))) {
    x <- r[measure == m & !is.na(padj)]
    if (!nrow(x)) next
    universe[[m]] <- x$gene_id
    ranks[[m]] <- stats::setNames(x$stat, x$gene_id)
    groups[[paste(m, "up")]] <- data.table::data.table(axis = m, group = "up", gene_id = x[padj < alpha & lfc > min_lfc, gene_id])
    groups[[paste(m, "down")]] <- data.table::data.table(axis = m, group = "down", gene_id = x[padj < alpha & lfc < -min_lfc, gene_id])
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
    cls <- w[class != "No change" & !is.na(dir_lfc)]
    cls[, group := paste(class, data.table::fifelse(dir_lfc > 0, "up", "down"))]
    if (nrow(cls)) groups[["class"]] <- cls[, .(axis = "class", group, gene_id)]
  }
  list(groups = data.table::rbindlist(groups), universe = universe, ranks = ranks)
}

#' GO enrichment of every contrast of a stored differential study product
#'
#' @param results data.table, the study's differential results (RiboCrypt <study>.results.fst)
#' @param index data.table, the study's differential index (contrast_id, measure, label, tested ...)
#' @param store GO annotation store of the organism
#' @param tx2gene data.table(id = transcript id, gene_id, symbol) of the reference (gene_symbol_tx_table)
#' @param alpha FDR for the gene groups; @param min_lfc minimum |lfc| of 1D groups
#' @param min_group integer, groups with fewer genes are not tested
#' @param min_size,max_size set size limits; @param keep_padj numeric, store rows with padj below this
#' @param rank logical, run the ranked test per axis
#' @return list(results = data.table, groups = data.table summary per contrast x axis x group)
#' @export
go_enrich_study <- function(results, index, store, tx2gene, alpha = 0.05, min_lfc = 0, min_group = 5L,
                            min_size = 10L, max_size = 500L, keep_padj = 0.25, rank = TRUE) {
  res <- data.table::copy(data.table::as.data.table(results))
  t2g <- unique(data.table::as.data.table(tx2gene)[, .(id, gene_id, symbol)], by = "id")
  res[t2g, `:=`(gene_id = i.gene_id), on = "id"]
  sym <- unique(t2g[, .(gene_id, symbol)], by = "gene_id")
  store <- list(gene_go = unique(store$gene_go[, .(term_id, gene_id)]), terms = store$terms)
  store$gene_go[store$terms, ontology := i.ontology, on = "term_id"]
  cids <- unique(index[(tested) & measure %chin% c("rna", "ribo", "te"), contrast_id])
  out <- list(); summ <- list()
  for (cid in cids) {
    gr <- go_contrast_groups(res[contrast_id == cid], alpha = alpha, min_lfc = min_lfc)
    for (ax in names(gr$universe)) {
      sets <- go_sets(store, gr$universe[[ax]], min_size = min_size, max_size = max_size)
      if (!nrow(sets)) next
      g_ax <- gr$groups[axis == ax]
      n_terms <- data.table::uniqueN(sets$term_id)
      for (g in unique(g_ax$group)) {
        hits <- g_ax[group == g, gene_id]
        summ[[length(summ) + 1L]] <- data.table::data.table(contrast_id = cid, axis = ax, group = g, analysis = "ora",
                                                           n_group = length(hits), n_universe = length(gr$universe[[ax]]),
                                                           tested = length(hits) >= min_group,
                                                           n_tests = if (length(hits) >= min_group) n_terms else 0L)
        if (length(hits) < min_group) next
        o <- go_ora(sets, hits)
        o <- go_reduce(o[padj < keep_padj], sets)
        if (nrow(o)) out[[length(out) + 1L]] <- o[, `:=`(contrast_id = cid, axis = ax, group = g, analysis = "ora")]
      }
      if (rank && ax %chin% names(gr$ranks)) {
        rk <- go_rank(sets, gr$ranks[[ax]], lead_p = keep_padj)
        summ[[length(summ) + 1L]] <- data.table::data.table(contrast_id = cid, axis = ax, group = "ranked", analysis = "rank",
                                                           n_group = length(gr$ranks[[ax]]), n_universe = length(gr$universe[[ax]]),
                                                           tested = TRUE, n_tests = n_terms)
        rk <- go_reduce(rk[padj < keep_padj], sets)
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
