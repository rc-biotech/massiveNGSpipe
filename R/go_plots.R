# Figures of the GO enrichment product (feat/go-enrichment-20261216).
# Colours: sequential blue for -log10 FDR, diverging blue (down) / gray / red (up) for signed scores.

go_plot_wrap <- function(x, width = 48) {
  x <- ifelse(nchar(x) > width + 12, paste0(substr(x, 1, width + 10), "..."), x)
  vapply(strwrap_safe(x, width), paste, "", collapse = "\n")
}
strwrap_safe <- function(x, width) lapply(x, function(s) strwrap(s, width = width))

#' Dot plot of one enrichment query
#'
#' Representative terms (one per redundancy cluster) of one contrast x axis x group, ordered by FDR. x = fold
#' enrichment (over-representation) or the CAMERA t statistic (ranked), size = genes in the group and term,
#' colour = -log10 FDR. The label carries the ontology and the number of collapsed similar terms.
#' @param res the \code{results} table of \code{go_enrich_study} (or a subset)
#' @param contrast,axis,group,analysis select the query
#' @param n integer, maximum terms
#' @param padj_max numeric FDR cut-off
#' @param title character or NULL
#' @return a ggplot
#' @export
go_plot_dot <- function(res, contrast, axis, group, analysis = "ora", n = 15L, padj_max = 0.05, title = NULL) {
  want_c <- contrast; want_a <- axis; want_g <- group; want_an <- analysis
  r <- res[contrast_id == want_c & axis == want_a & group == want_g & analysis == want_an & padj < padj_max]
  if (!nrow(r)) return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No enriched terms (FDR < 0.05)") +
                         ggplot2::theme_void() + ggplot2::ggtitle(title))
  members <- r[!is.na(cluster), .(n_members = .N), by = cluster]   # clusters span ontologies
  r <- r[(representative)]
  r[members, n_members := i.n_members, on = "cluster"]
  data.table::setorder(r, padj, -set_size)
  ora <- want_an == "ora"
  # ranked: the top terms of both directions (a set shifted down is as informative as one shifted up)
  r <- if (ora) utils::head(r, n) else r[, utils::head(.SD, ceiling(n / 2)), by = direction]
  r[, label := paste0(go_plot_wrap(name), "  [", ontology, "]",
                      data.table::fifelse(n_members > 1L, paste0(" +", n_members - 1L), ""))]
  r[, x := if (ora) fold else t]
  r[, size_v := if (ora) n_hits else set_size]
  if (!ora) data.table::setorder(r, -x)
  r[, label := factor(label, levels = rev(unique(label)))]
  r[, mlog := pmin(-log10(padj), 30)]
  p <- ggplot2::ggplot(r, ggplot2::aes(x = x, y = label)) +
    ggplot2::geom_segment(ggplot2::aes(x = if (ora) 1 else 0, xend = x, yend = label), colour = "#d9d9d9", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(size = size_v, fill = mlog), shape = 21, colour = "white", stroke = 0.6) +
    ggplot2::scale_fill_gradient(low = "#b6d5f8", high = "#0e3d7e", name = expression(-log[10]~FDR)) +
    ggplot2::scale_size_area(max_size = 7, name = if (ora) "genes" else "set size") +
    ggplot2::guides(size = ggplot2::guide_legend(override.aes = list(fill = "#6aabf1", colour = "#6aabf1"))) +
    ggplot2::labs(x = if (ora) "fold enrichment (observed / expected)" else "CAMERA t (set vs rest)", y = NULL, title = title) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 10, face = "bold"), plot.title.position = "plot",
                   axis.text.y = ggplot2::element_text(size = 8, lineheight = 0.85, colour = "#191919"))
  if (ora) p <- p + ggplot2::geom_vline(xintercept = 1, colour = "#9c9c9c", linewidth = 0.3)
  else p <- p + ggplot2::geom_vline(xintercept = 0, colour = "#9c9c9c", linewidth = 0.3)
  p
}

#' Order of the gene groups (columns) in the group comparison heatmap
#' @keywords internal
go_group_levels <- function() {
  one <- as.vector(t(outer(c("RNA", "Ribo", "TE"), c("up", "down"), paste)))
  cls <- c("Forwarded (RNA", "Intensified (RNA", "Translation (TE", "Buffered (TE", "mRNA only (RNA", "Ribo only (Ribo", "TE only (TE")
  c(one, as.vector(t(outer(cls, c("up)", "down)"), paste))), paste(c("RNA", "Ribo", "TE"), "ranked"),
    "RNA+Ribo rotated ranked", "Ribo-RNA rotated ranked")
}

# Display name of a group column: axis names in capitals; a class says which measure gives its direction
# (Buffered up = TE up while RNA goes down)
go_group_label <- function(axis, group) {
  ax <- c(rna = "RNA", ribo = "Ribo", te = "TE", rot_forwarded = "RNA+Ribo rotated", rot_translational = "Ribo-RNA rotated")
  cls <- c(Forwarded = "RNA", Intensified = "RNA", `mRNA only` = "RNA", Translation = "TE", `TE only` = "TE", Buffered = "TE", `Ribo only` = "Ribo")
  out <- paste(ifelse(is.na(ax[axis]), axis, ax[axis]), group)
  ic <- axis == "class"
  if (any(ic)) {
    k <- sub(" (up|down)$", "", group[ic]); d <- sub("^.* ", "", group[ic])
    out[ic] <- paste0(k, " (", ifelse(is.na(cls[k]), "", paste0(cls[k], " ")), d, ")")
  }
  out
}

#' Term x group heatmap of one contrast (1D axes next to the 2D regulation classes)
#'
#' Rows: the representative terms of the top \code{n_per_group} clusters of every group; columns: groups that
#' have at least one such term. Fill: -log10 FDR signed by the group direction (down groups negative; ranked
#' tests by the set direction); blank = FDR >= 0.25 (not stored).
#' @param res \code{results} of \code{go_enrich_study}
#' @param contrast character contrast_id
#' @param n_per_group integer
#' @param ontologies character
#' @param title character
#' @return a ggplot
#' @export
go_plot_groups <- function(res, contrast, n_per_group = 4L, ontologies = c("BP", "MF", "CC"), title = NULL) {
  want <- contrast
  r <- data.table::copy(res[contrast_id == want & ontology %chin% ontologies])
  r[, column := go_group_label(axis, group)]
  if (!"direction" %in% names(r)) r[, direction := NA_character_]
  r[, sign := data.table::fcase(analysis == "rank", data.table::fifelse(direction == "Up", 1, -1),
                                grepl("down$", group), -1, default = 1)]
  r[, score := sign * pmin(-log10(padj), 20)]
  top <- r[(representative) & padj < 0.05][order(padj)][, utils::head(.SD, n_per_group), by = column]
  # one row per driver-gene cluster across groups (terms carried by the same genes are shown once)
  top <- top[order(padj)][!duplicated(term_id)]
  if (nrow(top) > 1L) {
    gl <- strsplit(top$genes, ",", fixed = TRUE); keep <- logical(nrow(top)); kept <- list()
    for (i in seq_len(nrow(top))) {
      red <- any(vapply(kept, function(h) length(intersect(gl[[i]], h)) / max(1, min(length(gl[[i]]), length(h))) >= 0.5, TRUE))
      if (!red) { keep[i] <- TRUE; kept[[length(kept) + 1L]] <- gl[[i]] }
    }
    top <- top[keep]
  }
  terms <- unique(top$term_id)
  if (!length(terms)) return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::ggtitle(title))
  h <- r[term_id %chin% terms & padj < 0.25]
  lv <- intersect(go_group_levels(), unique(h$column))
  lv <- c(lv, setdiff(unique(h$column), lv))
  h[, column := factor(column, levels = lv)]
  # rows clustered by their signed profile
  m <- data.table::dcast(h, term_id ~ column, value.var = "score", fill = 0, fun.aggregate = function(v) v[which.max(abs(v))])
  mm <- as.matrix(m[, -1]); rownames(mm) <- m$term_id
  ord <- if (nrow(mm) > 2) stats::hclust(stats::dist(mm))$order else seq_len(nrow(mm))
  nm <- unique(r[, .(term_id, name, ontology)], by = "term_id")
  lab <- nm[match(rownames(mm)[ord], term_id), paste0(substr(name, 1, 55), " [", ontology, "]")]
  h[, row := factor(paste0(substr(name, 1, 55), " [", ontology, "]"), levels = rev(unique(lab)))]
  h[, sig := data.table::fifelse(padj < 0.05, "", "·")]
  lim <- max(abs(h$score), 2)
  ggplot2::ggplot(h, ggplot2::aes(x = column, y = row, fill = score)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sig), size = 3, colour = "#666666") +
    ggplot2::scale_fill_gradient2(low = "#1757ac", mid = "#efefef", high = "#c62a2b", midpoint = 0, limits = c(-lim, lim),
                                  name = "signed\n-log10 FDR") +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = NULL, y = NULL, title = title,
                  caption = "red: enriched among up-regulated genes / set shifted up; blue: down. · = 0.05 < FDR < 0.25; blank = not enriched") +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0, size = 8),
                   axis.text.y = ggplot2::element_text(size = 7.5, colour = "#191919"), panel.grid = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 10, face = "bold"), plot.title.position = "plot",
                   plot.caption = ggplot2::element_text(size = 7, colour = "#666666", hjust = 0))
}

#' Links to external enrichment web tools with a gene list prefilled
#'
#' @param genes character, gene ids or symbols of the group (public data only)
#' @param organism_gprofiler g:Profiler organism id (e.g. "hsapiens") or NA
#' @param taxid NCBI taxon id for STRING (species-level or the STRING strain id) or NA
#' @param background character or NULL (g:Profiler custom background is not URL-settable: only noted)
#' @return named character: gprofiler, string (NA when the organism is not supported)
#' @export
go_external_links <- function(genes, organism_gprofiler = NA_character_, taxid = NA_character_) {
  genes <- unique(genes[!is.na(genes) & genes != ""])
  enc <- function(x, sep) utils::URLencode(paste(x, collapse = sep), reserved = TRUE)
  gp <- if (is.na(organism_gprofiler)) NA_character_ else
    paste0("https://biit.cs.ut.ee/gprofiler/gost?organism=", organism_gprofiler, "&query=", enc(genes, "\n"),
           "&ordered=false&all_results=false&no_iea=false&combined=false&measure_underrepresentation=false",
           "&domain_scope=annotated&significance_threshold_method=g_SCS&user_threshold=0.05",
           "&sources=GO:MF,GO:CC,GO:BP,KEGG,REAC,WP")
  st <- if (is.na(taxid)) NA_character_ else
    paste0("https://string-db.org/cgi/network?identifiers=", enc(utils::head(genes, 2000), "\r"), "&species=", taxid)
  c(gprofiler = gp, string = st)
}
