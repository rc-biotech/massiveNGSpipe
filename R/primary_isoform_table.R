# Standard per-species primary-isoform tier table, stored next to the annotation in references/<org>/.
# One row per transcript with every isoform signal we have (MANE, APPRIS, Ensembl canonical, RefSeq Select, GENCODE
# basic, CCDS, TSL, complete CDS, NCBI curated / discrepancy / model_evidence, isoform-resolved Ribo-seq density), the
# evidence tier of the transcript, its rank inside the gene and the chosen primary isoform.
#
# Tier order (first tier that any candidate of the gene carries decides; ties by the tie-break key):
#   MANE Select > APPRIS principal (lowest PRINCIPAL rank) > Ensembl canonical > RefSeq Select > NCBI curated
#   (BestRefSeq / NM_) > expression (isoform-resolved Ribo-seq density) > longest CDS (coding) / longest tx (non-coding)
# Tie-break key: MANE, Ensembl canonical, NCBI curated, CCDS, lowest TSL, no NCBI discrepancy, complete CDS, NCBI
#   Gnomon model_evidence score, longest CDS, longest transcript, name.
# Why this order (evaluation: open_workspace/claude-megafst/primary_isoform_tiers_20261130/README.md):
#   - MANE first: joint Ensembl/NCBI curation; the human MANE pick beats longest CDS in 91% of Ribo pairs.
#   - APPRIS above Ensembl canonical: on isoform-unique sequence the APPRIS pick has the higher Ribo density in 62-84% of
#     informative pairs in mouse, rat, macaque, cow, pig and fly, and it fills the missing canonical tags in C. elegans
#     and chicken (68-80%). APPRIS is used only with a release-compatible table (zebrafish e104 vs our e108 was 50%, so
#     zebrafish APPRIS labels are stored but not used for the pick).
#   - GENCODE basic, CCDS and TSL exist only in human and mouse, where every gene has Ensembl canonical, so they never
#     decide as tiers; they are tie-breaks.
#   - Annotation tiers come before expression: they are independent of our data and reproducible, while the merged
#     Ribo-seq tracks are pooled over conditions, change as collections grow and do not model mappability.
#     Expression therefore only decides genes without any annotation evidence, before the arbitrary length rule.

#' Default sources for primary-isoform tier tables
#'
#' Built-in registry of species with an external APPRIS table (apprisws.bioinfo.cnio.es), merged with the
#' user registry \code{<references_dir>/primary_isoform_sources.csv} written by
#' \code{\link{register_primary_isoform_species}} (user rows win). Species that are not listed still get a table from
#' the annotation tags (MANE, Ensembl canonical, RefSeq Select, NCBI curated / evidence) and expression.
#' @param references_dir the references root (one folder per organism), default \code{ORFik::config()["ref"]}
#' @return data.table: organism (reference folder name), appris_species, appris_release (APPRIS datafiles directory,
#' e.g. "e108v48", NA = none), use_appris (logical: APPRIS principal decides as a tier; FALSE = labels stored only),
#' note
#' @export
primary_isoform_sources <- function(references_dir = ORFik::config()["ref"]) {
  # Releases closest to our references/<org> Ensembl release (checked 2026-11-30); use_appris from the expression
  # check in primary_isoform_tiers_20261130 (zebrafish e104 vs our e108: 50% of informative Ribo pairs, not used).
  def <- data.table(
    organism = c("homo_sapiens", "mus_musculus", "rattus_norvegicus", "danio_rerio", "bos_taurus", "sus_scrofa",
                 "gallus_gallus", "macaca_mulatta", "drosophila_melanogaster", "caenorhabditis_elegans"),
    appris_release = c("e108v48", "e108v48", "e110v48", "e104v48", "e114v50", "e113v49", "e108v48", "e105v48",
                       "e110v48", "e108v48"),
    use_appris = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    note = c("ours e108", "ours e108", "ours e109", "ours e108; e104 not supported by Ribo (50%), labels only",
             "ours e116, newest APPRIS e114", "ours e113", "ours e109 (GRCg7b)", "ours e113, only APPRIS release e105",
             "ours e109", "ours e108"))
  def[, appris_species := organism]
  setcolorder(def, c("organism", "appris_species", "appris_release", "use_appris", "note"))
  user_file <- file.path(references_dir, "primary_isoform_sources.csv")
  if (file.exists(user_file)) {
    u <- read_primary_isoform_registry(user_file)
    def <- rbind(def[!(organism %in% u$organism)], u[, names(def), with = FALSE])
  }
  setorder(def, organism)[]
}

# User registry csv -> data.table with NA (not "") for missing APPRIS releases
read_primary_isoform_registry <- function(user_file) {
  u <- fread(user_file, colClasses = list(character = c("organism", "appris_species", "appris_release", "note")),
             na.strings = c("", "NA"))
  u[, use_appris := as.logical(use_appris)]
  u[is.na(note), note := ""]
  u[]
}

#' Register (or update) a species for primary-isoform tier tables
#'
#' Upserts one row of the user registry \code{<references_dir>/primary_isoform_sources.csv} (read by
#' \code{\link{primary_isoform_sources}}). Idempotent: the same call twice leaves the same file. A species without
#' APPRIS needs no registration: \code{\link{primary_isoform_table}} works from the annotation alone.
#' @param organism reference folder name, e.g. "rattus_norvegicus"
#' @param appris_release APPRIS datafiles directory (e.g. "e110v48"; see
#' https://apprisws.bioinfo.cnio.es/pub/current_release/datafiles/<species>/), NA for none
#' @param use_appris logical, let APPRIS principal decide as a tier. Set FALSE when the release does not match the
#' annotation well enough (labels are then stored but not used for the pick).
#' @param appris_species species directory name at APPRIS, default \code{organism}
#' @param note free text (why this release, validation)
#' @inheritParams primary_isoform_sources
#' @return the registry (invisible)
#' @export
register_primary_isoform_species <- function(organism, appris_release = NA_character_,
                                             use_appris = !is.na(appris_release), appris_species = organism,
                                             note = "", references_dir = ORFik::config()["ref"]) {
  stopifnot(length(organism) == 1, grepl("^[a-z0-9_.-]+$", organism))
  if (!is.na(appris_release)) stopifnot(grepl("^[a-z]+[0-9]+v[0-9]+$", appris_release),
                                        grepl("^[a-z_]+$", appris_species))
  if (is.na(appris_release) && isTRUE(use_appris)) stop("use_appris = TRUE needs an appris_release")
  stopifnot(dir.exists(references_dir))
  user_file <- file.path(references_dir, "primary_isoform_sources.csv")
  row <- data.table(organism = organism, appris_species = appris_species, appris_release = as.character(appris_release),
                    use_appris = as.logical(use_appris), note = gsub("[\r\n]", " ", note))
  u <- if (file.exists(user_file)) {
    read_primary_isoform_registry(user_file)
  } else row[0]
  u <- rbind(u[organism != row$organism], row)
  setorder(u, organism)
  tmp <- paste0(user_file, ".tmp", Sys.getpid())
  fwrite(u, tmp)
  file.rename(tmp, user_file)
  invisible(primary_isoform_sources(references_dir))
}

#' Download an APPRIS principal-isoform table into the species' reference folder
#'
#' Fetches \code{appris_data.principal.txt} of one APPRIS release into
#' \code{<references_dir>/<organism>/appris/<release>/}, with a SOURCE.txt (URL, sha256, time). The download is
#' treated as untrusted: it goes to a temporary file in the same folder, is size-capped and must parse as the APPRIS
#' format (5 tab-separated columns, transcript IDs, labels PRINCIPAL:1-5 / ALTERNATIVE:1-2 / MINOR) before it is
#' renamed into place. Existing files are kept (idempotent).
#' @param organism reference folder name
#' @param release APPRIS release directory, e.g. "e108v48"
#' @param appris_species species directory at APPRIS, default \code{organism}
#' @param base_url APPRIS datafiles root
#' @param max_bytes size cap of the download
#' @inheritParams primary_isoform_sources
#' @return path of the validated file
#' @export
download_appris_principal <- function(organism, release, appris_species = organism,
                                      references_dir = ORFik::config()["ref"],
                                      base_url = "https://apprisws.bioinfo.cnio.es/pub/current_release/datafiles",
                                      max_bytes = 50e6) {
  stopifnot(grepl("^[a-z0-9_.-]+$", organism), grepl("^[a-z]+[0-9]+v[0-9]+$", release),
            grepl("^[a-z_]+$", appris_species), dir.exists(file.path(references_dir, organism)))
  dir <- file.path(references_dir, organism, "appris", release)
  dest <- file.path(dir, "appris_data.principal.txt")
  if (file.exists(dest)) return(dest)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  url <- paste(base_url, appris_species, release, "appris_data.principal.txt", sep = "/")
  part <- tempfile("appris_", tmpdir = dir, fileext = ".part")
  on.exit(unlink(part), add = TRUE)
  ok <- tryCatch(utils::download.file(url, part, mode = "wb", quiet = TRUE, method = "libcurl"),
                 error = function(e) 1L, warning = function(w) 1L)
  if (!identical(as.integer(ok), 0L) || !file.exists(part)) stop("APPRIS download failed: ", url)
  if (file.size(part) > max_bytes) stop("APPRIS download larger than max_bytes: ", url)
  a <- read_appris_principal(part)                                  # validates the format, errors otherwise
  if (nrow(a) < 100) stop("APPRIS table has fewer than 100 rows: ", url)
  sha <- digest::digest(file = part, algo = "sha256")
  file.rename(part, dest)
  writeLines(c(paste0("url: ", url), paste0("sha256: ", sha), paste0("rows: ", nrow(a)),
               paste0("downloaded_utc: ", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
               "format: APPRIS appris_data.principal.txt (gene name, gene id, transcript id, CCDS, label)"),
             file.path(dir, "SOURCE.txt"))
  dest
}

#' Read an APPRIS principal-isoform table
#'
#' @param file path to \code{appris_data.principal.txt} (columns gene name, gene id, transcript id, CCDS, label;
#' newer human releases add a header line and a MANE column). The file is validated strictly; anything else is an error.
#' @return data.table: id (transcript id as in the file), appris_label (PRINCIPAL:n / ALTERNATIVE:n / MINOR; best per
#' transcript), appris_principal (integer 1-5, NA if not principal)
#' @export
read_appris_principal <- function(file) {
  stopifnot(file.exists(file))
  first <- readLines(file, n = 1)
  header <- length(first) == 1 && startsWith(first, "Gene name\t")
  a <- fread(file, sep = "\t", header = FALSE, skip = as.integer(header), colClasses = "character", fill = TRUE,
             quote = "")
  # human / mouse releases add a 6th column (MANE) and a header line
  if (!ncol(a) %in% 5:6) stop("Not an APPRIS principal table (expected 5 or 6 columns): ", file)
  a <- a[, 1:5]
  setnames(a, c("gene_name", "gene_id", "id", "ccds", "label"))
  if (!all(grepl("^(PRINCIPAL:[1-5]|ALTERNATIVE:[1-2]|MINOR)$", a$label)))
    stop("Unexpected APPRIS labels in ", file)
  if (!all(grepl("^[A-Za-z0-9_.:-]+$", a$id))) stop("Unexpected APPRIS transcript ids in ", file)
  a[, num := suppressWarnings(as.integer(sub("^[A-Z]+:", "", label)))]
  a[is.na(num), num := 0L]
  a[, score := fifelse(startsWith(label, "PRINCIPAL"), 0L, fifelse(startsWith(label, "ALTERNATIVE"), 10L, 20L)) + num]
  setorder(a, id, score)
  a <- a[!duplicated(id)]
  a[, .(id, appris_label = label,
        appris_principal = fifelse(startsWith(label, "PRINCIPAL"), num, NA_integer_))]
}

#' Transcript-level isoform signals from a GTF / GFF3 (transcript lines only)
#'
#' One grep over transcript-like lines. Tags: MANE Select, Ensembl canonical, RefSeq Select, GENCODE basic, CCDS,
#' transcript support level, incomplete CDS (cds_start_NF / cds_end_NF / partial), NCBI curated (BestRefSeq / NM_),
#' NCBI "transcription discrepancy" and a Gnomon model_evidence score (1000 x samples with full intron support + 10 x
#' proteins + 10 x mRNAs + long SRA reads + 0.1 x ESTs).
#' @param annotation_file path to a GTF or GFF3 (optionally .gz)
#' @return data.table: id, mane, ensembl_canonical, refseq_select, gencode_basic, ccds, tsl (1-5, NA none),
#' incomplete, ncbi_curated, ncbi_discrepancy, ncbi_evidence; NULL when no transcript lines are found
#' @export
primary_isoform_signals <- function(annotation_file) {
  stopifnot(length(annotation_file) == 1, file.exists(annotation_file))
  gz <- grepl("\\.gz$", annotation_file)
  re <- paste0("\t(transcript|mRNA|ncRNA|lnc_RNA|tRNA|rRNA|snRNA|snoRNA|miRNA|primary_transcript|misc_RNA|",
               "pseudogenic_transcript)\t")
  lines <- suppressWarnings(system2(if (gz) "zgrep" else "grep", c("-P", shQuote(re), shQuote(annotation_file)),
                                    stdout = TRUE, stderr = FALSE))
  lines <- lines[!startsWith(lines, "#")]
  if (!length(lines)) return(NULL)
  src <- sub("^[^\t]*\t([^\t]*)\t.*", "\\1", lines)
  a <- sub("^([^\t]*\t){8}", "", lines)
  gff <- !grepl('transcript_id "', a[1], fixed = TRUE)
  grab <- function(re) {
    m <- regmatches(a, regexec(re, a)); vapply(m, function(x) if (length(x)) x[2] else NA_character_, "")
  }
  num <- function(re) { v <- suppressWarnings(as.numeric(grab(re))); fifelse(is.na(v), 0, v) }
  id <- if (gff) sub("^(rna-|transcript:|transcript-)", "", grab("(?:^|;)ID=([^;]+)")) else
    grab('transcript_id "([^"]+)"')
  tsl <- suppressWarnings(as.integer(grab('transcript_support_level[ =]"?([0-9])')))
  d <- data.table(id = id,
    mane = grepl("MANE_Select|MANE Select", a), ensembl_canonical = grepl("Ensembl_canonical", a, fixed = TRUE),
    refseq_select = grepl("RefSeq Select", a, fixed = TRUE),
    gencode_basic = grepl('tag "basic"|tag=([^;]*,)?basic', a), ccds = grepl('tag "CCDS"|ccds_id|CCDS:', a),
    tsl = tsl, incomplete = grepl('cds_start_NF|cds_end_NF|partial[ =]"?true', a),
    ncbi_curated = src == "BestRefSeq" | grepl('(transcript_id[ =]"?|ID=rna-)NM_', a),
    ncbi_discrepancy = grepl("transcription discrepancy", a, fixed = TRUE),
    ncbi_evidence = 1e3 * num("including ([0-9]+) samples? with support for all") + 10 * num("([0-9]+) Proteins?") +
      10 * num("([0-9]+) mRNAs?") + num("([0-9]+) long SRA reads?") + 0.1 * num("([0-9]+) ESTs?"))
  d <- d[!is.na(id)]
  d[, .(mane = any(mane), ensembl_canonical = any(ensembl_canonical), refseq_select = any(refseq_select),
        gencode_basic = any(gencode_basic), ccds = any(ccds),
        tsl = if (all(is.na(tsl))) NA_integer_ else min(tsl, na.rm = TRUE), incomplete = any(incomplete),
        ncbi_curated = any(ncbi_curated), ncbi_discrepancy = any(ncbi_discrepancy),
        ncbi_evidence = max(ncbi_evidence)), by = id]
}

#' Isoform-resolved Ribo-seq density per coding transcript
#'
#' For each coding gene the CDS exons of its coding transcripts are cut into disjoint parts; parts shared by all
#' coding transcripts of the gene carry no isoform information and are dropped. A transcript's score is the summed
#' track signal on its remaining (variable) parts divided by their width. A transcript is informative when its
#' variable part is at least \code{min_width} nt and carries at least \code{min_signal}.
#' @param txdb a TxDb (or path to a .db)
#' @param tracks character(2), forward and reverse strand bigWig (e.g. the merged unique-mapper P-site tracks
#' \code{all_merged-<Org>/unique_mappers/bigwig/all_{forward,reverse}.bigWig})
#' @param min_width,min_signal informativeness thresholds (defaults as in the 2026-11-30 coverage check)
#' @return data.table: tx_name, ribo_width (nt of variable CDS part), ribo_signal, ribo_density, ribo_informative
#' @export
primary_isoform_expression <- function(txdb, tracks, min_width = 30, min_signal = 20) {
  if (is.character(txdb)) txdb <- AnnotationDbi::loadDb(txdb)
  stopifnot(length(tracks) == 2, all(file.exists(tracks)))
  cds <- GenomicFeatures::cdsBy(txdb, "tx", use.names = TRUE)
  tx2gene <- suppressMessages(AnnotationDbi::select(txdb, keys = names(cds), keytype = "TXNAME",
                                                    columns = c("TXNAME", "GENEID")))
  tx2gene <- as.data.table(tx2gene)[!duplicated(TXNAME)]
  gene_of <- tx2gene$GENEID[match(names(cds), tx2gene$TXNAME)]
  gene_of[is.na(gene_of)] <- names(cds)[is.na(gene_of)]
  ntx <- table(gene_of)
  multi <- gene_of %in% names(ntx)[ntx >= 2]
  empty <- data.table(tx_name = character(), ribo_width = numeric(), ribo_signal = numeric(),
                      ribo_density = numeric(), ribo_informative = logical())
  if (!any(multi)) return(empty)
  cds <- cds[multi]; gene_of <- gene_of[multi]
  u <- unlist(cds, use.names = FALSE)
  u$tx <- rep(names(cds), lengths(cds)); u$gene <- rep(gene_of, lengths(cds))
  mcols(u) <- mcols(u)[, c("tx", "gene")]
  bins <- unlist(GenomicRanges::disjoin(split(GenomicRanges::granges(u), u$gene)))
  bins$gene <- names(bins); names(bins) <- NULL
  ov <- GenomicRanges::findOverlaps(bins, u, type = "within")
  mem <- unique(data.table(bin = S4Vectors::queryHits(ov), tx = u$tx[S4Vectors::subjectHits(ov)],
                           gene = u$gene[S4Vectors::subjectHits(ov)]))
  mem <- mem[gene == bins$gene[bin]]
  n_in_gene <- data.table(gene = gene_of)[, .(n = .N), by = gene]
  mem[, n_bin := .N, by = bin]
  mem <- merge(mem, n_in_gene, by = "gene")
  var_bins <- sort(unique(mem[n_bin < n]$bin))
  sig <- numeric(length(bins))
  if (length(var_bins)) sig[var_bins] <- primary_isoform_track_sum(bins[var_bins], tracks)
  bd <- data.table(bin = seq_along(bins), w = BiocGenerics::width(bins), s = sig)
  res <- merge(mem[n_bin < n, .(bin, tx)], bd, by = "bin")[, .(ribo_width = sum(w), ribo_signal = sum(s)), by = tx]
  res <- merge(data.table(tx = names(cds)), res, by = "tx", all.x = TRUE)
  res[is.na(ribo_width), `:=`(ribo_width = 0, ribo_signal = 0)]
  res[, ribo_density := fifelse(ribo_width > 0, ribo_signal / ribo_width, NA_real_)]
  res[, ribo_informative := ribo_width >= min_width & ribo_signal >= min_signal]
  setnames(res, "tx", "tx_name")[]
}

# Summed |signal| of a stranded bigWig pair over ranges (strand "+" from tracks[1], "-" from tracks[2])
primary_isoform_track_sum <- function(gr, tracks) {
  s <- numeric(length(gr))
  for (k in 1:2) {
    idx <- which(as.character(BiocGenerics::strand(gr)) == c("+", "-")[k]); if (!length(idx)) next
    b <- gr[idx]; bf <- rtracklayer::BigWigFile(tracks[k])
    keep <- as.character(GenomicRanges::seqnames(b)) %in% GenomeInfoDb::seqnames(GenomeInfoDb::seqinfo(bf))
    b <- b[keep]; idx <- idx[keep]
    if (!length(b)) next
    BiocGenerics::strand(b) <- "*"
    chrs <- as.character(GenomicRanges::seqnames(b))
    for (chr in unique(chrs)) {                                     # one chromosome at a time: bounded memory
      i <- which(chrs == chr)
      rl <- rtracklayer::import(bf, which = GenomicRanges::reduce(b[i]), as = "RleList")[[chr]]
      s[idx[i]] <- IRanges::viewSums(IRanges::Views(abs(rl), IRanges::ranges(b)[i]))
    }
  }
  s
}

# Schema of the stored table (fixed column order); bump PRIMARY_ISOFORM_TABLE_SCHEMA when it changes
PRIMARY_ISOFORM_TABLE_SCHEMA <- 1L
PRIMARY_ISOFORM_TIERS <- c("mane", "appris_principal", "ensembl_canonical", "refseq_select", "ncbi_curated",
                           "expression")
PRIMARY_ISOFORM_TIEBREAK <- c("mane", "ensembl_canonical", "ncbi_curated", "ccds", "tsl", "no_ncbi_discrepancy",
                              "complete_cds", "ncbi_evidence", "cds_len", "tx_len", "tx_name")
PRIMARY_ISOFORM_COLUMNS <- c("gene_id", "tx_name", "coding_gene", "candidate", "tx_len", "cds_len", "n_tx",
                             "mane", "appris_label", "appris_principal", "ensembl_canonical", "refseq_select",
                             "gencode_basic", "ccds", "tsl", "complete_cds", "ncbi_curated", "ncbi_discrepancy",
                             "ncbi_evidence", "ribo_width", "ribo_density", "ribo_informative", "tier", "gene_rank",
                             "primary", "primary_method")

#' Default path of a species' primary-isoform tier table
#' @param organism reference folder name
#' @inheritParams primary_isoform_sources
#' @return character path \code{<references_dir>/<organism>/primary_isoform_tiers.csv}
#' @export
primary_isoform_table_path <- function(organism, references_dir = ORFik::config()["ref"]) {
  file.path(references_dir, organism, "primary_isoform_tiers.csv")
}

#' Build and store the primary-isoform tier table of one species
#'
#' Builds the standard per-transcript table (columns: see Value) from every source available for the species and
#' writes it with a provenance header to \code{\link{primary_isoform_table_path}} (next to the annotation).
#' Sources: the annotation text (GTF / GFF3 tags, see \code{\link{primary_isoform_signals}}), an APPRIS principal
#' table when the species is registered (\code{\link{primary_isoform_sources}}; downloaded into
#' \code{<org>/appris/<release>/} by \code{\link{download_appris_principal}}) and isoform-resolved Ribo-seq density from
#' the merged unique-mapper P-site tracks of the organism collection when they exist
#' (\code{\link{primary_isoform_expression}}).
#'
#' Tier order (the first tier that any candidate of a gene carries decides; coding genes only consider CDS-bearing
#' transcripts): MANE Select > APPRIS principal (lowest PRINCIPAL rank; only with \code{use_appris}) > Ensembl canonical
#' > RefSeq Select > NCBI curated (BestRefSeq / NM_) > expression (highest informative Ribo density) > longest CDS
#' (coding) / longest transcript (non-coding). Ties: MANE, Ensembl canonical, NCBI curated, CCDS, lowest TSL, no NCBI
#' discrepancy, complete CDS, NCBI model_evidence, longest CDS, longest transcript, name. GENCODE basic is stored but
#' not used (it never decides: it only exists where Ensembl canonical covers every gene).
#'
#' Idempotent: the header holds a fingerprint of all inputs; when the stored table has the same fingerprint it is read
#' and returned without recomputation. A different fingerprint (new annotation, APPRIS release, tracks or schema) is an
#' error unless \code{overwrite = TRUE}, so a stored table never changes silently. The existing
#' \code{primary_isoforms.csv} (\code{\link{primary_isoforms}}) is not touched.
#' @param organism reference folder name, e.g. "mus_musculus"
#' @param annotation path to the GTF / GFF3 (its TxDb is \code{<annotation>.db}); default: the "gtf" entry of
#' \code{<references_dir>/<organism>/outputs.rds}
#' @param appris "auto" (registry; download if missing), NULL (none), or a path to an appris_data.principal.txt
#' @param use_appris logical, APPRIS decides as a tier; default from the registry (TRUE for a user-given path)
#' @param expression_tracks "auto" (merged unique-mapper Ribo P-site bigWigs of the collection
#' \code{all_merged-<Org>} under \code{processed_dir}, if present), NULL (none) or character(2) forward / reverse bigWig
#' @param processed_dir processed data root, default \code{ORFik::config()["bam"]}
#' @param out_file output path, default \code{\link{primary_isoform_table_path}}
#' @param write logical, write \code{out_file} (FALSE: only return)
#' @param overwrite logical, replace a stored table whose fingerprint differs
#' @inheritParams primary_isoform_sources
#' @return data.table (invisible when written), one row per transcript: gene_id, tx_name, coding_gene, candidate
#' (considered for the pick), tx_len, cds_len, n_tx, mane, appris_label, appris_principal, ensembl_canonical,
#' refseq_select, gencode_basic, ccds, tsl, complete_cds, ncbi_curated, ncbi_discrepancy, ncbi_evidence, ribo_width,
#' ribo_density, ribo_informative, tier (best evidence tier of the transcript, "none" if none), gene_rank (1 = primary;
#' NA for non-candidates), primary, primary_method (tier that decided the gene, or longest_cds / longest_tx).
#' Attribute "provenance": the header as a named character vector.
#' @export
#' @examples
#' \dontrun{
#' primary_isoform_table("mus_musculus")
#' tab <- read_primary_isoform_table("mus_musculus")
#' tab[primary == TRUE, .N, by = primary_method]
#' # a new species with APPRIS:
#' register_primary_isoform_species("rattus_norvegicus", "e110v48", note = "ours e109")
#' }
primary_isoform_table <- function(organism, annotation = NULL, appris = "auto", use_appris = NULL,
                                  expression_tracks = "auto", references_dir = ORFik::config()["ref"],
                                  processed_dir = ORFik::config()["bam"],
                                  out_file = primary_isoform_table_path(organism, references_dir),
                                  write = TRUE, overwrite = FALSE) {
  stopifnot(length(organism) == 1, grepl("^[a-z0-9_.-]+$", organism))
  references_dir <- path.expand(references_dir); processed_dir <- path.expand(processed_dir)
  org_dir <- file.path(references_dir, organism)
  if (is.null(annotation)) {
    out <- file.path(org_dir, "outputs.rds")
    if (!file.exists(out)) stop("No annotation given and no ", out)
    annotation <- file.path(org_dir, basename(readRDS(out)[["gtf"]]))   # rebase: outputs.rds holds container paths
  }
  if (!file.exists(annotation)) stop("Annotation not found: ", annotation)
  db <- paste0(annotation, ".db")
  if (!file.exists(db)) stop("TxDb not found: ", db)
  # Sources
  org_name <- organism
  src <- primary_isoform_sources(references_dir)[organism == org_name]
  appris_file <- NULL; appris_release <- NA_character_; appris_url <- NA_character_
  if (identical(appris, "auto")) {
    if (nrow(src) && !is.na(src$appris_release)) {
      appris_release <- src$appris_release
      appris_file <- download_appris_principal(organism, appris_release, src$appris_species, references_dir)
      if (is.null(use_appris)) use_appris <- isTRUE(src$use_appris)
    }
  } else if (!is.null(appris)) {
    stopifnot(is.character(appris), file.exists(appris)); appris_file <- appris
    if (is.null(use_appris)) use_appris <- TRUE
  }
  if (is.null(use_appris)) use_appris <- FALSE
  if (!is.null(appris_file)) {
    sf <- file.path(dirname(appris_file), "SOURCE.txt")
    if (file.exists(sf)) appris_url <- sub("^url: ", "", grep("^url: ", readLines(sf), value = TRUE)[1])
  }
  if (identical(expression_tracks, "auto")) {
    org_cap <- paste0(toupper(substr(organism, 1, 1)), substr(organism, 2, nchar(organism)))
    expression_tracks <- file.path(processed_dir, paste0("all_merged-", org_cap), "unique_mappers", "bigwig",
                                   c("all_forward.bigWig", "all_reverse.bigWig"))
    if (!all(file.exists(expression_tracks))) expression_tracks <- NULL
  }
  if (!is.null(expression_tracks)) stopifnot(length(expression_tracks) == 2, all(file.exists(expression_tracks)))
  # Fingerprint of everything that determines the table
  finfo <- function(f) if (is.null(f)) "none" else
    paste(basename(f), file.size(f), format(file.mtime(f), "%Y-%m-%dT%H:%M:%S", tz = "UTC"), collapse = ",")
  appris_sha <- if (is.null(appris_file)) "none" else digest::digest(file = appris_file, algo = "sha256")
  fp_parts <- c(schema = PRIMARY_ISOFORM_TABLE_SCHEMA, tiers = paste(PRIMARY_ISOFORM_TIERS, collapse = ">"),
                tiebreak = paste(PRIMARY_ISOFORM_TIEBREAK, collapse = ","), annotation = finfo(annotation),
                txdb = finfo(db), appris = appris_sha, use_appris = use_appris, expression = finfo(expression_tracks))
  fingerprint <- digest::digest(paste(names(fp_parts), fp_parts, sep = "=", collapse = ";"), algo = "md5")
  if (write && file.exists(out_file)) {
    old <- read_primary_isoform_table(out_file)
    if (identical(unname(attr(old, "provenance")["fingerprint"]), fingerprint)) return(invisible(old))
    if (!overwrite) stop("Stored table ", out_file, " was built from other inputs; use overwrite = TRUE to replace it")
  }
  # Transcript table + signals
  tx <- primary_isoform_tx_table(db)$tx
  key <- sub("\\.[0-9]+$", "", tx$tx_name)
  sig <- primary_isoform_signals(annotation)
  flags <- c("mane", "ensembl_canonical", "refseq_select", "gencode_basic", "ccds", "incomplete", "ncbi_curated",
             "ncbi_discrepancy")
  for (f in flags) set(tx, j = f, value = FALSE)
  tx[, `:=`(tsl = NA_integer_, ncbi_evidence = 0)]
  if (!is.null(sig) && nrow(sig)) {
    m <- match(tx$tx_name, sig$id); m2 <- match(key, sub("\\.[0-9]+$", "", sig$id)); m[is.na(m)] <- m2[is.na(m)]
    ok <- which(!is.na(m))
    for (f in c(flags, "tsl", "ncbi_evidence")) set(tx, ok, f, sig[[f]][m[ok]])
  }
  tx[, `:=`(appris_label = NA_character_, appris_principal = NA_integer_)]
  if (!is.null(appris_file)) {
    ap <- read_appris_principal(appris_file)
    m <- match(tx$tx_name, ap$id)                                   # exact id first, then without version suffix
    ap_key <- sub("\\.[0-9]+$", "", ap$id)
    ap_key[ap_key %in% ap_key[duplicated(ap_key)]] <- NA            # ambiguous after stripping (e.g. worm .1/.2)
    m2 <- match(key, ap_key); m[is.na(m)] <- m2[is.na(m)]
    tx[, `:=`(appris_label = ap$appris_label[m], appris_principal = ap$appris_principal[m])]
  }
  tx[, `:=`(ribo_width = NA_real_, ribo_density = NA_real_, ribo_informative = NA)]
  if (!is.null(expression_tracks)) {
    ex <- primary_isoform_expression(db, expression_tracks)
    m <- match(tx$tx_name, ex$tx_name)
    tx[, `:=`(ribo_width = ex$ribo_width[m], ribo_density = ex$ribo_density[m], ribo_informative = ex$ribo_informative[m])]
  }
  res <- primary_isoform_rank(tx, use_appris = use_appris)
  prov <- c(schema = as.character(PRIMARY_ISOFORM_TABLE_SCHEMA), organism = organism,
            created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            generator = paste0("massiveNGSpipe::primary_isoform_table ", utils::packageVersion("massiveNGSpipe")),
            tier_order = paste(c(PRIMARY_ISOFORM_TIERS, "longest_cds|longest_tx"), collapse = " > "),
            tiebreak = paste(PRIMARY_ISOFORM_TIEBREAK, collapse = ", "),
            annotation = finfo(annotation), txdb = finfo(db),
            appris = if (is.null(appris_file)) "none" else
              paste0(appris_release, " ", appris_url, " sha256=", appris_sha),
            use_appris = as.character(use_appris),
            expression = if (is.null(expression_tracks)) "none" else
              paste("Ribo-seq unique-mapper P-sites, variable CDS parts:", paste(expression_tracks, collapse = ", "),
                    "|", finfo(expression_tracks)),
            genes = as.character(uniqueN(res$gene_id)), transcripts = as.character(nrow(res)),
            fingerprint = fingerprint)
  setattr(res, "provenance", prov)
  if (write) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(out_file, ".tmp", Sys.getpid())
    writeLines(paste0("# ", names(prov), ": ", prov), tmp)
    fwrite(res, tmp, append = TRUE, col.names = TRUE)
    file.rename(tmp, out_file)
    return(invisible(res))
  }
  res
}

# Rank transcripts inside genes by tier, then tie-break; adds candidate, tier, gene_rank, primary, primary_method
primary_isoform_rank <- function(tx, use_appris = TRUE) {
  tx <- copy(as.data.table(tx))
  tx[, n_tx := .N, by = gene_id]
  tx[, coding_gene := any(cds_len > 0), by = gene_id]
  tx[, candidate := !coding_gene | cds_len > 0]
  tx[, complete_cds := !incomplete]
  tx[, no_ncbi_discrepancy := !ncbi_discrepancy]
  tx[, row := .I]
  cand <- tx[candidate == TRUE]
  # tier membership per transcript (rank tiers: best value inside the gene's candidates)
  tier_hit <- list(
    mane = cand$mane, ensembl_canonical = cand$ensembl_canonical, refseq_select = cand$refseq_select,
    ncbi_curated = cand$ncbi_curated,
    appris_principal = if (use_appris) {
      b <- cand[, .(b = suppressWarnings(min(as.numeric(appris_principal), na.rm = TRUE))), by = gene_id]
      !is.na(cand$appris_principal) & cand$appris_principal == b$b[match(cand$gene_id, b$gene_id)]
    } else rep(FALSE, nrow(cand)),
    expression = {
      d <- fifelse(cand$ribo_informative %in% TRUE, cand$ribo_density, NA_real_)
      b <- data.table(g = cand$gene_id, d = d)[, .(b = suppressWarnings(max(as.numeric(d), na.rm = TRUE))), by = g]
      !is.na(d) & d == b$b[match(cand$gene_id, b$g)] & d > 0
    })
  tier_idx <- rep(length(PRIMARY_ISOFORM_TIERS) + 1L, nrow(cand))
  for (i in rev(seq_along(PRIMARY_ISOFORM_TIERS))) tier_idx[tier_hit[[PRIMARY_ISOFORM_TIERS[i]]]] <- i
  cand[, tier_idx := tier_idx]
  cand[, tsl_key := fifelse(is.na(tsl), 6L, tsl)]
  keys <- c("gene_id", "tier_idx", sub("^tsl$", "tsl_key", PRIMARY_ISOFORM_TIEBREAK))
  ord <- c(1L, 1L, ifelse(PRIMARY_ISOFORM_TIEBREAK %in% c("tsl", "tx_name"), 1L, -1L))
  setorderv(cand, keys, ord)
  cand[, gene_rank := seq_len(.N), by = gene_id]
  cand[, primary_method := {
    t <- tier_idx[1]
    if (t <= length(PRIMARY_ISOFORM_TIERS)) PRIMARY_ISOFORM_TIERS[t] else if (coding_gene[1]) "longest_cds" else
      "longest_tx"
  }, by = gene_id]
  tx[, `:=`(tier = "none", gene_rank = NA_integer_, primary_method = NA_character_)]
  tier_name <- c(PRIMARY_ISOFORM_TIERS, "none")[cand$tier_idx]
  set(tx, cand$row, "tier", tier_name)
  set(tx, cand$row, "gene_rank", cand$gene_rank)
  tx[, primary_method := cand$primary_method[match(gene_id, cand$gene_id)]]
  tx[, primary := gene_rank %in% 1L]
  stopifnot(!anyDuplicated(tx[primary == TRUE]$gene_id), uniqueN(tx[primary == TRUE]$gene_id) == uniqueN(tx$gene_id))
  for (f in setdiff(PRIMARY_ISOFORM_COLUMNS, names(tx))) set(tx, j = f, value = NA)
  res <- tx[, PRIMARY_ISOFORM_COLUMNS, with = FALSE]
  setorder(res, gene_id, gene_rank, tx_name, na.last = TRUE)
  res[]
}

#' Read a stored primary-isoform tier table
#' @param x organism (reference folder name) or path to the table
#' @inheritParams primary_isoform_sources
#' @param primary_only logical, return only the primary isoform rows (one per gene)
#' @return data.table (schema of \code{\link{primary_isoform_table}}) with attribute "provenance"
#' @export
read_primary_isoform_table <- function(x, references_dir = ORFik::config()["ref"], primary_only = FALSE) {
  file <- if (file.exists(x)) x else primary_isoform_table_path(x, references_dir)
  if (!file.exists(file)) stop("No primary-isoform tier table: ", file)
  con <- file(file, "r"); on.exit(close(con))
  head <- character()
  repeat { l <- readLines(con, n = 1); if (!length(l) || !startsWith(l, "# ")) break; head <- c(head, l) }
  prov <- setNames(sub("^# [^:]+: ", "", head), sub("^# ([^:]+): .*", "\\1", head))
  if (!identical(unname(prov["schema"]), as.character(PRIMARY_ISOFORM_TABLE_SCHEMA)))
    warning("Table schema ", prov["schema"], " differs from this package's ", PRIMARY_ISOFORM_TABLE_SCHEMA)
  tab <- fread(file, skip = length(head), colClasses = list(character = c("gene_id", "tx_name", "appris_label")))
  if (primary_only) tab <- tab[primary == TRUE]
  setattr(tab, "provenance", prov)
  tab[]
}

#' Primary isoform per gene of one species, from the tier table with a fallback
#'
#' The set used to subset isoform-level outputs (translon tables, tracks) to one transcript per gene. Reads the
#' tier table \code{<references_dir>/<organism>/primary_isoform_tiers.csv} (\code{\link{read_primary_isoform_table}},
#' primary rows only) and, when a species has no tier table yet and \code{fallback = TRUE}, the older
#' \code{primary_isoforms.csv} next to it (\code{\link{primary_isoforms}} cache format).
#' @param organism reference folder name (e.g. "mus_musculus")
#' @inheritParams primary_isoform_sources
#' @param fallback logical, use \code{primary_isoforms.csv} when there is no tier table (default TRUE)
#' @return data.table, one row per gene: gene_id, tx_name, method (evidence that decided the gene), source
#' ("tiers" or "primary_isoforms_csv"); attribute "file" is the table read, "provenance" the tier table header.
#' @export
#' @examples
#' \dontrun{
#' prim <- primary_isoform_set("mus_musculus")
#' s <- subset_primary_isoforms(translons, prim, grl)
#' }
primary_isoform_set <- function(organism, references_dir = ORFik::config()["ref"], fallback = TRUE) {
  tiers <- primary_isoform_table_path(organism, references_dir)
  if (file.exists(tiers)) {
    tab <- read_primary_isoform_table(tiers, primary_only = TRUE)
    res <- tab[, .(gene_id, tx_name, method = primary_method, source = "tiers")]
    prov <- attr(tab, "provenance")
    file <- tiers
  } else {
    old <- file.path(references_dir, organism, "primary_isoforms.csv")
    if (!fallback || !file.exists(old)) stop("No primary-isoform table for ", organism, ": ", tiers,
                                             if (fallback) paste0(" or ", old))
    tab <- fread(old, colClasses = list(character = c("gene_id", "tx_name")))
    stopifnot(all(c("gene_id", "tx_name", "method") %in% names(tab)))
    res <- tab[, .(gene_id, tx_name, method, source = "primary_isoforms_csv")]
    prov <- NULL
    file <- old
  }
  stopifnot(!anyDuplicated(res$gene_id))
  setattr(res, "file", file)
  if (!is.null(prov)) setattr(res, "provenance", prov)
  res[]
}
