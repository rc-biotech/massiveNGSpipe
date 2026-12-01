# Per-compartment P-shifting for mixed libraries (t1130-27, 2026-12-01).
# A mitoribosome IP library can still hold a large share of cytosolic footprints (PRJNA924679 MitoIP: 60-80% of reads
# outside chrM). Mito mode (R/pshift_mito.R) shifts the whole library with offsets measured on mitochondrial CDSs, so
# nuclear reads of lengths whose mito and cytosolic offsets differ (28 nt: -11 vs -12) land out of frame.
# Mechanism (opt-in, per library): <pshifted>/compartment_shifts.rds, a list named by raw OFST path, each entry
# list(nuclear = data.frame(fraction, offsets_start), organelle_seqlevels = character, reason, staged). The organelle
# offsets stay the ordinary shifting_table.rds entry (mito mode), so the provenance binding is unchanged; after the
# native shift, libraries with an entry are rewritten: organelle-contig reads with the table entry, all other reads
# with the entry's nuclear table. Libraries without an entry are untouched.

#' Contig names treated as organelle (mitochondrial) genomes
#' @noRd
organelle_seqlevel_names <- function() c("MT", "chrM", "M", "Mt", "mitochondrion", "Mito", "chrMT", "mitochondrion_genome")

#' Shift footprints with separate offset tables for organelle and nuclear contigs
#'
#' @param footprints GAlignments/GRanges of unshifted reads (raw OFST import)
#' @param shifts data.frame(fraction, offsets_start) for reads on all other (nuclear) contigs
#' @param organelle_shifts data.frame(fraction, offsets_start) for reads on \code{organelle_seqlevels}
#' @param organelle_seqlevels character, contigs shifted with \code{organelle_shifts}
#' @param sort logical, sort the result
#' @return GRanges of P-sites (width 1, \code{size} = read length, score kept), as \code{ORFik::shiftFootprints()}
#' @noRd
shift_footprints_by_compartment <- function(footprints, shifts, organelle_shifts,
                                            organelle_seqlevels = organelle_seqlevel_names(), sort = TRUE) {
  is_org <- as.character(GenomicRanges::seqnames(footprints)) %in% organelle_seqlevels
  parts <- list()
  if (any(!is_org) && nrow(shifts)) parts$nuclear <- ORFik::shiftFootprints(footprints[!is_org], shifts, sort = FALSE)
  if (any(is_org) && nrow(organelle_shifts))
    parts$organelle <- ORFik::shiftFootprints(footprints[is_org], organelle_shifts, sort = FALSE)
  if (!length(parts)) stop("No reads left to shift in either compartment")
  shifted <- if (length(parts) == 1L) parts[[1]] else suppressWarnings(c(parts[[1]], parts[[2]]))
  shifted <- GenomeInfoDb::sortSeqlevels(shifted)
  if (sort) shifted <- BiocGenerics::sort(shifted)
  shifted
}

#' Offsets per read length from a frame table, constrained to an anchor offset +- 1 nt
#'
#' @param ft data.table(len, reads, best_frame, frame_frac) of 5' ends on CDS bodies (as \code{mito_frame_table()})
#' @param anchor data.frame(fraction, offsets_start): the lengths to shift (lengths without an anchor use -12 +- 1)
#' @param add_lengths logical, also return callable lengths that have no anchor (default FALSE: never add lengths)
#' @return data.table(fraction, offsets_start, method): "frame" where the length passes the frame test
#' (offset whose residue puts the best frame on codon position 1), else "anchor" (the anchor kept)
#' @noRd
compartment_offsets_from_frames <- function(ft, anchor, min_reads = 1000, min_frame_frac = 0.42, add_lengths = FALSE) {
  anchor <- data.table::as.data.table(anchor)[, .(fraction = as.integer(fraction), offsets_start = as.integer(offsets_start))]
  lens <- sort(unique(c(anchor$fraction, if (add_lengths) ft[reads >= min_reads & frame_frac >= min_frame_frac]$len)))
  out <- lapply(lens, function(L) {
    a <- anchor[fraction == L]$offsets_start
    f <- ft[len == L & reads >= min_reads & frame_frac >= min_frame_frac]
    if (!nrow(f)) return(data.table::data.table(fraction = L, offsets_start = a, method = "anchor"))
    centre <- if (length(a)) -a else 12L
    cand <- (centre - 1L):(centre + 1L)
    off <- cand[((f$best_frame + cand) %% 3L) == 0L]
    data.table::data.table(fraction = L, offsets_start = -as.integer(off), method = "frame")
  })
  res <- data.table::rbindlist(out)
  if (!nrow(res)) return(data.table::data.table(fraction = integer(), offsets_start = integer(), method = character()))
  res[offsets_start < 0 & -offsets_start < fraction]
}

#' Path of the per-compartment table of a mapper branch
#' @noRd
pshift_compartment_path <- function(df) file.path(dirname(pshifted_filepath(df[1, ])), "compartment_shifts.rds")

#' Stage per-compartment shifting for libraries (nuclear tables; organelle offsets stay in shifting_table.rds)
#'
#' @param df ORFik experiment at the intended uniqueMappers() setting
#' @param nuclear named list (raw OFST paths of \code{df}) of data.frame(fraction, offsets_start)
#' @return invisible path of the compartment table
#' @noRd
pshift_stage_compartments <- function(df, nuclear, organelle_seqlevels = organelle_seqlevel_names(), reason = "") {
  raw <- ofst_filepath(df)
  if (is.null(names(nuclear)) || !all(names(nuclear) %in% raw)) stop("Nuclear offset keys do not match this mapper branch")
  path <- pshift_compartment_path(df)
  tab <- if (file.exists(path)) readRDS(path) else list()
  for (k in names(nuclear))
    tab[[k]] <- list(nuclear = pshift_canonical_offsets(nuclear[[k]]), organelle_seqlevels = organelle_seqlevels,
                     reason = reason, staged = Sys.time())
  pshift_atomic_record(tab, path)
  invisible(path)
}

#' Remove per-compartment entries (libraries go back to one table per library)
#' @noRd
pshift_unstage_compartments <- function(df) {
  path <- pshift_compartment_path(df)
  if (!file.exists(path)) return(invisible(NULL))
  tab <- readRDS(path); tab[ofst_filepath(df)] <- NULL
  if (length(tab)) pshift_atomic_record(tab, path) else unlink(path)
  invisible(path)
}

#' Rewrite the P-site files of libraries that have a per-compartment entry
#'
#' Organelle reads use the library's shifting_table.rds entry, other reads the staged nuclear table. Call after the
#' native shift and before \code{pshift_record_applied_offsets()}. No-op for libraries without an entry.
#' @return invisible character, raw OFST paths rewritten
#' @noRd
pshift_apply_compartments <- function(df) {
  path <- pshift_compartment_path(df)
  if (!file.exists(path)) return(invisible(character()))
  comp <- readRDS(path)
  keys <- normalizePath(names(comp), mustWork = FALSE)
  table_path <- file.path(dirname(pshifted_filepath(df[1, ])), "shifting_table.rds")
  index <- pshift_table_index(table_path)
  done <- character()
  for (i in seq_len(nrow(df))) {
    raw <- ofst_filepath(df[i, ])
    hit <- which(keys == normalizePath(raw, mustWork = FALSE))
    if (length(hit) != 1L) next
    entry <- comp[[hit]]
    organelle <- pshift_table_entry(raw, table_path, index = index)
    if (is.null(organelle)) stop("Compartment shifting needs a shifting_table.rds entry (organelle offsets): ", raw)
    reads <- ORFik::fimport(raw)
    shifted <- shift_footprints_by_compartment(reads, entry$nuclear, organelle, entry$organelle_seqlevels)
    out <- pshifted_filepath(df[i, ])
    ORFik::export.ofst(ORFik::convertToOneBasedRanges(shifted, addScoreColumn = TRUE, addSizeColumn = TRUE), out)
    message("- compartment P-shift ", basename(raw), ": organelle ", paste0(organelle$fraction, ":", organelle$offsets_start, collapse = " "),
            " | nuclear ", paste0(entry$nuclear$fraction, ":", entry$nuclear$offsets_start, collapse = " "))
    done <- c(done, raw)
  }
  invisible(done)
}
