#' Organism name standard (w128, Håkon 2026-12-08)
#'
#' Folder, collection and experiment organism names are a two-word Latin binomial ("Genus species"; ICTV binomials for
#' viruses, e.g. "Betacoronavirus pandemicum"). Strain, variety, serovar and isolate are not part of the name: they belong
#' in the reference pin (\code{reference_assembly()}), the reference's \code{species_info.csv} and the sample columns.
#' Allowed besides plain binomials: hyphenated epithets ("Echinochloa crus-galli"), registered pseudo-binomials for
#' species without one (table rule \code{no_binomial_*}, e.g. "Synechocystis pcc6803") and composite custom genomes
#' "<binomial> x <binomial or construct>".
#'
#' The table \code{inst/extdata/organism_names.csv} maps names seen in SRA / sheets to the standard name
#' (columns name, species, taxid, rule, strain, display_name, note).
#' @return data.table of the mapping table
#' @noRd
organism_name_table <- function(file = system.file("extdata", "organism_names.csv", package = "massiveNGSpipe")) {
  if (!nzchar(file) || !file.exists(file))
    return(data.table(name = character(), species = character(), taxid = character(), rule = character(),
                      strain = character(), display_name = character(), note = character()))
  fread(file, colClasses = "character", na.strings = "")
}

organism_name_key <- function(x) gsub("\\s+", " ", trimws(tolower(x)))

#' Is an organism name a standard (binomial) name?
#' @param x character, organism names
#' @param table the mapping table (registered pseudo-binomials count as standard)
#' @return logical, same length (NA input -> FALSE)
#' @noRd
organism_name_is_standard <- function(x, table = organism_name_table()) {
  x <- as.character(x)
  binomial <- "^[A-Z][a-z]+ [a-z]+(-[a-z]+)?$"
  part_ok <- function(p) grepl(binomial, p) | p %in% table$species
  ok <- vapply(strsplit(ifelse(is.na(x), "", x), " x ", fixed = TRUE), function(parts) {
    if (!length(parts)) return(FALSE)
    if (length(parts) == 1) return(part_ok(parts))
    # composite: the host (first part) must be standard; constructs (vaccines, IVT) may follow
    part_ok(parts[1])
  }, logical(1))
  ok & !is.na(x)
}

#' Standard (binomial) name of organism names
#'
#' Order: the mapping table (case-insensitive, by full name); then infraspecific parts are dropped ("subsp.", "var.",
#' "str.", "substr.", "serovar", "pv.", "f. sp." and anything after them) and a strain suffix after "Genus species" is
#' dropped ("Escherichia coli BL21", "Saccharomyces cerevisiae W303", "Streptomyces coelicolor A3(2)"). "Genus sp. X"
#' and other names without a binomial are left unchanged (register them in the table). Composites are normalised per
#' part. Never changes the case of a valid binomial and never invents names: unknown non-binomials come back unchanged.
#' @param x character, organism names
#' @param table mapping table, default \code{organism_name_table()}
#' @return character, same length
#' @export
organism_name_standard <- function(x, table = organism_name_table()) {
  x <- as.character(x)
  one <- function(n) {
    if (is.na(n) || !nzchar(trimws(n))) return(n)
    n <- gsub("\\s+", " ", trimws(n))
    hit <- match(organism_name_key(n), organism_name_key(table$name))
    if (!is.na(hit)) return(table$species[hit])
    if (n %in% table$species) return(n)
    m <- sub(" (subsp|var|str|substr|serovar|pv|f\\. sp|biovar|bv)\\.? .*$", "", n)
    t <- strsplit(m, " ", fixed = TRUE)[[1]]
    if (length(t) >= 3 && grepl("^[A-Z][a-z]+$", t[1]) && grepl("^[a-z]+(-[a-z]+)?$", t[2]) && t[2] != "sp")
      m <- paste(t[1:2], collapse = " ")
    m
  }
  vapply(x, function(n) {
    if (!is.na(n) && grepl(" x ", n, fixed = TRUE))
      return(paste(vapply(strsplit(n, " x ", fixed = TRUE)[[1]], one, character(1)), collapse = " x "))
    one(n)
  }, character(1), USE.NAMES = FALSE)
}

#' Check (and optionally normalise) organism names at ingestion
#'
#' Called where ScientificName enters the pipeline (\code{stage_new_runs()}, \code{add_new_data()},
#' \code{init_and_load_complete_metadata()}). Mode "normalize" (default since the w128 swap, \code{getOption("mngsp.organism_names", "normalize")})
#' only reports non-standard names with their proposed standard name; "normalize" replaces them; "off" does nothing.
#' Normalising is switched on only after the on-disk rename (w128 swap): before it, a normalised name would point to a
#' reference folder that does not exist yet and \code{pipeline_init_all()} would download a new reference.
#' @param x character, ScientificName values
#' @param mode "warn", "normalize" or "off"
#' @param context character, where the check runs (for the message)
#' @param table mapping table
#' @return character, \code{x} (warn/off) or the standard names (normalize); attribute "nonstandard" holds a
#'  data.table(name, standard, n) of names that are not standard
#' @export
organism_names_check <- function(x, mode = getOption("mngsp.organism_names", "normalize"), context = "",
                                 table = organism_name_table()) {
  mode <- match.arg(mode, c("warn", "normalize", "off"))
  x <- as.character(x)
  if (mode == "off" || !length(x)) return(x)
  bad <- !organism_name_is_standard(x, table) & !is.na(x) & nzchar(x)
  std <- organism_name_standard(x, table)
  changed <- bad | (std != x & !is.na(std))
  report <- data.table(name = x[changed], standard = std[changed])[, .(n = .N), by = .(name, standard)]
  if (nrow(report)) {
    msg <- paste0(report$name, " -> ", report$standard, " (", report$n, ")", collapse = "; ")
    message("- Organism names", if (nzchar(context)) paste0(" (", context, ")"), ": ", nrow(report),
            " not in the binomial standard", if (mode == "normalize") ", normalised" else "", ": ", msg)
  }
  # composites ("<host> x <...>") are custom genomes with their own reference folders: reported, never normalised
  out <- if (mode == "normalize") ifelse(grepl(" x ", x, fixed = TRUE), x, std) else x
  attr(out, "nonstandard") <- report
  out
}

#' Display (common) name of organisms, for apps and reports
#' @param x character, standard names
#' @param table mapping table
#' @return character: table display_name when set, else \code{x}
#' @export
organism_display_name <- function(x, table = organism_name_table()) {
  hit <- match(organism_name_key(x), organism_name_key(table$species))
  d <- table$display_name[hit]
  ifelse(is.na(d) | !nzchar(ifelse(is.na(d), "", d)), x, d)
}

#' Species information file of a reference folder
#'
#' \code{<reference folder>/species_info.csv}: one row per reference with the standard name, taxonomy, display names
#' and the assembly/annotation used, so the name, kingdom and common name never have to be looked up again. The full
#' taxonomy columns (lineage, common names, genetic codes) are filled by the generator script
#' (\code{inst/scripts/species_info_generate.py}, NCBI Taxonomy); this function writes the fields known locally at
#' reference creation and keeps any existing file (\code{overwrite = FALSE}).
#' Written by \code{get_annotation_and_index()} unless \code{getOption("mngsp.species_info", TRUE)} is FALSE.
#' @param organism standard organism name
#' @param dir reference folder
#' @param annotation named character from \code{get_annotation()} (gtf, genome), optional
#' @param taxid NCBI taxid (e.g. the sheet TaxID), optional
#' @param overwrite logical, default FALSE
#' @return the file path (invisibly)
#' @export
species_info_write <- function(organism, dir, annotation = NULL, taxid = NA_character_, overwrite = FALSE) {
  file <- file.path(dir, "species_info.csv")
  if (file.exists(file) && !overwrite) return(invisible(file))
  tab <- organism_name_table()
  std <- organism_name_standard(organism, tab)
  hit <- match(organism_name_key(organism), organism_name_key(tab$name))
  if (is.na(hit)) hit <- match(organism_name_key(std), organism_name_key(tab$species))
  acc <- reference_assembly(organism)
  info <- data.table(
    folder = basename(dir), scientific_name = std, display_name = organism_display_name(std, tab),
    species_taxid = if (!is.na(hit) && nzchar(tab$taxid[hit])) tab$taxid[hit] else as.character(taxid),
    ncbi_scientific_name = NA_character_, common_name = NA_character_, kingdom = NA_character_,
    group = NA_character_, lineage = NA_character_,
    genetic_code = NA_character_, mito_genetic_code = NA_character_, plastid_genetic_code = NA_character_,
    strain = if (!is.na(hit)) tab$strain[hit] else NA_character_,
    assembly_accession = if (grepl("^GC[AF]_", acc)) acc else NA_character_,
    annotation_db = reference_db(organism),
    genome_file = if (!is.null(annotation) && !is.na(annotation["genome"])) basename(annotation["genome"]) else NA_character_,
    gtf_file = if (!is.null(annotation) && !is.na(annotation["gtf"])) basename(annotation["gtf"]) else NA_character_,
    organelle_notes = NA_character_, source = "massiveNGSpipe::species_info_write", updated = format(Sys.Date()))
  # same columns, same order as the generator (species_info_generate.py, DESIGN.md); unknown fields stay NA
  setnames(info, "annotation_db", "annotation_source")
  cols <- species_info_columns()
  for (col in setdiff(cols, names(info))) set(info, j = col, value = NA_character_)
  setcolorder(info, cols)
  fwrite(info, file)
  invisible(file)
}

#' Column names of species_info.csv (stable: RiboCrypt reads them)
#' @return character vector
#' @keywords internal
species_info_columns <- function() {
  c("folder", "scientific_name", "display_name", "common_name", "species_taxid", "ncbi_scientific_name", "rank",
    "kingdom", "domain", "group", "phylum", "class", "order", "family", "genus", "lineage", "genetic_code",
    "mito_genetic_code", "plastid_genetic_code", "strain", "sheet_taxids", "assembly_accession", "assembly_name",
    "annotation_source", "annotation_release", "genome_file", "gtf_file", "n_sequences", "genome_size_bp",
    "organelle_sequences", "organelle_notes", "star_index", "composite_parts", "name_status", "planned_folder",
    "notes", "source", "updated")
}
