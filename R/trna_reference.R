#' tRNA gene reference (GtRNAdb / tRNAscan-SE) per organism
#'
#' Every organism reference folder can hold the GtRNAdb (Genomic tRNA Database, release 22) tRNAscan-SE gene set
#' of its species in \code{<ref_dir>/<organism>/tRNAscan/gtrnadb_r22/} with a relative symlink
#' \code{tRNAscan/current -> gtrnadb_r22}. The folder has the unpacked GtRNAdb tarball
#' (\code{<prefix>-tRNAs.fa}: genomic high-confidence tRNA genes with introns; \code{-mature-tRNAs.fa}: spliced, RNA
#' alphabet, 3' CCA not added; \code{-tRNAs.bed}; \code{-confidence-set.out/.ss} (high-confidence set, newer entries);
#' \code{-detailed.out/.ss} and \code{-filtered-tRNAs.fa} (all / filtered-out predictions); name map), the original
#' tarball, \code{tRNAscan-SE_run_stats.txt}, \code{README.md} (source, release, genome build, tRNAscan-SE version, date,
#' md5) and \code{SHA256SUMS}. It is a reference product only: the contaminant reference used in alignment stays
#' \code{tRNA.fasta}, and the QC set stays \code{trna_qc/} (\code{\link{trna_qc_reference}}).
#'
#' \code{get_annotation_and_index()} (reference step of \code{pipeline_init_all}) calls \code{trna_reference_fetch()}
#' for each organism (opt out with \code{options(mngsp.trna_reference = FALSE)}). A species GtRNAdb lacks, or one with
#' several strains and no pinned genome, is recorded in \code{tRNAscan/gtrnadb_r22_missing.txt} and never fails the
#' pipeline. Genome lookup: the pinned table \code{inst/extdata/gtrnadb_r22_pinned.tsv} (reference folder -> GtRNAdb
#' genome id), else the Latin binomial in the GtRNAdb genome index (bundled snapshot of
#' \url{https://gtrnadb.ucsc.edu/js/species.json}, 4854 genomes): one hit is used; several builds of one assembly
#' series (e.g. Btaur8 / Btaur9) take the newest; several strains are left to a pin.
#' @name trna_reference
NULL

#' @describeIn trna_reference GtRNAdb r22 genome index (domain, genome_id, name, file_prefix)
#' @param live logical, default FALSE: read the live index from gtrnadb.ucsc.edu instead of the bundled snapshot
#' @return trna_gtrnadb_index: data.table
#' @export
trna_gtrnadb_index <- function(live = FALSE) {
  if (isTRUE(live)) {
    x <- jsonlite::fromJSON("https://gtrnadb.ucsc.edu/js/species.json")
    dom <- c(e = "eukaryota", b = "bacteria", a = "archaea")
    return(data.table::data.table(domain = unname(dom[x$d]), genome_id = x$i, name = x$n,
                                  file_prefix = ifelse(is.na(x$f), "", x$f)))
  }
  data.table::fread(system.file("extdata", "gtrnadb_r22_genomes.tsv.gz", package = "massiveNGSpipe", mustWork = TRUE),
                    sep = "\t", quote = "", colClasses = "character", na.strings = NULL)
}

#' @describeIn trna_reference Choose the GtRNAdb genome of an organism (one row of the index, or zero rows
#'  with the reason as attribute "reason")
#' @param organism character, scientific name (e.g. "Homo sapiens")
#' @param folder character, reference folder name (default \code{reference_folder_name(organism)}), used for pins
#' @param index the genome index, default \code{trna_gtrnadb_index()}
#' @export
trna_gtrnadb_genome <- function(organism, folder = reference_folder_name(organism), index = trna_gtrnadb_index()) {
  stopifnot(is.character(organism), length(organism) == 1, !is.na(organism), nzchar(organism))
  pins <- data.table::fread(system.file("extdata", "gtrnadb_r22_pinned.tsv", package = "massiveNGSpipe",
                                        mustWork = TRUE), sep = "\t", colClasses = "character")
  pin <- pins$genome_id[pins$organism == folder]
  if (length(pin) == 1 && pin %in% index$genome_id) return(index[index$genome_id == pin, ])
  words <- strsplit(trimws(gsub("_", " ", tolower(organism))), " +")[[1]]
  none <- function(reason) structure(index[0, ], reason = reason)
  if (length(words) < 2) return(none(paste0("no binomial in '", organism, "'")))
  binomial <- paste(words[1:2], collapse = " ")
  nm <- tolower(index$name)
  hit <- index[substr(nm, 1, nchar(binomial)) == binomial &
                 substr(nm, nchar(binomial) + 1, nchar(binomial) + 1) %in% c("", " ", "("), ]
  if (nrow(hit) == 1) return(hit)
  if (nrow(hit) == 0) return(none(paste0("'", binomial, "' not in GtRNAdb r22")))
  stem <- sub("[0-9_.]+$", "", hit$genome_id)
  if (length(unique(stem)) == 1 && all(hit$domain == "eukaryota")) {
    ver <- suppressWarnings(as.numeric(gsub("_", ".", substring(hit$genome_id, nchar(stem) + 1))))
    if (!anyNA(ver)) return(hit[which.max(ver), ])
  }
  none(paste0(nrow(hit), " GtRNAdb genomes for '", binomial, "' (", paste(utils::head(hit$genome_id, 8), collapse = ", "),
              if (nrow(hit) > 8) ", ...", "); pin one in inst/extdata/gtrnadb_r22_pinned.tsv"))
}

#' @describeIn trna_reference Paths of the installed tRNA reference of an organism, or NULL
#' @param ref_dir reference root, default \code{ORFik::config()["ref"]}
#' @param dir the organism reference folder (default from organism and ref_dir)
#' @return trna_reference: NULL or a list with dir, genome_id, trnas_fa, mature_fa, bed, confidence_out,
#'  detailed_out, name_map, readme (missing files as NA)
#' @export
trna_reference <- function(organism, ref_dir = ORFik::config()["ref"],
                           dir = file.path(path.expand(unname(ref_dir)), reference_folder_name(organism))) {
  cur <- file.path(dir, "tRNAscan", "current")
  if (!dir.exists(cur)) return(NULL)
  files <- list.files(cur)
  tar <- grep("-tRNAs\\.tar\\.gz$", files, value = TRUE)
  prefix <- if (length(tar) == 1) sub("-tRNAs\\.tar\\.gz$", "", tar) else
    sub("-tRNAs\\.fa$", "", grep("-tRNAs\\.fa$", grep("mature|filtered", files, invert = TRUE, value = TRUE),
                                 value = TRUE)[1])
  f <- function(suffix) {
    p <- file.path(cur, paste0(prefix, suffix)); if (file.exists(p)) p else NA_character_
  }
  readme <- file.path(cur, "README.md")
  gid <- NA_character_
  if (file.exists(readme)) {
    l <- grep("^- Genome page:", readLines(readme, warn = FALSE), value = TRUE)
    if (length(l)) gid <- basename(sub("/+$", "", sub("^- Genome page: *", "", l[1])))
  }
  out <- f("-tRNAs.out"); if (is.na(out)) out <- f("-tRNAs.out-noChrM")
  list(dir = cur, genome_id = gid, trnas_fa = f("-tRNAs.fa"), mature_fa = f("-mature-tRNAs.fa"), bed = f("-tRNAs.bed"),
       confidence_out = if (!is.na(f("-tRNAs-confidence-set.out"))) f("-tRNAs-confidence-set.out") else out,
       detailed_out = f("-tRNAs-detailed.out"), name_map = f("-tRNAs_name_map.txt"),
       readme = if (file.exists(readme)) readme else NA_character_)
}

#' Download helper (separate so tests can mock it)
#' @noRd
trna_download <- function(url, dest) {
  old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old))
  utils::download.file(url, dest, mode = "wb", quiet = TRUE)
  invisible(dest)
}

#' @describeIn trna_reference Fetch and install the GtRNAdb r22 set of an organism if missing (never errors on a
#'  species GtRNAdb lacks: the miss is written to tRNAscan/gtrnadb_r22_missing.txt and NULL returned)
#' @param force logical, default FALSE: reinstall even if current exists / retry a recorded miss
#' @param genome a row of the index to use instead of the lookup (optional)
#' @export
trna_reference_fetch <- function(organism, ref_dir = ORFik::config()["ref"],
                                 dir = file.path(path.expand(unname(ref_dir)), reference_folder_name(organism)),
                                 force = FALSE, genome = NULL, index = trna_gtrnadb_index()) {
  tdir <- file.path(dir, "tRNAscan")
  cur <- file.path(tdir, "current")
  miss <- file.path(tdir, "gtrnadb_r22_missing.txt")
  if (!force && dir.exists(cur)) return(invisible(trna_reference(organism, dir = dir)))
  if (!force && file.exists(miss)) return(invisible(NULL))
  if (grepl("_x_", basename(dir))) return(invisible(NULL))  # composite references (host x virus/vaccine)
  if (!dir.exists(dir)) stop("No reference folder ", dir)
  if (is.null(genome)) genome <- trna_gtrnadb_genome(organism, basename(dir), index)
  dir.create(tdir, showWarnings = FALSE)
  if (is.null(genome) || nrow(genome) != 1 || !nzchar(genome$file_prefix)) {
    reason <- attr(genome, "reason"); if (is.null(reason)) reason <- "no GtRNAdb genome"
    writeLines(c(paste0("organism: ", organism), paste0("checked: ", format(Sys.time(), "%Y-%m-%d", tz = "UTC")),
                 paste0("reason: ", reason),
                 "GtRNAdb r22 index: https://gtrnadb.ucsc.edu/js/species.json (massiveNGSpipe::trna_gtrnadb_index())",
                 "Retry with massiveNGSpipe::trna_reference_fetch(organism, force = TRUE, genome = <index row>)"), miss)
    message("tRNAscan reference: none for ", organism, " (", reason, ")")
    return(invisible(NULL))
  }
  pins <- data.table::fread(system.file("extdata", "gtrnadb_r22_pinned.tsv", package = "massiveNGSpipe", mustWork = TRUE),
                            sep = "\t", colClasses = "character")
  pin_note <- pins$note[pins$organism == basename(dir) & pins$genome_id == genome$genome_id]
  pin_note <- if (length(pin_note) == 1 && !is.na(pin_note)) pin_note else ""
  page <- paste0("https://gtrnadb.ucsc.edu/genomes/", genome$domain, "/", genome$genome_id, "/")
  tarname <- paste0(genome$file_prefix, "-tRNAs.tar.gz")
  url <- paste0(page, tarname)
  stage <- file.path(tdir, paste0(".gtrnadb_r22.partial_", Sys.getpid()))
  unlink(stage, recursive = TRUE); dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  tar <- file.path(stage, tarname)
  trna_download(url, tar)
  md5 <- unname(tools::md5sum(tar))
  members <- utils::untar(tar, list = TRUE)
  if (!length(members) || any(grepl("/|^\\.|\\.\\.", members)))
    stop("Unexpected members in ", url, ": ", paste(members, collapse = ", "))
  utils::untar(tar, exdir = stage)
  Sys.chmod(file.path(stage, members), "644")
  stats_txt <- tryCatch({
    sf <- file.path(stage, ".stats.html")
    trna_download(paste0(page, genome$genome_id, "-stats.html"), sf)
    s <- paste(readLines(sf, warn = FALSE), collapse = "\n"); unlink(sf)
    s <- gsub("<[^>]+>", "", s)
    s <- gsub("&nbsp;", " ", gsub("&amp;", "&", s, fixed = TRUE), fixed = TRUE)
    i <- regexpr("tRNAscan-SE v", s, fixed = TRUE)
    j <- regexpr("Overall scan speed[^\n]*", s)
    if (i > 0) substr(s, i, if (j > 0) j + attr(j, "match.length") - 1 else i + 4000) else ""
  }, error = function(e) "")
  if (nzchar(stats_txt))
    writeLines(c(paste0("Copied from ", page, genome$genome_id, "-stats.html on ", Sys.Date()), "", stats_txt),
               file.path(stage, "tRNAscan-SE_run_stats.txt"))
  version <- if (nzchar(stats_txt)) strsplit(stats_txt, "\n")[[1]][1] else "not stated (stats page not read)"
  nseq <- function(f) sum(startsWith(readLines(file.path(stage, f), warn = FALSE), ">"))
  desc <- c("-tRNAs.fa" = "genomic tRNA genes (DNA, introns included) = GtRNAdb gene set (tRNAscan-SE high-confidence set)",
            "-mature-tRNAs.fa" = "same genes, introns spliced, RNA alphabet (U); 3' CCA not added (only genome-encoded CCA present)",
            "-filtered-tRNAs.fa" = "predictions filtered OUT of the high-confidence set; disjoint from -tRNAs.fa",
            "-tRNAs-confidence-set.out" = "tRNAscan-SE table of the high-confidence set",
            "-tRNAs-confidence-set.ss" = "secondary structures of the high-confidence set",
            "-tRNAs-detailed.out" = "tRNAscan-SE table of ALL predictions",
            "-tRNAs-detailed.ss" = "secondary structures of ALL predictions",
            "-tRNAs.out" = "tRNAscan-SE table of the gene set (older entry, no separate confidence-set file)",
            "-tRNAs.out-noChrM" = "tRNAscan-SE table of the gene set, nuclear (older entry)",
            "-tRNAs.ss.sort" = "secondary structures of the gene set (older entry)",
            "-tRNAs.bed" = "BED12 (0-based, introns as blocks) on the GtRNAdb genome build; newer entries also list filtered/low-confidence predictions (subset by name to -tRNAs.fa)",
            "-tRNAs.gtf" = "GTF of all predictions",
            "-tRNAs_name_map.txt" = "tRNAscan-SE id to GtRNAdb name map",
            "-tRNAs.tar.gz" = "original GtRNAdb tarball (md5 above)")
  files <- sort(c(members, tarname, if (nzchar(stats_txt)) "tRNAscan-SE_run_stats.txt"))
  lines <- vapply(files, function(f) {
    d <- desc[paste0(genome$file_prefix, names(desc)) == f]
    if (f == "tRNAscan-SE_run_stats.txt") d <- "tRNAscan-SE version, run date and options (GtRNAdb 'Run Options/Stats' page)"
    if (!length(d)) d <- "(GtRNAdb file)"
    n <- if (grepl("\\.fa$", f)) paste0(" (", nseq(f), " sequences)") else ""
    paste0("- `", f, "`", n, ": ", d)
  }, character(1))
  has_conf <- any(grepl("confidence-set", members))
  writeLines(c(paste0("# tRNA genes of ", organism, ": GtRNAdb release 22 (tRNAscan-SE)"), "",
               paste0("Installed ", Sys.Date(), " by massiveNGSpipe::trna_reference_fetch(); `../current` points here."), "",
               "- Source: GtRNAdb (Genomic tRNA Database, Lowe Lab UCSC), data release 22 (Sep 2024), https://gtrnadb.ucsc.edu/",
               paste0("- Genome page: ", page), paste0("- Tarball: ", url),
               paste0("- Downloaded: ", Sys.Date(), "; md5 `", md5, "`; ", file.size(tar), " bytes"),
               paste0("- GtRNAdb genome build: ", genome$name, " [", genome$genome_id, "]"),
               paste0("- tRNAscan-SE version (GtRNAdb run page): ", version),
               if (nzchar(pin_note)) paste0("- Genome choice: ", pin_note),
               "- Build check: not run (compare the build above with species_info.csv before using bed coordinates)", "",
               if (has_conf) "High-confidence set: `*-confidence-set.*`, `*-tRNAs.fa` and `*-mature-tRNAs.fa`; `*-detailed.*`, `*-filtered-tRNAs.fa` and extra `*.bed` rows hold the rest." else
                 "Older GtRNAdb entry without a separate confidence-set file: `*-tRNAs.fa`, `*.bed` and the `.out` file are the GtRNAdb gene set.",
               "Not a pipeline input: the contaminant tRNA reference stays `../../tRNA.fasta`.", "", "## Files", lines,
               "- `SHA256SUMS`: `sha256sum -c SHA256SUMS`"), file.path(stage, "README.md"))
  all <- sort(setdiff(list.files(stage), "SHA256SUMS"))
  writeLines(paste0(vapply(file.path(stage, all), function(p) digest::digest(p, algo = "sha256", file = TRUE), ""), "  ", all),
             file.path(stage, "SHA256SUMS"))
  dest <- file.path(tdir, "gtrnadb_r22")
  if (dir.exists(dest)) unlink(dest, recursive = TRUE)
  if (!file.rename(stage, dest)) stop("Could not move ", stage, " to ", dest)
  if (file.exists(cur) || nzchar(Sys.readlink(cur))) unlink(cur)
  file.symlink("gtrnadb_r22", cur)
  if (file.exists(miss)) unlink(miss)
  message("tRNAscan reference: ", genome$genome_id, " installed for ", organism)
  invisible(trna_reference(organism, dir = dir))
}

#' @describeIn trna_reference Add the tRNA reference to existing reference folders (sequential, polite)
#' @param folders reference folder names (default: all organism folders with species_info.csv or outputs.rds,
#'  except symlinks and composite '_x_' folders)
#' @param pause seconds between downloads, default 3
#' @return trna_reference_backfill: data.table folder, organism, status (existing, installed, missing, error), detail
#' @export
trna_reference_backfill <- function(ref_dir = ORFik::config()["ref"], folders = NULL, force = FALSE, pause = 3,
                                    index = trna_gtrnadb_index()) {
  ref_dir <- path.expand(unname(ref_dir))
  if (is.null(folders)) {
    folders <- list.dirs(ref_dir, full.names = FALSE, recursive = FALSE)
    folders <- folders[!grepl("_x_", folders) & nzchar(folders)]
    keep <- vapply(folders, function(f) {
      p <- file.path(ref_dir, f)
      !nzchar(Sys.readlink(p)) && (file.exists(file.path(p, "species_info.csv")) || file.exists(file.path(p, "outputs.rds")))
    }, logical(1))
    folders <- folders[keep]
  }
  res <- lapply(folders, function(f) {
    d <- file.path(ref_dir, f)
    org <- gsub("_", " ", f)
    si <- file.path(d, "species_info.csv")
    if (file.exists(si)) {
      s <- tryCatch(data.table::fread(si, select = "scientific_name")$scientific_name[1], error = function(e) NA)
      if (length(s) == 1 && !is.na(s) && nzchar(s)) org <- s
    }
    if (!force && dir.exists(file.path(d, "tRNAscan", "current")))
      return(data.table::data.table(folder = f, organism = org, status = "existing", detail = ""))
    r <- tryCatch({
      x <- trna_reference_fetch(org, dir = d, force = force, index = index)
      Sys.sleep(pause)
      if (is.null(x)) {
        m <- file.path(d, "tRNAscan", "gtrnadb_r22_missing.txt")
        list("missing", if (file.exists(m)) sub("^reason: ", "", grep("^reason:", readLines(m), value = TRUE)[1]) else "")
      } else list("installed", x$genome_id)
    }, error = function(e) list("error", conditionMessage(e)))
    data.table::data.table(folder = f, organism = org, status = r[[1]], detail = r[[2]])
  })
  data.table::rbindlist(res)
}
