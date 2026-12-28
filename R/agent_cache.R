# Agent study cache: source records of a study and the compact digest an agent reads. Lives in the study store
# (config$study_store) or, without one, in <project>/agent/study_cache. Same folder layout, see study_store.R.

#' Fetch one source record (GEO, SRA, BioSample, PubMed ...) for the study cache
#'
#' With \code{agent$cache$helper} (e.g. a site-wide cache script called as \code{<helper> get <kind> <id>} that prints
#' the file path) the helper does the request, so rate limits and the cache are shared with other users of that
#' helper. Without one, a built-in fetcher is used, spaced to 3 NCBI requests per second (10 for E-utilities with an API
#' key) through a lock file. E-utilities requests name the tool, contact e-mail and key as in ORFik (environment
#' variables \code{ENTREZ_EMAIL} and \code{ENTREZ_KEY} or \code{NCBI_API_KEY}, all optional).
#' @param kind record kind: geo_series_full, gds_search, europepmc_core, pubmed, biosample
#' @param id record id
#' @param agent agent config
#' @return path of a local file with the record, or NULL when it could not be fetched
#' @export
agent_cache_fetch <- function(kind, id, agent) {
  if (!isTRUE(agent$private$allow_network_fetch)) return(NULL)
  helper <- agent$cache$helper
  if (!is.null(helper)) {
    cmd <- strsplit(helper, " +")[[1]]
    age <- if (is.finite(agent$cache$max_age_days) && kind %in% c("geo_series_full", "gds_search"))
      c("--max-age-days", agent$cache$max_age_days) else NULL
    out <- suppressWarnings(tryCatch(system2(cmd[1], c(cmd[-1], "get", kind, shQuote(id), age), stdout = TRUE, stderr = FALSE),
                                     error = function(e) character()))
    f <- utils::tail(out, 1)
    return(if (length(f) && file.exists(f)) f else NULL)
  }
  agent_cache_fetch_builtin(kind, id, agent)
}

#' @noRd
agent_cache_fetch_builtin <- function(kind, id, agent) {
  E <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
  url <- switch(kind,
    geo_series_full = paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", id, "&targ=all&form=text&view=brief"),
    gds_search = paste0(E, "esearch.fcgi?db=gds&retmax=50&term=", id),
    pubmed = paste0(E, "efetch.fcgi?db=pubmed&retmode=xml&id=", id),
    biosample = paste0(E, "efetch.fcgi?db=biosample&id=", id),
    europepmc_core = paste0("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:", id,
                            "%20AND%20SRC:MED&format=json&resultType=core"),
    stop("No built-in fetcher for kind ", kind))
  root <- file.path(agent$cache$dir, ".fetch"); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(root, paste0(kind, "_", id))
  eutils <- startsWith(url, E)
  # All processes share one request slot (at most 3 per second, 10 for E-utilities with a key). Retries keep the slot,
  # so nobody else asks while NCBI says "too many requests"; wait_sec covers 4 attempts that all time out.
  study_store_locked(root, "rate", wait_sec = 600, code = {
    Sys.sleep(if (eutils && ncbi_has_key()) 0.11 else 0.34)
    ok <- tryCatch({
      if (eutils) { xml2::write_xml(ncbi_eutils_xml(url, max_tries = 4), dest); TRUE }
      else utils::download.file(url, dest, quiet = TRUE) == 0
    }, error = function(e) FALSE, warning = function(w) FALSE)
  })
  if (ok && file.size(dest) > 0) dest else NULL
}

#' Parse a GEO SOFT "series + all samples" text record
#' @param lines character vector of the record
#' @return list(series = named list, samples = data.table, one row per GSM)
#' @export
geo_soft_parse <- function(lines) {
  lines <- lines[nzchar(lines)]
  ent <- cumsum(grepl("^\\^", lines))
  field <- function(x, key) {
    v <- sub("^![A-Za-z_0-9]+ = ?", "", x[grepl(paste0("^!", key, " ="), x)])
    paste(unique(v), collapse = " | ")
  }
  blocks <- split(lines, ent)
  heads <- vapply(blocks, function(b) b[1], "")
  s <- blocks[grepl("^\\^SERIES", heads)]
  series <- if (length(s)) list(gse = sub("^\\^SERIES = ", "", s[[1]][1]), title = field(s[[1]], "Series_title"),
                                summary = field(s[[1]], "Series_summary"), design = field(s[[1]], "Series_overall_design"),
                                pubmed = field(s[[1]], "Series_pubmed_id")) else list()
  sm <- blocks[grepl("^\\^SAMPLE", heads)]
  samples <- rbindlist(lapply(sm, function(b) data.table(
    gsm = sub("^\\^SAMPLE = ", "", b[1]), title = field(b, "Sample_title"), source = field(b, "Sample_source_name_ch1"),
    characteristics = field(b, "Sample_characteristics_ch1"), molecule = field(b, "Sample_molecule_ch1"),
    strategy = field(b, "Sample_library_strategy"), description = field(b, "Sample_description"),
    treatment = field(b, "Sample_treatment_protocol_ch1"), growth = field(b, "Sample_growth_protocol_ch1"),
    extract = field(b, "Sample_extract_protocol_ch1"))))
  list(series = series, samples = samples)
}

#' Fill the study cache of one study and write its digest
#'
#' Resolves the GEO series of the accession, stores the records under \code{raw/}, and writes the compact
#' \code{digest/study.md} (titles, summary, design, each distinct protocol text once, paper abstract) and
#' \code{digest/samples.tsv}. Existing records younger than \code{cache$max_age_days} are not fetched again.
#' @param accession study accession (BioProject or GSE)
#' @param agent agent config
#' @param fetch function(kind, id, agent) returning a file path or NULL
#' @return the study folder (invisible)
#' @export
agent_cache_fill <- function(accession, agent, fetch = agent_cache_fetch) {
  store <- agent$cache$dir
  dir <- study_store_dir(store, accession, create = TRUE)
  study_store_locked(store, accession, {
    record <- function(kind, id, ext) {
      dest <- file.path(dir, "raw", kind, paste0(id, ".", ext))
      age <- as.numeric(difftime(Sys.time(), file.mtime(dest), units = "days"))
      if (file.exists(dest) && age <= agent$cache$max_age_days) return(dest)
      src <- fetch(kind, id, agent)
      if (is.null(src)) return(if (file.exists(dest)) dest else NULL)
      if (file.size(src) > agent$cache$max_mb_per_study * 1e6) return(NULL)
      dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
      file.copy(src, dest, overwrite = TRUE)
      study_store_manifest_add(dir, kind, id, dest, "fetch")
      dest
    }
    gse <- if (grepl("^GSE", accession)) accession else {
      f <- record("gds_search", accession, "xml")
      xml <- if (is.null(f)) "" else paste(readLines(f, warn = FALSE), collapse = "")
      ids <- regmatches(xml, gregexpr("<Id>200[0-9]+</Id>", xml))[[1]]     # GDS uid of a series = 200000000 + GSE number
      utils::head(paste0("GSE", as.numeric(sub("^200", "", gsub("<[^>]+>", "", ids)))), 1)
    }
    geo <- if (length(gse)) record("geo_series_full", gse, "txt")
    parsed <- if (!is.null(geo)) geo_soft_parse(readLines(geo, warn = FALSE)) else list(series = list(), samples = data.table())
    abstract <- ""
    pm <- strsplit(if (is.null(parsed$series$pubmed)) "" else parsed$series$pubmed, " \\| ")[[1]]
    if (length(pm) && nzchar(pm[1])) {
      f <- record("europepmc_core", pm[1], "json")
      if (!is.null(f)) abstract <- tryCatch({
        r <- jsonlite::fromJSON(f, simplifyVector = FALSE)$resultList$result[[1]]
        paste0(r$title, " (", r$pubYear, ", PMID ", pm[1], "): ", gsub("<[^>]+>", "", r$abstractText))
      }, error = function(e) "")
    }
    agent_cache_digest(dir, accession, parsed, abstract)
  })
  invisible(dir)
}

#' @noRd
agent_cache_digest <- function(dir, accession, parsed, abstract = "", cut = 1500) {
  dg <- file.path(dir, "digest"); dir.create(dg, showWarnings = FALSE)
  clip <- function(x, n = cut) if (length(x) && !is.na(x) && nchar(x) > n) paste0(substr(x, 1, n), " [cut]") else x
  s <- parsed$series; sm <- parsed$samples
  out <- c(paste0("study: ", accession, if (length(s$gse)) paste0(" (", s$gse, ")")),
           if (length(s$title)) c(paste0("title: ", s$title), paste0("summary: ", clip(s$summary)), paste0("design: ", clip(s$design))))
  if (nrow(sm)) for (p in c("growth", "treatment", "extract")) {
    x <- sm[[p]]
    tab <- sm[nzchar(x), .(gsm = list(gsm)), by = .(text = x[nzchar(x)])]
    for (i in seq_len(nrow(tab))) {
      who <- if (length(tab$gsm[[i]]) == nrow(sm)) "all samples" else paste(tab$gsm[[i]], collapse = ",")
      out <- c(out, paste0(p, " protocol [", who, "]: ", clip(tab$text[i], 1200)))
    }
  }
  if (nzchar(abstract)) out <- c(out, paste0("paper: ", clip(abstract, 2000)))
  writeLines(out, file.path(dg, "study.md"))
  if (nrow(sm)) fwrite(sm[, .(gsm, title, source, characteristics, strategy, description = vapply(description, clip, "", n = 200))],
                       file.path(dg, "samples.tsv"), sep = "\t")
  invisible(dg)
}
