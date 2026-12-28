# No network: httr::GET is replaced, so the real ORFik reader builds the requests that are checked here.
ncbi_response <- function(body, status = 200L, headers = list())
  structure(list(url = "https://eutils.ncbi.nlm.nih.gov/x.fcgi", status_code = status, headers = headers, content = charToRaw(body)), class = "response")
ncbi_no_settings <- function(env = parent.frame()) {
  withr::local_envvar(ENTREZ_EMAIL = NA, ENTREZ_KEY = NA, NCBI_API_KEY = NA, .local_envir = env)
  withr::local_options(ORFik.entrez_email = NULL, .local_envir = env)
}
search_xml <- "<eSearchResult><IdList><Id>200000001</Id></IdList></eSearchResult>"

test_that("ncbi_eutils_xml sends the tool name, and e-mail and key only when set", {
  ncbi_no_settings()
  q <- NULL
  testthat::local_mocked_bindings(GET = function(url, query, ...) { q <<- query; ncbi_response(search_xml) }, .package = "httr")
  url <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=PRJNA1"
  ncbi_eutils_xml(url)
  expect_identical(q$tool, "massiveNGSpipe")
  expect_identical(q$term, "PRJNA1")
  expect_null(q$email); expect_null(q$api_key)
  expect_false(ncbi_has_key())
  withr::local_envvar(ENTREZ_EMAIL = "contact-placeholder", NCBI_API_KEY = "key-b")
  ncbi_eutils_xml(url)
  expect_identical(q[c("tool", "email", "api_key")], list(tool = "massiveNGSpipe", email = "contact-placeholder", api_key = "key-b"))
  withr::local_envvar(ENTREZ_KEY = "key-a")
  ncbi_eutils_xml(url)
  expect_identical(q$api_key, "key-a")
  expect_true(ncbi_has_key())
})

test_that("ncbi_eutils_xml retries on HTTP 429 with Retry-After and gives up on other client errors", {
  ncbi_no_settings()
  n <- 0
  testthat::local_mocked_bindings(GET = function(...) {
    n <<- n + 1
    if (n == 1) ncbi_response("busy", 429L, list("retry-after" = "0")) else ncbi_response(search_xml)
  }, .package = "httr")
  expect_s3_class(suppressMessages(ncbi_eutils_xml("https://eutils.ncbi.nlm.nih.gov/x.fcgi?db=gds")), "xml_document")
  expect_identical(n, 2)
  testthat::local_mocked_bindings(GET = function(...) { n <<- n + 1; ncbi_response("no", 400L) }, .package = "httr")
  expect_error(ncbi_eutils_xml("https://eutils.ncbi.nlm.nih.gov/x.fcgi?db=gds"), "HTTP 400")
  expect_identical(n, 3)
})

test_that("metadata_biosample_attributes: esearch, then efetch of the UIDs, both identified", {
  ncbi_no_settings()
  sent <- list()
  testthat::local_mocked_bindings(GET = function(url, query, ...) {
    sent[[length(sent) + 1]] <<- c(list(url = basename(url)), query)
    ncbi_response(if (grepl("esearch", url)) "<eSearchResult><IdList><Id>77</Id></IdList></eSearchResult>" else paste0(
      '<BioSampleSet><BioSample accession="SAMEA1"><Attributes><Attribute attribute_name="Tissue" harmonized_name="tissue">',
      "leaf</Attribute></Attributes></BioSample></BioSampleSet>"))
  }, .package = "httr")
  a <- metadata_biosample_attributes("SAMEA1", withr::local_tempdir())
  expect_identical(a$value, "leaf")
  expect_identical(vapply(sent, function(s) s$url, ""), c("esearch.fcgi", "efetch.fcgi"))
  expect_identical(vapply(sent, function(s) s$tool, ""), rep("massiveNGSpipe", 2))
  expect_identical(sent[[1]]$term, "SAMEA1[accn]")
  expect_identical(sent[[2]]$id, "77")
  testthat::local_mocked_bindings(GET = function(...) ncbi_response("no", 400L), .package = "httr")
  expect_warning(metadata_biosample_attributes("SAMEA2", withr::local_tempdir()), "esearch failed")
})

test_that("agent_cache_fetch_builtin: E-utilities identified and sent under the shared lock, other sites unchanged", {
  ncbi_no_settings()
  agent <- list(cache = list(dir = withr::local_tempdir()))
  lock <- file.path(agent$cache$dir, ".fetch", ".locks", "rate.lock")
  q <- NULL; locked <- FALSE; other <- character()
  testthat::local_mocked_bindings(GET = function(url, query, ...) {
    q <<- query; locked <<- dir.exists(lock); ncbi_response(search_xml)
  }, .package = "httr")
  testthat::local_mocked_bindings(download.file = function(url, destfile, ...) {
    other <<- url; writeLines("^SERIES = GSE1", destfile); 0L
  }, .package = "utils")
  f <- agent_cache_fetch_builtin("gds_search", "PRJNA1", agent)
  expect_match(paste(readLines(f), collapse = ""), "<Id>200000001</Id>", fixed = TRUE)
  expect_identical(q$tool, "massiveNGSpipe")
  expect_true(locked)
  expect_false(dir.exists(lock))
  expect_length(other, 0)
  g <- agent_cache_fetch_builtin("geo_series_full", "GSE1", agent)
  expect_identical(readLines(g), "^SERIES = GSE1")
  expect_no_match(other, "tool=|email=|api_key=")
  testthat::local_mocked_bindings(GET = function(...) ncbi_response("no", 400L), .package = "httr")
  unlink(f)
  expect_null(agent_cache_fetch_builtin("gds_search", "PRJNA1", agent))
  expect_false(dir.exists(lock))
})
