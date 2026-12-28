# NCBI E-utilities access. Every E-utilities request made by this package itself goes through ncbi_eutils_xml().

#' Read an NCBI E-utilities URL as XML, identified as massiveNGSpipe
#'
#' Uses the E-utilities reader of ORFik, which keeps NCBI's usage rules: contact e-mail (\code{ENTREZ_EMAIL}) and API key
#' (\code{ENTREZ_KEY} or \code{NCBI_API_KEY}) are sent when set, requests are spaced (3 per second, 10 with a key, per R
#' process), HTTP 429 / 5xx are retried honouring \code{Retry-After}, and long id lists are sent as POST.
#' @param url character, a full E-utilities URL with a query
#' @param max_tries integer, attempts before giving up
#' @return an xml2 document; an error when NCBI does not answer
#' @noRd
ncbi_eutils_xml <- function(url, max_tries = 6) {
  ORFik:::eutils_read_xml(paste0(url, "&tool=massiveNGSpipe"), max_tries = max_tries)
}

#' Is an NCBI API key set? Same lookup as ORFik
#' @noRd
ncbi_has_key <- function() nzchar(Sys.getenv("ENTREZ_KEY", Sys.getenv("NCBI_API_KEY")))
