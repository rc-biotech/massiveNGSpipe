\name{collection_precheck}
\alias{collection_precheck}
\title{Validate study inputs before a collection step}
\usage{
collection_precheck(inputs = NULL, organism = NULL, lib_type = "RFP",
  mappers = c("all", "unique"), stop_on_fail = TRUE, config = NULL,
  data_root = Sys.getenv("MNGSP_DATA_ROOT", "~/livemount/Bio_data"),
  workers = 4L, report = "precheck.tsv", require_bigwig = FALSE)
}
\arguments{
\item{inputs}{Experiment names, a data frame with an \code{experiment} column
and optional \code{organism} column, or an inputs_snapshot.csv path. NULL
selects curated studies of the supplied organism(s).}
\item{organism}{Optional scientific name(s) to select.}
\item{lib_type}{Pipeline library type, e.g. RFP, RNA, disome or SSU.}
\item{mappers}{Mapper branches to check (all and/or unique).}
\item{stop_on_fail}{After writing the report, signal a
\code{collection_precheck_failed} error with the table in \code{result}.}
\item{config}{Optional existing pipeline config. When NULL use the standard
online paths under \code{data_root}.}
\item{data_root}{Root of the standard online pipeline directories.}
\item{workers}{Number of parallel study checks on Unix.}
\item{report}{Tab-separated report path, or NULL to skip writing it.}
\item{require_bigwig}{Also check the headers of the per-Run bigWigs used by
steps that require them.}
}
\value{A data.table with study, Run, check, status, path and fix_hint.
Attributes \code{summary}, \code{selection} and \code{exclusions} give check
totals, selected studies and failed study/Run/check/path rows, respectively.}
\description{Validate local study flags, experiment Runs against FINAL_LIST KEEP
rows, mapper outputs and done-sample catalogs before constructing a collection.}
\details{OFST checks read FST metadata and decode the final score block.
Check all count and coverage headers. Fully decode one count region and one
coverage file per mapper for each of up to 20 studies, or every fifth study
for larger inputs. The sampled count region rotates by study. Unsampled payload
corruption and count-label mismatches can remain.}
