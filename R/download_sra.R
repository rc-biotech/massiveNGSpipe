download_sra <- function(info, outdir, compress = TRUE,
                         sratoolkit_path =
                           fs::path_dir(ORFik::install.sratoolkit()),
                         delete_srr_preformat = TRUE,
                         after_run = NULL) {
  fs::dir_create(outdir)
  outdir <- fs::path_real(outdir)

  accessions <- info$Run
  if (is.null(accessions) | (length(accessions) == 0)) {
    stop("Could not find SRR numbers in 'info' i.e. the study table")
  }

  message("Downloading SRA runs:")
  for (accession in accessions) {
    PAIRED_END <- info$LibraryLayout[info$Run == accession] == "PAIRED"
    download_raw_srr(accession, outdir, compress, sratoolkit_path, PAIRED_END, info)
    if (!is.null(after_run)) after_run(accession)
  }
  delete_existing_preformat_files(outdir, accessions, delete_srr_preformat)
}

download_raw_srr <- function(accession, outdir, compress = TRUE,
                             sratoolkit_path =
                                 fs::path_dir(ORFik::install.sratoolkit()),
                             PAIRED_END, study_info_dt = NULL,
                             attempt_fast_sra_format = sra_or_direct_fastq_format(study_info_dt, accession) ) {
  # Check if the run is available on AWS / ASCP (not always the case, e.g.
  # SRR627627)
  # NCBI prefetch is the last fast route: runs neither on AWS ODP nor mirrored by ENA (GSE282943, 2026-12-08: 35 runs,
  # no ENA sra/fastq files) otherwise fell through to single-threaded fastq-dump (~40 min per 1.2 GB run vs ~5 min).
  # small_run_retry: the .sra route as a second chance for small runs (<= 100 MB) whose EBI fastq download failed
  # (Valen batch 8, 2026-12-14/15: such runs went EBI -> fastq-dump only and the whole study failed). ascp is skipped
  # there: it needs the same ENA that just failed.
  sra_route_to_fastq <- function(small_run_retry = FALSE) {
    downloaded <- download_sra_aws(accession, outdir) ||
      (!small_run_retry && download_sra_ascp(accession, outdir)) ||
      download_sra_prefetch(accession, outdir, sratoolkit_path)
    if (!downloaded) return(FALSE)
    fast_try <- try(sra_to_fastq(accession, outdir, compress, sratoolkit_path, PAIRED_END, study_info_dt))
    !is(fast_try, "try-error")
  }

  fastq_done <- attempt_fast_sra_format && sra_route_to_fastq()
  if (!fastq_done) {
    if (attempt_fast_sra_format) {
      download_sra_ebi(accession, outdir, compress)
    } else {
      download_sra_ebi(accession, outdir, compress, before_fastq_dump = function() {
        message("EBI fastq route failed for small run ", accession, ", trying AWS / NCBI prefetch before fastq-dump")
        sra_route_to_fastq(small_run_retry = TRUE)
      })
    }
  }
  return(cleanup_and_validate_fastq_download(accession, outdir, PAIRED_END,
                                             compress))
}

#' Check whether a run's final fastq output already exists and looks valid
#'
#' Read-only existence/size check used to support resuming an interrupted
#' fetch stage -- does NOT delete or modify anything (deliberately does
#' not call \code{cleanup_and_validate_fastq_download()}/
#' \code{validate_fastq_download()}, whose job is to delete stray/
#' duplicate files and is not appropriate to invoke just to decide
#' whether a re-download can be skipped). \code{download_sra()}/
#' \code{download_raw_srr()} have no idempotency of their own (confirmed:
#' they always re-download/re-extract unconditionally, and
#' \code{validate_fastq_download()} will even delete a leftover file of
#' the "wrong" compression format) -- this is the check
#' \code{pipeline_download()} uses instead of trusting a sample marker
#' alone, so a stale/deleted-since-marked file still gets re-downloaded.
#' @param accession character, the run accession (SRR/ERR/DRR...)
#' @param outdir character, directory the fastq(s) should be in
#' @param PAIRED_END logical
#' @param compress logical, TRUE if a ".gz" suffix is expected
#' @return logical, TRUE only if every expected output file exists and is non-empty
#' @noRd
fastq_output_exists_and_valid <- function(accession, outdir, PAIRED_END, compress = TRUE) {
  suffix <- paste0(".fastq", if (compress) ".gz" else "")
  expected <- if (isTRUE(PAIRED_END)) {
    file.path(outdir, paste0(accession, c("_1", "_2"), suffix))
  } else {
    file.path(outdir, paste0(accession, suffix))
  }
  all(file.exists(expected)) && all(file.info(expected)$size > 0)
}

#' Should the fast AWS/ASCP `.sra` path be attempted for this run?
#'
#' Defaults to TRUE unless `study_info_dt` gives an unambiguous, known
#' `size_MB` for `accession` that's at or below 100MB (small enough that
#' the direct-fastq EBI fallback is not worth skipping).
#' @param study_info_dt data.table with `Run`/`size_MB` columns, or NULL
#' @param accession character, the run accession
#' @return logical, length 1
#' @noRd
sra_or_direct_fastq_format <- function(study_info_dt, accession) {
  attempt_fast_sra_format <- TRUE
  valid_study_info <- (!is.null(study_info_dt) && !is.null(study_info_dt$Run) &&
                         !is.null(study_info_dt$size_MB) && nrow(study_info_dt[Run == accession,]) == 1 &&
                         !is.na(study_info_dt[Run == accession,]$size_MB))
  if (valid_study_info) attempt_fast_sra_format <- study_info_dt[Run == accession,]$size_MB > 100
  return(attempt_fast_sra_format)
}

download_sra_aws <- function(run_accession, outdir, aws_bin = install_aws(),
                             aws_mirror = "s3://sra-pub-run-odp/sra") {

  # Never errors (Valen batch 8, 2026-12-15): a failing awscli (sync exit code, missing binary, full disk) returns
  # FALSE so download_raw_srr() tries the next route instead of the whole study fetch stopping.
  file_aws_url <- file.path(aws_mirror, run_accession)
  check_file_on_aws <- tryCatch(system2(aws_bin, c(
    "--no-sign-request", "s3", "ls",
    file_aws_url
  ), stdout = FALSE), error = function(e) { message("aws check failed: ", conditionMessage(e)); 1L })
  run_exists_on_aws <- identical(as.integer(check_file_on_aws), 0L)

  if (run_exists_on_aws) {
    download_status <- tryCatch(system2(aws_bin, c(
      "--no-sign-request", "s3", "sync", "--no-progress",
      file_aws_url,
      outdir
    )), error = function(e) { message("aws sync failed: ", conditionMessage(e)); 1L })
    succesful_download_aws <- identical(as.integer(download_status), 0L)
    out_path <- file.path(outdir, run_accession)
    if (!succesful_download_aws) {
      message("Run ", run_accession, " found on aws, but awscli exited with non-zero exit code: trying the next route")
      if (file.exists(out_path)) unlink(out_path)
    }
    run_exists_on_aws <- succesful_download_aws && file.exists(out_path)
  }
  return(run_exists_on_aws)
}

download_sra_ascp <- function(run_accession, outdir,
                              ascp_bin = install_ascp(),
                              ascp_private_key = "~/.aspera/connect/etc/asperaweb_id_dsa.openssh",
                              resume_level = 1,
                              ssh_port = 33001,
                              max_transfer_rate = "300m",
                              ebi_server_run_path = find_ascp_srr_url(run_accession)) {
  # EBI servers via Aspera.
  message("Falling back to ascp")
  no_aspera_sra_url <- length(ebi_server_run_path) == 0
  if (no_aspera_sra_url) return(FALSE)

  out_path <- fs::path_join(c(outdir, run_accession))
  # Never errors: a failing ascp (exit code, or install_ascp() itself) returns FALSE so the next route runs.
  ret <- tryCatch(system2(ascp_bin, c(
    "-T", "-q",
    "-k", resume_level,
    "-l", max_transfer_rate,
    "-P", ssh_port,
    "-i", ascp_private_key,
    ebi_server_run_path, out_path
  )), error = function(e) { message("ascp failed: ", conditionMessage(e)); 1L })
  if (!identical(as.integer(ret), 0L)) {
    message("ascp exited with non-zero exit code for ", run_accession, ": trying the next route")
    leftovers <- paste0(out_path, c("", ".aspx", ".partial"))
    unlink(leftovers[file.exists(leftovers)])
    return(FALSE)
  }
  return(TRUE)
}

#' Download a run's .sra file from NCBI with sratoolkit prefetch
#'
#' Writes \code{<outdir>/<run_accession>} (same layout as the AWS route, so \code{sra_to_fastq()} and
#' \code{delete_existing_preformat_files()} apply). Never errors: FALSE when prefetch is missing or fails.
#' @param run_accession character, run accession
#' @param outdir character, output directory
#' @param sratoolkit_path character, directory with the sratoolkit binaries
#' @return logical, TRUE when the .sra file was downloaded
#' @noRd
download_sra_prefetch <- function(run_accession, outdir, sratoolkit_path) {
  prefetch_bin <- file.path(sratoolkit_path, "prefetch")
  if (!file.exists(prefetch_bin)) return(FALSE)
  message("Falling back to NCBI prefetch")
  out_path <- file.path(outdir, run_accession)
  ret <- tryCatch(system2(prefetch_bin, c("--max-size", "1000000000", "--output-file", out_path, run_accession)),
                  error = function(e) 1L)
  ok <- identical(as.integer(ret), 0L) && file.exists(out_path) && isTRUE(file.info(out_path)$size > 0)
  if (!ok) {
    leftovers <- paste0(out_path, c("", ".tmp", ".lock", ".prf"))
    unlink(leftovers[file.exists(leftovers)])
    message("NCBI prefetch failed for ", run_accession)
  }
  ok
}

#' EBI fastq download of one run, fastq-dump as the last resort
#'
#' @param before_fastq_dump NULL or a function() returning TRUE when it produced the run's fastq some other way; called
#' after the EBI route failed and before fastq-dump. With it, the EBI route is only tried when ENA lists fastq urls
#' (otherwise ORFik::download.SRA() would go straight to its own fastq-dump), and an empty result also counts as failed.
#' @noRd
download_sra_ebi <- function(accession, outdir, compress, before_fastq_dump = NULL) {
  message("Using ebi fallback")
  # R's default 60 s download timeout cut every large EBI file at ~1 GB (2026-10-29), so the slow fastq-dump ran instead
  old_timeout <- options(timeout = max(getOption("timeout"), 24 * 3600)); on.exit(options(old_timeout), add = TRUE)
  has_hook <- is.function(before_fastq_dump)
  ebi_urls <- if (has_hook) {
    tryCatch(ORFik::find_url_ebi(accession), error = function(e) character())
  } else NA_character_
  res <- if (length(ebi_urls) == 0) {
    message("No EBI fastq urls for ", accession)
    structure("no EBI fastq urls", class = "try-error")
  } else {
    # One accession has at most two mates; avoid inheriting a study-level
    # MulticoreParam inside this already-isolated subprocess.
    try(ORFik::download.SRA(accession, outdir, rename = FALSE,
                            BPPARAM = BiocParallel::SerialParam()))
  }
  ebi_failed <- is(res, "try-error") ||
    (has_hook && !(length(res) > 0 && all(file.exists(res)) && all(file.size(res) > 0)))
  if (ebi_failed) {
    # partial EBI files next to fastq-dump's output made validate_fastq_download() reject the run
    remove_partial_fastq(accession, outdir, "\\.fastq\\.gz$", "partial EBI downloads")
    if (has_hook) {
      if (isTRUE(before_fastq_dump())) return(invisible(TRUE))
      remove_partial_fastq(accession, outdir, "\\.fastq(\\.gz)?$", "partial fastq from the .sra route")
    }
    message("Using fastq-dump fallback")
    res <- ORFik::download.SRA(accession, outdir, use.ebi.ftp = FALSE,
                               rename = FALSE, compress = compress,
                               BPPARAM = BiocParallel::SerialParam())
  } else {
    if (!compress) {
      lapply(res, function(fastq) R.utils::gunzip(fastq, overwrite = TRUE))
    }
  }
}

#' Remove a run's fastq files left by a failed route (they made validate_fastq_download() reject the run)
#' @noRd
remove_partial_fastq <- function(accession, outdir, suffix_regex, what) {
  partial <- list.files(outdir, paste0("^", accession, "(_[12])?", suffix_regex), full.names = TRUE)
  if (length(partial)) { message("Removing ", what, ": ", paste(basename(partial), collapse = ", ")); file.remove(partial) }
  invisible(partial)
}

sra_to_fastq <- function(accession, outdir, compress = TRUE,
                         sratoolkit_path = fs::path_dir(ORFik::install.sratoolkit()),
                         PAIRED_END, study_info_dt = NULL,
                         fasterq_temp_dir = NULL,
                         progress_bar = FALSE) {
  message("Extracting SRA run:", accession)
  sra_path <- fs::path_join(c(outdir, accession))
  if (!file.exists(sra_path)) {
    stop(".SRA file does not exist to convert to fastq")
  }
  binary <- "fasterq-dump"
  sratoolkit_binary <- fs::path_join(c(sratoolkit_path, binary))
  stopifnot(file.exists(sratoolkit_binary))

  progress_bar <- ifelse(progress_bar, "-p", "")
  # Temp drive (tempdir(), i.e. the shared root disk) only with a granted space
  # claim (R/tmp_space.R): the claim covers a per-run work dir that is always
  # deleted afterwards, also on error, and by the next claimer if this process dies.
  claim <- NULL; claim_root <- tmp_claim_root()
  if (is.null(fasterq_temp_dir)) {
    work_dir <- file.path(tempdir(), paste0("fasterq_", accession))
    need_gb <- fasterq_tmp_need_gb(accession, outdir, PAIRED_END, study_info_dt)
    claim <- tmp_space_claim(claim_root, need_gb, paths = work_dir)
    if (!is.null(claim)) {
      on.exit(tmp_space_release(claim_root, claim), add = TRUE)
      dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
      fasterq_temp_dir <- work_dir
    } else {
      message("- Not enough claimable temp space (", round(need_gb, 1), " GB), extracting on the output drive")
      fasterq_temp_dir <- outdir
    }
  }
  using_temp_dir <- !is.null(claim)
  threads <- paste("--threads", resource_threads("fasterq_dump", if (using_temp_dir) 24L else 6L))
  temp_path <- sra_path
  if (using_temp_dir) {
    message("- Copying file to temp drive..")
    temp_path <- file.path(fasterq_temp_dir, accession)
    if (!isTRUE(file.copy(sra_path, temp_path))) stop("Copying .sra file to temp drive failed (disk full?)")
  }
  ret <- system2(sratoolkit_binary,
                 c(temp_path, "-f", progress_bar, "-t", fasterq_temp_dir,
                   threads, "--split-files", "--skip-technical",
                   "--outdir", fasterq_temp_dir)
  )

  # Some SINGLE archives contain a zero-length technical mate: --split-files then writes only RUN_1.fastq (and maybe an
  # empty RUN_2.fastq) although there is one biological read. Normalize to RUN.fastq before the copy/compress steps.
  # A non-empty RUN_2.fastq (two real reads per spot) is left to the rule below and validate_fastq_download().
  if (ret == 0 && !PAIRED_END) {
    numbered <- paste0(temp_path, "_1.fastq")
    second <- paste0(temp_path, "_2.fastq")
    unnumbered <- paste0(temp_path, ".fastq")
    second_empty <- !file.exists(second) || isTRUE(file.info(second)$size == 0)
    if (!file.exists(unnumbered) && file.exists(numbered) && second_empty) {
      if (file.exists(second)) file.remove(second)
      if (!file.rename(numbered, unnumbered)) stop("Could not normalize single-end FASTQ name")
    }
  }
  out_file_temp <- paste0(temp_path, if(PAIRED_END) c("_1", "_2"), ".fastq")
  # a run labelled SINGLE can hold two reads per spot (--split-files then writes _1/_2): take what was written,
  # validate_fastq_download() keeps read 1
  if (ret == 0 && !all(file.exists(out_file_temp)) && all(file.exists(paste0(temp_path, c("_1", "_2"), ".fastq"))))
    out_file_temp <- paste0(temp_path, c("_1", "_2"), ".fastq")
  out_suffix <- substring(out_file_temp, nchar(temp_path) + 1)

  if (ret != 0) {
    # Keep the cached archive when extraction used the output drive.
    # Only a private scratch copy belongs to this failed extraction.
    rm_files <- c(out_file_temp, if (using_temp_dir) temp_path)
    file.remove(rm_files[file.exists(rm_files)])
    stop("Fasterq dump failed!")
  }
  if (isTRUE(PAIRED_END)) {
    remove_unpaired_fastqs(out_file_temp, paste0(temp_path, ".fastq"))
  }
  if (using_temp_dir) {
    message("- Copying file back to main drive..")
    stopifnot(all(file.exists(out_file_temp)))
    out_file <- paste0(sra_path, out_suffix)
    if (!all(file.copy(out_file_temp, out_file, overwrite = TRUE)))
      stop("Copying fastq back to main drive failed (disk full?)")
    # work dir (with any lite file / fasterq.tmp.* leftovers) is removed by the claim release
  }

  # Compress the output if needed
  if (compress) {
    # sra_path already includes outdir: fs::path_join(c(outdir, <absolute path>)) doubled it (fs 2.x), so pigz never
    # found the file and every .sra route with compress = TRUE fell through to EBI / fastq-dump
    filenames <- paste0(sra_path, out_suffix)
    for (filename in filenames) {
      ret <- system2("pigz", c("-f", "--best", filename))
      stopifnot("pigz exited with non-zero exit code" = ret == 0)
    }
  }
  return(ret == 0)
}

remove_unpaired_fastqs <- function(mates, candidates) {
  if (!all(file_test("-f", mates))) return(character())

  unpaired <- candidates[file_test("-f", candidates)]
  for (path in unpaired) {
    # The count is for the log only: a leftover truncated by an interrupted earlier attempt must still be removed,
    # or every retry stops here again.
    reads <- tryCatch(count_unpaired_fastq_reads(path), error = function(e) NA_real_)
    if (!file.remove(path)) stop("Could not remove extra FASTQ: ", path)
    message("Removed extra FASTQ ", basename(path), " (",
            if (is.na(reads)) "truncated or unreadable" else
              paste(format(reads, scientific = FALSE, trim = TRUE), "reads"), ")")
  }
  invisible(unpaired)
}

count_unpaired_fastq_reads <- function(path) {
  con <- gzfile(path, "rt") # Reads both plain and gzip files.
  on.exit(close(con))
  lines <- 0
  repeat {
    chunk <- readLines(con, n = 40000L, warn = FALSE)
    lines <- lines + length(chunk)
    if (length(chunk) < 40000L) break
  }
  if (lines %% 4 != 0) stop("Incomplete FASTQ record in ", path)
  lines / 4
}

#'
#' Check 2 files for paired end etc.
#' Validate no other files exist that should not be there, try to remove
#' @noRd
cleanup_and_validate_fastq_download <- function(accession, outdir, PAIRED_END,
                                                compress, suffix = ".fastq",
                                                compression_format = ".gz") {
  if(!compress) {
    compression_format <- compression_format_regex <- ""
  } else compression_format_regex <- paste0("\\", compression_format)
  # An accession can be a prefix of a sibling with a different layout.
  filenames_all <- filenames <- list.files(outdir, pattern = paste0("^", accession, "([_.]|$)"))
  if (length(filenames) == 0) stop("There are no files with pattern ", accession, "in directory: ",
                                   outdir)
  suffix_regex <- paste0("\\", suffix, compression_format_regex)
  # An uncompressed copy next to its compressed file (e.g. left by a failed .sra route before the EBI fallback) must
  # reach validate_fastq_download(), which deletes it: left on disk it made run_files_organizer() fail at trim.
  stale_plain <- if (compress) {
    plain <- grep(paste0("\\", suffix, "$"), filenames, value = TRUE)
    plain[paste0(plain, compression_format) %in% filenames]
  }
  filenames <- grep(suffix_regex, filenames, value = TRUE)
  if (length(filenames) == 0) stop("Accession found, but no file with valid suffix: ", suffix_regex,
                                   "Found accession files: ", paste(filenames_all, collapse = ", "))
  # TODO: Check this is correct, If special format .lite fastq, remove the larger file
  lite_file_format <- paste0(accession, c("", "_1"), suffix, compression_format)
  if (setequal(filenames, lite_file_format)) {
    lite_file_regex <- paste0("^", accession, "_1", suffix_regex, "$")
    lite_file <- list.files(outdir, lite_file_regex, full.names = TRUE)
    message("Removing detected 'lite file' from SRA: ", lite_file)
    file.remove(lite_file)
    filenames <- filenames[grep(lite_file_regex, filenames, invert = TRUE)]
    stopifnot(length(filenames) == 1)
  }
  filenames <- c(filenames, stale_plain[paste0(stale_plain, compression_format) %in% filenames])
  return(validate_fastq_download(filenames, accession, PAIRED_END, compress,
                                 outdir))
}

#' Check if fastq-dump returned either a single accession.fastq file or
#' two accession_(1,2).fastq files and whether it matches LibraryLayout
#' TODO: figure out what to do otherwise
#' @noRd
validate_fastq_download <- function(filenames, accession, PAIRED_END, is_compressed = FALSE,
                                    outdir, suffix = ".fastq", compression_format = ".gz") {

  # Both cleanup passes below used to check only the bare accession name
  # (accession.fastq / accession.fastq.gz) -- for a PAIRED-END download
  # the real files are accession_1.* / accession_2.*, so this
  # duplicate-compression cleanup never ran for paired-end at all. A
  # paired-end download left with both a stray compressed AND
  # uncompressed copy of each read (a real, reproducible leftover from
  # a retried/interrupted download, confirmed live,
  # PRJNA673613/SRR12958771, 2026-10-06) fell through to the final
  # "invalid filenames" branch below and got deleted outright,
  # discarding an otherwise fully successful download. Loop over both
  # expected base names for paired-end instead of just the one.
  expected_bases <- if (PAIRED_END) paste0(accession, c("_1", "_2")) else accession
  if (is_compressed) {
    suffix_old <- suffix
    for (base in expected_bases) {
      non_compressed_version <- paste0(base, suffix_old)
      if (non_compressed_version %in% filenames) {
        warning("Non compressed version of ", suffix, " found in directory,
                deleting noncompressed version!")
        file.remove(file.path(outdir, non_compressed_version))
        filenames <- filenames[!(filenames %in% non_compressed_version)]
      }
    }
    suffix <- paste0(suffix, compression_format)
  } else {
    suffix_old <- paste0(suffix, compression_format)
    for (base in expected_bases) {
      compressed_version <- paste0(base, suffix_old)
      if (compressed_version %in% filenames) {
        warning("Compressed version of ", suffix, " found in directory,
                deleting compressed version!")
        file.remove(file.path(outdir, compressed_version))
        filenames <- filenames[!(filenames %in% compressed_version)]
      }
    }
  }
  # The old fastq-dump fallback (used when both the AWS/SRA-toolkit path
  # and the EBI fallback fail, e.g. no EBI network access -- verified
  # live for SRR27790697) names its SINGLE-end output <accession>_1.fastq,
  # not the plain <accession>.fastq every other download path and the
  # rest of the pipeline expects. Rather than erroring and deleting a
  # fully, correctly downloaded file over a naming quirk, a lone
  # <accession>_1.fastq for a SINGLE-end run is renamed to the plain
  # name and treated as valid.
  single_end_1_suffix_only <- !PAIRED_END && setequal(filenames, paste0(accession, "_1", suffix))
  if (single_end_1_suffix_only) {
    old_path <- file.path(outdir, paste0(accession, "_1", suffix))
    new_path <- file.path(outdir, paste0(accession, suffix))
    message("fastq-dump fallback returned ", basename(old_path),
           " for a SINGLE-end run -- renaming to ", basename(new_path))
    file.rename(old_path, new_path)
    filenames <- paste0(accession, suffix)
  }
  # SRA sometimes labels a run SINGLE although every spot holds two reads (e.g. PRJNA1029246: 2 x 150 nt, read 1 =
  # insert + adapter). Use read 1 as the single-end file, as for SINGLE runs in general, and drop read 2.
  mates <- paste0(accession, c("_1", "_2"), suffix)
  if (isTRUE(PAIRED_END)) {
    # A bare FASTQ can also be left over from an earlier SINGLE download.
    unpaired <- paste0(accession, c(suffix, suffix_old))
    if (all(mates %in% filenames) && all(filenames %in% c(mates, unpaired))) {
      removed <- remove_unpaired_fastqs(file.path(outdir, mates),
                                        file.path(outdir, unpaired))
      filenames <- setdiff(filenames, basename(removed))
    }
  }
  if (!isTRUE(PAIRED_END) && setequal(filenames, c(mates, paste0(accession, suffix)))) {
    # SINGLE run with two reads per spot, re-extracted next to the read-1 file a previous attempt already renamed to
    # the bare name (PRJNA1007379/SRR25702608, 2026-11-29). The fresh mates win; the stale bare file is replaced below.
    message(accession, ": removing bare FASTQ left by an earlier extraction; using the fresh read 1")
    file.remove(file.path(outdir, paste0(accession, suffix)))
    filenames <- mates
  }
  two_reads <- setequal(filenames, mates)
  if (!PAIRED_END && two_reads) {
    message(accession, ": LibraryLayout is SINGLE but SRA returned two reads per spot; using read 1, removing read 2")
    file.remove(file.path(outdir, paste0(accession, "_2", suffix)))
    file.rename(file.path(outdir, paste0(accession, "_1", suffix)), file.path(outdir, paste0(accession, suffix)))
    filenames <- paste0(accession, suffix)
  }
  if (setequal(filenames, paste0(accession, suffix))) {
    stopifnot(
      "extracted one fastq, but LibraryLayout is not SINGLE" =
        !PAIRED_END
    )
  } else if (setequal(filenames, mates)) {
    stopifnot(
      "extracted two fastqs, but LibraryLayout is not PAIRED" =
        PAIRED_END
    )
  } else {
    invalid <- filenames[filenames == paste0(accession, suffix) |
                         (startsWith(filenames, paste0(accession, "_")) & endsWith(filenames, suffix))]
    if (length(invalid)) fs::file_delete(file.path(outdir, invalid))
    stop(
      "Deleting .fastq suffix files, invalid filenames returned from fasterq-dump: ",
      paste(filenames, collapse = " ")
    )
  }
  return(filenames)
}

find_ascp_srr_url <- function(run_accession) {
  # A failing or slow ENA filereport API (GSE282943/SRR31521213, 2026-12-08) must not kill the study fetch:
  # no ASCP url means download_raw_srr() continues with the EBI-fastq / NCBI fastq-dump route for this run.
  # (ORFik >= 1.29.31 retries the call itself; older ORFik errors on the first failure.)
  tryCatch(ORFik::find_url_ebi(run_accession, ebi_file_format = "sra_ftp", convert_to_ascp = TRUE),
           error = function(e) {
             message("ENA url lookup failed for ", run_accession, " (", conditionMessage(e), "), skipping ascp")
             character()
           })
}

#' GB a fasterq-dump extraction on a temp drive needs at most
#'
#' Copied .sra file + fastq output + fasterq-dump's own scratch (about the
#' output size), plus 10 percent. The output estimate is
#' \code{estimate_fastq_tmp_gb()} when the run's SraRunInfo row is known,
#' otherwise 5x the .sra size (x2 for paired end), as before.
#' @noRd
fasterq_tmp_need_gb <- function(accession, outdir, PAIRED_END, study_info_dt = NULL) {
  sra_file <- fs::path_join(c(outdir, accession))
  sra_gb <- if (file.exists(sra_file)) file.size(sra_file) / 1024^3 else 0
  fastq_gb <- NA_real_
  if (!is.null(study_info_dt) && accession %in% study_info_dt$Run)
    fastq_gb <- tryCatch(estimate_fastq_tmp_gb(study_info_dt[Run == accession])$total_GiB, error = function(e) NA_real_)
  if (is.na(fastq_gb) || fastq_gb <= 0)
    fastq_gb <- (if (sra_gb > 0) 5 * sra_gb else 5) * ifelse(PAIRED_END, 2, 1)
  1.1 * (sra_gb + 2 * fastq_gb)
}

check_tempdir_has_space_sra_to_fastq <- function(accession, outdir, tempdir, PAIRED_END, study_info_dt = NULL) {
  file <- fs::path_join(c(outdir, accession))
  if (!is.null(study_info_dt)) {
    if (!(accession %in% study_info_dt$Run)) {
      stop("accession '", accession, "' was not found in proved study_info_dt!")
    }
    dt_row <- study_info_dt[Run == accession]
    file_extracted_gb <- estimate_fastq_tmp_gb(dt_row)$total_GB
  } else if (!file.exists(file)) {
    file_extracted_gb <- 5 # Set a guess, TODO: make safe
    file_extracted_gb <- ifelse(PAIRED_END, file_extracted_gb*2, file_extracted_gb)
  } else {
    file_extracted_gb <- 5*(file.size(file) / (1024^3))
    file_extracted_gb <- ifelse(PAIRED_END, file_extracted_gb*2, file_extracted_gb)
  }

  tempdir_free_gb <- get_system_usage(drive = ORFik::detect_drive(tempdir))$Drive_Free
  tempdir_free_gb <- as.numeric(sub("[a-z]+|[A-Z]+", "", tempdir_free_gb))

  dir_to_use <- ifelse(file_extracted_gb > tempdir_free_gb, outdir, tempdir)
  if (is.na(dir_to_use)) dir_to_use <- outdir
  return(dir_to_use)
}

#' Estimate a run's decompressed fastq size
#'
#' Pure arithmetic estimate from read count/length, no files touched.
#' @param dt_row 1-row data.table/data.frame with `Run`, `spots`, `bases`,
#' `avgLength`, `LibraryLayout`
#' @param read_len numeric, override the read length instead of deriving
#' it from `dt_row`
#' @param header_template character, fastq header template used to
#' estimate per-read header byte count
#' @param plus_repeats_header logical, whether the "+" line repeats the
#' full header (vs. just "+")
#' @param newline_bytes integer, bytes per line terminator
#' @return list with `Run`, `LibraryLayout`, `reads`, `read_length`, and
#' size estimates (`total_bytes`, `total_GB`, `total_GiB`)
#' @noRd
estimate_fastq_tmp_gb <- function(dt_row,
                                  read_len = NULL,
                                  header_template = "{run}.{i} {i} length={L}",
                                  plus_repeats_header = TRUE,
                                  newline_bytes = 1L) {
  # dt_row: 1-row data.table/data.frame with Run, spots, bases, avgLength, LibraryLayout
  # Returns: list with bytes + human-friendly GB/GiB

  run <- as.character(dt_row[["Run"]])
  layout <- toupper(as.character(dt_row[["LibraryLayout"]]))
  spots <- as.numeric(dt_row[["spots"]])
  bases <- as.numeric(dt_row[["bases"]])
  avgL <- suppressWarnings(as.numeric(dt_row[["avgLength"]]))

  # Determine read length
  L <- read_len
  if (is.null(L) || is.na(L)) {
    if (!is.na(avgL) && avgL > 0) {
      L <- avgL
    } else {
      # fallback from bases/spots for SINGLE; for PAIRED we approximate per-read length = bases/(2*spots)
      L <- if (layout == "PAIRED") bases / (2 * spots) else bases / spots
    }
  }
  L <- as.integer(round(L))

  # Determine number of reads
  n_reads <- if (layout == "PAIRED") 2 * spots else spots
  n_reads <- as.numeric(n_reads)

  # Average digit count of i from 1..n_reads (fast exact formula, no loops)
  sum_digits_1_to_n <- function(n) {
    n <- as.numeric(n)
    if (n <= 0) return(0)
    total <- 0
    # count digits in blocks: 1-9, 10-99, ...
    k <- 1
    start <- 1
    repeat {
      end <- min(n, 10^k - 1)
      if (end < start) break
      total <- total + k * (end - start + 1)
      if (end == n) break
      k <- k + 1
      start <- 10^(k - 1)
    }
    total
  }

  sum_d <- sum_digits_1_to_n(n_reads)
  avg_d <- sum_d / n_reads

  # Compute fixed part of header length (in chars/bytes) excluding the {i} occurrences.
  # We assume ASCII for these header fields (true for typical SRA headers), so chars == bytes.
  # Build a representative header with i replaced by "" and L/run filled in, then measure.
  header_fixed <- header_template
  header_fixed <- gsub("\\{run\\}", run, header_fixed, fixed = FALSE)
  header_fixed <- gsub("\\{L\\}", as.character(L), header_fixed, fixed = FALSE)
  header_fixed <- gsub("\\{i\\}", "", header_fixed, fixed = FALSE)
  fixed_chars <- nchar(header_fixed, type = "chars")

  # header bytes per read:
  # '@' + header + '\n'  => 1 + (fixed + (#i_occurrences * avg_d)) + newline
  i_occurrences <- lengths(regmatches(header_template, gregexpr("\\{i\\}", header_template)))
  header_line_bytes <- 1 + (fixed_chars + i_occurrences * avg_d) + newline_bytes

  # plus line bytes:
  plus_line_bytes <- if (plus_repeats_header) {
    1 + (fixed_chars + i_occurrences * avg_d) + newline_bytes  # '+' + same header + \n
  } else {
    1 + newline_bytes # "+\n"
  }

  # seq + qual line bytes
  seq_line_bytes  <- L + newline_bytes
  qual_line_bytes <- L + newline_bytes

  bytes_per_read <- header_line_bytes + seq_line_bytes + plus_line_bytes + qual_line_bytes
  total_bytes <- bytes_per_read * n_reads

  list(
    Run = run,
    LibraryLayout = layout,
    reads = n_reads,
    read_length = L,
    plus_repeats_header = plus_repeats_header,
    header_template = header_template,
    avg_index_digits = avg_d,
    bytes_per_read = bytes_per_read,
    total_bytes = total_bytes,
    total_GB  = total_bytes / 1e9,
    total_GiB = total_bytes / 1024^3
  )
}


#' Delete leftover pre-format `.sra` files for a set of accessions
#' @param outdir character, directory to look in
#' @param accessions character vector of run accessions
#' @param delete_srr_preformat logical, default TRUE. FALSE is a no-op.
#' @return invisible(NULL)
#' @noRd
delete_existing_preformat_files <- function(outdir, accessions, delete_srr_preformat = TRUE) {
  preformat_files <- fs::path(outdir, accessions)
  delete_srr_preformat <- delete_srr_preformat && any(file.exists(preformat_files))
  if(delete_srr_preformat) {
    fs::file_delete(preformat_files[file.exists(preformat_files)])
  }
}

#' Install ascp (IBM Aspera Connect), if not already installed
#'
#' Default location matches Aspera Connect's own default non-root install
#' path (a hidden dotfolder under home, same as its official installer),
#' which is also what \code{\link{download_sra_ascp}} looks for by default.
#' @param path path to the ascp binary, relative to the home directory,
#' default ".aspera/connect/bin/ascp".
#' @return path to runnable ascp, only ever returned if it exists.
install_ascp <- function(path = ".aspera/connect/bin/ascp") {
  install_path <- fs::path_home(path)
  if (file.exists(install_path)) return(install_path)
  message("Installing ascp to default location: ", install_path)
  if (.Platform$OS.type != "unix")
    stop("On windows OS, run through WSL!")
  is_linux <- Sys.info()[1] == "Linux"
  if (!is_linux)
    stop("Mac ascp install not yet implemented. A working download URL is known ",
         "(https://d3gcli72yxqn2z.cloudfront.net/downloads/connect/latest/bin/",
         "ibm-aspera-connect_4.2.19.956-HEAD_macOS_x86_64.pkg), but the silent-install ",
         "invocation and resulting ascp path are unverified without a Mac to test on.")
  # The previous IBM delivery host (ak-delivery04-mul.dhe.ibm.com) was
  # retired; this CloudFront URL was confirmed working 2026-09-21.
  archive_url <- "https://d3gcli72yxqn2z.cloudfront.net/downloads/connect/latest/bin/ibm-aspera-connect_4.2.19.956-HEAD_linux_x86_64.tar.gz"
  tmp_archive <- file.path(tempdir(), "aspera.tar.gz")
  download.file(archive_url, tmp_archive)
  # Do not assume the archive's internal installer name matches our local
  # download filename -- list it first and find the real .sh entry.
  entries <- untar(tmp_archive, list = TRUE)
  installer <- entries[grepl("\\.sh$", entries)]
  if (length(installer) != 1)
    stop("Could not identify a unique Aspera Connect install script inside the downloaded archive")
  untar(tmp_archive, exdir = dirname(tmp_archive))
  sh <- file.path(dirname(tmp_archive), installer)
  system(paste("chmod +x", sh))
  system(sh)
  if (!file.exists(install_path) || file.access(install_path, mode = 1) != 0)
    stop("ascp installation failed: ", install_path, " does not exist or is not executable after running the installer")
  message("done")
  return(install_path)
}

#' Install aws (AWS CLI v2), if not already installed
#'
#' @param path path to the aws binary, relative to the home directory,
#' default "bin/aws".
#' @return path to runnable aws, only ever returned if it exists.
install_aws <- function(path = "bin/aws") {
  install_path <- fs::path_home(path)
  if (file.exists(install_path)) return(install_path)
  message("Installing aws to default location: ", install_path)
  if (.Platform$OS.type != "unix")
    stop("On windows OS, run through WSL!")
  is_linux <- Sys.info()[1] == "Linux"
  if (!is_linux) stop("Implement")
  base_url <- "https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip"
  tmp_archive <- file.path(tempdir(), "aws-cli.zip")
  download.file(base_url, tmp_archive)
  exdir <- file.path(tempdir(), "aws-cli-extracted")
  dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
  # Do not assume the zip's internal layout -- list it first and find the
  # real "install" script entry (official layout nests it under "aws/").
  entries <- unzip(tmp_archive, list = TRUE)$Name
  installer <- entries[basename(entries) == "install"]
  if (length(installer) != 1)
    stop("Could not identify a unique AWS CLI install script inside the downloaded archive")
  unzip(tmp_archive, exdir = exdir)
  # unzip() does not preserve the zip's stored Unix executable bits, so the
  # bundled "dist/aws" binary the install script depends on (and everything
  # else in dist/) comes out non-executable even after chmod'ing the
  # top-level install script alone.
  system(paste("chmod -R +x", file.path(exdir, dirname(installer))))
  sh <- file.path(exdir, installer)
  bin_dir <- dirname(install_path)
  dir.create(bin_dir, showWarnings = FALSE, recursive = TRUE)
  install_dir <- file.path(bin_dir, "aws-cli")
  system(paste(sh, "-i", install_dir, "-b", bin_dir))
  if (!file.exists(install_path) || file.access(install_path, mode = 1) != 0)
    stop("aws installation failed: ", install_path, " does not exist or is not executable after running the installer")
  message("done")
  return(install_path)
}
