#' Helper function to find the main adapter in a .fastq.gz file
#' @param file full path to fastq file to check with qc. Supports both
#' ".gz" and non compressed.
#' @param nreads integer, default 6000000 (6e6),
#' number of reads to read in for check
#' @param adapters_file = fs::path(tempdir(), "adapter_candidates.txt"),
#'  will use a internal set of known adapters, saved to a tempfile.
#' @return adapter candidates
#' @export
#' @examples
#' # Define parameters
#' n_strings <- 500000  # Number of strings
#' fixed_total_size <- 51
#' string_length <- seq(20, 33)  # Length of each string
#' string_lengths <- sample(string_length, n_strings, replace = TRUE)  # Length of each string
#' letters <- c("A", "T", "C", "G")  # DNA letters
#' # Generate random DNA strings
#' all_chars <- DNAString(paste(sample(letters, sum(string_lengths), replace = TRUE), collapse = ""))
#' dna_strings <- DNAStringSet(successiveViews(all_chars, width = string_lengths))
#' # View the first few strings
#' head(dna_strings)
#'
#' # Make barcode, dna, adapter
#' illumina_true_seq <- DNAStringSet(DNAString("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"))
#' barcode5p <- DNAStringSet(DNAString("AATTGG"))
#' barcode3p <- DNAStringSet(DNAString("AATTGG"))
#' dna <- DNAStringSet(paste0(barcode5p, dna_strings, barcode3p, illumina_true_seq))
#' dna <- subseq(dna, 1, fixed_total_size)
#' names(dna) <- paste0("seq_", seq(length(dna)))
#' qualities <- substr("#<GGGGIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIFFFFFFGGGGGGGGG", 1, fixed_total_size)
#' mcols(dna)$qualities <- rep(BStringSet(qualities), length(dna))
#'
#' tempfile <- tempfile(fileext = ".fastq")
#' writeXStringSet(dna, tempfile, format = "fastq")
#'
#' fastqc_adapters_info(tempfile, 1e6)
fastqc_adapters_info <- function(file, nreads = 2e6,
                                 adapters_file = fs::path(tempdir(), "adapter_candidates.txt"),
                                 adapter_manual_dir = dirname(file[1])) {
  manual_defined_adapters <- file.path(adapter_manual_dir, "adapters_manual.csv")
  if (file.exists(manual_defined_adapters)) {
    message("Using manually defined adapters from file")
    adapters <- fread(manual_defined_adapters, header = TRUE)
    # Match the run id from the file name first: the file's folder need not hold the other runs of the table
    # (paired footprint mates are trimmed from <trim>/.mate_input/<Run>/<Run>.fastq, a folder with only that run;
    # the folder listing below then failed on the table's first row and the manual adapter was silently ignored,
    # PRJNA951361 wave 3 re-trim 2026-11-27).
    hit <- manual_adapter_row_for_file(adapters$Run, file)
    if (length(hit) == 1) return(adapters[hit]$adapter)
    adapters[, LibraryLayout := "SINGLE"]
    run_to_path <- try(unlist(run_files_organizer(adapters, dirname(file))), silent = TRUE)
    if (is(run_to_path, "try-error")) {
      # TODO: make this more failsafe
      adapters[, LibraryLayout := "PAIRED"]
      run_to_path <- unlist(heads(run_files_organizer(adapters, dirname(file)), 1))
    }

    index <- run_to_path == ORFik:::pasteDir(path.expand(file))
    if (sum(index) != 1) stop("Could not find Run id matching file: ", file)
    return(adapters[index]$adapter)
  }
  message("- Auto detecting adapter with fastQC candidate list:")
  # Create and save the candidate adapter table.
  candidates <- adapter_list(adapters_file)

  adapters <- fastqc_parse_adapters(file, nreads, adapters_file)

  status <- attributes(adapters)$status
  no_adapter_found <- status == "pass" | nrow(adapters) == 0
  if (no_adapter_found) {
    message("- No adapter found, searching with 5x reads sampled")
    adapters <- fastqc_parse_adapters(file, nreads*5, adapters_file)

    status <- attributes(adapters)$status
    no_adapter_found <- status == "pass" | nrow(adapters) == 0
    if (no_adapter_found) {
      message("- No adapter found, returning disable")
      return("disable")
    }
  }
  adapter_name <- names(which.max(colSums(adapters[, -c("#Position")])))
  found_adapter <- candidates[name %in% adapter_name]$value
  names(found_adapter) <- candidates[name %in% adapter_name]$name
  return(found_adapter)
}

#' Row(s) of a manual adapter table whose Run is the run of a raw fastq file
#'
#' Matches \code{<prefix><Run><mate suffix>.<format>[.gz]} on the base name (prefixes "", trimmed[2]_,
#' collapsed_trimmed[2]_; mate suffixes "", _1/_2, _R1_001/_R2_001), so a run id that is a prefix of another
#' (SRR1 vs SRR10) cannot match.
#' @param runs character, the table's Run column
#' @param file character, path to the fastq/fasta file
#' @return integer indices into \code{runs}
#' @noRd
manual_adapter_row_for_file <- function(runs, file) {
  b <- basename(file[1])
  pat <- paste0("^(collapsed_)?(trimmed2?_)?", runs, "(_[12]|_R[12]_001)?\\.(fastq|fq|fa|fasta)(\\.gz)?$")
  which(vapply(pat, grepl, logical(1), x = b, USE.NAMES = FALSE))
}

fastqc_parse_adapters <- function(file, nreads, adapters_file =
                                  fs::path(tempdir(), "adapter_candidates.txt")) {

  qc_report_path <- run_fastqc(file, nreads, adapters_file)
  # The report dir (html, zip, extracted folder) is only needed for parsing;
  # R would otherwise keep it in tempdir() until the session exits (forever
  # after a crash).
  on.exit(unlink(dirname(dirname(qc_report_path)), recursive = TRUE), add = TRUE)
  return(read_fastq_adapter_output(qc_report_path))
}

#' Read fastqc output (subset adapter)
#'
#' Parse the report and return the adapter sequence with most hits
#' (or "disable" if none found). Threshold defined by fastqc and
#' "fail" means adapter was found.
read_fastq_adapter_output <- function(qc_report_path) {
  report <- fread(text = readLines(qc_report_path), fill = Inf)

  adapter_section_index <- grep("^>>Adapter Content", report$V1)
  adapters <- report[-c((seq(adapter_section_index + 1)), nrow(report)),]
  colnames(adapters) <- unlist(report[adapter_section_index + 1,])
  score_columns <- adapters[, -1]
  adapters <- cbind(`#Position` = adapters[, `#Position`], score_columns[, (names(score_columns)) := lapply(.SD, as.numeric)])
  status <- report[adapter_section_index, 2][[1]]
  attributes(adapters) <- c(attributes(adapters), status = status, qc_report_path = qc_report_path)
  return(adapters)
}

run_fastqc <- function(file, nreads, adapters_file) {
  stopifnot(file.exists(file))
  stopifnot(file.exists(adapters_file))
  if (!nzchar(Sys.which("fastqc"))) stop("fastqc not found on PATH")
  if (!nzchar(Sys.which("java"))) stop("java (needed by fastqc) not found on PATH")

  file_extension <- tools::file_ext(file)
  cat <- ifelse(file_extension == "gz", "zcat ", "cat ")
  temp_dir_unique <- tempfile()
  if (!dir.create(temp_dir_unique)) stop("fastqc: cannot create ", temp_dir_unique, " (tempdir not writable?)")
  free_gb <- suppressWarnings(as.numeric(system2("df", c("-Pk", shQuote(temp_dir_unique)), stdout = TRUE)[2] |>
                                           strsplit("[[:space:]]+") |> unlist() |> (\(x) x[4])()) / 1e6)
  if (isTRUE(free_gb < 1)) stop("fastqc: less than 1 GB free in ", dirname(temp_dir_unique))
  nreads <- nreads*4 # 4 lines per read

  res <- system(paste0(
    cat, file,
    " 2>/dev/null | head -n ", format(nreads, scientific = FALSE),
    " | fastqc stdin --extract",
    " --adapters ", adapters_file,
    " -o ", temp_dir_unique
  ))
  qc_report_path <- fs::path(temp_dir_unique, "stdin_fastqc", "fastqc_data.txt")
  if (!file.exists(qc_report_path)) stop("fastqc produced no report (exit status ", res, ") for ", file)
  return(qc_report_path)
}

#' Known adapter name/sequence pairs
#'
#' Writes the built-in candidate table to `candidates_file` on first call;
#' re-reads it from disk on later calls.
#' @param candidates_file character, path to read/write the table
#' @return data.table with `name`/`value` columns
#' @noRd
adapter_list <- function(candidates_file = fs::path(tempdir(), "adapter_candidates.txt")) {

  if (!file.exists(candidates_file)) {
    candidates <- data.table::rbindlist(list(
      list(name = "Illumina Universal Adapter",    value = "AGATCGGAAGAG"), #AGATCGGAAGAGCACACGTCTGAACTCCAGTCA
      list(name = "Illumina Small RNA 3' Adapter", value = "TGGAATTCTCGG"),
      list(name = "Illumina Small RNA 5' Adapter", value = "GATCGTCGGACT"),
      list(name = "Nextera Transposase Sequence",  value = "CTGTCTCTTATA"),
      list(name = "SOLID Small RNA Adapter",       value = "CGCCTTGGCCGT"),
      list(name = "Ingolia 2012 adapter",          value = "CTGTAGGCACCA"),#CTGTAGGCACCATCAAT
      list(name = "Illumina Uni. Adapter var2",    value = "ATCGTAGATCGG"), #ATCGTAGATCGGAAG
      list(name = "RiboLace adapter",    value = "TCTCCTTGCATA"), #TCTCCTTGCATAATCACCAACC
      list(name = "polyA",   value = "AAAAAAAAAA"),
      list(name = "polyT",   value = "TTTTTTTTTT"),
      list(name = "polyN",   value = "NNNNNNNNNN"),
      list(name = "New CAC", value = "CACTCGGGCACC"), #CACTCGGGCACCAAGGA
      list(name = "New GTG", value = "GTGTCAGTCACT"),#GTGTCAGTCACTTCCAGCGG
      list(name = "New TGT", value = "TGTAGGCACCAT"), #TGTAGGCACCATC
      list(name = "New TCG", value = "TCGTATGCCGTC") #TCGTATGCCGTCTTCTGCTTG
    ))
    data.table::fwrite(
      candidates,
      file = candidates_file, sep = "\t", col.names = FALSE
    )
  } else {
    candidates <- fread(candidates_file, header = FALSE)
    stopifnot(ncol(candidates) == 2)
    colnames(candidates) <- c("name", "value")
  }
  return(candidates)
}

#' Get file path from study id
#' @param runs a data.table of study, with columns Run and LibraryLayout
#' @param source_dir character path, directory to match study ids
#' @param exclude formats to exclude, default: c("","json", "html", "md5")
#' @param format formats to search for, default: c(".fastq", ".fq", ".fa", ".fasta")
#' @param compressions character, suffixes to allow for formats,
#' default: c("", ".gz")
#' @param prefixes a list of length 2: prefixes allowed for files, default
#' list(c("", "trimmed_", "collapsed_trimmed_"), c("", "trimmed2_", "collapsed_trimmed2_"))
#' @param paired_end_suffixes a list of length 2: suffixes allowed for files, default
#' list(c("_1", "_2"), c("_R1_001", "_R2_001"))
#' @return a list of character vectors (paths)
#' @export
run_files_organizer <- function(runs, source_dir, exclude = c("","json", "html", "md5"),
                                format = c(".fastq", ".fq", ".fa", ".fasta"),
                                compressions = c("", ".gz"),
                                prefixes = list(c("", "trimmed_", "collapsed_trimmed_"),
                                                c("", "trimmed2_", "collapsed_trimmed2_")),
                                paired_end_suffixes = list(c("_1", "_2"), c("_R1_001", "_R2_001")),
                                extra_files_warning = TRUE) {
  stopifnot(is(runs, "data.table"))
  stopifnot(all(c("Run", "LibraryLayout") %in% colnames(runs)))

  if (!all(dir.exists(source_dir))) stop("Input directory of runs does not exist!")
  files <- list.files(source_dir, full.names = TRUE)
  files <- files[!(tools::file_ext(files) %in% exclude)]
  if (length(files) == 0) stop("There are no files of specified formats + compressions
                               in this directory!")
  if (length(files) > sum(ifelse(runs$LibraryLayout == "SINGLE", 1, 2)) & extra_files_warning)
    warning("You have additional files of wanted format in the folder, please move them!")

  all_files <-
    lapply(seq_len(nrow(runs)), function(i)
      run_files_organizer_internal(i, runs, files, format, compressions,
                                   prefixes, paired_end_suffixes))

  file_vec <- unlist(all_files, use.names = FALSE)
  no_duplicates <- length(unique(file_vec)) == length(file_vec)
  stopifnot(no_duplicates)
  stopifnot(!anyNA(file_vec))
  return(all_files)
}

#' Match one run's expected fastq filename(s) against real files present
#'
#' Per-row matching logic behind `run_files_organizer()`: tries each
#' `paired_end_suffixes` variant in turn, disambiguating by `prefixes`/
#' `format`/`compressions` when a plain grep match is ambiguous.
#' @param i integer, row index into `runs`
#' @inheritParams run_files_organizer
#' @param files character vector of candidate file paths (already listed,
#' no disk I/O here)
#' @return character vector of length 1 (SINGLE) or 2 (PAIRED)
#' @noRd
run_files_organizer_internal <- function(i, runs, files,
                                         format = c(".fastq", ".fq", ".fa", ".fasta"),
                                         compressions = c("", ".gz"),
                                         prefixes = list(c("", "trimmed_", "collapsed_trimmed_"),
                                                         c("", "trimmed2_", "collapsed_trimmed2_")),
                                         paired_end_suffixes = list(c("_1", "_2"), c("_R1_001", "_R2_001"))) {
  for (paired_end_suffix in paired_end_suffixes) {
    filenames <-
      if (runs[i]$LibraryLayout == "PAIRED") {
        paste0(runs[i]$Run, paired_end_suffix)
      } else {
        runs[i]$Run
      }

    file <- grep(filenames[1], files, value = TRUE)
    file2 <- NULL
    if (length(file) == 2 & runs[i]$LibraryLayout == "PAIRED") {
      file2 <- file[2]
      file <- file[1]
    } else if(!is.na(filenames[2])) {
      file2 <- grep(filenames[2], files, value = TRUE)
    }
    if (length(file) != 0) break
  }

  file_1_single_match <- length(file) == 1
  if (!file_1_single_match) {
    if (length(file) == 0) {
      stop("Input File does not exist (Compressions checked ", paste0(compressions, collapse = ", "), ": ",
           runs[i]$Run)
    } else {
      read_1_search <- paste0(filenames[1], format,
                              rep(compressions, each = length(format)))
      read_1_search <- paste0(rep(prefixes[[1]], each = length(read_1_search)), read_1_search)

      temp_file <- file[basename(file) %in% read_1_search]
      if (length(temp_file) != 1) {
        if (length(temp_file) == 0) {
          file <- runs[i]$Run
        }
        stop("File format could not be detected ",
             file[1])
      } else file <- temp_file
    }
  }

  file_2_multi_match <- length(file2) > 1
  if (file_2_multi_match) {
    if (length(file2) == 0) {
      stop("Input File does not exist (both .gz and unzipped): ",
           runs[i]$Run)
    } else {
      read_2_search <- paste0(filenames[1], format,
                              rep(compressions, each = length(format)))
      read_2_search <- paste0(rep(prefixes[[2]], each = length(read_2_search)), read_2_search)
      temp_file <- file2[basename(file2) %in% read_2_search]
      if (length(temp_file) != 1) {
        if (length(temp_file) == 0) {
          file <- rep(runs[i]$Run, 2)
        }
        stop("File format could not be detected ",
             file[2])
      } else file2 <- temp_file
    }
  }
  return(c(file, file2))
}

#' NGS barcode detector
#' Detects both 5' and 3' barcodes
#'
#' @param pipeline a pipeline object
#' @param redownload_raw_if_needed logical, default TRUE.
#' For additional stats redownload fastq if removed.
#' @return data.table with stats for all runs in experiment
#' @examples
#' config <- pipeline_config()
#' pipelines <- pipeline_init_all(config, only_complete_genomes = TRUE, gene_symbols = FALSE, progress_report = FALSE)
#' pipeline <- pipelines[["PRJNA634994"]]
#' # barcode_detector_pipeline(pipeline, FALSE)
#' # debug(detect_adapter_and_trim)
#' # pipeline$study <- pipeline$study[Run == "SRR10846527"]
#' # barcode_detector_pipeline(pipeline, TRUE)
barcode_detector_pipeline <- function(pipeline, redownload_raw_if_needed = TRUE) {
  message("Barcode detection for study (", pipeline$accession, ")")
  dt_stats <- data.table()
  study_all <- pipeline$study

  organism <- names(pipeline$organisms)[1]
  for (organism in names(pipeline$organisms)) {
    message("- ", organism)
    study <- study_all[ScientificName == organism]
    if (!all(study$LibraryLayout == "SINGLE")) {
      message("Paired end data, can only detect barcode for single end, next experiment..")
      next
    }
    index <- pipeline$organisms[[organism]]$index
    conf <- pipeline$organisms[[organism]]$conf
    fastq_dir <- conf["fastq"]
    process_dir <- conf["bam"]
    trimmed_dir <- fs::path(process_dir, "trim")

    i <- 1
    dt_stats_org <- data.table()

    dt_stats_org <- rbindlist(lapply(seq(nrow(study)), function(i)
      barcode_detector_single(study[i], fastq_dir, process_dir, trimmed_dir,
                              redownload_raw_if_needed)))

    dt_stats <- rbindlist(list(dt_stats, dt_stats_org))
  }
  return(dt_stats)
}

#' Internal barcode detector
#'
#' @param detect_reads_to_process numeric, default 0 (process the whole
#' file, the historical/standalone behavior -- unchanged for any existing
#' caller). When \code{> 0} AND this call needs to produce its own
#' trimmed file (i.e. \code{trimmed_dir} doesn't already have one), a
#' cheap subsampled fastp pass (\code{\link{fastp_detect_sample}}) is
#' used instead of a full-file pass -- verified live to give identical
#' detected barcode sizes at a fraction of the cost (see
#' \code{\link{run_barcode_detection_and_trim}} for the numbers). Passed
#' by the pipeline-integrated caller; left at the default for the
#' standalone \code{barcode_detector_pipeline()} use case.
#' @param accepted_lengths integer, Ribo-seq read lengths that are P-shifted (\code{config$accepted_lengths_rpf},
#' passed by the pipeline through \code{options(massiveNGSpipe.accepted_lengths_rpf)}); used by
#' \code{\link{post_trim_length_guard}}. The detector itself is chosen with
#' \code{options(massiveNGSpipe.barcode_detector)}, see \code{\link{barcode_detector_mode}}.
#' @param alignment_signature NULL (default: off, behaviour unchanged) or the result of
#' \code{\link{end_alignment_signature}} on a pilot STAR pass of this run's adapter-trimmed reads (or its
#' \code{calls} table). Guarded detector only: a second vote in \code{\link{end_barcode_call}} where the templating
#' test cannot decide (untestable positions, unsupported boundary). When NULL and
#' \code{options(massiveNGSpipe.alignment_signature)} is TRUE (default under \code{options(massiveNGSpipe.detector_policy
#' = "v32")}), a 1M-read pilot pass of the detection sample is aligned to \code{options(massiveNGSpipe.pilot_index)}
#' (\code{\link{pilot_alignment_signature}}); without an index the call has no signature.
#' @import Biostrings IRanges
#' @noRd
#' @examples
#' library(massiveNGSpipe)
#' config <- ORFik::config()
#' fastq_dir <- "directory_with_fastq_run" # Change this to correct
#' stopifnot(dir.exists(fastq_dir))
#' # Specify run and paired end status. This is filename in fastq_dir, can have suffix .fastq or .fastq.gz
#' run <- data.table(Run = "SRR12031232", LibraryLayout = "SINGLE")
#' stopifnot(length(list.files(fastq_dir, pattern = paste0(run$Run, ".fastq"))))
#' output_dir <- file.path(config["bam"], basename(fastq_dir)) # Main output dir, change if wanted
#' trim_dir <- file.path(output_dir, "trim") # fastp / barcode output dir
#' dir.create(trim_dir, recursive = TRUE)
#' # Run in debug mode, press n + enter to step through, s + enter to step into sub function
#' debug(barcode_detector_single)
#' #barcode_detector_single(run,
#' #                                         fastq_dir, output_dir, trim_dir,
#' #                                         redownload_raw_if_needed = FALSE)
barcode_detector_single <- function(study_sample, fastq_dir, process_dir, trimmed_dir,
                                    redownload_raw_if_needed = TRUE,
                                    check_at_mean_size = if (barcode_detector_mode() == "guarded") 0 else 33,
                                    minimum_size = 26, max_barcode_left_size = 18,
                                    max_barcode_right_size = 18, detect_reads_to_process = 0,
                                    accepted_lengths = getOption("massiveNGSpipe.accepted_lengths_rpf",
                                                                 c(20, 21, 25:33)),
                                    alignment_signature = NULL) {
  sample <- study_sample$Run
  message("-- ", sample)
  stopifnot(is(study_sample, "data.table") && nrow(study_sample) == 1)
  # Pre-define variables
  barcode_sizes <- barcode5p_size <- barcode3p_size <- cut_left_rel_pos <- cut_right_rel_pos <- 0
  consensus_string_5p <- consensus_string_3p <- ""

  manual_specified_barcodes_file <- file.path(trimmed_dir, "barcodes_manual.csv")
  manual_specified_barcodes_exists <- file.exists(manual_specified_barcodes_file)
  if (manual_specified_barcodes_exists) {
    dt_barcode <- fread(manual_specified_barcodes_file)
    stopifnot(ncol(dt_barcode) == 3 &&
                all(colnames(dt_barcode) == c("Run", "barcode5p_size", "barcode3p_size")))
    if (sample %in% dt_barcode$Run) {
      barcode_sizes <- unlist(dt_barcode[Run == sample, 2:3], use.names = TRUE)
      barcode5p_size <- barcode_sizes["barcode5p_size"]
      barcode3p_size <- barcode_sizes["barcode3p_size"]
    } else { # table exists for other runs of the study (one-off fixes): detect this run instead of stopping
      message("barcodes_manual.csv has no row for ", sample, ": running the detector for this run")
      manual_specified_barcodes_exists <- FALSE
    }
  }

  json_file <- grep(sample, dir(trimmed_dir, "\\.json$", full.names = TRUE), value = TRUE)
  if (length(json_file) == 1 && detect_reads_to_process == 0) {
    trim_stats <- ORFik::trimming.table(trimmed_dir, json_file, TRUE)
    if (trim_stats$trim_mean_length <= check_at_mean_size) {
      return(data.table(id = sample, adapter = trim_stats$adapter,
                        barcode_detected = max(barcode_sizes) > 0,
                        max_length_raw = trim_stats$raw_mean_length,
                        mean_length_raw = trim_stats$raw_mean_length,
                        mean_length_adapter_filtered = trim_stats$trim_mean_length,
                        mean_length_adapter_barcode_filtered = NA,
                        barcode5p_size, barcode3p_size,
                        `reads_no_adapter_removed fastp(%)` = NA,
                        `reads_no_adapter_removed ORFik(%)` = NA,
                        consensus_string_5p, consensus_string_3p))
    }
  }



  file_trim <- try(run_files_organizer(study_sample, trimmed_dir)[[1]], silent = TRUE)
  # Pipeline detection must inspect raw-derived adapter-only reads, never a
  # previously barcode-trimmed final output (or a partial retry output).
  trimmed_file_exists <- !is(file_trim, "try-error") && detect_reads_to_process == 0
  if (trimmed_file_exists) {
    expected_report <- sub("/trimmed_", "/report_", sub("\\.fastq$", ".json", file_trim[1]))
    if (!file.exists(expected_report)) {
      message("Existing trimmed FASTQ has no report; regenerate detection from raw: ", sample)
      trimmed_file_exists <- FALSE
    }
  }
  file <- try(run_files_organizer(study_sample, fastq_dir)[[1]][1], silent = TRUE)
  raw_file_exists <- !is(file, "try-error")
  # Download
  if (!raw_file_exists & redownload_raw_if_needed) {
    download_sra(study_sample, fastq_dir, compress = FALSE)
    file <- try(run_files_organizer(study_sample, fastq_dir)[[1]][1], silent = TRUE)
    raw_file_exists <- !is(file, "try-error")
  }
  # Trim -- a trimmed file already on disk (e.g. from a prior standalone
  # call) is always reused as-is. Otherwise, either run the ordinary
  # full-file trim (detect_reads_to_process == 0, the historical/
  # standalone behavior), or a cheap subsampled trim purely for
  # detection purposes (detect_reads_to_process > 0, used by the
  # pipeline-integrated caller -- see run_barcode_detection_and_trim()).
  detect_dir <- NULL
  if (!trimmed_file_exists) {
    if (detect_reads_to_process > 0) {
      resolved <- resolve_adapter_for_trim(file, process_dir)
      detect_dir <- file.path(trimmed_dir, "barcode_detect_sample", sample)
      file_trim <- fastp_detect_sample(resolved$tempfile, detect_dir, resolved$adapter,
                                       detect_reads_to_process)
      if (resolved$polyN_adapter) file.remove(resolved$tempfile)
    } else {
      detect_adapter_and_trim(file, process_dir)
      file_trim <- run_files_organizer(study_sample, trimmed_dir)[[1]][1]
    }
  } else {
    file_trim <- run_files_organizer(study_sample, trimmed_dir)[[1]][1]
  }

  read_trim_report <- function(file_trim) {
    json_file <- sub("/trimmed_", "/report_", sub("\\.fastq$", ".json", file_trim))
    if (!file.exists(json_file)) stop("Json file from fastp does not exist: ", json_file)
    jsonlite::fromJSON(json_file)
  }
  a <- read_trim_report(file_trim)
  adapter <- a$adapter_cutting$read1_adapter_sequence
  if (is.null(adapter)) adapter <- "passed"

  guarded <- barcode_detector_mode() == "guarded"
  # Poly(A)-tailing libraries (e.g. GSE36892, 35 nt reads = footprint + poly(A)) have no ligated adapter, so adapter
  # detection reports "passed" and the A tail was read as a 3' "barcode" (fixed 8 nt cut). When enough reads end in an
  # A run after a footprint-sized insert, redo the detection sample with a poly(A) adapter (polyA_tail_fraction()).
  # Long reads of poly(A)-tailing + template-switching kits read THROUGH the tail into the Illumina adapter (GSE319640,
  # 2x151: insert + ~15 A + AGATCGGAAGAG): the adapter is found, but the tail stays on every insert (STAR lost ~80% as
  # too short, two runs failed P-shifting). Same switch, with a higher threshold (polyA_adapter_switch()).
  polyA <- unname(adapter_list()[name == "polyA", value])
  if (guarded && !identical(adapter, polyA) && raw_file_exists && !adapter_manually_specified(trimmed_dir, sample)) {
    tail_reads <- tryCatch(as.character(readDNAStringSet(file_trim, format = "fastq", nrec = 2e5, use.names = FALSE)),
                           error = function(e) character())
    # adapter found: the A run is followed by more read (error-rich tail, adapter remnants), so it need not end the read
    polyA_frac <- if (identical(adapter, "passed")) polyA_tail_fraction(tail_reads) else
      polyA_tail_fraction(tail_reads, min_run = 10L, anchored = FALSE)
    if (length(tail_reads) > 0 && polyA_adapter_switch(adapter, polyA_frac)) {
      message("-- ", if (identical(adapter, "passed")) "No adapter found, but " else
                paste0("Adapter ", adapter, " found after a poly(A) tail: "),
              round(100 * polyA_frac, 1), "% of trimmed reads end in a poly(A) run: using poly(A) adapter ", polyA)
      polyA_dir <- file.path(trimmed_dir, "barcode_detect_sample", paste0(sample, "_polyA"))
      file_trim <- fastp_detect_sample(file, polyA_dir, polyA,
                                       if (detect_reads_to_process > 0) detect_reads_to_process else 1e6)
      detect_dir <- c(detect_dir, polyA_dir)
      a <- read_trim_report(file_trim)
      adapter <- polyA
    }
  }
  adapter_trimmed_reads <- a$adapter_cutting$adapter_trimmed_reads
  if (is.null(adapter_trimmed_reads)) adapter_trimmed_reads <- NA
  reads_no_adapter_removed <- round(100 - (100* (adapter_trimmed_reads / a$summary$before_filtering$total_reads)), 1)
  max_size_before <- a$read1_before_filtering$total_cycles
  mean_size_before <- a$summary$before_filtering$read1_mean_length
  max_size_after <- a$summary$after_filtering$read1_mean_length
  max_size_after_all <- max_size_after

  reads_no_adapter_removed_ORFik <- NA
  fastq_cut <- NULL


  auto_detect_barcodes <- (max_size_after >= check_at_mean_size) & !manual_specified_barcodes_exists
  if (auto_detect_barcodes) {
    reads_dup <- tryCatch(as.character(readDNAStringSet(file_trim, format = "fastq", nrec = 3e5, use.names = FALSE)),
                          error = function(e) character())
    if (guarded && is.null(alignment_signature) && pilot_signature_wanted()) {
      # detector v3.2: alignment fingerprint from a pilot pass of the detection sample (options
      # massiveNGSpipe.pilot_index = the organism's STAR genomeDir, set by pipeline_trim())
      alignment_signature <- tryCatch(
        pilot_alignment_signature(file_trim, getOption("massiveNGSpipe.pilot_index", NULL),
                                  file.path(trimmed_dir, "barcode_detect_sample", paste0(sample, "_pilot")),
                                  n_reads = getOption("massiveNGSpipe.pilot_reads", 1e6)),
        error = function(e) { message("Pilot alignment failed, no alignment signature: ", conditionMessage(e)); NULL })
    }
    if (guarded) {
      # Sequence evidence only (2026-11-23 reviews): cut = fixed run + non-templated (random) run, both measured on
      # the reads (end_barcode_call(): top-base share and templating kappa). Change point calls on fastp's or the
      # tail-anchored curves never cut, at either end: raw 5' quality-curve calls cut 3 footprint nt in GSE73553 and
      # the z-score retry cut 6 nt in SRR5766466. Reads of full cycle length (no adapter found) have no molecule 3'
      # end and are left out of the 3' test.
      e5 <- end_barcode_call(reads_dup, "5p", max_k = max_barcode_left_size, sample = sample,
                             signature = alignment_signature)
      e3 <- end_barcode_call(reads_dup, "3p", max_k = max_barcode_right_size, full_length = max_size_before,
                             sample = sample, signature = alignment_signature)
      barcode5p_size <- sum(e5); barcode3p_size <- sum(e3)
      message("-- Barcode from reads: 5' ", barcode5p_size, " nt (fixed ", e5[["fixed"]], " + random ", e5[["umi"]],
              "), 3' ", barcode3p_size, " nt (fixed ", e3[["fixed"]], " + random ", e3[["umi"]], ")")
    } else {
      # Legacy detector (options(massiveNGSpipe.barcode_detector = "legacy")), unchanged from 1914c90 + UMI calls.
      # 5' and 3' use different curve sources (see barcode_change_point_5p()/_3p()'s own docs for why), so each side
      # is retried independently on a failed (size-0) detection.
      curves <- a$read1_after_filtering[c("quality_curves", "content_curves")]
      curves$content_curves$max <- MatrixGenerics::rowMaxs(as.matrix(setDT(curves$content_curves)), useNames = FALSE)

      barcode5p_size <- barcode_change_point_5p(curves, max_barcode_left_size, max_size_after,
                                                z_score_normalize = FALSE)
      if (barcode5p_size == 0) {
        barcode5p_size <- barcode_change_point_5p(curves, max_barcode_left_size, max_size_after,
                                                  z_score_normalize = TRUE)
      }

      curves_3p <- tail_anchored_3p_curves(file_trim, window = max_barcode_right_size)
      barcode3p_size <- barcode_change_point_3p(curves_3p, max_barcode_right_size,
                                                z_score_normalize = FALSE)
      if (barcode3p_size == 0) {
        barcode3p_size <- barcode_change_point_3p(curves_3p, max_barcode_right_size,
                                                  z_score_normalize = TRUE)
      }

      # Random UMIs are invisible to the curves above (random UMI bases next to a random-looking insert); read
      # duplication finds them (umi_length_from_duplication()). The larger call per side wins.
      umi5 <- umi_length_from_duplication(reads_dup, "5p", max_k = max_barcode_left_size)
      umi3 <- umi_length_from_duplication(reads_dup, "3p", max_k = max_barcode_right_size)
      if (umi5 > barcode5p_size || umi3 > barcode3p_size)
        message("-- UMI from read duplication: 5' ", umi5, " nt (curves ", barcode5p_size, "), 3' ", umi3, " nt (curves ", barcode3p_size, ")")
      barcode5p_size <- max(barcode5p_size, umi5); barcode3p_size <- max(barcode3p_size, umi3)
    }

    # Guarded: every cut position is sequence-supported, so the size check uses the 90th percentile read length rather
    # than the mean (short contaminant reads pulled the mean of McGlincy libraries, 2 + footprint + 10 nt, to 36 and
    # rejected their real 3' cut), and the length guard only reports (a contaminant length mode rejected the real 2 + 5
    # nt cut of SRR26984481).
    size_for_check <- if (guarded && length(reads_dup)) unname(stats::quantile(nchar(reads_dup), 0.9)) else max_size_after
    barcode_sizes <- constrain_barcode_sizes(barcode5p_size, barcode3p_size,
                                             size_for_check, minimum_size, clip = !guarded)
    if (guarded && is_ribo_library(study_sample)) {
      barcode_sizes <- post_trim_length_guard(reads_dup, barcode_sizes, accepted_lengths, sample, reject = FALSE)
      short_insert_review(reads_dup, barcode_sizes, sample)
    }
    barcode5p_size <- barcode_sizes["barcode5p_size"]
    barcode3p_size <- barcode_sizes["barcode3p_size"]

    if (raw_file_exists) { # Internal fastq validations
      # Adapter checker
      if (adapter != "passed") {
        fastq_raw <- readDNAStringSet(file, format = "fastq", nrec = 1e6, use.names = FALSE)
        fastq_raw_trimmed <- remove_adapter_ORFik(fastq_raw, adapter, max.mismatch = 2)
        reads_no_adapter_removed_ORFik <- attr(fastq_raw_trimmed, "statistics")$reads_no_adapter_removed
      }
      # Barcode checker
      fastq <- readDNAStringSet(file_trim, format = "fastq", nrec = 1e5, use.names = FALSE)
      fastq_cut <- trim_flanks_ORFik(fastq, barcode5p_size, barcode3p_size)
    }
  }
  consensus_string_5p <- attr(fastq_cut, "consensus_string_5p")
  consensus_string_3p <- attr(fastq_cut, "consensus_string_3p")
  # subseq(dna, cut_left_rel_pos, width(dna) - cut_right_rel_pos)
  dt_stats_this <- data.table(id = sample, adapter = adapter,
                              barcode_detected = max(barcode_sizes) > 0,
                              max_length_raw = max_size_before,
                              mean_length_raw = mean_size_before,
                              mean_length_adapter_filtered = max_size_after,
                              mean_length_adapter_barcode_filtered = attr(fastq_cut, "mean_size_after_trim"),
                              barcode5p_size, barcode3p_size,
                              `reads_no_adapter_removed fastp(%)` = reads_no_adapter_removed,
                              `reads_no_adapter_removed ORFik(%)` = reads_no_adapter_removed_ORFik,
                              consensus_string_5p, consensus_string_3p)
  if (nrow(dt_stats_this) == 0) stop("Malformed values for barcode table, some are NULL")
  if (is.na(dt_stats_this$barcode_detected)) dt_stats_this[, barcode_detected := FALSE]
  print(dt_stats_this)

  if (!is.null(detect_dir)) unlink(detect_dir, recursive = TRUE)
  return(dt_stats_this)
}

#' Table of changepoint positions across all curves, from `changepoint::cpt.mean()`
#'
#' Shared core of \code{\link{barcode_change_point_5p}} and
#' \code{\link{barcode_change_point_3p}}. \code{cpt.mean()} always
#' includes the last index of a curve as a trivial "changepoint" (the
#' segment boundary at the vector's own end) -- since that position would
#' otherwise dominate any max-count position search, its single highest
#' position bucket is always dropped from the returned table.
#' @param curves list of "curve type" groups, each a list of individual
#' numeric curve vectors -- NOT a flat numeric vector
#' @param upper_bound numeric, drop any changepoint position beyond this
#' @param z_score_normalize logical, default FALSE. Normalize curves
#' before changepoint detection.
#' @param Q integer, default 3. Max number of changepoints `changepoint::cpt.mean()` looks for.
#' @return a `table` of position (as character) -> count, restricted to
#' `<= upper_bound` with the trivial endpoint dropped; may have 0 rows.
#' @noRd
changepoint_position_table <- function(curves, upper_bound, z_score_normalize = FALSE, Q = 3) {
  cpt_func <- if (z_score_normalize) {
    function(curve_vec, Q) {
      vec <- as.vector(scale(curve_vec))
      if (all(!is.finite(vec))) {
        vec <- rep(0, length(vec))
      } else vec[!is.finite(vec)] <- mean(vec, na.rm = TRUE)
      vec <- vec * abs(vec)
      data.table(changepoint::cpt.mean(vec, Q = Q)@cpts)
    }
  } else {
    function(curve_vec, Q) {
      data.table(changepoint::cpt.mean(curve_vec, Q = Q)@cpts)
    }
  }

  list <- lapply(curves, function(curve_type) {
    lapply(curve_type, function(curve_vec) cpt_func(curve_vec, Q))
  })

  set <- unlist(list)
  tab <- table(set)
  tab <- tab[-length(tab)]
  tab[as.numeric(names(tab)) <= upper_bound]
}

#' Infer the 5' barcode size from fastp's own (head-anchored) curves
#'
#' fastp's quality/content curves are population-averaged and anchored
#' from each read's TRUE 5' START -- correct for 5' barcode detection,
#' since the 5' barcode sits at a fixed offset from that same start for
#' every read regardless of insert/footprint length.
#' @param curves list of "curve type" groups, each a list of individual
#' numeric curve vectors (fastp's own head-anchored curves)
#' @param max_barcode_left_size numeric, upper bound to search for a 5' barcode
#' @param max_size_after numeric, read size after adapter removal
#' @param z_score_normalize logical, default FALSE. Normalize curves
#' before changepoint detection.
#' @param Q integer, default 3. Max number of changepoints `changepoint::cpt.mean()` looks for.
#' @return numeric, the inferred 5' barcode size (0 if none found)
#' @noRd
barcode_change_point_5p <- function(curves, max_barcode_left_size, max_size_after,
                                    z_score_normalize = FALSE, Q = 3) {
  tab <- changepoint_position_table(curves, max_size_after, z_score_normalize, Q)
  pos <- as.numeric(names(tab))
  cut_left <- as.numeric(names(which.max(rev(tab[pos < max_barcode_left_size]))))
  max(0, cut_left, na.rm = TRUE)
}

#' Infer the 3' barcode size from tail-anchored curves
#'
#' Unlike the 5' side, fastp's own curves are unusable here: the 3'
#' barcode sits at a fixed offset from each read's OWN TRUE END, and
#' insert/footprint length varies read-to-read, so its absolute position
#' from the 5' start differs per read and smears a head-anchored
#' population average regardless of where a search window looks. Takes
#' curves already built tail-anchored (see
#' \code{\link{tail_anchored_3p_curves}}), where position 1 already means
#' "1 base from the read's own true end" by construction -- so, unlike
#' the old joint function, no `max_size_before - pos - 2` conversion is
#' needed: the detected changepoint position IS the barcode size.
#' @param curves_3p list as returned by \code{\link{tail_anchored_3p_curves}},
#' or NULL (too few reads reached the search window -- returns 0)
#' @param max_barcode_right_size numeric, upper bound to search for a 3' barcode
#' @param z_score_normalize logical, default FALSE. Normalize curves
#' before changepoint detection.
#' @param Q integer, default 3. Max number of changepoints `changepoint::cpt.mean()` looks for.
#' @return numeric, the inferred 3' barcode size (0 if none found)
#' @noRd
barcode_change_point_3p <- function(curves_3p, max_barcode_right_size,
                                    z_score_normalize = FALSE, Q = 3) {
  if (is.null(curves_3p)) return(0)
  tab <- changepoint_position_table(curves_3p, max_barcode_right_size, z_score_normalize, Q)
  pos <- as.numeric(names(tab))
  cut_right <- as.numeric(names(which.max(rev(tab[pos <= max_barcode_right_size]))))
  max(0, cut_right, na.rm = TRUE)
}

#' Length of a random UMI at one read end, from read duplication
#'
#' Base-content and quality curves find fixed barcodes, but not random UMIs: N random bases followed by an insert look
#' the same position by position (real data, 2026-11-10: PRJNA1301971 read 2 = GAT + 5 nt UMI + footprint; quality 39
#' at every position, top-base share 33-38\% in the UMI vs 27-32\% in the insert). Duplication sees them: copies of one
#' footprint carry different UMIs, so trimming one more UMI base makes more reads identical, increasingly so towards the
#' UMI end, and once the UMI is gone trimming further merges almost nothing (PRJNA1301971: 0.2, 0.5, 1.1, 2.2, 4.3\%
#' then 0.1\%). Footprint ends without a UMI give a different shape: ragged 5' ends merge most at the first base and
#' less after it (PRJNA638018: 22, 23, 9, 1\%), never a rise followed by a collapse.
#' The UMI end is the position k where the merge fraction has risen (non-decreasing from k - 1) to at least
#' \code{min_drop} and falls below \code{collapse_ratio} of it at k + 1.
#' @param seqs character, adapter-trimmed reads (inserts with their flanks)
#' @param side "5p" (trim from the read start) or "3p" (from the read end)
#' @param max_k largest UMI length tested
#' @param min_rest reads must keep at least this many nucleotides after trimming max_k
#' @param min_drop,collapse_ratio decision thresholds, see above
#' @param min_reads fewer usable reads: no call (0)
#' @return integer, nucleotides to trim (0 when no UMI signal); attribute "merge" holds the merge fractions
#' @noRd
umi_length_from_duplication <- function(seqs, side = c("5p", "3p"), max_k = 18L, min_rest = 18L,
                                        min_drop = 0.01, collapse_ratio = 0.1, min_reads = 20000L) {
  side <- match.arg(side)
  seqs <- seqs[nchar(seqs) >= max_k + min_rest]
  if (length(seqs) < min_reads) return(structure(0L, merge = numeric()))
  if (side == "3p") seqs <- as.character(Biostrings::reverse(Biostrings::BStringSet(seqs)))
  u <- vapply(0:max_k, function(k) length(unique(substring(seqs, k + 1L))), numeric(1))
  merge <- (u[-length(u)] - u[-1]) / u[-length(u)]                 # merge[k]: fraction merged by trimming base k
  k <- 0L
  for (i in seq_len(length(merge) - 1L)) {
    rising <- i == 1L || merge[i] >= merge[i - 1L]
    if (rising && merge[i] >= min_drop && merge[i + 1L] < collapse_ratio * merge[i]) k <- i
  }
  structure(as.integer(k), merge = round(merge, 4))
}

#' Tail-anchored quality/content curves for 3' barcode detection
#'
#' Reverses each read to its own true end BEFORE windowing, so position 1
#' means "1 base from THIS read's own end" for every read regardless of
#' its individual length -- exactly what a fixed-size 3' barcode needs
#' (see \code{\link{barcode_change_point_3p}} for why fastp's own
#' head-anchored curves can't be reused here).
#' @param file_trim character, path to the (adapter-)trimmed fastq file
#' @param window numeric, default 18. How many bases from each read's end
#' to build curves over (matches \code{max_barcode_right_size})
#' @param n_reads numeric, default 1e5. Subsample to at most this many reads.
#' @return a list shaped like \code{barcode_change_point_3p()} expects
#' (\code{list(quality_curves = list(...), content_curves = list(...))}),
#' or NULL if too few reads reach `window` length to trust an estimate
#' @noRd
tail_anchored_3p_curves <- function(file_trim, window = 18, n_reads = 1e5) {
  fq <- ShortRead::readFastq(file_trim)
  if (length(fq) > n_reads) fq <- fq[sample(length(fq), n_reads)]
  fq <- fq[ShortRead::width(fq) >= window]
  if (length(fq) == 0) return(NULL)

  seqs_window <- Biostrings::subseq(Biostrings::reverse(ShortRead::sread(fq)), 1, window)
  # QualityScore objects (e.g. FastqQuality) don't support subseq()
  # directly -- unwrap to the underlying BStringSet first via its
  # `quality` slot.
  quals_rev <- Biostrings::reverse(Biostrings::quality(fq))@quality
  quals_window <- Biostrings::subseq(quals_rev, 1, window)

  cm <- Biostrings::consensusMatrix(seqs_window, as.prob = TRUE)
  content_curve <- MatrixGenerics::colMaxs(cm[c("A", "C", "G", "T"), , drop = FALSE])
  quality_curve <- colMeans(as(Biostrings::PhredQuality(quals_window), "matrix"), na.rm = TRUE)

  list(quality_curves = list(quality_curve), content_curves = list(content_curve))
}

#' Shrink 5'/3' barcode sizes together if they'd leave too few usable bases
#'
#' Kept as one joint step (unlike detection, which now retries each side
#' independently -- see \code{barcode_detector_single()}): whether the
#' combined size is "too big" is inherently a joint question about the
#' two sizes' sum relative to \code{max_size_after}.
#' @param barcode5p_size,barcode3p_size numeric, as detected
#' @param max_size_after numeric, read size after adapter removal
#' @param minimum_size numeric, minimum acceptable trimmed read size
#' @param clip logical, default FALSE: a call that would leave fewer than \code{minimum_size} nt is rejected (set to
#' 0, 3' first, then 5'). TRUE is the legacy behaviour: shrink the call until \code{minimum_size} nt remain, which
#' turned spurious calls into partial cuts (2026-11-22: 11 nt 3' call on SRR5766466 clipped to a 6 nt cut).
#' @return named numeric vector: `barcode5p_size`, `barcode3p_size`
#' @noRd
constrain_barcode_sizes <- function(barcode5p_size, barcode3p_size, max_size_after, minimum_size, clip = FALSE) {
  too_big <- (max_size_after - (barcode5p_size + barcode3p_size)) < minimum_size
  if (too_big && !clip) {
    message("-- Barcode call 5' ", barcode5p_size, " + 3' ", barcode3p_size, " nt would leave fewer than ",
            minimum_size, " nt (mean read ", max_size_after, " nt): rejected")
    barcode3p_size <- 0
    if ((max_size_after - barcode5p_size) < minimum_size) barcode5p_size <- 0
    return(c(barcode5p_size = barcode5p_size, barcode3p_size = barcode3p_size))
  }
  if (too_big) { # Reduce 3p barcode size
    amount_too_big <- minimum_size - (max_size_after - (barcode5p_size + barcode3p_size))
    barcode3p_size <- max(barcode3p_size - amount_too_big, 0)
    too_big <- (max_size_after - (barcode5p_size + barcode3p_size)) < minimum_size
    if (too_big) { # Reduce 5p barcode size
      amount_too_big <- minimum_size - (max_size_after - (barcode5p_size + barcode3p_size))
      barcode5p_size <- max(barcode5p_size - amount_too_big, 0)
    }
  }
  c(barcode5p_size = barcode5p_size, barcode3p_size = barcode3p_size)
}

#' Which automatic barcode detector to use
#'
#' \code{options(massiveNGSpipe.barcode_detector = "legacy")} restores the detector as it was from 1914c90
#' (2026-09-29) to this change: curve change point calls (raw, then z-score retry) plus duplication UMI calls, calls
#' clipped to \code{minimum_size}, no length guard and no poly(A) fallback. Default "guarded": cuts only on sequence
#' evidence (\code{\link{end_barcode_call}}: fixed run + non-templated run), rejects instead of clipping
#' (\code{\link{constrain_barcode_sizes}}), \code{\link{post_trim_length_guard}} and \code{\link{polyA_tail_fraction}}.
#' @return "guarded" or "legacy"
#' @noRd
barcode_detector_mode <- function() {
  mode <- getOption("massiveNGSpipe.barcode_detector", "guarded")
  if (!(length(mode) == 1 && mode %in% c("guarded", "legacy")))
    stop("options(massiveNGSpipe.barcode_detector) must be \"guarded\" or \"legacy\", not: ", paste(mode, collapse = ", "))
  mode
}

#' Barcode at one read end from sequence evidence: fixed run + non-templated (random) run
#'
#' The guarded detector's only cutter (curve change points never cut). On distinct adapter-trimmed reads of at least
#' \code{max_k + min_fixed_rest} nt, each position from the read end of \code{side} is
#' \itemize{
#'  \item fixed: top-base share >= \code{fixed_share} on distinct reads (one abundant contaminant cannot fake a
#'  barcode), needing \code{min_fixed_reads} distinct reads;
#'  \item non-templated: templating kappa <= \code{kappa_cut} with at least \code{min_pairs} read pairs
#'  (\code{\link{end_templating_profile}}): reads that share the adjacent \code{anchor} nt do not share this base, so it
#'  was not copied from the RNA (random UMI, random adapter or primer N bases, template-switch bases). Unlike
#'  composition (entropy) or PCR duplicates (merge fractions) this needs neither a base bias nor copies of a molecule;
#'  \item templated: kappa above \code{kappa_cut}; or untestable (fewer pairs, or chance above \code{chance_max}).
#' }
#' kappa divides by (1 - chance): when one fragment family dominates the reads (failed rRNA depletion, low input),
#' nearly all anchor groups carry the same base, chance approaches 1 and sequencing errors alone push kappa under
#' \code{kappa_cut} (2026-11-24 review: 8 of 40 synthetic runs with a 97-99\% fragment family got 5-17 nt false cuts).
#' Positions with chance above \code{chance_max} are therefore untestable: no random-flank call there, and a review
#' line when such a position looks non-templated.
#' The cut ends at a boundary: a fixed or non-templated position followed by a templated one (untestable positions in
#' between are allowed and reported). No position outside the boundary may be templated (kappa above
#' \code{kappa_partial}) when tested against the boundary's insert anchor (their own anchors contain random bases, which
#' inflates their kappa). With
#' several boundaries the innermost supported one wins.
#'
#' No cut, with a manual review line, when: the leading fixed run is one base of \code{min_homopolymer} nt or more
#' (a tail such as poly(A), not a barcode); the leading fixed run (at least \code{adapter_min_fixed} nt) matches a
#' known adapter or index construct (\code{\link{barcode_adapter_hit}}: adapter remnant or read-through, e.g.
#' SRR12879541, where the adapter step is wrong, not a barcode); no templated position is found within \code{max_k}
#' (flank length unknown); or no position is testable because one fragment family dominates. Only the fixed run is cut, with a review line, when no position is testable. A review line without a
#' change to the cut: untestable positions at the boundary (the cut may be short) or an unsupported boundary. A partly
#' non-templated position after the cut (kappa in (\code{kappa_cut}, \code{kappa_partial}], e.g. a base added to part
#' of the reads, 690 of 801 review lines of the 2026-11-23 re-detect) is a normal property of footprint libraries: it
#' is reported as a note (plain message, attribute "note"), not a review line, and left to the aligner's soft clipping,
#' since cutting it would remove a footprint base from the other reads.
#'
#' Thresholds from the 2026-11-23 panel (pshift_regression_20261122/RANDOM_FLANK_REVIEW_20261123.md: 1M-read ENA
#' prefixes of Ribo-seq libraries, truth from soft clips of a local alignment to CDS windows).
#' @param seqs character, adapter-trimmed reads
#' @param side "5p" or "3p"
#' @param max_k largest flank length tested
#' @param min_fixed_rest reads must keep at least this many nt after \code{max_k}
#' @param anchor,cap see \code{\link{end_templating_profile}}
#' @param kappa_cut positions with kappa at or below this are non-templated (cut). Innermost random positions of the
#' panel: median 0.05, up to 0.34 in libraries with many PCR copies (copies of one molecule agree at its UMI);
#' first footprint positions: 0.51 or more
#' @param kappa_partial a position after the cut with kappa at or below this is reported (not cut)
#' @param kappa_single a 3' flank of a single non-fixed position is cut only when its kappa is at or below this (detector
#' v4: a single non-fixed 5' position is never cut, see the code); NULL: 0.1
#' at the 5' end, 0.2 at the 3' end (a 5' over-cut moves the P-site anchor, a 3' over-cut only shortens the read). kappa
#' is about the squared templated share, so a base added to 30-50\% of the reads (untemplated RT addition) reaches
#' 0.1-0.3, while single random bases score about 0 (RealSeq SRR22990340 5': 0.01)
#' @param min_pairs read pairs needed to test a position
#' @param chance_max positions whose chance agreement (sum of squared base frequencies over the anchor groups) is above
#' this are untestable: one fragment family dominates and kappa is driven by sequencing errors. Random and footprint
#' positions of ordinary libraries: 0.25-0.5; fixed barcode bases (found by top-base share instead) near 1
#' @param adapters named character, adapter and index constructs a fixed run must not match
#' (\code{\link{known_adapter_constructs}})
#' @param adapter_min_fixed fixed runs of at least this length are compared with \code{adapters}
#' @param full_length integer or NA: for side "3p", reads of at least this length (the sequencing cycle count: no
#' adapter found, the read stops inside the insert) are left out unless they are most of the reads
#' @param max_reads distinct reads used at most (the first ones)
#' @param sample run id for review lines
#' @param signature NULL (default: off) or the alignment fingerprint of the same reads
#' (\code{\link{end_alignment_signature}}: its result, its \code{calls} table or the row of this side). A called
#' signature (call TRUE, confidence high or medium) is a second vote, used only where the templating test cannot
#' decide: no testable position (instead of no cut, or only the fixed run), no templated position within \code{max_k}
#' (flank length unknown), no supported boundary, and untestable positions after the boundary (the cut is extended to
#' the signature's k when that lies in the untestable gap). It never overrides a tail or adapter rejection, a supported
#' boundary or the single-position rule. Each use adds a review line "alignment signature".
#' @param policy "v31" (default, \code{options(massiveNGSpipe.detector_policy)}): the templating test decides, the
#' signature only fills gaps (above). "v32" (detector v3.2, Håkon 2026-12-01): a confidence policy by tag length,
#' \code{\link{end_barcode_policy_v32}}: tags shorter than \code{short_tag} nt are cut only when the templating test
#' and the signature agree on k, at least \code{strict_share} of the mapped reads carry the tag and the signature call
#' is stable across read-length strata; longer tags are cut on reasonable evidence (a signature vote alone when the
#' templating test is untestable or has no supported boundary). Without a signature no tag below \code{short_tag} nt is
#' cut.
#' @param short_tag,strict_share,max_tag v3.2 policy: shortest tag cut on reasonable evidence, share of mapped reads
#' that must carry a short tag (signature column window), longest tag cut (18 nt)
#' @param quiet do not print the review and note lines (they stay in the attributes)
#' @return named integer c(fixed, umi): the leading fixed run and the flank after it (random bases plus any inner fixed
#' bases); attributes "kappa", "pairs", "top", "kappa_outer" (outer positions against the boundary's anchor) and
#' "review" (character, MANUAL REVIEW lines, empty when clean) and "note" (character, benign observations)
#' @noRd
end_barcode_call <- function(seqs, side = c("5p", "3p"), max_k = 18L, min_fixed_rest = 10L, fixed_share = 0.8,
                             min_fixed_reads = 200L, min_homopolymer = 4L, anchor = 12L, cap = 20L, kappa_cut = 0.35,
                             kappa_partial = 0.75, kappa_single = NULL, min_pairs = 300, chance_max = 0.85,
                             full_length = NA, max_reads = 3e5, adapters = known_adapter_constructs(),
                             adapter_min_fixed = 8L, sample = "", signature = NULL,
                             policy = detector_policy(), short_tag = 5L, strict_share = 0.6, max_tag = 18L,
                             quiet = FALSE) {
  side <- match.arg(side); max_k <- as.integer(max_k)
  policy <- match.arg(policy, c("v31", "v32"))
  if (policy == "v32") {
    max_k <- min(max_k, as.integer(max_tag))
    seq_call <- end_barcode_call(seqs, side, max_k, min_fixed_rest, fixed_share, min_fixed_reads, min_homopolymer,
                                 anchor, cap, kappa_cut, kappa_partial, kappa_single, min_pairs, chance_max,
                                 full_length, max_reads, adapters, adapter_min_fixed, sample, signature = NULL,
                                 policy = "v31", quiet = TRUE)
    return(end_barcode_policy_v32(seq_call, signature_row(signature, side), side, max_k, short_tag, strict_share,
                                  sample, quiet))
  }
  sig_k <- signature_vote_k(signature, side, max_k)
  sig_used <- function(why, k_new) {
    review <<- c(review, paste0("alignment signature: ", k_new, " nt used (", why, ")"))
    k_new
  }
  if (is.null(kappa_single)) kappa_single <- if (side == "5p") 0.1 else 0.2
  review <- note <- character(); kappa <- pairs <- top <- kappa_outer <- chance <- numeric()
  status <- "none"; gap_end <- NA_integer_
  out <- function(f, k) {
    if (!quiet && length(note)) message("-- Note ", sample, " ", side, ": ", paste(note, collapse = "; "))
    if (!quiet && length(review)) message("-- MANUAL REVIEW ", sample, " ", side, ": ", paste(review, collapse = "; "))
    structure(c(fixed = as.integer(f), umi = as.integer(k)), kappa = round(kappa, 3), pairs = round(pairs),
              top = round(top, 3), chance = round(chance, 3), kappa_outer = round(kappa_outer, 3), review = review,
              note = note, status = status, gap_end = gap_end)
  }
  if (side == "3p" && !is.na(full_length)) {
    untrimmed <- nchar(seqs) >= full_length
    if (any(untrimmed) && mean(untrimmed) < 0.5) seqs <- seqs[!untrimmed]
  }
  seqs <- seqs[nchar(seqs) >= max_k + min_fixed_rest]
  if (side == "3p") seqs <- as.character(Biostrings::reverse(Biostrings::BStringSet(seqs)))
  u <- unique(seqs)
  if (length(u) > max_reads) u <- u[seq_len(max_reads)]
  if (length(u) < min_fixed_reads) { status <- "few_reads"; return(out(0L, 0L)) }
  cm <- Biostrings::consensusMatrix(Biostrings::DNAStringSet(substr(u, 1, max_k)), as.prob = TRUE)
  cm <- cm[c("A", "C", "G", "T"), , drop = FALSE]
  top <- MatrixGenerics::colMaxs(cm, useNames = FALSE)
  prof <- end_templating_profile(u, max_k, anchor, cap)
  kappa <- prof$kappa; pairs <- prof$pairs; chance <- prof$chance
  enough <- !is.na(kappa) & pairs >= min_pairs
  # a base bias is not a barcode when the base is clearly copied from the RNA (E. coli SRR13362463 5' position 5:
  # top share 0.86, kappa 0.96); true barcode bases have kappa near 0 or chance near 1 (kappa undefined)
  fixed <- top >= fixed_share & !(enough & chance < 0.9 & kappa > 0.9)
  # one fragment family dominates: kappa = (concordance - chance) / (1 - chance) is driven by sequencing errors
  dominated <- enough & chance > chance_max
  testable <- enough & !dominated
  flank <- fixed | (testable & kappa <= kappa_cut)
  templated <- testable & !flank
  # v4 (F4): a run of >= 3 low-entropy positions at the read end (top share >= 0.5 and at least twice the median):
  # a barcode whose position shifts by 0-2 nt (adapter leftover of an incomplete pre-trim, e.g. McGlincy uploads that
  # keep 5N + barcode at the 3' end) or a pool of sample barcodes. Copies of one molecule agree there, so the outer
  # positions look templated against the insert anchor. Such a run supports the outer positions of a flank boundary
  # behind it (a boundary, i.e. a random flank followed by templated insert, is still required).
  pooled <- rep(FALSE, length(top))
  lowent <- top >= 0.5 & top >= 2 * stats::median(top)
  pr <- 0L; while (pr < max_k && lowent[pr + 1L]) pr <- pr + 1L
  if (pr >= 3L) pooled[seq_len(pr)] <- TRUE
  f <- 0L; while (f < max_k && fixed[f + 1L]) f <- f + 1L
  if (f >= min_homopolymer) {
    bases <- rownames(cm)[apply(cm[, seq_len(f), drop = FALSE], 2, which.max)]
    if (length(unique(bases)) == 1L) {
      review <- c(review, paste0(f, " nt ", bases[1], " run at the read end is a tail, not a barcode: not cut"))
      status <- "tail"
      return(out(0L, 0L))
    }
  }
  if (f >= adapter_min_fixed && length(adapters)) {
    cons <- paste(rownames(cm)[apply(cm[, seq_len(f), drop = FALSE], 2, which.max)], collapse = "")
    if (side == "3p") cons <- paste(rev(strsplit(cons, "")[[1]]), collapse = "")   # read orientation
    hit <- barcode_adapter_hit(cons, adapters)
    if (!is.null(hit)) {
      review <- c(review, paste0(f, " nt fixed run ", cons, " matches ", hit$name, " (", hit$mismatches,
                                 " mismatch(es)): adapter remnant or read-through, not a barcode; check the adapter: not cut"))
      status <- "adapter"
      return(out(0L, 0L))
    }
  }
  dom_flank <- which(dominated & !fixed & kappa <= kappa_partial)
  if (length(dom_flank))
    review <- c(review, paste0("position(s) ", paste(dom_flank, collapse = ","), " untestable: one fragment family ",
                               "dominates (chance up to ", round(max(chance[dom_flank]), 2), " > ", chance_max,
                               "), no random-flank call there"))
  # nothing testable and one family dominates: its own bases can pass as a fixed run (top share 0.8-0.9 with
  # sequencing errors; a real barcode is followed by diverse, testable inserts)
  if (!any(testable) && any(dominated)) {
    review <- c(review, paste0("no testable position (one fragment family dominates the reads, chance up to ",
                               round(max(chance[dominated]), 2), "): not cut"))
    status <- "dominated"
    if (!is.na(sig_k)) { ks <- sig_used("no testable position", sig_k); return(out(min(f, ks), ks - min(f, ks))) }
    return(out(0L, 0L))
  }
  if (!any(testable)) {
    review <- c(review, paste0("too few read pairs to test templating (max ", round(max(pairs)), "): only the fixed run is cut"))
    status <- "too_few_pairs"
    if (!is.na(sig_k) && sig_k > f) { ks <- sig_used("too few read pairs", sig_k); return(out(f, ks - f)) }
    return(out(f, 0L))
  }
  if (!any(templated)) {
    review <- c(review, paste0("no templated position within ", max_k, " nt: flank length unknown, not cut"))
    status <- "unknown_length"
    if (!is.na(sig_k)) { ks <- sig_used("flank length unknown", sig_k); return(out(min(f, ks), ks - min(f, ks))) }
    return(out(0L, 0L))
  }
  # Boundaries: a flank position followed by a templated one (untestable positions in between allowed). The anchor of
  # the innermost flank position lies in the insert, so its kappa is unbiased; the outer flank positions have random
  # bases in their own anchor, which groups copies of one molecule and inflates their kappa (ERR4467418 5': 0.50 at
  # position 1 of a 7 nt random flank). They are therefore re-tested against the insert anchor of the boundary.
  known <- which(flank | templated)
  cand <- integer(); gap <- integer()
  for (j in which(templated)) {
    i <- known[known < j]; if (!length(i)) next
    i <- max(i); if (flank[i]) { cand <- c(cand, i); gap <- c(gap, j - i - 1L) }
  }
  k <- f; supported <- FALSE
  for (ci in rev(seq_along(cand))) {
    b <- cand[ci]
    outer <- end_templating_profile(u, b, anchor, cap, anchor_start = b + 1L)
    ok <- fixed[seq_len(b)] | pooled[seq_len(b)] | (!is.na(outer$kappa) & outer$pairs >= min_pairs & outer$chance <= chance_max &
                                outer$kappa <= kappa_partial)
    if (all(ok)) {
      k <- max(b, f); kappa_outer <- outer$kappa; supported <- TRUE; status <- "supported"; gap_end <- b + gap[ci]
      if (gap[ci] > 0) {
        review <- c(review, paste0("position(s) ", b + 1L, "-", b + gap[ci], " untestable (read pairs ",
                                   paste(round(pairs[b + seq_len(gap[ci])]), collapse = "/"), "): cut may be short"))
        if (!is.na(sig_k) && sig_k > k && sig_k <= b + gap[ci]) k <- sig_used("untestable positions after the boundary", sig_k)
      }
      break
    }
    review <- c(review, paste0("flank boundary at ", b, " not supported by the outer positions (kappa against the insert ",
                               paste(round(outer$kappa, 2), collapse = " "), ")"))
  }
  if (!supported && length(cand)) status <- "unsupported"
  if (!supported && length(cand) && !is.na(sig_k) && sig_k > f) k <- sig_used("no supported boundary", sig_k)
  # v4 (F1): a single 5' position that is not fixed in nearly all reads is never cut, whatever its kappa. A base added
  # to part of the reads (untemplated +1 of the RT: 15-65 % of the reads) shows kappa 0-0.3 depending on the share, so
  # kappa cannot tell it from a 1 nt random tag, and cutting it for all reads removes an insert base from the others.
  # Tags below 5 nt are cut only when very sure (Hakon 2026-12-05); a 1 nt leftover is soft-clipped by STAR.
  if (k - f == 1L && !fixed[k] && (side == "5p" || isTRUE(kappa[k] > kappa_single))) {
    review <- c(review, paste0("single non-templated position ", k, " (kappa ", round(kappa[k], 2),
                               if (side == "5p") ", not fixed in the reads" else paste0(" > ", kappa_single),
                               "): a base added to part of the reads, not cut"))
    k <- f; status <- "single_rejected"
  }
  nxt <- k + 1L
  if (nxt <= max_k && isTRUE(testable[nxt] && !flank[nxt] && kappa[nxt] <= kappa_partial))
    note <- c(note, paste0("position ", nxt, " is non-templated in part of the reads (kappa ", round(kappa[nxt], 2),
                           "): not cut, left to soft clipping"))
  out(f, k - f)
}

#' k of a called alignment signature at one read end, NA when there is no usable call
#' @param signature NULL, \code{\link{end_alignment_signature}} result, its calls table or one row of it
#' @noRd
signature_vote_k <- function(signature, side, max_k) {
  if (is.null(signature)) return(NA_integer_)
  if (is.list(signature) && !is.data.frame(signature) && !is.null(signature$calls)) signature <- signature$calls
  signature <- data.table::as.data.table(signature)
  this_side <- side
  if ("side" %in% names(signature)) signature <- signature[signature[["side"]] == this_side]
  if (nrow(signature) != 1 || !isTRUE(signature$call) || !(signature$confidence %in% c("high", "medium")))
    return(NA_integer_)
  k <- as.integer(signature$k)
  if (is.na(k) || k < 1L || k > max_k) return(NA_integer_)
  k
}

#' Detector cut policy: options(massiveNGSpipe.detector_policy), "v31" (default) or "v32"
#' @noRd
detector_policy <- function() {
  p <- getOption("massiveNGSpipe.detector_policy", "v31")
  if (!(length(p) == 1 && p %in% c("v31", "v32")))
    stop("options(massiveNGSpipe.detector_policy) must be \"v31\" or \"v32\", not: ", paste(p, collapse = ", "))
  p
}

#' The signature calls row of one read end (one-row data.table), NULL when there is none
#' @noRd
signature_row <- function(signature, side) {
  if (is.null(signature)) return(NULL)
  if (is.list(signature) && !is.data.frame(signature) && !is.null(signature$calls)) signature <- signature$calls
  signature <- data.table::as.data.table(signature)
  this_side <- side
  if ("side" %in% names(signature)) signature <- signature[signature[["side"]] == this_side]
  if (nrow(signature) != 1) return(NULL)
  signature
}

#' Detector v3.2: cut decision by tag length from the templating call and the alignment signature
#'
#' Håkon's policy (2026-12-01): a tag shorter than \code{short_tag} (5) nt cannot be placed as a STAR mini-exon
#' (alignSJoverhangMin 5), so it only moves the 5' end by chance extensions; such a tag is cut only when all of
#' \itemize{
#'  \item the templating (kappa) call and the alignment signature agree on k at this end;
#'  \item at least \code{strict_share} of the mapped reads carry the tag (signature window: e in k-2 .. k);
#'  \item the signature call is stable across read-length strata (column stable TRUE).
#' }
#' A tag of \code{short_tag} nt or more is cut on reasonable evidence: a supported templating boundary, a fixed run of
#' that length, or a signature call alone (confidence high or medium) when the templating test is untestable (one
#' fragment family, too few read pairs), finds no templated position or no supported boundary. A templating test that
#' finds the end templated (no flank, a rejected single position) is not overruled; tail and adapter rejections are
#' final. Never more than \code{max_k} nt.
#' @param unstratified_ok when the reads have one length (no read-length strata: fixed-length or full-cycle reads
#' without adapter) stability is untestable; FALSE (default, strict): no short cut; TRUE
#' (\code{options(massiveNGSpipe.detector_v32_unstratified_ok = TRUE)}): the other two conditions suffice
#' @param agree_tolerance the signature agrees with a short templating call of k nt when its k lies in k .. k +
#' agree_tolerance. 0 (default, strict); 1 (\code{options(massiveNGSpipe.detector_v32_agree_tolerance = 1)}): the
#' fingerprint often counts one more base than the random tag (an untemplated or mismatched first footprint base:
#' kappa 2, signature 3 in 8 of 18 short-tag disagreements on the v3.0 real panel/holdout)
#' @param seq_call result of end_barcode_call(policy = "v31", signature = NULL) (attributes status, gap_end, review)
#' @param sig NULL or the one-row signature calls table of this end (\code{\link{end_alignment_signature}})
#' @return as end_barcode_call(); attributes "policy" ("v32"), "decision" (short reason), "seq_k", "sig_k"
#' @noRd
end_barcode_policy_v32 <- function(seq_call, sig, side, max_k, short_tag = 5L, strict_share = 0.6, sample = "",
                                   quiet = FALSE,
                                   unstratified_ok = getOption("massiveNGSpipe.detector_v32_unstratified_ok", FALSE),
                                   agree_tolerance = getOption("massiveNGSpipe.detector_v32_agree_tolerance", 0L)) {
  status <- attr(seq_call, "status"); gap_end <- attr(seq_call, "gap_end")
  f <- seq_call[["fixed"]]; k_seq <- f + seq_call[["umi"]]
  review <- attr(seq_call, "review"); note <- attr(seq_call, "note")
  sig_called <- !is.null(sig) && isTRUE(sig$call) && isTRUE(sig$confidence %in% c("high", "medium"))
  k_sig <- if (sig_called) as.integer(sig$k) else NA_integer_
  if (!is.na(k_sig) && (k_sig < 1L || k_sig > max_k)) k_sig <- NA_integer_
  win <- if (!is.null(sig) && "window" %in% names(sig)) as.numeric(sig$window) else NA_real_
  # share of reads carrying a k nt tag: the window (e in k-2 .. k) misses reads whose alignment extends into the tag by
  # more than min(k - 1, 2) chance matches (probability 4^-(min(k - 1, 2) + 1): 25% at k = 1, 6% at k = 2)
  carry <- function(k) win / (1 - 4^-(min(k - 1L, 2L) + 1L))
  stable <- if (!is.null(sig) && "stable" %in% names(sig)) sig$stable else NA
  # one read length (fixed-length or pre-trimmed reads): stability across read lengths cannot be tested
  if (isTRUE(unstratified_ok) && !is.null(sig) && is.na(stable) && isTRUE(sig$strata_tested <= 1L)) stable <- TRUE
  agree <- function(k) !is.na(k_sig) && k_sig >= k && k_sig <= k + agree_tolerance
  strict <- function(k) agree(k) && isTRUE(carry(k) >= strict_share) && isTRUE(stable)
  strict_why <- function(k) {
    if (is.null(sig)) return("no alignment signature")
    if (is.na(k_sig)) return(paste0("signature has no call (", sig$reason, ")"))
    if (!agree(k)) return(paste0("signature k ", k_sig, " != ", k))
    if (!isTRUE(carry(k) >= strict_share)) return(paste0(round(100 * carry(k)), "% of reads carry it < ", 100 * strict_share, "%"))
    "signature not stable across read-length strata"
  }
  k <- 0L; why <- ""
  if (status %in% c("tail", "adapter", "few_reads")) {
    why <- paste0("templating test: ", status)
  } else if (status == "supported") {
    k <- k_seq
    if (!is.na(k_sig) && !is.na(gap_end) && k_sig > k && k_sig <= gap_end) { k <- k_sig; why <- "signature k in the untestable gap; " }
    if (k >= short_tag) {
      why <- paste0(why, "supported boundary, ", k, " nt >= ", short_tag)
      if (!is.na(k_sig) && k_sig != k) review <- c(review, paste0("v3.2: signature calls ", k_sig, " nt, templating ", k))
    } else if (strict(k)) {
      why <- paste0(why, "short tag ", k, " nt confirmed (templating + signature agree, ", round(100 * carry(k)),
                    "% of reads, stable)")
    } else {
      why <- paste0("short tag ", k, " nt not confirmed: ", strict_why(k), ": not cut")
      review <- c(review, paste0("v3.2: ", why)); k <- 0L
    }
  } else if (status %in% c("none", "single_rejected")) {
    # the templating test is testable and finds the end (beyond the fixed run) templated
    k <- f
    if (k > 0L && k < short_tag && !strict(k)) {
      why <- paste0("fixed run ", k, " nt not confirmed: ", strict_why(k), ": not cut"); k <- 0L
      review <- c(review, paste0("v3.2: ", why))
    } else why <- if (k > 0L) paste0("fixed run ", k, " nt") else "templated end"
    if (!is.na(k_sig) && k_sig >= short_tag && k_sig > k)
      review <- c(review, paste0("v3.2: signature calls ", k_sig, " nt but the templating test finds the end templated: not cut"))
  } else {
    # untestable / unknown length / unsupported boundary: a signature vote alone justifies a tag of >= short_tag nt.
    # A fixed run of >= short_tag nt is measured on the sequence and wins (the signature undershoots by 1 nt at the
    # maximum tag length: STAR's 0.66 filter keeps mostly reads with a chance extension, v3.1b)
    if (status != "dominated" && f >= short_tag && (is.na(k_sig) || f >= k_sig)) {
      k <- f; why <- paste0("fixed run ", k, " nt (templating ", status, ")")
    } else if (!is.na(k_sig) && k_sig >= short_tag) {
      k <- k_sig; why <- paste0("signature vote ", k, " nt (templating ", status, ")")
      review <- c(review, paste0("alignment signature: ", k, " nt used (v3.2, templating ", status, ")"))
    } else {
      cand <- if (status == "dominated") 0L else k_seq
      if (cand >= short_tag) { k <- cand; why <- paste0("fixed run / flank ", k, " nt (templating ", status, ")") }
      else if (cand > 0L && strict(cand)) { k <- cand; why <- paste0("short tag ", k, " nt confirmed by the signature") }
      else {
        why <- paste0("templating ", status, if (cand > 0L) paste0(", ", cand, " nt not confirmed: ", strict_why(cand)),
                      ": not cut")
        if (cand > 0L) review <- c(review, paste0("v3.2: ", why))
      }
    }
  }
  k <- min(as.integer(k), as.integer(max_k)); fx <- min(f, k)
  if (!quiet && length(note)) message("-- Note ", sample, " ", side, ": ", paste(note, collapse = "; "))
  if (!quiet && length(review)) message("-- MANUAL REVIEW ", sample, " ", side, ": ", paste(review, collapse = "; "))
  if (!quiet) message("-- v3.2 ", sample, " ", side, ": ", k, " nt (", why, ")")
  at <- attributes(seq_call); at$names <- NULL
  res <- c(fixed = fx, umi = k - fx)
  for (a in setdiff(names(at), c("review", "note"))) attr(res, a) <- at[[a]]
  attr(res, "review") <- review; attr(res, "note") <- note
  attr(res, "policy") <- "v32"; attr(res, "decision") <- why; attr(res, "seq_k") <- k_seq; attr(res, "sig_k") <- k_sig
  res
}

#' Adapter and index constructs a fixed barcode run must not match
#'
#' \code{\link{adapter_list}} (without the poly-N entries) plus full Illumina constructs, index bases as N (6 and 8 nt
#' indices): a fixed run that is a piece of these is an adapter remnant (wrong or partial adapter trimmed, adapter
#' dimers, index read-through), not a barcode (SRR12879541: 5' GGAAGAGC and 3' CCAGTCACGCCAATATC are TruSeq adapter +
#' index GCCAAT after fastp trimmed at TCGTATGCCGTC).
#' @return named character
#' @noRd
known_adapter_constructs <- function() {
  al <- tryCatch(adapter_list(), error = function(e) data.table::data.table(name = character(), value = character()))
  al <- al[!(al$name %in% c("polyA", "polyT", "polyN")), ]
  idx <- function(pre, post) c(paste0(pre, strrep("N", 6), post), paste0(pre, strrep("N", 8), post))
  p7 <- "ATCTCGTATGCCGTCTTCTGCTTG"
  constructs <- c(
    stats::setNames(idx("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", p7), paste("TruSeq read 1 3' adapter + index", c(6, 8))),
    stats::setNames(idx("TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC", p7), paste("Small RNA 3' adapter + index", c(6, 8))),
    stats::setNames(idx("CTGTCTCTTATACACATCTCCGAGCCCACGAGAC", p7), paste("Nextera read 1 adapter + index", c(6, 8))),
    "TruSeq read 2 3' adapter" = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "Small RNA 5' adapter (RA5)" = "GTTCAGAGTTCTACAGTCCGACGATC",
    "Ingolia 2012 linker" = "CTGTAGGCACCATCAAT",
    "RiboLace adapter" = "TCTCCTTGCATAATCACCAACC")
  c(stats::setNames(al$value, al$name), constructs)
}

#' Does a fixed run match a known adapter or index construct?
#'
#' Substring match on the forward strand, IUPAC codes in the constructs (index N) match any base, but a hit must
#' cover at least max(8, half the run) adapter bases (an 8 nt run inside an index N8 is no hit). Mismatches allowed:
#' 0 below 10 nt, 1 for 10-19 nt, 2 from 20 nt (random runs hit by chance: 8 nt 0.2%, 12 nt 0.5%).
#' @param cons character(1), fixed-run consensus in read orientation
#' @param adapters named character (\code{\link{known_adapter_constructs}})
#' @return NULL or list(name, mismatches) of the first hit with the fewest mismatches
#' @noRd
barcode_adapter_hit <- function(cons, adapters) {
  if (!length(adapters) || is.na(cons) || nchar(cons) < 1) return(NULL)
  L <- nchar(cons); max_mm <- if (L < 10) 0L else if (L < 20) 1L else 2L
  pat <- Biostrings::DNAString(cons)
  for (mm in 0:max_mm) for (i in seq_along(adapters)) {
    if (nchar(adapters[[i]]) < L) next
    subject <- Biostrings::DNAString(adapters[[i]])
    m <- Biostrings::matchPattern(pat, subject, max.mismatch = mm, fixed = c(pattern = TRUE, subject = FALSE))
    if (!length(m)) next
    # index N match anything: a hit needs at least max(8, L / 2) adapter (non-N) bases
    informative <- L - vapply(as.character(m), function(x) nchar(gsub("[^N]", "", x)), 0L, USE.NAMES = FALSE)
    if (any(informative >= max(8, L / 2))) return(list(name = names(adapters)[i], mismatches = mm))
  }
  NULL
}

#' Templating profile of a read end: is the base at each end position copied from the RNA?
#'
#' For end position i (1 = terminal base), distinct reads are grouped by their \code{anchor} nt just inside of it
#' (positions i + 1 .. i + anchor). A base copied from the RNA is the same in all reads of a group: the anchor fixes
#' the place in the transcriptome, whatever the read's other end, length or copy number. A random base (UMI, adapter
#' or primer N, untemplated addition) agrees only by chance. kappa = (concordance - chance) / (1 - chance), with
#' concordance = share of read pairs within a group that agree (groups weighted by min(size, cap) - 1 so one abundant
#' fragment cannot dominate) and chance = sum of squared base frequencies at i under the same weights. kappa is about
#' the squared share of reads with a templated base at i: near 0 for random positions, near 1 for footprint positions,
#' in between for a base added to part of the reads.
#' It needs no PCR duplicates, only two distinct reads with the same end at the same place (rRNA and tRNA fragments and
#' abundant mRNAs give hundreds of pairs in 3,000 reads). At fixed barcode positions chance is close to 1 and kappa is
#' undefined; those are found by their top-base share.
#' @param u character, distinct reads oriented with the tested end first
#' @param max_k positions tested
#' @param anchor anchor length (at most 15)
#' @param cap largest group size counted in the weights
#' @param anchor_start NULL (anchor next to each position) or one anchor start for all positions (positions 1 ..
#' \code{max_k} tested against the same insert anchor)
#' @return data.table: pos, kappa, concordance, chance, pairs (sum of group weights)
#' @noRd
end_templating_profile <- function(u, max_k = 18L, anchor = 12L, cap = 20L, anchor_start = NULL) {
  stopifnot(anchor <= 15L)
  max_k <- as.integer(max_k); anchor <- as.integer(anchor)
  w <- if (is.null(anchor_start)) max_k + anchor else max(max_k, anchor_start + anchor - 1L)
  u <- u[nchar(u) >= 1L + anchor]
  res <- matrix(c(NA, NA, NA, 0), 4, max_k)
  if (length(u) >= 2L) {
    x <- substr(paste0(u, strrep("N", w)), 1L, w)                       # N: unknown base or past the read end
    lut <- rep(NA_integer_, 256L); lut[utf8ToInt("ACGT")] <- 0:3
    M <- matrix(lut[utf8ToInt(paste(x, collapse = ""))], ncol = w, byrow = TRUE)
    pw <- 4^((anchor - 1L):0)
    for (i in seq_len(max_k)) {
      st <- if (is.null(anchor_start)) i + 1L else anchor_start
      a <- as.vector(M[, st:(st + anchor - 1L), drop = FALSE] %*% pw)   # anchor code, NA when it holds an N
      b <- M[, i]
      ok <- !is.na(a) & !is.na(b)
      if (sum(ok) < 2L) next
      r <- rle(sort(a[ok] * 4 + b[ok]))                                 # distinct (anchor, base) with counts
      a <- r$values %/% 4; b <- r$values %% 4 + 1; N <- r$lengths
      g <- cumsum(c(TRUE, a[-1L] != a[-length(a)]))                     # anchor group index
      ng <- as.vector(rowsum(N, g, reorder = FALSE)); keep <- ng >= 2
      if (!any(keep)) next
      agree <- as.vector(rowsum(N * (N - 1), g, reorder = FALSE))
      wt <- pmin(ng, cap) - 1
      conc <- sum((wt * agree / (ng * (ng - 1)))[keep]) / sum(wt[keep])
      kr <- keep[g]; p <- as.vector(rowsum((wt[g] * N / ng[g])[kr], b[kr])); p <- p / sum(p); chance <- sum(p^2)
      res[, i] <- c(if (chance < 1) (conc - chance) / (1 - chance) else NA, conc, chance, sum(wt[keep]))
    }
  }
  data.table::data.table(pos = seq_len(max_k), kappa = res[1, ], concordance = res[2, ], chance = res[3, ], pairs = res[4, ])
}

#' Is this run a Ribo-seq (footprint) library?
#'
#' Runs without a \code{LIBRARYTYPE} column count as Ribo-seq: automatic barcode detection is only run for them.
#' @noRd
is_ribo_library <- function(study_sample) {
  type <- study_sample$LIBRARYTYPE
  is.null(type) || length(type) == 0 || is.na(type[1]) || identical(as.character(type[1]), "RFP")
}

#' Reject a barcode cut that moves Ribo-seq footprints out of the P-shifted lengths
#'
#' Predicts the post-trim read length mode from the sampled adapter-trimmed reads. When the cut moves the mode out of
#' \code{accepted_lengths} (\code{config$accepted_lengths_rpf}) although the untrimmed mode is inside, the cut is
#' rejected (both sides 0) with a warning. When the untrimmed mode is outside as well (long untrimmed inserts,
#' organisms with short footprints, UMIs that make reads longer than any footprint) the lengths cannot tell a real cut
#' from a spurious one and the call is kept.
#' @param seqs character, adapter-trimmed reads
#' @param barcode_sizes named numeric, \code{barcode5p_size}, \code{barcode3p_size}
#' @param accepted_lengths integer, accepted Ribo-seq read lengths
#' @param sample character, run id for the warning
#' @param reject logical: FALSE only warns (the guarded detector, whose cuts are all sequence-supported)
#' @return \code{barcode_sizes}, possibly set to 0
#' @noRd
post_trim_length_guard <- function(seqs, barcode_sizes, accepted_lengths, sample = "", reject = TRUE) {
  cut <- sum(barcode_sizes)
  if (cut == 0 || length(seqs) == 0 || length(accepted_lengths) == 0) return(barcode_sizes)
  w <- nchar(seqs)
  length_mode <- function(x) { x <- x[x > 0]; if (!length(x)) return(NA_integer_); as.integer(names(which.max(table(x)))) }
  mode_before <- length_mode(w); mode_after <- length_mode(w - cut)
  if (is.na(mode_after) || mode_after %in% accepted_lengths || !(mode_before %in% accepted_lengths))
    return(barcode_sizes)
  warning(sample, ": barcode cut 5' ", barcode_sizes[["barcode5p_size"]], " + 3' ", barcode_sizes[["barcode3p_size"]],
          " nt would move the read length mode from ", mode_before, " to ", mode_after,
          " nt, outside accepted_lengths_rpf: ", if (reject) "cut rejected" else "kept (sequence-supported cut), MANUAL REVIEW",
          call. = FALSE)
  if (!reject) return(barcode_sizes)
  barcode_sizes[] <- 0
  barcode_sizes
}

#' Review line for a barcode cut that leaves short inserts
#'
#' A cut that leaves a mean insert under \code{min_mean_insert} nt (option
#' \code{massiveNGSpipe.barcode_min_mean_insert}, default 24) means a contaminant-dominated sample or a wrong adapter
#' (2026-11-24 review: 22 libraries of the re-detect, e.g. SRR12879541 with 22 nt). The cut is kept, with a MANUAL
#' REVIEW line, so it is never accepted silently.
#' @param seqs character, adapter-trimmed reads
#' @param barcode_sizes named numeric, \code{barcode5p_size}, \code{barcode3p_size}
#' @return invisible mean insert after the cut (NA when nothing is cut)
#' @noRd
short_insert_review <- function(seqs, barcode_sizes, sample = "",
                                min_mean_insert = getOption("massiveNGSpipe.barcode_min_mean_insert", 24)) {
  cut <- sum(barcode_sizes)
  if (is.na(cut) || cut == 0 || length(seqs) == 0) return(invisible(NA_real_))
  m <- mean(pmax(nchar(seqs) - cut, 0))
  if (m < min_mean_insert)
    message("-- MANUAL REVIEW ", sample, ": barcode cut 5' ", barcode_sizes[["barcode5p_size"]], " + 3' ",
            barcode_sizes[["barcode3p_size"]], " nt leaves a mean insert of ", round(m, 1), " nt (< ", min_mean_insert,
            "): contaminant-dominated sample or wrong adapter? cut kept")
  invisible(m)
}

#' Share of reads that end in a poly(A) run after a footprint-sized insert
#'
#' Poly(A)-tailing Ribo-seq protocols (e.g. GSE36892, 35-36 nt reads) read into the A tail before any adapter, so
#' adapter detection finds nothing ("passed"). A read counts when it ends in at least \code{min_run} A after at least
#' \code{min_insert} nt ending in a non-A base and holds no known adapter: pure A reads and reads running through the
#' adapter into the flow cell poly(A) (P7 + A, e.g. PRJNA530200) are not poly(A) tails of footprints.
#' Threshold (\code{options(massiveNGSpipe.polyA_tail_min_fraction)}, default 0.10), from 2026-11-23 scans: 0-6\%
#' (99th percentile 0.4\%) in 583 Ribo-seq libraries with adapter "passed" (collapsed reads, 2 per study), 22\%
#' (SRR449467) and 45\% (SRR449475) in GSE36892.
#' @param seqs character, reads (adapter-trimmed sample)
#' @param anchored logical, the A run must end the read (default); FALSE also counts reads continuing after the run
#'   (poly(A) tail before a detected adapter, \code{polyA_adapter_switch()})
#' @return numeric share (0 for no reads)
#' @noRd
polyA_tail_fraction <- function(seqs, min_run = 8L, min_insert = 18L, anchored = TRUE) {
  if (length(seqs) == 0) return(0)
  tail <- grepl(paste0("^[ACGTN]{", min_insert - 1L, ",}[CGTN]A{", min_run, ",}", if (anchored) "$"), seqs)
  cand <- adapter_list()
  real <- cand$value[!(cand$name %in% c("polyA", "polyT", "polyN"))]
  if (any(tail)) {
    with_adapter <- Reduce(`|`, lapply(real, function(a) grepl(a, seqs[tail], fixed = TRUE)))
    tail[which(tail)[with_adapter]] <- FALSE
  }
  mean(tail)
}

#' Switch the trim adapter to poly(A)?
#'
#' Without a detected adapter ("passed") a share of \code{options(massiveNGSpipe.polyA_tail_min_fraction)} (default
#' 0.10, see \code{polyA_tail_fraction()}) reads ending in a poly(A) tail suffices. With a detected adapter the A tail
#' sits between insert and adapter (poly(A)-tailing kits read through it), so the share is measured on the
#' adapter-trimmed reads (A run of >= 10 nt after a footprint-sized insert, not necessarily at the read end) and must
#' reach \code{options(massiveNGSpipe.polyA_before_adapter_min_fraction)} (default 0.30). 2026-12-09 scan of collapsed
#' reads (200k per library): 150 random adapter-trimmed libraries max 4.0\% (median 0.002\%, 99th percentile 0.9\%);
#' GSE319640 SRR37261026/36/37 75-82\%.
#' @param adapter character, the detected adapter ("passed" = none)
#' @param polyA_frac numeric, \code{polyA_tail_fraction()} of the trimmed detection sample
#' @return logical(1)
#' @noRd
polyA_adapter_switch <- function(adapter, polyA_frac) {
  if (length(polyA_frac) != 1L || is.na(polyA_frac)) return(FALSE)
  polyA <- unname(adapter_list()[name == "polyA", value])
  if (identical(adapter, polyA)) return(FALSE)
  min_frac <- if (identical(adapter, "passed")) getOption("massiveNGSpipe.polyA_tail_min_fraction", 0.10) else
    getOption("massiveNGSpipe.polyA_before_adapter_min_fraction", 0.30)
  polyA_frac >= min_frac
}

#' Does barcodes_manual.csv hold a row for this run?
#' @noRd
barcode_manually_specified <- function(trimmed_dir, run) {
  f <- file.path(trimmed_dir, "barcodes_manual.csv")
  if (!file.exists(f)) return(FALSE)
  m <- data.table::fread(f)
  "Run" %in% names(m) && run %in% m$Run
}

#' Does adapters_manual.csv hold an adapter for this run?
#' @noRd
adapter_manually_specified <- function(trimmed_dir, run) {
  f <- file.path(trimmed_dir, "adapters_manual.csv")
  if (!file.exists(f)) return(FALSE)
  m <- data.table::fread(f)
  "Run" %in% names(m) && run %in% m$Run
}

#' Detect barcode sizes and trim them in the correct biological order
#'
#' Front cuts can share the adapter pass. Fixed tail cuts must follow adapter
#' removal: fastp applies trim_tail before its adapter matcher. For a nonzero
#' 3-prime barcode and enabled adapter trimming, stream two fastp processes to
#' keep one input read/output write without a large intermediate FASTQ. Other
#' cases retain the existing single-pass path. Cheap detection is unchanged.
#' @param file,file2 character, the RAW input fastq path(s) (file2 for
#' paired-end; unused by detection itself -- barcode detection is
#' single-end only by existing design, see \code{barcode_detector_pipeline()})
#' @param detect_reads_to_process numeric, default 1e6. Subsample size
#' for the cheap detection pass (see \code{\link{barcode_detector_single}}).
#' @inheritParams pipeline_download
#' @return the barcode_dt data.table row (see \code{\link{barcode_detector_single}})
#' @noRd
run_barcode_detection_and_trim <- function(study_sample, source_dir, target_dir, trimmed_dir,
                                           mode, file, file2 = NULL,
                                           detect_reads_to_process = 1e6) {
  barcode_dt <- barcode_detection_for_trim(study_sample, source_dir, target_dir, trimmed_dir, mode,
                                           detect_reads_to_process)
  barcode_trim_pass(barcode_dt, study_sample, target_dir, trimmed_dir, file, file2)
}

#' Detection half of run_barcode_detection_and_trim(): barcode sizes and adapter from a subsample
#'
#' Reads only the start of the raw file (adapter scan, 1 M-read detection sample); split from the trim pass so the
#' parallel trim stage can detect one library while another library's full trim pass runs (pipeline_trim_parallel.R).
#' @return the barcode_dt row
#' @noRd
barcode_detection_for_trim <- function(study_sample, source_dir, target_dir, trimmed_dir, mode,
                                       detect_reads_to_process = 1e6) {
  barcode_dt <- barcode_detector_single(study_sample, source_dir, target_dir, trimmed_dir,
                                        redownload_raw_if_needed = mode == "online",
                                        detect_reads_to_process = detect_reads_to_process)
  if (barcode_dt$barcode_detected) message("Barcode detected") else message("No barcodes detected")
  # detector v4 (F2): mixed adapters in a single-end library -> column adapter_mixed ("A1,A2,..."), used by the
  # insert finder's guard (insert_detector_guard()); the classic trim keeps the single adapter
  if (!identical(study_sample$LibraryLayout, "PAIRED") && grepl("^[ACGT]{5,}$", barcode_dt$adapter[1])) {
    raw <- tryCatch(run_files_organizer(study_sample, source_dir)[[1]][1], error = function(e) NA_character_)
    mixed <- if (!is.na(raw) && file.exists(raw))
      tryCatch(mixed_adapter_scan(raw, barcode_dt$adapter[1]), error = function(e) NULL)
    if (length(mixed)) barcode_dt[, adapter_mixed := paste(mixed, collapse = ",")]
  }
  # detector v4 (F3): no adapter found in short reads: a known adapter prefix enriched at the read 3' end -> column
  # adapter_partial, the insert finder's guard adapter (>= 5 nt overlaps are cut, insert-less reads are dimers)
  if (!identical(study_sample$LibraryLayout, "PAIRED") && !grepl("^[ACGT]{5,}$", barcode_dt$adapter[1])) {
    raw <- tryCatch(run_files_organizer(study_sample, source_dir)[[1]][1], error = function(e) NA_character_)
    partial <- if (!is.na(raw) && file.exists(raw)) tryCatch(partial_adapter_scan(raw), error = function(e) NULL)
    if (length(partial)) barcode_dt[, adapter_partial := unname(partial)]
  }
  barcode_dt
}

#' Trim half of run_barcode_detection_and_trim(): the full-file trim (+ collapse) pass with the detected cuts
#' @param barcode_dt row from barcode_detection_for_trim()
#' @return barcode_dt (with anchored-front columns when that trim applies)
#' @noRd
barcode_trim_pass <- function(barcode_dt, study_sample, target_dir, trimmed_dir, file, file2 = NULL) {

  # barcode_dt$adapter is fastp's own self-reported "what did I actually
  # cut" value (read back from its JSON) -- it can be the sentinel
  # "passed" when the detection pass found nothing to cut, which is NOT
  # a valid adapter.sequence input (STAR.align.single()'s shell script
  # only accepts "auto"/"disable"/a real sequence/a known preset name;
  # verified live: passing "passed" through crashes fastp with "adapter
  # can only have bases in {A, T, C, G}"). "auto" is the safe equivalent
  # here -- let fastp make its own determination on the full file.
  adapter_for_real_pass <- if (identical(barcode_dt$adapter, "passed")) "auto" else barcode_dt$adapter
  # Explicit sample overrides must not be replaced by fastp's self-report
  # sentinel (recent fastp versions can omit a supplied adapter from JSON).
  manual_adapters <- file.path(trimmed_dir, "adapters_manual.csv")
  if (file.exists(manual_adapters)) {
    overrides <- data.table::fread(manual_adapters)
    if (all(c("Run", "adapter") %in% names(overrides))) {
      specified <- overrides[Run == study_sample$Run, adapter]
      if (length(specified) == 1L && !is.na(specified) && nzchar(specified))
        adapter_for_real_pass <- specified
    }
  }

  # Insert finder (pipeline_config(insert_finder = "it07"), R/insert_trim.R): per-read insert boundaries for Ribo-seq
  # single-end runs without manual rows; manual tables, mate overrides and anchored fronts keep the classic trim.
  if (insert_trim_eligible(study_sample, trimmed_dir, file, file2)) {
    out <- insert_trim_pass(barcode_dt, study_sample, target_dir, trimmed_dir, file)
    if (!is.null(out)) return(out)
    # the finder abstained (mixed layout): classic trim below, recorded in the barcode table
    barcode_dt <- data.table::copy(barcode_dt)
    barcode_dt[, `:=`(trim_engine = "classic", insert_reason = "insert finder abstained (mixed layout or no 5' block): classic trim")]
  }
  # Classic trim: every cut passes the genome-match gate first, detector calls and barcodes_manual.csv rows alike
  # (pipeline_config(genome_match_gate, genome_match_gate_manual); trim_shift_audit_20261130: 21 of 71 manual groups
  # cut genomic bases). A manual row is never rewritten; the gated widths are applied and recorded in barcode_dt.
  if (is.null(file2) || all(is.na(file2))) {
    gate_source <- if (barcode_manually_specified(trimmed_dir, study_sample$Run)) "manual" else "detector"
    barcode_dt <- classic_genome_gate(barcode_dt, file, adapter_for_real_pass, trimmed_dir, source = gate_source)
  }

  anchored_pre <- anchored_front_settings(trimmed_dir, study_sample$Run,
    paired = !is.null(file2) && length(file2) > 0L && !is.na(file2))
  if (is.null(anchored_pre) && fast_trim_enabled(file, file2, adapter_for_real_pass)) {
    # One pass: trim exactly as the fastp branches below and collapse (R/trimcollapse.R); writes
    # trim/report_<id>.json and trim/SINGLE/collapsed_trimmed_<id>.fasta.gz, no trimmed fastq.
    post_tail <- barcode_dt$barcode3p_size > 0 && adapter_for_real_pass != "disable"
    trimcollapse_run(file, target_dir, adapter_for_real_pass, trim.front = barcode_dt$barcode5p_size,
                     trim.tail = if (post_tail) 0 else barcode_dt$barcode3p_size,
                     tail_after_adapter = if (post_tail) barcode_dt$barcode3p_size else 0)
    return(barcode_dt)
  }
  if (barcode_dt$barcode3p_size > 0 && adapter_for_real_pass != "disable") {
    fastp_post_adapter_tail(file, file2, output.dir = target_dir,
      adapter = adapter_for_real_pass, trim.front = barcode_dt$barcode5p_size,
      trim.tail = barcode_dt$barcode3p_size)
  } else {
    ORFik::STAR.align.single(
      file, file2, output.dir = target_dir,
      adapter.sequence = adapter_for_real_pass, index.dir = "none", steps = "tr",
      max.cpus = resource_threads("fastp", min(90, BiocParallel::bpparam()$workers)),
      trim.front = barcode_dt$barcode5p_size, trim.tail = barcode_dt$barcode3p_size)
  }

  anchored <- anchored_front_settings(trimmed_dir, study_sample$Run,
    paired = !is.null(file2) && length(file2) > 0L && !is.na(file2))
  if (!is.null(anchored)) {
    id <- tools::file_path_sans_ext(sub("\\.gz$", "", basename(file)))
    details <- anchored_front_trim_fastq(
      file.path(target_dir, "trim", paste0("trimmed_", id, ".fastq")), anchored,
      report_json = file.path(target_dir, "trim", paste0("report_", id, ".json")))
    barcode_dt[, anchored_front_base := anchored$base]
    barcode_dt[, anchored_front_min := anchored$min]
    barcode_dt[, anchored_front_max := anchored$max]
    barcode_dt[, anchored_front_removed_bases := details$removed_bases]
  }
  return(barcode_dt)
}

#' Move one run's trimmed fastq + its json/html report siblings aside
#'
#' Strips the `"trimmed_"` prefix from the moved files' new names.
#' @param study_sample 1-row data.table with a `Run` column
#' @param trimmed_dir character, directory the trimmed files currently live in
#' @param barcode_dir character, directory to move them into
#' @return invisible(NULL)
#' @noRd
move_trimmed_files <- function(study_sample, trimmed_dir, barcode_dir) {
  # Ignores file 2 in pair for now!
  run <- study_sample$Run

  file_trim_all <- run_files_organizer(study_sample, trimmed_dir)[[1]]
  file_trim <- file_trim_all[1]
  json_file <- grep(run, dir(trimmed_dir, "\\.json$", full.names = TRUE), value = TRUE)
  html_file <- grep(run, dir(trimmed_dir, "\\.html$", full.names = TRUE), value = TRUE)

  all_3_old_files <- c(file_trim, json_file, html_file)
  all_3_new_files <- sub("/trimmed_", "/", file.path(barcode_dir, basename(all_3_old_files))) # /trimmed2_
  stopifnot(length(file_trim) > 0)
  stopifnot(!any(duplicated(all_3_new_files)))
  # Step 4: Move old files
  dir.create(barcode_dir, showWarnings = FALSE, recursive = TRUE)
  fs::file_move(all_3_old_files, all_3_new_files)
  return(all_3_new_files[1])
}


#' Resolve the adapter sequence to use for trimming a file, without running fastp
#'
#' Pure adapter-string resolution (fastqc-based detection plus the
#' fasta/polyN special cases), factored out of
#' \code{\link{detect_adapter_and_trim}} so barcode detection can learn
#' the adapter BEFORE running any fastp pass -- otherwise a full/cheap
#' pass would be needed just to learn a value this step already
#' determines on its own.
#' @param file character, path to the raw fastq(.gz)/fasta(.gz) file
#' @param process_dir character, base output dir
#' (\code{adapter_manual_dir} is \code{file.path(process_dir, "trim")},
#' matching \code{detect_adapter_and_trim()})
#' @param adapter character/try-error, default: auto-detected via
#' \code{fastqc_adapters_info()}
#' @return list(adapter = character, tempfile = character, polyN_adapter
#' = logical). \code{tempfile} is \code{file} unless the polyN special
#' case rewrote it to a stripped copy under \code{tempdir()} (caller's
#' responsibility to remove when \code{polyN_adapter} is TRUE and the
#' file is no longer needed).
#' @noRd
resolve_adapter_for_trim <- function(file, process_dir,
      adapter = try(detect_adapter(file, adapter_manual_dir = file.path(process_dir, "trim")))) {
  tempfile <- file
  is_fastq <- !grepl("\\.fasta$|\\.fasta\\.gz$", file)
  polyN_adapter <- FALSE
  if (is_fastq) {
    # unname(): fastqc_adapters_info() tags its returned adapter with a
    # names() attribute (e.g. c(polyN = "NNNNNNNNNN"), the matched
    # candidate's name) -- identical() treats that as unequal to the
    # plain "NNNNNNNNNN" literal even when the value matches, which
    # skipped this branch entirely and let a literal "NNNNNNNNNN" reach
    # fastp's --adapter_sequence (fastp then aborts: "the adapter
    # <adapter_sequence> can only have bases in {A, T, C, G}"). Confirmed
    # live, PRJNA659894-plasmodium_falciparum/SRR12538978, 2026-10-07.
    polyN_adapter <- !is(adapter, "try-error") && identical(unname(adapter), "NNNNNNNNNN")
    if (is(adapter, "try-error")) {
      # fastq, but FastQC failed (not installed, java missing, ...): scan the reads instead of disabling trimming
      message("FastQC adapter detection failed (", trimws(conditionMessage(attr(adapter, "condition"))), "); scanning reads")
      adapter <- adapter_scan_reads(file)
    } else if (polyN_adapter) {
      message("PolyN adapter found, removing polyN and setting adapter to 'disable'")
      seqs <- readDNAStringSet(file, "fastq", use.names = FALSE, with.qualities = TRUE)
      seqs_sub <- trimLRPatterns(Lpattern="", Rpattern=paste(rep("N", max(width(seqs))), collapse = ""), subject=seqs)
      seqs_sub <- seqs_sub[width(seqs_sub) > 20]
      seqs_sub@elementMetadata$qualities <- subseq(seqs_sub@elementMetadata$qualities, 1, width(seqs_sub))
      names(seqs_sub) <- as.character(seq_along(seqs_sub))
      tempfile <- file.path(tempdir(), basename(file))
      writeXStringSet(seqs_sub, tempfile, format = "fastq")
      adapter <- "AGATCGGAAGAG"
    }
  } else adapter <- "disable" # IF fasta

  list(adapter = adapter, tempfile = tempfile, polyN_adapter = polyN_adapter)
}

detect_adapter_and_trim <- function(file, process_dir, file2 = NULL,
      adapter = try(detect_adapter(file, adapter_manual_dir = file.path(process_dir, "trim")))) {
  resolved <- resolve_adapter_for_trim(file, process_dir, adapter)
  adapter_trim_pass(resolved, file, process_dir, file2)
}

#' Trim half of detect_adapter_and_trim(): full-file trim with an adapter from resolve_adapter_for_trim()
#' @noRd
adapter_trim_pass <- function(resolved, file, process_dir, file2 = NULL) {
  if (!resolved$polyN_adapter && fast_trim_enabled(file, file2, resolved$adapter)) {
    trimcollapse_run(file, process_dir, resolved$adapter)
    return(resolved$adapter)
  }

  ORFik::STAR.align.single(
    resolved$tempfile, file2,
    output.dir = process_dir,
    adapter.sequence = resolved$adapter,
    index.dir = "none", steps = "tr",
    max.cpus = resource_threads("fastp", min(90, BiocParallel::bpparam()$workers))
  )
  if (resolved$polyN_adapter) {file.remove(resolved$tempfile)}
  return(resolved$adapter)
}

#' Cheap subsampled adapter-trim pass, purely for barcode-size detection
#'
#' Shells out to fastp directly (\code{ORFik::STAR.align.single()} has no
#' \code{reads_to_process} passthrough) with \code{--reads_to_process},
#' so cost scales with the subsample size instead of the whole file --
#' verified live on real production data: ~2-3s vs ~8-10s for a full
#' 5M-read pass, with IDENTICAL detected barcode sizes from a 500k-read
#' subsample vs the full file. Written to its own throwaway directory
#' (not the real trim output), using the same
#' \code{trimmed_<id>.fastq}/\code{report_<id>.json} naming
#' \code{barcode_detector_single()}'s json lookup already expects.
#' @param file character, RAW fastq path -- pass the resolved
#' \code{tempfile} from \code{\link{resolve_adapter_for_trim}}, not the
#' original file, so the polyN special case is honored.
#' @param out_dir character, scratch directory for this sample's
#' detection sample + json/html (caller's responsibility to remove
#' afterward)
#' @param adapter character, resolved adapter sequence, or \code{"disable"}
#' (see \code{\link{resolve_adapter_for_trim}})
#' @param reads_to_process numeric, how many reads fastp processes
#' @param fastp_path character, path to the fastp binary
#' @return character, path to the small trimmed sample fastq
#' @noRd
#' Build fastp_detect_sample()'s fastp command-line arguments
#'
#' Factored out from \code{\link{fastp_detect_sample}} so the
#' argument-building itself (in particular, the scientific-notation
#' pitfall below) is directly unit-testable without shelling out.
#' @param file,out_file,json_file,html_file character, paths (see
#' \code{\link{fastp_detect_sample}})
#' @param adapter character, resolved adapter sequence, or \code{"disable"}
#' @param reads_to_process numeric
#' @return character vector, ready for \code{system2(fastp_path, args)}
#' @noRd
fastp_detect_sample_args <- function(file, out_file, json_file, html_file, adapter, reads_to_process) {
  # format(..., scientific = FALSE): c() coercing a numeric like 1e6
  # straight to character gives "1e+06", which fastp rejects as an
  # invalid integer -- verified live (system2() failed silently, only
  # surfacing as a missing downstream json file with no clear error).
  c("--in1", file, "--out1", out_file,
   "--json", json_file, "--html", html_file,
   "--reads_to_process", format(reads_to_process, scientific = FALSE),
   "--length_required", "20", "--thread", "4",
   if (identical(adapter, "disable")) "--disable_adapter_trimming"
   else c("--adapter_sequence", adapter))
}

fastp_detect_sample <- function(file, out_dir, adapter, reads_to_process,
                                fastp_path = install.fastp()) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  ibn <- sub("\\.gz$", "", basename(file))
  ibn <- sub("\\.[^.]*$", "", ibn)
  out_file <- file.path(out_dir, paste0("trimmed_", ibn, ".fastq"))
  json_file <- file.path(out_dir, paste0("report_", ibn, ".json"))
  html_file <- file.path(out_dir, paste0("report_", ibn, ".html"))

  if (fast_trim_enabled(file, NULL, adapter)) {   # same sample, report and names, without fastp (R/trimcollapse.R)
    trimcollapse_run(file, out_dir, adapter, min.length = 20, quality_filtering = TRUE, reads_to_process = reads_to_process,
                     fastq_out = out_file, json = json_file, threads = resource_threads("fastp", 4L))
    return(out_file)
  }
  args <- fastp_detect_sample_args(file, out_file, json_file, html_file, adapter, reads_to_process)
  # path.expand(): install.fastp() can return a literal "~/bin/fastp" --
  # system2() (unlike system()) does not go through a shell, so it never
  # expands "~" itself and would otherwise look for a file literally
  # named "~" (verified live: silent "error in running command").
  status <- system2(path.expand(fastp_path), args, stdout = FALSE, stderr = FALSE)
  if (status != 0) stop("fastp_detect_sample(): fastp exited with status ", status,
                        " for ", file)
  out_file
}

#' @export
barcodes_manual_assign <- function(pipeline, barcode5p_size, barcode3p_size) {
  stopifnot(length(pipeline) > 0 & is.list(pipeline))
  study <- pipeline$study
  for (organism in names(pipeline$organisms)) {
    conf <- pipeline$organisms[[organism]]$conf
    index <- pipeline$organisms[[organism]]$index
    process_dir <- target_dir <- conf["bam"]
    trimmed_dir <- fs::path(process_dir, "trim")

    runs <- study[ScientificName == organism]
    barcodes_manual_assign_table(trimmed_dir, runs$Run, barcode5p_size,
                                 barcode3p_size)
  }
}

#' Write a manual barcode-size override CSV
#' @param trimmed_dir character, directory to write `barcodes_manual.csv` into
#' @param run_ids character vector of run accessions
#' @param barcode5p_size,barcode3p_size numeric, sizes to assign to every run in `run_ids`
#' @return invisible(NULL)
#' @noRd
barcodes_manual_assign_table <- function(trimmed_dir, run_ids, barcode5p_size,
                                         barcode3p_size) {
  path <- file.path(trimmed_dir, "barcodes_manual.csv")
  dt_barcode <- data.table(Run = run_ids, barcode5p_size, barcode3p_size)
  fwrite(dt_barcode, path)
  message("Barcodes saved to: ", path)
  return(dt_barcode[])
}

#' @export
adapters_manual_assign <- function(pipeline, adapters) {
  stopifnot(length(pipeline) > 0 & is.list(pipeline))
  study <- pipeline$study
  for (organism in names(pipeline$organisms)) {
    conf <- pipeline$organisms[[organism]]$conf
    index <- pipeline$organisms[[organism]]$index
    process_dir <- target_dir <- conf["bam"]
    trimmed_dir <- fs::path(process_dir, "trim")

    runs <- study[ScientificName == organism]
    adapters_manual_assign_table(trimmed_dir, runs$Run, adapters)
  }
}

#' Write a manual adapter-sequence override CSV
#' @param trimmed_dir character, directory to write `adapters_manual.csv` into
#' @param run_ids character vector of run accessions
#' @param adapters character, adapter sequence to assign to every run in `run_ids`
#' @return invisible(NULL)
#' @noRd
adapters_manual_assign_table <- function(trimmed_dir, run_ids, adapters) {
  path <- file.path(trimmed_dir, "adapters_manual.csv")
  dt_barcode <- data.table(Run = run_ids, adapter = adapters)
  fwrite(dt_barcode, path)
  message("Adapters saved to: ", path)
  return(dt_barcode[])
}

#' Find and 3'-trim an adapter from reads
#' @param fastq_raw a DNAStringSet/DNAString of reads
#' @param adapter character, adapter sequence to search for
#' @param max.mismatch integer, default 2
#' @param fixed logical, default TRUE, passed to `Biostrings::vmatchPattern()`
#' @param add_statistics logical, default TRUE. Attach a per-read
#' trimming-statistics data.table as a `"statistics"` attribute.
#' @return the trimmed DNAStringSet
#' @noRd
remove_adapter_ORFik <- function(fastq_raw, adapter, max.mismatch = 2,
                                 fixed = TRUE, add_statistics = TRUE) {

  hits <- find_adapter_start_pos(fastq_raw, adapter, max.mismatch, fixed)

  fastq_raw_trimmed <- subseqSafeNonEmptyTrim3p(fastq_raw, hits)

  if (add_statistics) {
    original_widths <- width(fastq_raw)
    trimmed_widths <- width(fastq_raw_trimmed)
    trimmed_too_short <- trimmed_widths < 20
    untrimmed_reads_raw_ORFik <- sum(trimmed_widths == original_widths)
    reads_no_adapter_removed_ORFik <- round((100* ( untrimmed_reads_raw_ORFik / length(fastq_raw_trimmed))), 1)
    attr(fastq_raw_trimmed, "statistics") <-
    data.table(original_reads = length(fastq_raw), trimmed_reads = length(fastq_raw_trimmed),
               reads_no_adapter_removed = reads_no_adapter_removed_ORFik,
               reads_too_short = sum(trimmed_too_short),
               zero_length_reads = sum(width(fastq_raw_trimmed) == 0),
               max_size_reads = sum(trimmed_widths == max(trimmed_widths)),
               mean_readlength = mean(trimmed_widths),
               median_readlength = median(trimmed_widths))
  }
  return(fastq_raw_trimmed)
}

#' Trim fixed-length 5'/3' flanks from reads
#'
#' Records the consensus sequence of the trimmed-off flanks as attributes.
#' @param fastq a DNAStringSet/DNAString of reads
#' @param left,right integer, number of bases to trim from each end,
#' default 0 (no trim on that side)
#' @return the trimmed DNAStringSet/DNAString
#' @noRd
trim_flanks_ORFik <- function(fastq, left = 0, right = 0) {
  stopifnot(!is.character(fastq) | is(fastq, "DNAString") | is(fastq, "DNAStringSet"))
  stopifnot(is.numeric(left) & is.numeric(right))
  stopifnot(min(c(left, right)) >= 0)

  cut_left_rel_pos <- left + 1
  cut_right_rel_pos <- right + 1


  fastq_width <- width(fastq)
  fastq_cut <- subseqSafe(fastq, cut_left_rel_pos, fastq_width - right)

  mean_size_after_trim <- round(mean(width(fastq_cut)), 0)
  attr(fastq_cut, "mean_size_after_trim") <- mean_size_after_trim
  string_5p <- string_3p <- ""
  if (left > 0) {
    string_5p <- consensusString(subseqSafe(fastq, 1, left))
  }
  if (right > 0) {
    right_start <- fastq_width - right + 1
    string_3p <- consensusString(subseqSafe(fastq, right_start, fastq_width))
  }
  attr(fastq_cut, "consensus_string_5p") <- ifelse(length(string_5p) == 0, "", string_5p)
  attr(fastq_cut, "consensus_string_3p") <- ifelse(length(string_3p) == 0, "", string_3p)

  return(fastq_cut)
}

#' Trim each read at its first adapter-hit position
#'
#' Reads with no hit are left untouched.
#' @param fastq_raw a DNAStringSet/DNAString of reads
#' @param hits an IRanges::IntegerList (or list), one element per read,
#' of adapter match start positions (see `find_adapter_start_pos()`)
#' @return the trimmed DNAStringSet/DNAString, with an `"empty"`
#' attribute (logical, TRUE for reads that had no hit)
#' @noRd
subseqSafeNonEmptyTrim3p <- function(fastq_raw, hits) {
  empty <- lengths(hits) == 0
  h <- hits[!empty] - 1
  h <- unlist(heads(h, 1))
  fastq_raw_trimmed <- fastq_raw
  fastq_raw_trimmed[!empty] <- subseqSafe(fastq_raw_trimmed[!empty], 1, h)
  attr(fastq_raw_trimmed, "empty") <- empty
  return(fastq_raw_trimmed)
}

#' A `Biostrings::subseq()` wrapper that tolerates out-of-range start/end
#'
#' Per-element start/end that fall outside a sequence's width don't
#' error; they're either blanked (kept, empty string) or dropped,
#' depending on `include_invalid`.
#' @param x a DNAStringSet/DNAString (or similar XStringSet)
#' @param start,end numeric, length 1 or `length(x)`; `NA` (default)
#' passes through to a plain `subseq(x, NA, NA)`
#' @param include_invalid logical, default TRUE. TRUE blanks invalid
#' elements to `""` (preserves length/order); FALSE drops them entirely.
#' @return the (possibly shorter, if `include_invalid = FALSE`) subsequence
#' @noRd
subseqSafe <- function(x, start = NA, end = NA, include_invalid = TRUE) {
  stopifnot(length(start) == 1 | length(start) == length(x))
  stopifnot(length(end) == 1 | length(end) == length(x))
  if (identical(start, NA) & identical(end, NA)) return(subseq(x, start, end))
  width_x <- width(x)
  if (identical(start, NA)) start <- rep(1, length(x))
  if (identical(end, NA)) end <- width_x
  valid <- width_x >= start & width_x >= end & end != 0 & end >= start
  if (length(start) != 1) start <- start[valid]
  if (length(end) != 1) end <- end[valid]

  if (include_invalid) {
    if (any(!valid)) x[!valid] <- ""
    x[valid] <- subseq(x[valid], start, end)
  } else x <- subseq(x[valid], start, end)

  return(x)
}

find_adapter_start_pos <- function(reads, adapter, max.mismatch = 2, fixed = TRUE,
                                   minimum_adapter_start = NA, maximum_adapter_start = NA,
                                   bpparam = MulticoreParam(8, exportglobals = FALSE, log = FALSE)) {
  # if (!all(is.na(c(minimum_adapter_start, maximum_adapter_start)))) {
  #   reads <- subseqSafe(reads, minimum_adapter_start, maximum_adapter_start)
  # }
  adapter_time <- Sys.time()
  message("-- Detecting start positions of 3' adapter")
  if (is.na(minimum_adapter_start)) minimum_adapter_start <- 1

  hits <- bpvec(
    reads,
    FUN = function(chunk_reads, adapter_dna, max.mismatch, fixed) {
      start(IRangesList(vmatchPattern(adapter_dna,
                    chunk_reads,
                    max.mismatch = max.mismatch,
                    fixed = fixed)))
    },
    adapter_dna = DNAString(adapter),
    max.mismatch = max.mismatch,
    fixed = fixed,
    BPPARAM = bpparam
  )
  # vmatchPattern(DNAString(adapter), reads, max.mismatch = max.mismatch, fixed = fixed)
  message("---- Adapters detected per read before minimum pos filter:")
  print(table(lengths(hits)))
  hits <- hits[hits >= minimum_adapter_start]
  message("---- Adapters detected per read after minimum pos filter:")
  print(table(lengths(hits)))
  cat("--- Done Detecting adapter start positions "); print(round(Sys.time() - adapter_time, 1))
  return(hits)
}

#' Adapter detection without FastQC: scan the first reads for the known adapter sequences
#'
#' Fallback for \code{resolve_adapter_for_trim()} when \code{fastqc_adapters_info()} fails on a fastq file (no
#' fastqc/java on the machine, e.g. valen01 2026-10: every failed study had adapter "passed", reads untrimmed).
#' Real adapters (all \code{adapter_list()} entries except polyA/polyT/polyN) are preferred when present in at least
#' \code{min_frac} of reads; a poly-A / poly-T run is returned only when no real adapter is found and it occurs in at
#' least \code{min_frac_poly} of reads (poly(A)-tailing protocols, e.g. PRJNA1206226); otherwise "disable".
#' @param file fastq(.gz)
#' @param n reads scanned from the start of the file
#' @return adapter sequence (named by candidate) or "disable"
#' @noRd
adapter_scan_reads <- function(file, n = 2e5, min_frac = 0.05, min_frac_poly = 0.3) {
  con <- if (grepl("\\.gz$", file)) gzfile(file, "r") else file(file, "r"); on.exit(close(con))
  l <- readLines(con, n = 4 * n); s <- l[seq(2, length(l), by = 4)]
  if (!length(s)) return("disable")
  cand <- adapter_list()
  hit <- lapply(cand$value, function(a) regexpr(a, s, fixed = TRUE))
  frac <- vapply(hit, function(h) mean(h > 0), numeric(1)); names(frac) <- cand$name
  mpos <- vapply(hit, function(h) if (any(h > 0)) stats::median(h[h > 0]) else Inf, numeric(1))
  poly <- cand$name %in% c("polyA", "polyT", "polyN")
  # several adapter pieces can sit in the same reads (RiboLace linker before the Illumina adapter, the Illumina adapter
  # before its P7 part). Start from the most frequent real adapter and move to an upstream piece only when that piece
  # precedes it in at least half of its reads (a 5 nt sample barcode + adapter, e.g. var2 = ATCGT + AGATCGG, does not).
  real <- frac[!poly]; ri <- which(!poly)
  top <- ri[which.max(real)]
  if (frac[top] >= min_frac) {
    with_top <- hit[[top]] > 0
    up <- ri[ri != top & frac[ri] >= min_frac & mpos[ri] < mpos[top]]
    share <- vapply(up, function(k) mean(hit[[k]][with_top] > 0 & hit[[k]][with_top] < hit[[top]][with_top]), numeric(1))
    up <- up[share >= 0.5]
    if (length(up)) top <- up[which.min(mpos[up])]
  }
  best <- match(names(frac)[top], names(real))
  message("- Adapter scan (", length(s), " reads): ", paste(sprintf("%s %.1f%%", names(sort(frac, decreasing = TRUE))[1:3],
                                                                    100 * sort(frac, decreasing = TRUE)[1:3]), collapse = ", "))
  if (length(best) && real[best] >= min_frac) {
    # poly(A)-tailing protocols: the tail sits directly before the adapter, so the tail is the cut point
    ad <- cand$value[!poly][best]; w <- s[grepl(ad, s, fixed = TRUE)]
    up <- substr(w, pmax(1, regexpr(ad, w, fixed = TRUE) - 20), regexpr(ad, w, fixed = TRUE) - 1)   # tail + short linker
    homo <- c(polyA = "AAAAAAAA", polyT = "TTTTTTTT")
    for (hn in names(homo))
      if (mean(grepl(homo[[hn]], up, fixed = TRUE)) >= 0.5) {
        message("- ", hn, " tail within 20 nt before ", names(real)[best], " in most reads: using ", hn)
        return(setNames(cand$value[cand$name == hn], hn))
      }
    return(setNames(ad, names(real)[best]))
  }
  if (frac[["polyN"]] >= min_frac_poly) return(setNames(cand$value[cand$name == "polyN"], "polyN"))
  novo <- adapter_denovo(s)
  if (!is.null(novo)) {
    # Genome-match gate (R/insert_trim.R): a de novo "adapter" that continues the genome is an abundant fragment
    gate <- denovo_adapter_genome_gate(s, novo, getOption("massiveNGSpipe.insert_reference", NULL),
                                       file.path(dirname(file), paste0(".adapter_gate_", Sys.getpid())))
    unlink(file.path(dirname(file), paste0(".adapter_gate_", Sys.getpid())), recursive = TRUE)
    message("- De novo adapter genome-match gate: ", gate$reason)
    if (gate$accept) return(novo)
  }
  pf <- frac[cand$name %in% c("polyA", "polyT")]; bp <- which.max(pf)
  if (length(bp) && pf[bp] >= min_frac_poly) return(setNames(cand$value[cand$name == names(pf)[bp]], names(pf)[bp]))
  "disable"
}

#' Several known adapters in one library (detector v4, F2)
#'
#' Libraries pooled from different kits (or re-sequenced with a second adapter) carry a different adapter in a large
#' share of the reads. One guarded adapter then sends the reads of the others 10-28 nt into the adapter (coverageSim
#' p08_mixed: 99.9 \% harmful). An adapter is added when it is found in at least \code{min_share} of the reads and
#' is not a piece of the adapters already accepted: it shares no 6-mer with them (pieces of one construct, e.g. the
#' Ingolia linker and "New TGT": the earlier-starting one is kept) and at most \code{max_overlap} of its reads carry
#' an accepted adapter upstream of it (downstream P7 piece of the same molecules). The insert finder cuts each read
#' at the earliest adapter.
#' @param file raw fastq(.gz)
#' @param primary the detected adapter (first in the result)
#' @return character, the adapters (primary first) when there are at least 2, the upstream adapter alone when it
#'   replaces the primary (F6), else NULL
#' @noRd
mixed_adapter_scan <- function(file, primary, n = 1e5, min_share = 0.1, max_overlap = 0.2) {
  cand <- adapter_list()
  cand <- cand[!(cand$name %in% c("polyA", "polyT", "polyN")), ]
  if (length(primary) != 1L || is.na(primary) || !(primary %in% cand$value)) return(NULL)
  con <- if (grepl("\\.gz$", file)) gzfile(file, "r") else file(file, "r"); on.exit(close(con))
  l <- readLines(con, n = 4 * n); s <- l[seq(2, length(l), by = 4)]
  if (length(s) < 1000L) return(NULL)
  pos <- lapply(cand$value, function(a) regexpr(a, s, fixed = TRUE))
  frac <- vapply(pos, function(h) mean(h > 0), numeric(1))
  mpos <- vapply(pos, function(h) if (any(h > 0)) stats::median(h[h > 0]) else Inf, numeric(1))
  kmers <- function(a) substring(a, seq_len(nchar(a) - 5L), seq_len(nchar(a) - 5L) + 5L)
  piece <- function(i, j) any(kmers(cand$value[i]) %in% kmers(cand$value[j]))
  acc <- match(primary, cand$value)
  if (frac[acc] < min_share) return(NULL)
  # v4 (F6): the detected adapter is a downstream piece of the construct (OTTR: P7 TCGTATGCCGTC detected, the adapter
  # starts with A/G + GATCGGAAGAG): a known adapter found, with at most 1 mismatch, upstream of it in >= 80 % of its
  # reads starts at the insert boundary and replaces it (adapter dimers then end at the read's 5' cut)
  with_p <- which(pos[[acc]] > 0)
  if (length(with_p) >= 200L) {
    sub_p <- Biostrings::DNAStringSet(s[with_p])
    up_share <- vapply(seq_along(cand$value), function(i) {
      if (i == acc || frac[i] < min_share || mpos[i] >= mpos[acc]) return(0)
      first <- vapply(Biostrings::startIndex(Biostrings::vmatchPattern(cand$value[i], sub_p, max.mismatch = 1L)),
                      function(x) if (length(x)) min(x) else NA_integer_, integer(1))
      mean(!is.na(first) & first < pos[[acc]][with_p])
    }, numeric(1))
    if (max(up_share) >= 0.8) {
      up <- which(up_share >= 0.8); up <- up[which.min(mpos[up])]
      message("- ", cand$name[up], " precedes ", cand$name[acc], " in ", round(100 * up_share[up]), "% of its reads: ",
              "using the upstream adapter")
      acc <- up
    }
  }
  for (i in order(frac, decreasing = TRUE)) {
    if (i %in% acc || frac[i] < min_share) next
    same <- acc[vapply(acc, function(j) piece(i, j), logical(1))]
    if (length(same)) {
      # two pieces of one construct (Ingolia linker CTGTAGGCACCA, "New TGT" TGTAGGCACCAT): keep the one that starts
      # first in the reads, so the cut lands at the insert boundary (not for the detected adapter itself)
      j <- same[1]
      if (j != acc[1] && mpos[i] < mpos[j] && frac[i] >= 0.8 * frac[j]) acc[acc == j] <- i
      next
    }
    # a piece downstream of an accepted adapter in the same reads (P7 behind the TruSeq adapter) is no second adapter;
    # an adapter upstream of an accepted one (Ingolia linker + TruSeq adapter) is
    down <- Reduce(`|`, lapply(acc, function(j) pos[[j]] > 0 & pos[[j]] < pos[[i]]))
    if (mean(down[pos[[i]] > 0]) > max_overlap) next
    acc <- c(acc, i)
  }
  if (length(acc) < 2L) return(if (cand$value[acc] != primary) cand$value[acc] else NULL)
  message("- Mixed adapters (", length(s), " reads): ", paste(sprintf("%s %.1f%%", cand$name[acc], 100 * frac[acc]),
                                                              collapse = ", "), ": each read is cut at its own adapter")
  cand$value[acc]
}

#' Known adapter seen only as a short prefix at the 3' end of short reads (detector v4, F3)
#'
#' In short reads (36-50 cycles) of long inserts only 1-7 nt of the adapter are ever visible, so the adapter scan (a
#' full 12-mer) finds none and the insert finder got no 3' anchor (coverageSim p03_short40: 28 \% of the reads kept
#' >= 5 adapter nt, all adapter dimers kept). Counts, per known adapter, the reads that end in its first k bases
#' (k = \code{ks}) and the same k-mers 10 nt inside the reads (chance). The adapter with the largest read-end share is
#' returned when that share is at least \code{min_share} and \code{min_enrich} times the inside share (and 4^-k).
#' Only for untrimmed runs of at most \code{max_cycles} cycles (most reads at full length).
#' @return the adapter (named), or NULL
#' @noRd
partial_adapter_scan <- function(file, n = 1e5, ks = 3:8, min_share = 0.05, min_enrich = 5, max_cycles = 50L) {
  con <- if (grepl("\\.gz$", file)) gzfile(file, "r") else file(file, "r"); on.exit(close(con))
  l <- readLines(con, n = 4 * n); s <- l[seq(2, length(l), by = 4)]
  if (length(s) < 1000L) return(NULL)
  w <- nchar(s); cycles <- max(w)
  if (cycles > max_cycles || mean(w == cycles) < 0.5) return(NULL)
  s <- s[w == cycles]
  cand <- adapter_list()
  cand <- cand[!(cand$name %in% c("polyA", "polyT", "polyN")), ]
  score <- vapply(cand$value, function(a) {
    end <- inside <- 0
    for (k in ks) {
      pre <- substr(a, 1, k)
      end <- end + mean(substr(s, cycles - k + 1L, cycles) == pre)
      inside <- inside + max(mean(substr(s, cycles - k - 9L, cycles - 10L) == pre), 4^-k)
    }
    c(end, inside)
  }, numeric(2))
  best <- which.max(score[1, ])
  if (score[1, best] < min_share || score[1, best] < min_enrich * score[2, best]) return(NULL)
  message("- Partial adapter at the read 3' end: ", cand$name[best], " prefix in ", round(100 * score[1, best], 1),
          "% of the reads (", round(score[1, best] / score[2, best], 1), "x the read inside)")
  stats::setNames(cand$value[best], cand$name[best])
}

#' Adapter of a raw fastq: manual table, else read scan (default) or FastQC
#'
#' \code{options(massiveNGSpipe.adapter_detection)} = "scan" (default, \code{adapter_scan_reads()}: no Java, a few
#' seconds, picks the upstream-most known adapter and recognises poly(A)-tailing protocols) or "fastqc"
#' (\code{fastqc_adapters_info()}; falls back to the scan if FastQC fails). \code{<trim>/adapters_manual.csv} rows
#' always win.
#' @noRd
detect_adapter <- function(file, adapter_manual_dir) {
  if (file.exists(file.path(adapter_manual_dir, "adapters_manual.csv")))
    return(fastqc_adapters_info(file, adapter_manual_dir = adapter_manual_dir))   # returns the manual row, no FastQC run
  if (identical(getOption("massiveNGSpipe.adapter_detection", "scan"), "fastqc")) {
    a <- try(fastqc_adapters_info(file, adapter_manual_dir = adapter_manual_dir), silent = TRUE)
    if (!is(a, "try-error")) return(a)
    message("FastQC adapter detection failed (", trimws(conditionMessage(attr(a, "condition"))), "); scanning reads")
  }
  adapter_scan_reads(file)
}

#' De novo adapter: the most frequent 12-mer in the 3' part of the reads, walked upstream to the insert junction
#'
#' Used by \code{adapter_scan_reads()} only when no known adapter / poly tail is present. A 12-mer present in at least
#' \code{min_frac} of the sampled reads (positions >= \code{min_pos}, at least 3 different bases) is taken as adapter;
#' while one 12-mer directly precedes it in at least half of those reads, the start moves 1 nt upstream (so the cut is
#' at the start of the constant sequence, not inside it). Variable bases (inserts, barcodes, UMIs) stop the walk.
#' @return named adapter ("de novo") or NULL
#' @noRd
adapter_denovo <- function(s, n = 20000, k = 12, min_pos = 18, min_frac = 0.2) {
  s <- utils::head(s[nchar(s) >= min_pos + k], n)
  if (length(s) < 100) return(NULL)
  w <- nchar(s)
  starts <- unlist(lapply(w, function(x) seq(min_pos, x - k + 1)))
  idx <- rep(seq_along(s), w - k - min_pos + 2)
  km <- substring(s[idx], starts, starts + k - 1)
  per_read <- unique(data.table(r = idx, km = km))
  tab <- per_read[, .N, by = km][order(-N)]
  tab <- tab[vapply(strsplit(km, ""), function(x) length(unique(x)) >= 3, logical(1))]
  if (!nrow(tab) || tab$N[1] / length(s) < min_frac) return(NULL)
  ad <- tab$km[1]
  for (step in 1:30) {                                   # walk upstream while one base precedes the adapter
    hits <- regexpr(ad, s, fixed = TRUE); keep <- hits > 1
    if (sum(keep) < 50) break
    prev <- substr(s[keep], hits[keep] - 1, hits[keep] - 1)
    tp <- sort(table(prev), decreasing = TRUE)
    if (tp[1] / sum(keep) < 0.5) break
    ad <- substr(paste0(names(tp)[1], ad), 1, k)
  }
  message("- De novo adapter (", round(100 * tab$N[1] / length(s)), "% of reads): ", ad)
  setNames(ad, "de novo")
}
