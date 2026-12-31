#' Initial config setup
#'
#' Set up all paths, functions to be run and flag directories.
#' Also adds parallel processing settings and google integration.
#' @inheritParams libtype_flags
#' @param project_dir where will specific pipeline outputs be put. Default:
#'  file.path(dirname(config)[1], "NGS_pipeline").
#'  If you need seperat pipelines, please use different locations.
#' @param config path, default \code{ORFik::config()}, where will
#' fastq, bam, references and ORFik experiments go
#' @param complete_metadata path, default: file.path(project_dir, "FINAL_LIST.csv")
#' Where should completed valid metadata be stored as csv?
#' @param backup_metadata path, default: file.path(project_dir, "BACKUP_LIST.csv").
#' The complete list of all unique runs checked in this pipelines,
#'  even ones deleted earlier. Useful for check of what has been done before.
#' @param temp_metadata  path, default: file.path(project_dir, "next_round_manual.csv").
#' The intermediate file used after curation, but before it is validated. This is
#' the where you update the current new metadata annotations for final approval into the
#' complete_metadata. This syncs automatically to the google_url sheet if included.
#' @param blacklist path, Which studies to ignore for this config,
#' default: file.path(project_dir, "BLACKLIST.csv")\cr
#' A csv with columns id (study accession), run_id (blank = whole study blacklisted, else only that
#' sample) and reason. See \code{blacklist_read()}; the online sheet URL is read from
#' <project>/blacklist_google_url.csv.
#' @param google_url url or sheet object for google sheet to use. Set to NULL to
#' not use google sheet.
#' @param flags named character vector, with cut points, where can
#' the pipeline continue if it breaks? Is defined in combination with
#' 'steps' argument that defines that actuall function called for each break point.
#' Increasing break points makes the pipeline run faster at the cost of more
#' resource usage.
#' @param flag_steps list, mapping of functions to ids. The names per list element is a function.
#' The character elements inside each list element are the flag name ids for all steps that will
#' be "marked as done" inside that function. Example: In default preset,
#' the pipe_trim_collapse function marks as done both the trim and collapse flags.
#' @param pipeline_steps a list of the functions to actually run, the functions
#' must be named equal to names of the 'flag_step' argument.
#' @param mode = \code{c("online", "local")[1]}. "online" will assume project IDs for
#' online repository (SRA, ENA, PRJ etc). Local means local folders as accessions.
#' @param fast_trim logical, default TRUE. Trim and collapse single-end reads in one pass with the fastp
#' 1.3.7-compatible C program (R/trimcollapse.R): same reads, collapsed file and report as fastp + ORFik
#' collapse, ~12x faster and without the trimmed fastq. Paired-end data and fastp's "auto" adapter detection
#' keep using fastp. FALSE uses fastp + ORFik::collapse.fastq for everything.
#' @param trim_parallel character, how the trim stage handles the libraries of one experiment: "staged" (default:
#' detection of the next libraries overlaps the full trim passes of earlier ones, in forked jobs), "naive" (whole
#' libraries in parallel) or "serial" (one after the other, the previous behaviour). Outputs are identical.
#' Default from \code{options(massiveNGSpipe.trim_parallel)}.
#' @param trim_workers integer or NULL (default): libraries trimmed at once. NULL chooses from idle CPUs and free
#' memory when the stage starts (\code{trim_workers_dynamic()}); default from
#' \code{options(massiveNGSpipe.trim_workers)}.
#' @param demultiplex logical, default FALSE. TRUE adds a first stage that demultiplexes pooled lanes
#' (\code{<raw_data>/<pool>/multiplexed/controlfile.csv}, see \code{?demultiplex}) and delivers each pooled
#' run that is in the curated metadata to its experiment, ready for alignment. Runs that are not pooled are
#' processed as usual, so this can stay on for mixed projects.
#' @param delete_raw_files logical, default: mode == "online". If online do delete
#' raw fastq files after trim step is done, for local samples do not delete.
#' Set only to TRUE for mode local, if you have backups!
#' @param delete_trimmed_files logical, default: mode == "online".
#' If TRUE deletes the trimmed fasta files.
#' @param delete_collapsed_files logical, default: FALSE. Collapsed fasta files
#' (trim/SINGLE/collapsed_trimmed_<Run>.fasta.gz) are kept in all modes (Håkon 2026-12-08).
#' If TRUE deletes the collapsed fasta files after alignment.
#' @param keep_contaminants logical, default FALSE. Do not keep contaminant aligned reads,
#'  if TRUE they are saved in contamination dir. Ignored if "contam" is not in flags to use.
#' @param keep_unaligned_genome logical, default FALSE. Do not keep contaminant aligned reads,
#'  else saved in contamination dir.
#' @param ssd_scratch_dir character or NULL, default
#' "~/livemount/ssd/tmp/" when that directory exists on this machine
#' (auto-enabled on this server), else NULL (feature off, zero behavior
#' change -- e.g. on any other massiveNGSpipe deployment that doesn't
#' have this specific SSD path). When set to a real path on a local
#' SSD, pipeline_align_one_organism()
#' opportunistically copies each sample's trimmed fastq there before
#' alignment and writes STAR's output there too (the genome index itself
#' stays wherever it already is -- copying every reference's 20-30GB index
#' per organism isn't practical, and a 2026-10-09 benchmark found no
#' benefit from doing so anyway at high thread counts), copying the final
#' aligned BAM back afterward and cleaning up the scratch copy. Confirmed
#' ~12.5% faster at 46 threads and ~32% faster at 96 threads vs the main
#' drive (see
#' ~/shared_workspace/hakon_playground/server_and_software_benchmarks/2026-10-06_star_alignment_ssd_vs_main_drive/FINDINGS.md).
#' Purely opportunistic: insufficient free space (checked against
#' ssd_min_free_gb before copying) or any copy/alignment problem on the
#' scratch copy falls back to running that one sample directly on the
#' main drive instead, exactly like today -- never fails a sample over an
#' SSD-specific problem.
#' @param ssd_min_free_gb numeric, default 50. Safety margin used by the
#' ssd_scratch_dir free-space check: a sample needs
#' 2 * (its own fastq size in GB) + this margin free on the SSD before
#' scratch copying is attempted (the 2x covers both the input copy and the
#' output BAM, roughly the same order of magnitude as the input; the flat
#' margin absorbs estimation error and leaves headroom for anything else
#' using the same drive). Ignored when ssd_scratch_dir is NULL.
#' @param pshift_per_library logical, default FALSE. When the study-wide strict P-shift pass fails, detect offsets
#' per library (strict, then weak only for that library) instead of a study-wide weak pass; a study with libraries
#' that fail both stops and lists them (exclude them or stage offsets). Default FALSE keeps the study-wide passes:
#' failures usually correlate within a study (e.g. a wrong adapter), so failing study-wide moves on faster.
#' @param adapter_detection character, default "scan": adapter detection from the first 200k raw reads without FastQC
#' (known adapters, the upstream-most junction, poly(A)-tailing protocols, de novo 12-mer; 3-7x faster than FastQC and
#' correct on linker designs where FastQC picks the downstream adapter). "fastqc" = the previous FastQC-based detection
#' (falls back to the scan if FastQC fails). adapters_manual.csv rows always win.
#' @param insert_finder character, default "it07": Ribo-seq (RFP) single-end runs are trimmed per read at the insert
#' boundaries of \code{\link{find_read_inserts}} (it07 sequence-only layout, 19-nt minimum, dimer filter) and collapsed
#' in one pass; "off" = the classic adapter + barcode/UMI detector. Rows in \code{trim/barcodes_manual.csv} or
#' \code{trim/adapters_manual.csv}, mate overrides and anchored-front tables always win (classic trim with those
#' values). Applies to new trims only; done runs are not re-trimmed.
#' @param insert_refine logical, default FALSE. Gated STAR refinement of ambiguous 5' starts and poly(A) ends against the
#' organism's compact reference (\code{find_read_inserts(reference =)}, triggered when the ambiguous 5' share reaches
#' \code{insert_refine_amb5}). Needs Python >= 3.10.
#' @param insert_pool logical, default FALSE. it11 pooled layout fit, accepted only when the median insert width drops
#' by at least \code{insert_pool_median_drop} with the same adapter.
#' @param insert_refine_amb5 numeric, default 0.3, see \code{find_read_inserts()}.
#' @param insert_pool_median_drop numeric, default 1, see \code{find_read_inserts()}.
#' @param insert_min_length integer, default 19. Shortest insert kept by the insert finder (also the trim length filter).
#' @param insert_keep_unresolved logical, default TRUE. Reads whose 3' end the insert finder cannot see (no adapter in
#' the read, status right_unknown) are kept from their 5' cut to the read end, as fastp keeps a read without adapter;
#' FALSE drops them (36-nt reads of short-adapter libraries are almost all right_unknown).
#' @param insert_sample_reads integer, default 18000. Reads the insert finder learns the layout from.
#' @param insert_guard character, default "detector" (w66, 2026-12-02): the insert finder's per-read calls are guarded
#' by the classic detector's call of the run (its adapter and 5'/3' barcode widths fix the finder's widths; the
#' genome-match gate can still give bases back). Beats both the classic detector and unguarded it07 on the it09
#' holdout and testset_v4 (D-Plex 5' UMI+TSO blocks that unguarded it07 kept;
#' detector_generalization_20261202/W66_DEFAULT_PROPOSAL.md). "off" = the previous default: unguarded it07 calls.
#' Use \code{insert_finder = "off"} for the classic trim only.
#' @param genome_match_gate logical, default TRUE. Before any 5'/3' cut is applied (insert finder, classic detector or,
#' with \code{genome_match_gate_manual}, a \code{barcodes_manual.csv} row), the removed bases of the first \code{genome_match_reads} reads are compared with the
#' reference just outside the insert (end-to-end unique alignment to a compact reference built once per organism in
#' \code{<reference dir>/insert_reference}). Removed positions next to the insert matching at a rate of at least
#' \code{genome_match_max_rate} are genomic and are given back to the insert (random barcode/UMI bases match ~25\%,
#' genomic bases 75-100\%). A de novo adapter (\code{adapter_denovo()}) whose sequence continues the reference after
#' the insert is an abundant fragment and is rejected (adapter detection goes on as if none was found).
#' @param genome_match_gate_manual logical, default TRUE. Gate the cuts of \code{barcodes_manual.csv} rows too (the row
#' is not rewritten; the applied widths and gate rates are in the barcode table and
#' \code{trim/insert_finder/<run>_genome_gate.csv}). FALSE applies manual rows unchecked.
#' @param genome_match_max_rate numeric, default 0.5, see \code{genome_match_gate}.
#' @param genome_match_reads numeric, default 2e5. Raw reads (file prefix) used by the gate.
#' @param auto_footprint_mate logical, default TRUE. Paired-end footprint libraries (RFP, disome, SSU) are processed from
#' one mate only, as single-end: read 1, or read 2 (reverse-complemented) when read 1 has no insert (one fixed prefix in
#' most reads). Both mates cover the same footprint, so aligning them as a pair only lost reads (R/mate_override.R).
#' FALSE restores the previous paired processing.
#' @param skip_failed_sessions integer vector, default 0 (off). Studies with an error record in these previous
#' sessions are left out of \code{run_pipeline()}: 1 = the last session, 2 = the second last, c(1, 2) = both (session
#' index as in \code{\link{pipeline_errors}}, newest first), or a start time ("2026-10-25" / POSIXct) = every session
#' started at or after it. Avoids re-failing known errors on restart; clear or fix them and set 0 to retry.
#' @param wait_for_upstream_stages logical, default FALSE (option \code{massiveNGSpipe.wait_for_upstream_stages}).
#' \code{run_pipeline()} runs all stage loops at once, and a stage loop exits as soon as its own flags are set. An
#' upstream stage can still clear those flags later in the same session: the ofst step of RNA-seq studies retires
#' ofst, covRLE, bigwig and count tables and resets their flags when the detected strand changed
#' (\code{rna_strand_invalidate()}). With FALSE (previous behaviour) the downstream loops may already have exited, so
#' the session ends "finished early" with those outputs missing (RNA strand rebuild 2026-12-01: 71 experiments).
#' TRUE: a stage loop whose steps are all done keeps polling (every \code{wait} seconds) until every earlier stage loop
#' of the session has exited, then checks its flags once more and runs again for any experiment whose flags were reset.
#' A rebuild then only needs to remove the flag of the first step to redo.
#' @param skip_failed_organisms logical, default FALSE (option \code{massiveNGSpipe.skip_failed_organisms}).
#' Multi-organism studies: \code{pipeline_create_experiment()} waits for the "exp" step of every organism of the study
#' before any of them gets an experiment and ofst files. With FALSE (previous behaviour) one organism that failed
#' upstream (e.g. alignment) keeps the exp/ofst stage loop polling for the whole session, because its siblings have no
#' error record (PRJNA143627, pan_paniscus align error, 2026-12-02: rna-strand-rebuild-b3 hung for 4 h).
#' TRUE: an organism whose own experiment, or whose study, has an error record in this session is left out (message
#' plus an "organism_skipped_upstream" event in the error events log); the other organisms continue, and the failed
#' organism ends the stage loops through the usual error-record check. Organisms that are only not finished yet are
#' still waited for.
#' @param max_ram_wait_minutes numeric, default 120 (10 before 2026-10-23: with the shared-budget reserve, waits of
#'  20+ minutes for ~115 GB free are normal on the shared server, and 10 failed PRJNA627881). See
#' R/pipeline_align_memory.R: when a sample's estimated STAR BAM-sort RAM
#' need exceeds CURRENTLY free memory but not the machine's total (so it's
#' deferred to the next sample rather than crashed), this is how long --
#' tracked from the true start of waiting, not reset on each check -- a
#' sample can stay in that deferred state across repeated
#' pipeline_align_one_organism() passes before it's treated as truly stuck
#' and raised as a real error instead of deferred again.
#'  Only continuous waiting counts (2026-10-22): a sample not re-checked for longer than
#'  \code{config$ram_wait_gap_minutes} (default 30) starts a new wait. Related optional fields (set on the config
#'  list): \code{config$ram_reserve_gb} (memory an alignment must leave available; default the shared budget's
#'  reserve_gb from open_workspace/agent_mail/resources/policy.json, else 0) and \code{config$ram_recheck_seconds}
#'  (default 300; deferred samples are re-checked once before a study is left for the next round).
#'  Optional \code{config$bam_sort_memory_gb} caps the per-job BAM-sort budget even when the host has more free RAM.
#'  Estimates above this cap select the external Rsamtools sorter (requires an ORFik with \code{bam.sort});
#'  its budget is the smaller of this cap and \code{config$external_bam_sort_gb} (default16GB).
#'  The genome index and R workers require additional memory in the total job reservation.
#' @param compress_raw_data logical, default FALSE. If TRUE, will compress raw fastq files.
#' @param stop_downloading_new_data_at_drive_usage integer, default 92,
#' percentage value where the drive will stop downloading new data. Set to 101 to
#' disable a cap.
#' @param max_unprocessed_downloads numeric, default 30. Temporarily stop downloading more data
#' if > 30 studies are not done with the first post download processing step
#' (usually trimming)
#' @param accepted_lengths_rpf default c(20, 21, 25:33), which read lengths to pshift.
#' Default is the standard fractions of normal 80S ~28 and the smaller size of ~21.
#' @param reuse_shifts_if_existing for Ribo-seq, reuse shift table called shifting_table.rds
#' in pshifted folder if it is valid (equal number of sample shift tables in file
#' relative toexperiment)
#' @param split_unique_mappers logical, default FALSE.
#' Run for unique mappers only, split out into seperate directory.
#' @param count_cache logical, default FALSE. Reuse validated per-sample coverage counts.
#' @param all_mappers logical, default TRUE. Run for all mappers
#' @param min_raw_reads_pshift numeric, default 1e5. Raw read-count
#' threshold (summed across a study's runs) below which a study is
#' recorded (see \code{\link{qc_diagnostics_path}}) as likely
#' too-few-reads for a usable P-shift. Record-only for now: does not by
#' itself skip or block any step (see \code{skip_pshift_on_low_reads}).
#' @param min_alignment_rate_pshift numeric, percent, default 10. Unique
#' genome-mapping-rate threshold below which a study is recorded as
#' likely wrong-organism. Record-only for now (see
#' \code{skip_pshift_on_low_alignment}).
#' @param max_no_adapter_removed_pct numeric, percent, default 80. Share
#' of reads with no adapter removed at all (fastp), above which a study
#' is recorded as likely bad adapter/barcode/UMI trimming. Record-only:
#' this signal is never used to block a step today.
#' @param skip_pshift_on_low_reads logical, default FALSE. Placeholder
#' for a future pipeline change: does not currently skip anything, even
#' when \code{min_raw_reads_pshift} is tripped.
#' @param skip_pshift_on_low_alignment logical, default FALSE. Placeholder
#' for a future pipeline change: does not currently skip anything, even
#' when \code{min_alignment_rate_pshift} is tripped.
#' @param parallel_conf a bpoptions object, default:
#' \code{bpoptions(log =TRUE,
#'  jobname = "pipeline_step",
#'  logdir = file.path(project_dir, "log_pipeline"),
#'  stop.on.error = TRUE)}
#' Specific pipeline config for parallel settings and log directory for BPPARAM_MAIN
#' @param verbose logical, default TRUE, give start up message
#' @param threads named list, worker counts per step, read via
#' \code{\link{bpparam_from_config}(config, step)}. Every step started
#' with \code{bpparam_from_config()} must have a matching name here
#' (checked there, not here). \code{collapse} defaults to
#' \code{min(threads_default, 16)} -- 16 has worked well in practice as
#' an upper bound, but the real worker count used is further capped at
#' runtime by available memory (see \code{memory_safe_worker_count()},
#' R/pipeline_collapse.R) since collapsing large fastq files is memory-
#' heavy per worker. \code{pshifted}/\code{valid_pshift}/\code{pcounts}
#' default to \code{min(threads_default, threads_blas_cap)} for the
#' same kind of reason, see \code{threads_blas_cap}'s own roxygen.
#' @param threads_blas_cap numeric, default 32. Upper bound used for
#' \code{pshifted}/\code{valid_pshift}/\code{pcounts} in \code{threads}
#' below (the steps that otherwise default to the FULL
#' \code{threads_default} worker count, unlike \code{trim}/\code{collapse}
#' which already have their own smaller fixed caps). Confirmed live,
#' 2026-10-08: running \code{threads_default} (46) forked workers of a
#' stage-group that is ITSELF one of several workers forked by
#' \code{run_pipeline()}'s own main-level dispatch multiplies out to
#' hundreds of OS-level processes+threads very quickly -- each one
#' ALSO starting its own uncapped OpenBLAS thread pool (as many threads
#' as detected cores, by default) -- and can exhaust the container's
#' cgroup \code{pids.max} outright (\code{pthread_create() ->
#' EAGAIN "Resource temporarily unavailable"}, reproduced live; this
#' is a real, separate failure mode from the actual hang that prompted
#' the investigation, but a closely related one, and 46 is unsafe for
#' the same underlying reason either way). A real-data benchmark
#' (\code{shift_qc_cached()}, 30 samples, PRJNA637713-zea_mays) found
#' 32 workers fastest in practice anyway (180s vs 46 workers' 201-300s
#' across two repeated runs, and vs 371s at 8 workers) -- this is not a
#' safety-for-speed tradeoff, 32 wins on both counts. See also
#' \code{blas_set_num_threads()}/\code{omp_set_num_threads()}
#' (RhpcBLASctl) below, called once here with this SAME value: capping
#' the worker COUNT alone isn't sufficient on its own, since each
#' forked worker can ALSO independently try to spin up its own
#' full-width BLAS thread pool regardless of how many sibling workers
#' exist.
#' @param dynamic_thread_count logical, default TRUE (option \code{massiveNGSpipe.dynamic_thread_count}). Every
#' thread / worker count (\code{threads}, \code{threads_blas_cap}, STAR, trim, collapse, ...) is a MAXIMUM: the
#' count used is load-based (idle CPUs and MemAvailable above the reserve, \code{\link{resource_threads}}) and capped
#' further by the server-wide resource mode file when one is active (\code{\link{resource_mode_set}}). FALSE: the
#' configured values exactly, ignoring load and the mode file.
#' @param agent_config path of an agent configuration file or NULL (default: \code{\link{agent_config_path}()},
#' NULL when no file exists). Agent features (\code{curate_metadata(agent = TRUE)}) are off without it; nothing else in the
#' pipeline reads it.
#' @param study_store folder of the study store shared by the projects of all modalities (SRA run tables and the
#' agent study cache, see \code{\link{study_store_runinfo}}), or NULL (default): per-project \code{metadata/} as before.
#' Never point a local (private) project at the store of the online projects.
#' @param rrna_qc logical, default FALSE (no behaviour change). Opt-in rRNA QC (measure and label only, never
#' contaminant depletion: ncRNA / rRNA reads are always kept). TRUE marks the project for the rRNA QC measurements
#' against the versioned QC fasta of the organism (\code{\link{rrna_qc_reference}}, see \code{\link{rrna_qc}}).
#' @param pas_protocol NULL (default) or a PAS-seq protocol (\code{pas_protocol_rules()$protocol}), one for all runs
#' or a vector named by Run; only used by preset "PAS-seq". \code{trim/pas_protocol_manual.csv} (Run, protocol,
#' front) of a study wins.
#' @param pas_site_reads "polyA" (default) or "all": which reads give the 3'-end (poly(A) site) tracks of the
#' PAS-seq preset. "polyA" uses only reads whose poly(A) tail was seen; "all" also uses reads that end before it.
#' @param disome_pshift logical, default TRUE for preset "disome", FALSE for all others. Adds the last steps of the disome
#' preset: P-site tracks of the leading (\code{aligned/disome_leading/}) and trailing ribosome
#' (\code{aligned/disome_trailing/}) in separate files, a study pool of each, and count tables of the leading P sites.
#' The whole-read files are unchanged.
#' @param disome_pshift_params list, values that replace the defaults of \code{\link{disome_pshift_params}}.
#' @param discord_webhook = discord_connection_default_cached()
#' @param BPPARAM_MAIN BiocParallel::MulticoreParam(length(pipeline_steps))
#' The main parallel backend for pipeline, specifying logging behavoir etc.
#' @param BPPARAM_TRIM BiocParallel::MulticoreParam(max(BiocParallel::bpworkers(), 8)),
#' number of cores/threads to use for trimming. Optimal is 8 for most data.
#' @param BPPARAM = bpparam(), number of cores/threads to use.
#' @return a list with a defined config
#' @export
pipeline_config <- function(project_dir = file.path(dirname(config)[1], "NGS_pipeline"),
                            config = ORFik::config(),
                            complete_metadata = catalog_file("FINAL_LIST.csv", project_dir),
                            backup_metadata = file.path(project_dir, "BACKUP_LIST.csv"),
                            temp_metadata = file.path(project_dir, "next_round_manual.csv"),
                            blacklist = file.path(project_dir, "BLACKLIST.csv"),
                            google_url = default_sheets(project_dir),
                            preset = "Ribo-seq",
                            flags = pipeline_flags(project_dir, mode, preset, contam, demultiplex = demultiplex,
                                                   disome_pshift = disome_pshift),
                            flag_steps = flag_grouping(flags),
                            pipeline_steps = lapply(names(flag_steps),
                                                    function(x) get(x, mode = "function")),
                            mode = c("online", "local")[1],
                            contam = FALSE,
                            demultiplex = FALSE,
                            fast_trim = TRUE,
                            trim_parallel = getOption("massiveNGSpipe.trim_parallel", "staged"),
                            trim_workers = getOption("massiveNGSpipe.trim_workers", NULL),
                            ssd_scratch_dir = if (dir.exists(path.expand("~/livemount/ssd/tmp/")))
                              "~/livemount/ssd/tmp/" else NULL,
                            ssd_min_free_gb = 50,
                            max_ram_wait_minutes = 120,
                            skip_failed_sessions = 0,
                            wait_for_upstream_stages = getOption("massiveNGSpipe.wait_for_upstream_stages", FALSE),
                            skip_failed_organisms = getOption("massiveNGSpipe.skip_failed_organisms", FALSE),
                            auto_footprint_mate = TRUE,
                            adapter_detection = c("scan", "fastqc")[1],
                            insert_finder = c("it07", "off")[1],
                            insert_refine = FALSE,
                            insert_pool = FALSE,
                            insert_refine_amb5 = 0.3,
                            insert_pool_median_drop = 1,
                            insert_min_length = 19L,
                            insert_keep_unresolved = TRUE,
                            insert_sample_reads = 18000L,
                            insert_guard = c("detector", "off")[1],
                            genome_match_gate = TRUE,
                            genome_match_gate_manual = TRUE,
                            genome_match_max_rate = 0.5,
                            genome_match_reads = 2e5,
                            pshift_per_library = FALSE,
                            delete_raw_files = mode == "online",
                            delete_trimmed_files = mode == "online",
                            delete_collapsed_files = FALSE,
                            keep_contaminants = FALSE,
                            keep_unaligned_genome = FALSE,
                            compress_raw_data = FALSE,
                            stop_downloading_new_data_at_drive_usage = 92,
                            max_unprocessed_downloads = 30,
                            accepted_lengths_rpf = c(20, 21, 25:33),
                            reuse_shifts_if_existing = TRUE,
                            split_unique_mappers = FALSE,
                            all_mappers = TRUE,
                            min_raw_reads_pshift = 1e5,
                            min_alignment_rate_pshift = 10,
                            max_no_adapter_removed_pct = 80,
                            skip_pshift_on_low_reads = FALSE,
                            skip_pshift_on_low_alignment = FALSE,
                            parallel_conf = bpoptions(log = TRUE,
                                                      jobname = "pipeline_step",
                                                      logdir = file.path(project_dir, "log_pipeline"),
                                                      stop.on.error = TRUE),
                            discord_webhook = discord_connection_default_cached(),
                            verbose = TRUE,
                            thread_type = BiocParallel::MulticoreParam,
                            threads_default = BiocParallel::bpworkers(),
                            threads_blas_cap = 32,
                            threads = list(main = length(pipeline_steps),
                                           default = threads_default,
                                           trim = min(threads_default, 8),
                                           collapse = min(threads_default, 16),
                                           pshifted = min(threads_default, threads_blas_cap),
                                           valid_pshift = min(threads_default, threads_blas_cap),
                                           pcounts = min(threads_default, threads_blas_cap)
                                           ), count_cache = FALSE,
                            dynamic_thread_count = getOption("massiveNGSpipe.dynamic_thread_count", TRUE),
                            agent_config = agent_config_path(project_dir),
                            study_store = getOption("massiveNGSpipe.study_store", NULL),
                            rrna_qc = FALSE,
                            pas_protocol = NULL,
                            pas_site_reads = c("polyA", "all")[1],
                            disome_pshift = identical(preset, "disome"),
                            disome_pshift_params = list()) {
  # Caps each forked worker's OWN internal BLAS/OpenMP thread pool to
  # the same bound as threads_blas_cap above -- see that parameter's
  # own roxygen for why the worker COUNT cap alone isn't sufficient.
  # Set once, here, in the parent: confirmed live that this setting
  # survives fork() and is correctly honored by every forked
  # descendant without needing to be re-called inside each one
  # (RhpcBLASctl::blas_set_num_threads() sets a plain thread-count
  # value, not a live thread-pool handle, so copy-on-write fork
  # semantics carry it over cleanly -- unlike the thread pool itself,
  # which is exactly why OpenBLAS's own uncapped-by-default pool is
  # unsafe to inherit through a fork in the first place).
  stopifnot(is.logical(dynamic_thread_count), length(dynamic_thread_count) == 1, !is.na(dynamic_thread_count))
  blas_threads <- resource_threads("blas", threads_blas_cap, config = list(dynamic_thread_count = dynamic_thread_count))
  RhpcBLASctl::blas_set_num_threads(blas_threads)
  RhpcBLASctl::omp_set_num_threads(blas_threads)
  if (verbose) {
    message("Setting up mNGSp config..")
    message("- Preset (mode): ", preset, " (", mode, ")")
    message("- Workers (threads): ", threads$default, " (", get_fun_name(thread_type, "BiocParallel"), ")")
    message("- Sync to google: ", !is.null(google_url))
    message("- Metadata dir: ", project_dir)
    message("- Output data dir: ", config["bam"])
  }

  stopifnot(mode %in% c("online", "local"))
  stopifnot(is.logical(delete_raw_files) & is.logical(delete_trimmed_files) &
            is.logical(delete_collapsed_files) & is.logical(keep_contaminants) &
            is.logical(keep_unaligned_genome) & is.logical(compress_raw_data) &
            is.logical(split_unique_mappers) & is.logical(all_mappers))
  stopifnot(all_mappers | split_unique_mappers)
  stopifnot(isTRUE(wait_for_upstream_stages) || isFALSE(wait_for_upstream_stages),
            isTRUE(skip_failed_organisms) || isFALSE(skip_failed_organisms))
  stopifnot(isTRUE(rrna_qc) || isFALSE(rrna_qc))
  stopifnot(pas_site_reads %in% c("polyA", "all"), length(pas_site_reads) == 1)
  stopifnot(isTRUE(disome_pshift) || isFALSE(disome_pshift))
  if (disome_pshift) disome_pshift_params(disome_pshift_params) # stops on unknown parameters
  if (!is.null(pas_protocol)) stopifnot(all(pas_protocol %in% pas_protocol_rules()$protocol))
  stopifnot(is(pipeline_steps, "list"))
  if (preset == "empty") message("Using empty preset, now add your steps: using add_step_to_pipeline()")
  if (preset != "empty") stopifnot(is(pipeline_steps[[1]], "function"))
  stopifnot(length(pipeline_steps) == length(flag_steps))

  delete_any_files <- c(delete_raw_files, delete_trimmed_files, delete_collapsed_files)
  names(delete_any_files) <- c("raw", "trimmed", "collapsed")
  if (mode == "local" & any(delete_any_files))
    message("You have run local fastq files with delete ",
    paste(names(delete_any_files)[delete_any_files], collapse = " & "), " files,",
            "are you sure this is what you want?")



  return(list(project = project_dir, config = config, flag = flags,
              flag_steps = flag_steps,
              pipeline_steps = pipeline_steps,
              metadata = paste0(project_dir, "/metadata"),
              complete_metadata = complete_metadata,
              backup_metadata = backup_metadata,
              temp_metadata = temp_metadata,
              blacklist = blacklist,
              google_url = google_url, mode = mode, demultiplex = demultiplex, fast_trim = fast_trim,
              trim_parallel = trim_parallel, trim_workers = trim_workers,
              delete_raw_files = delete_raw_files,
              delete_trimmed_files = delete_trimmed_files,
              delete_collapsed_files = delete_collapsed_files,
              keep_contaminants = keep_contaminants,
              keep.unaligned.genome = keep_unaligned_genome,
              ssd_scratch_dir = ssd_scratch_dir,
              ssd_min_free_gb = ssd_min_free_gb,
              max_ram_wait_minutes = max_ram_wait_minutes,
              skip_failed_sessions = skip_failed_sessions,
              wait_for_upstream_stages = wait_for_upstream_stages,
              skip_failed_organisms = skip_failed_organisms,
              auto_footprint_mate = auto_footprint_mate,
              adapter_detection = adapter_detection,
              insert_finder = insert_finder, insert_refine = insert_refine, insert_pool = insert_pool,
              insert_refine_amb5 = insert_refine_amb5, insert_pool_median_drop = insert_pool_median_drop,
              insert_min_length = insert_min_length, insert_keep_unresolved = insert_keep_unresolved,
              insert_sample_reads = insert_sample_reads, insert_guard = insert_guard,
              genome_match_gate = genome_match_gate,
              genome_match_gate_manual = genome_match_gate_manual,
              genome_match_max_rate = genome_match_max_rate, genome_match_reads = genome_match_reads,
              pshift_per_library = pshift_per_library,
              compress_raw_data = compress_raw_data,
              stop_downloading_new_data_at_drive_usage = stop_downloading_new_data_at_drive_usage,
              max_unprocessed_downloads = max_unprocessed_downloads,
              accepted_lengths_rpf = accepted_lengths_rpf,
              reuse_shifts_if_existing = reuse_shifts_if_existing,
              split_unique_mappers = split_unique_mappers,
              all_mappers = all_mappers,
              count_cache = count_cache,
              min_raw_reads_pshift = min_raw_reads_pshift,
              min_alignment_rate_pshift = min_alignment_rate_pshift,
              max_no_adapter_removed_pct = max_no_adapter_removed_pct,
              skip_pshift_on_low_reads = skip_pshift_on_low_reads,
              skip_pshift_on_low_alignment = skip_pshift_on_low_alignment,
              preset = preset, parallel_conf = parallel_conf,
              discord_webhook = discord_webhook,
              thread_type = thread_type,
              threads = threads,
              threads_blas_cap = threads_blas_cap,
              dynamic_thread_count = dynamic_thread_count,
              agent_config = agent_config,
              study_store = study_store,
              rrna_qc = rrna_qc,
              pas_protocol = pas_protocol,
              pas_site_reads = pas_site_reads,
              disome_pshift = disome_pshift,
              disome_pshift_params = disome_pshift_params
              ))
}

#' Define which flags are done in each function
#' @param flags character vector, of paths with names as flag steps and
#' attribute called "grouping" with length same as flag with grouping information,
#' where group names are the group functions.
#' @param substeps a list of character vectors, where each sub list
#' is the steps that happen in that sub component of the pipeline
#' @return a list, returns the validated 'substeps' argument.
#' @export
flag_grouping <- function(flags, substeps = preset_grouping(flags)) {
  if (length(flags) == 0) return(list())
  stopifnot(all(unlist(substeps) %in% names(flags)))
  stopifnot(length(unlist(substeps)) > 0)
  stopifnot(length(flags) > 0)
  if (!all(names(flags) %in% unlist(substeps)))
    message("Running pipeline with not all flags set, is this intentional?")
  return(substeps)
}

#' Reconstruct the step-id groupings from a flags vector's grouping attribute
#'
#' `split(names(flags), grouping)`, preserving the grouping's own
#' first-occurrence order (not alphabetical `split()` order).
#' @param flags a flags vector as returned by `pipeline_flags()`: named by
#' step id, with a parallel `"grouping"` attribute naming each step's
#' owning pipe_*() function
#' @return named list, one element per group, each a character vector of
#' step ids
#' @noRd
preset_grouping <- function(flags) {
  grouping <- attr(flags, "grouping")
  if (is.null(names(flags))) stop("flags must have names!")
  if (is.null(grouping)) stop("Your flags does not have defined attr 'grouping',",
                              "it should contain the grouping of flags")
  if (length(flags) != length(grouping)) stop("The grouping attribute must be",
                                              "equal size to number of flags!")
  return(split(names(flags), grouping)[unique(grouping)])
}

#' Find the exported name(s) of a value in a package's namespace
#'
#' Reverse lookup via `identical()`, used only for a startup message
#' naming e.g. the resolved `BiocParallel` param type.
#' @param fun the value to search for
#' @param pkg character, package name to search
#' @return character vector of matching names, `character(0)` if none found
#' @noRd
get_fun_name <- function(fun, pkg) {
  nm <- ls(getNamespace(pkg))
  nm[vapply(nm, function(n)
    identical(get(n, envir = getNamespace(pkg)), fun),
    logical(1)
  )]
}
