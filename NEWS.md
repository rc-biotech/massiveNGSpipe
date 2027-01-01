# massiveNGSpipe NEWS

## 2027-01-01 (0.0.4.11): P-site files without a record of their offsets

- A P-site file whose offsets were never recorded no longer counts as valid only because `shifting_table.rds` has an entry for it:
  files older than their edited table were found. It is reported as unknown, kept, and not shifted again on its own.
  Files without a table entry (a first pass that crashed) are still shifted again.
- Offsets of an unknown all-mapper file do not replace offsets that the unique branch already has (warning).
- Bug fix: the region totals of the app library metrics (`log2_leader_cds`, `log2_trailer_cds`, `cds_reads`) are looked up by Run.
  They were matched by position. All 173 current live collections have the right order, so no value changes there.

## 2026-12-31 (0.0.4.10): depletion oligo tables without chosen Runs

- `options(massiveNGSpipe.oligo_exclude_runs = )` (argument `exclude_runs` of `oligo_candidates_update()`): these Runs are neither
  read nor taken from the cache, and are named in the manifest. Hiding or removing the collapsed file was not enough: the
  tables then used the stored sequences. That rule stays for files that were removed after processing.
  Text that is not a Run accession is an error.
- Collapsed files that are not from the aligned trim (trimmed and aligned again on another server) are found by the number of
  sequences against the newest STAR log and named in the manifest. `options(massiveNGSpipe.oligo_old_collapsed = "exclude")`
  leaves them out; the default `"report"` changes no table.

## 2026-12-31 (0.0.4.9): checks and options for a data freeze

- `study_pool_freshness()` tells whether the study pools (`pshifted_merged`) hold exactly the libraries of the study experiment.
  A pool that was not rebuilt after a P-shift correction or after a Run was removed passed all earlier checks, because the
  master is compared with the pools.
- `input_overlay_build()`: leave single Runs out of a master and collection without changing the study. The filtered experiment,
  pools and count tables are in a folder of their own, used only when `options(massiveNGSpipe.input_overlay = )` or
  `MNGSP_INPUT_OVERLAY` names it. Off by default. The list of Runs is copied into the build as `excluded_runs.tsv`.
- Bug fix: `collection_precheck()` refused studies whose annotation has no trailers or leaders (many bacteria), because the count
  table has no rows. It loads one region per study, so only some studies of an organism failed.
- `options(massiveNGSpipe.catalog_dir = )` or `MNGSP_CATALOG_DIR`: a freeze can use its own copy of the FINAL list, the done-sample
  tables and `shifts_per_sample.csv`; the live tables stay as they are. A table missing there is an error. Off by default.

## 2026-12-30 (0.0.4.8): marked read orientation cannot be missed

- `pipeline_align()` stops when a run marked in `trim/reads_reverse_manual.csv` has a collapsed file that was not turned
  (no record in `trim/.orientation`, or another md5). 24 files collapsed by the batch 8 backfill had this error.
- After the ofst step the strand of footprint libraries (RFP, disome, SSU) is written to `QC_STATS/strand_qc.csv`, with a
  warning for antisense runs. Nothing is stopped or changed.
- New `copy_trim_tables(from, to)` and `trim_table_names()`: all tables that decide trimming and collapsing, for scripts that
  collapse outside the study folder. The backfill scripts had their own list, without the orientation table.
- Turned collapsed files (orientation table, mate override, read 2) have one line per read again. Reads longer than 80 nt
  were written over several lines.

## 2026-12-30 (0.0.4.7): depletion oligo tables for all species, with cache; swap check

- New collection product `depletion_oligos`: the tables of `oligo_candidates_update()` (`<collection>/QC/oligo_*.csv`) for every
  Ribo-seq collection, also those with 10 libraries or fewer. An unchanged collection is skipped without reading a library.
  Otherwise only new or changed libraries are read (size and modification time of the collapsed file and the fastp report)
  and only unknown sequences are aligned. The cache is in `<project>/qc_cache/depletion_oligos`, outside the collection
  folder, so it survives a rebuild and swap (`?oligo_cache`). `oligo_candidates_update()` still works alone (`cache_dir = `).
- rRNA reference: rRNA QC fasta, else `rRNA.fasta` from the GTF, else the rRNA features of the annotation cut out of the
  genome (`rRNA.fasta` is empty for most RefSeq annotations). The manifest names the reference and the rRNAs in it.
  Without 18S / 28S or 16S / 23S, without a usable library, and for viruses the product is skipped; the reason is in
  `QC/oligo_status.json`. Host x construct collections use the rRNA of the host.
- `collection_product_register()` has new arguments `skip`, `estimate`, `status_file`, `strict_inputs` and `small_collections`;
  a dry run gives the reason and the expected seconds.
- `collection_swap_lost()` and `collection_swap_inventory()` list the products that a swap of a rebuilt collection would lose;
  `release_tools/swap.R` stops when there are any.
- Bug fix: `oligo_top_sequences()` failed on collapsed files with wrapped sequences (reads over 80 nt), and the library
  was reported as having no collapsed file.

## 2026-12-30 (0.0.4.6): trailing disome P sites on the first nucleotide of the codon

- The trailing offset is no longer 13 nt for all reads. Per library and read length it is 11, 12 or 13 nt, the one that puts
  most coding-sequence reads on the first nucleotide of a codon (`disome_trailing_offsets()`, frame class from ORFik's
  `shift_frame_class()`). One gene counts for at most 1% of the reads of a length, so a single stall site cannot set the
  offset. Lengths without a clear class take the class of the study, then 13 nt.
  `disome_offsets.csv` holds the source and the shares of the three codon positions for every library and length.
- The frame does not validate the codon. It cannot tell 11 from 14 nt, and at offset 11 the next codon is often as well
  supported. Under the model used so far, slightly fewer single reads land on the right codon than with 13 nt (median
  0.88 against 0.91; yeast 0.63 against 0.85), because 13 nt lies in the middle of the codon and absorbs trimming by 1 nt.
- `trailing_smeared` marks libraries with less than 56% of trailing P sites on the first nucleotide
  (`disome_libraries.csv`, `disome_status_table()`, `merge_input_files.csv`). It is a mark only: nothing is dropped.
- The leading track, whole-read files and count tables are unchanged.
- Bug fix: `study_list_plan()` and `study_list_reset()` used the Ribo-seq experiment name and folder in disome, RNA-seq, SSU
  and PAS-seq projects, so `mngsp run --apply --reset` there could delete the Ribo-seq results of a study. They now use the
  project's own name and folder, and refuse names that do not belong to it before anything is removed.

## 2026-12-30 (0.0.4.5): disome P sites, leading and trailing branch

- Preset "disome" has three new last steps (default on; `pipeline_config(disome_pshift = FALSE)` gives the old steps):
  `disome_pshifted`, `disome_merged_lib`, `disome_pcounts`. All other presets are unchanged, and the whole-read files,
  tracks and count tables of disome studies stay as they are.
- Each study continues as two branches with separate files: `aligned/disome_leading/` (P site from the read 3' end,
  offset per run and read length set at the stop codon) and `aligned/disome_trailing/` (from the read 5' end, see 0.0.4.6; only
  libraries with a recorded RNase I digestion and a clean stop peak). Libraries that do not qualify get the bare 5' end in
  `aligned/disome_trailing_5end/`. The nuclease comes from `<project>/disome_nuclease.csv` (Run, nuclease).
- Not supported by the data so far: the exact codon of the trailing P site. The 13-nt rule was not shown to be better than
  a fixed distance behind the leading ribosome in an independent test. Use trailing tracks as profiles.
- In experiments that also hold trisome or Ribo-seq libraries only the disome libraries are shifted.
- Count tables (`disome_leading/QC_STATS`) count the leading P site only: one count per disome, for the region that
  holds the leading P site, also when the trailing ribosome lies upstream in another region.
- New functions: `disome_branch()`, `disome_variant()`, `pipeline_merge_disome_org()` (merged tracks per organism and
  branch, studies with a clean stop peak only), `disome_status_table()`, `pipeline_collection_org(disome_branch = )`.

## 2026-12-28 (0.0.4.3): review fixes, NCBI identification, opt-in fst count tables

- Review fixes (`fix/mngsp-review-20261226`, 23 commits; report
  open_workspace/claude-megafst/mngsp_review_20261226/REPORT.md): download (`sra_to_fastq()` pigz path, so compressed
  AWS/ascp/prefetch routes no longer fall back to EBI; stale uncompressed copy next to a .fastq.gz; partial
  `custom_reference_fetch()` retry; `get_kingdom_for_species()` by name), trim (a lock without its pid file no longer
  skips the genome-match gate; adapter scans on empty/truncated fastq; `subseqSafe()` start < 1; duplicated
  `barcodes_manual.csv` rows; a fastq whose last record has no final newline), alignment/P-shift
  (`shifts_load_safe()` renamed shift tables so offsets could be permuted between libraries; `set_read_orientation()`
  dropped offsets of Runs whose id merely contains the marked id, and now drops every key of a marked Run;
  `reshift_app_exp_names(study_subset = )`), merge/collection (`pipeline_collection_org()` takes the collection's Run
  ids from the studies, so local collections get a Run column; two test bugs in test-merge_collection.R), curation
  (`pipeline_validate_metadata(only_curated)` also by BioProject, `rpfdb_org_name()`, `fill_with_random()` column
  filters, `curate_metadata()` return value, CONDITION fill without a knockout title).
- NCBI E-utilities requests made by this package name the tool, the contact e-mail (`ENTREZ_EMAIL`) and the API key
  (`ENTREZ_KEY` / `NCBI_API_KEY`) and share ORFik's spacing and retries (`ncbi_eutils_xml()`).
- New option `massiveNGSpipe.rna_adapter_min_percent` (default 50, old behaviour) for the RNA inline adapter
  threshold.
- Opt-in fst count tables of collections: `collection_count_fst()`, `config$count_fst` /
  `options(massiveNGSpipe.count_fst = TRUE)`; needs an ORFik with `countTable_fst_write()` (>= 1.29.49), the
  companion of ORFik `feat/fst-count-tables-20261226`. Without it nothing is written.


## 2026-12-02 (0.0.4.2): trim default w66: guarded insert finder (detector v3.2 path) + poly(A)-anchor fix

- New default `pipeline_config(insert_guard = "detector")`: Ribo-seq single-end runs are still trimmed per read by
  the it07 insert finder (`insert_finder = "it07"`), but its widths are fixed by the classic detector's call of the run
  (adapter if an ACGT sequence of >= 5 nt, 5'/3' barcode widths). The genome-match gate, the classic-trim fallback for
  abstaining (mixed) layouts and the precedence of manual tables are unchanged. `insert_guard = "off"` restores the
  previous unguarded it07 default; `insert_finder = "off"` the classic trim only. Applies to new trims only.
  Evidence: detector_generalization_20261202/W66_DEFAULT_PROPOSAL.md (it09 holdout split 69.39 -> 69.41; testset_v4
  64.51 -> 70.69 vs classic 69.58; unguarded it07 kept the 12+4 nt D-Plex UMI/TSO block, exact 5' 0 %).
- insertfinder: one non-A with >= 6 A on both sides inside the poly(A) interval belongs to the anchored oligo(dT) RT
  primer (D-Plex/CATS `A10CA10`), not the insert (was 9-11 nt of primer left on the read).
- Detector v3.2 (opt-in, default policy stays "v31"): `end_barcode_call(policy = "v32")` /
  `options(massiveNGSpipe.detector_policy = "v32")`, `pilot_alignment_signature()` (1M-read STAR pilot, only run
  under policy v32 or `options(massiveNGSpipe.alignment_signature = TRUE)`), tag-carrying share corrected for chance.

## 2026-11-30: genome-match gate review fixes (after 39a882b)

- Cut gate (`classic_genome_gate()`, insert finder): the 3' side is tested on reads whose adapter was found (39a882b
  skipped reads tied at the longest trimmed length, so equal-length inserts were never 3'-tested). Status `pass` only
  when every side with a cut was tested, else `untestable`; new column `genome_gate_untested`.
- `genome_gate_widths()`: a position is given back only with kappa >= 0.5 over the composition chance (chance <= 0.85);
  a 1-nt synthetic base equal to the genomic base before the insert no longer undoes a correct manual cut. New columns
  `chance`, `kappa` in `<run>_genome_gate.csv`.
- `denovo_adapter_genome_gate()`: a candidate walked to read position 1 is rejected when those reads align to the
  reference; alignment errors leave the candidate untested (accepted).
- `insert_reference_build()`: a `ready.json` without `star/SA`, `star/Genome` or `ref.fa` is stale; the reference is rebuilt.
- Documented (not changed): retained paired-end runs and explicit mate overrides are not gated; config lists without
  `genome_match_gate_manual` default to TRUE (set it FALSE to keep manual widths); no reference = gate skipped.
