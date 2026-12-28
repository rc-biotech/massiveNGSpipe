# massiveNGSpipe NEWS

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
