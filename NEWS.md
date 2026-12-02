# massiveNGSpipe NEWS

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
