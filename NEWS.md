# massiveNGSpipe NEWS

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
