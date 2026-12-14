# Mixed single-end and paired-end studies

Line references are to the unmodified base `e37b529`. The evidence file
`~/shared_workspace/open_workspace/claude-megafst/batch5_fixfirst_20261214/sheet_snapshot_after.csv`
has 12 PRJNA1120791 rows with KEEP true, all RFP, 8 PAIRED and 4 SINGLE.
This establishes the layout mix. It does not establish a specific production error.

## Layout contract

One study and one experiment per organism continue through the existing pipeline.
The raw layout determines the required FASTQs. A paired footprint may become
single-end through an automatic or manual mate decision. Otherwise collapse keeps
only R1 in trim/PAIRED. With uncollapsed paired RNA, STAR aligns only the selected
mate. All three routes therefore produce one single-end BAM per Run.
The RNA orientation of that final BAM is a separate per-library decision.
Curated source rows retain their original layout.

## Findings and changes

| Stage | Base source | Failure mode and resolution |
|---|---|---|
| Metadata | R/pipeline_metadata.R:61,218,237,452,469 | Public callers already pass both layouts. The filter alone defaulted to SINGLE. It now also accepts both by default and respects explicit filters. |
| Local input | R/pipeline_metadata.R:721,774–826 | The paired subset replaced the entire Run vector. A paired-only duplicate mask could recycle across SE rows, pair sizes by position or keep R2 metadata. Preserve file indices, match R1 to R2 by stem, then remove R2 rows. |
| Download and resume | R/download_sra.R:15–17,68–76,241–268,329–346,368–451,480–493 and R/pipeline_preset_steps_sub.R:33–42 | Layout, size estimation and resume already use each accession. Substring listing and wildcard cleanup could include or delete a longer sibling accession. Restrict discovery and cleanup to the requested accession. |
| File validation | R/fastq_helpers.R:211–235,251–316 | A substring match could use a sibling, two R1 matches could count as a pair, and missing R2 silently became SE. Resolve literal basenames, validate both mates and distinguish fastp's shared R1 stem from the intentional single collapsed R1 FASTA. |
| Adapter and barcode | R/fastq_helpers.R:39–61,96–100,343–360,437–494,1623–1639 | The manual fallback tried the entire table as SE then PE. One pair suppressed standalone detection for all SE siblings. Match overrides by Run, detect unmatched inputs, process eligible SE rows, and move both trimmed reads and exact reports. |
| Trim dispatch | R/pipeline_preset_steps_sub.R:116–164,197–220, R/pipeline_trim_parallel.R:77–155, R/fastq_helpers.R:1517–1526,1572–1601,1706–1718, R/barcode_trim_order.R:10–32, R/trimcollapse.R:80–83, R/insert_trim.R:383–386 | Already per run. A missing mate used to reach the single-input fast path. The corrected resolver prevents that before dispatch. Fastp receives R2 only for intact pairs. The marker table already binds heterogeneous rows with fill. |
| Footprint mates and collapse | R/mate_override.R:41–56,136–175, R/cli_study_list.R:229–235, R/pipeline_collapse.R:63–103,112–147 | Override tables already select individual runs. The collapse loop reused modified metadata across organisms and treated unknown layouts as SE. Resolve fresh per organism and validate. The non-overridden pair still contributes R1 only. |
| Adapter probe, strand and STAR | R/pipeline_preset_steps_sub.R:345–401,422–437,486–495,568–573, R/bam_utils.R:377–382,438–510, R/rna_inline_adapter.R:3–22 | First sample's adapter or scalar cache controlled the first pair's probe. The mate then applied to every pair. In mixed studies probe each intact pair with its own R1, including on partial retries. Pass the same selected file to inline adapter detection and STAR. Delete only that file's trim intermediate. Uniform PE retains its scalar cache. |
| Optional contaminants | R/pipeline_preset_steps_sub.R:701–755 | Two folder passes could process the same directory twice and request mates from collapsed R1. Use individual input vectors for mixed layouts, including overrides. Uniform input retains folder dispatch. |
| BAM validation and promotion | R/pipeline_preset_steps_sub.R:643–650,821–842 | Counts could mask missing siblings and cleanup missed R2, leaving a stale or absent final BAM. Check exact outputs per Run and accept either mate. Refuse ambiguous native names. |
| Experiment | R/pipeline_metadata.R:531–537,565–571, R/pipeline_preset_steps_sub.R:905–935 | Any PE row collapsed the BAM layout flag to one scalar. Match one final BAM per metadata row on a copy, pass a same-length vector of false BAM flags, preserve order and use one create call. |
| Expanded QC | R/pipeline_preset_steps_sub.R:845–849, R/bam_utils.R:99–110,186–204,292–337,539–541 | Raw PE rows were skipped even after footprint selection. Whole-experiment QC only searched SINGLE with bare names. Resolve effective layouts and both FASTA locations. For missing FASTA, use the matching fastp report and count one read per pair for R1 collapse. Qualify Rsamtools calls. |
| Other QC and navigation | R/sample_qc_table.R:26–55, R/pipeline_progress.R:295–316, R/collection_qc_flags.R:185, R/pipeline_checklist_rates.R:136–140, R/pipeline_utils.R:169–170 | Suffixes lost PE reports or STAR rows, splitting at the first underscore damaged local IDs, and navigation hid the second folder. Resolve output IDs against known runs, include mate-specific logs and tolerate partial barcode columns. Show the common parent when both layout directories exist. |

## Other paths checked

- R/rna_strand.R:102,190,228–235 guards mixed records within one BAM. The
  per-BAM constraint is correct for selected-mate output. R/metadata_qc_table.R:139,363–377
  parses accession and BAM flags per run. BAM flags describe alignment layout.
- R/pipeline_list_files.R:99 and R/pipeline_utils.R:240 already enumerate both
  directories. R/pipeline_demultiplex.R:98–104 and R/demultiplex_fast.R:112
  produce individual single-read outputs, independently of other runs.
- R/pshift_diagnostics.R:151–160,175–203 aggregates study totals. Legacy
  full_process_SINGLE.csv precedence is unchanged. The new mixed workflow
  writes a combined genome report. Historical split reports are not migrated.

## Scope of verification

The focused fixture uses three metadata rows with prefix-sharing IDs, two SE and
one PE. Tests use disposable directories. Genome alignment, strand probing,
contaminant calls and experiment publication are mocked in the orchestration
tests. The expanded QC test uses tiny local BAM files. No live accession,
production pipeline, reference build, or publication was run.

## Results on 2026-12-14

- ORFik 1.29.24 and testthat 3.3.2, loaded from source for massiveNGSpipe.
  25 test files, 217 tests, 684 passing expectations, zero failures, errors
  or skips. The 10 mixed-layout tests contributed 41 passing expectations.
- Two nonfatal QC warnings arose from the empty BAM placeholders in
  tests/testthat/test-pipeline_align.R:302,344. The new BAM test passed.
- A separate serial smoke test with 600 synthetic records per FASTQ used
  fastp 1.3.7 on the three runs and resolved four trimmed files in order.
  Automatic RFP mate selection chose R1 only for SRR10. Trimcollapse produced
  three Run-named FASTAs and the raw metadata still marked SRR10 PAIRED.
- Full output is in test-output.log and smoke.log in the task directory.
  The evidence does not establish production performance or end-to-end
  results on PRJNA1120791.
