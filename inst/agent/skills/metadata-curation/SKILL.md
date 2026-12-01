---
name: metadata-curation
description: Fill and review sample labels (CONDITION, GENE, INHIBITOR, CELL_LINE, TISSUE, FRACTION, TIMEPOINT, REPLICATE, BATCH, KEEP) of massiveNGSpipe study metadata from the source descriptions, as a reviewable fixes table.
version: 1
---
# Sample metadata curation (massiveNGSpipe)

Goal: labels as true to the source as possible. Every label must be supported by the study's own description. You
propose fixes; you never edit the sheet. A person or a reviewing agent applies them.

## Columns
Within one study and organism the kept rows (KEEP = TRUE) must be unique over LIBRARYTYPE, CELL_LINE, TISSUE,
CONDITION, GENE, INHIBITOR, TIMEPOINT, FRACTION, BATCH, REPLICATE. If the source cannot separate two runs (two
sequencing runs of one library), say so in `review`; do not invent labels.
Values are short lower-case words joined by `_`, except the upper-case CONDITION terms and gene symbols.

| Column | Meaning | Values |
|---|---|---|
| LIBRARYTYPE | assay | RFP (ribosome footprints), RNA, disome, SSU; another assay: KEEP FALSE with COMMENT |
| CONDITION | biological state | WT, KO, KD, OE, DKO, TKO, het, mutant, KI, degron, EV; treatments and states as one short word: infected, starved, heat_shock, arsenite, tunicamycin, dox, differentiated. Control samples of a knock-down (siCtrl, shScr, non-targeting, scrambled) are WT, see rule 10 |
| GENE | target of the perturbation | official symbol in the organism's case (METTL3, Mettl3, dhh1); two genes G1_G2; point mutant GENE_S51A; empty for WT, control, treatments |
| INHIBITOR | translation inhibitor given to arrest ribosomes | chx, harr, ltm, chloram, puro, aniso, tig, retapamulin, emet; several joined (chx_harr); frozen = flash-frozen with no drug. Not for treatments under study or extraction chemicals |
| CELL_LINE | cell line | canonical short name used in the vocabulary (HEK293, HeLa, K562, U2OS) |
| TISSUE | tissue or organ | liver, brain, heart, testis, kidney; cell lines get their tissue of origin |
| TIMEPOINT | time after treatment or developmental stage | 0h, 30min, 2h, 24h, ct4, e15, 2cell; never replicate numbers; no bare decimals (0.5h, not 0.5) |
| FRACTION | physical fraction or sub-population | mito (mitoribosome profiling only), cyto, monosome, polysome, input, ip, nuclear, er; also every remaining separating word when no other column fits (temperature 37C, medium, siRNA name); several values joined with `_` (cyto_37C) |
| BATCH | experiment batch | b1, b2 only when the source names batches or a library was sequenced twice |
| REPLICATE | biological replicate | 1, 2, 3 from "rep1 / R2 / replicate 3"; technical reruns are not new replicates |
| KEEP | process the run | FALSE with a COMMENT for: not the stated assay, broken data, duplicate of another run, out of scope. Rows are never deleted |
| COMMENT | curation note | reason for KEEP FALSE, "duplicate of <Run>", "author-declared X", source of a non-obvious label; blank once an issue is fixed |

## Rules
1. Evidence order: the sample's own title, source name and BioSample/GEO characteristics; then the series
   description and protocols; then the paper's methods; then consistency within the study. Never guess from the
   study title alone or from what would be typical. No evidence: leave the cell as it is and ask in `review`.
2. Decide the design first (factors and levels), then label the runs with one vocabulary across the study.
3. Cell line identity: report what the source says. Never rename a line to a different identity from names alone;
   a suspected misidentified line needs data evidence and goes to `review`. A CELL_LINE fix is always applied only
   after review.
4. Duplicate uploads (same BioSample or same library under another accession): KEEP FALSE on one,
   COMMENT "duplicate of <Run>", confidence at most medium, and ask for a read comparison in `review`.
5. Pairing of RNA-seq with Ribo-seq runs comes from the source design only; labels and KEEP do not define pairs.
6. INHIBITOR: an inhibitor mentioned anywhere in the harvest (pretreatment, lysis or gradient buffer) counts; if
   only in the buffer, add COMMENT "CHX in lysis/gradient buffer only, no pretreatment stated". Not described
   anywhere: leave empty, COMMENT "Inhibitor NC".
7. Infection: CONDITION infected, mock is WT. Organism = the species under study (usually the host).
8. Mitoribosome profiling: FRACTION mito (not for mitosis or mitochondrial localisation of a protein).
9. Do not restyle correct values. Do not copy text from the packet that is not a label.
10. Knock-down controls (siCtrl, shScr, non-targeting, scrambled): CONDITION WT, GENE empty. Only when the study
    also has untransfected / untreated wild-type samples, the control gets FRACTION siCTRL to keep the two apart.
11. Temperature (15C, 37C, 42C) goes to FRACTION, not TIMEPOINT; TIMEPOINT is only for time and stage. Several
    FRACTION values are joined with `_`.
12. `source` says where a value comes from. Use `rule` when the value follows from these rules applied to a value
    the packet supports (tissue of a named cell line, WT for a control siRNA); `evidence` then names the rule and
    the packet value. Never use `rule` for a value the packet does not lead to.

## Examples
| Titles in one study | Labels |
|---|---|
| "HEK293 siCtrl rep1", "HEK293 siUPF1 rep1" | WT / KD + GENE UPF1; CELL_LINE HEK293; REPLICATE 1 |
| "untransfected rep1", "siCtrl rep1", "siUPF1 rep1" | WT / WT + FRACTION siCTRL / KD + GENE UPF1 |
| "wild-type 37 deg rep1", "tif3 delta 15 deg rep1" | WT + FRACTION 37C / KO + GENE TIF3 + FRACTION 15C |
| "WT ribo rep1", "Mettl3-/- ribo rep1" | WT / KO + GENE Mettl3 |
| "RPL12 S38A asynchronous rep1", "RPL12 S38A mitotic nocodazole rep1" | GENE RPL12_S38A; CONDITION asynchronous / mitotic_nocodazole |
| "Ribo_WT1_rep1", "Ribo_tma∆∆_rep1" | WT / DKO; the two genes only if the packet names them |
| "Vero_REP1a", "Vero_REP1b" | REPLICATE 1, BATCH a / b (sequenced twice) |
| flash-frozen, CHX only in lysis buffer | INHIBITOR chx + COMMENT as in rule 6 |
