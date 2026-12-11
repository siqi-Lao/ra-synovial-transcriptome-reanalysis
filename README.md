# Rheumatoid arthritis paired synovial transcriptome reanalysis

Repository v1.0 — corresponding to manuscript RA_Final_Submission_v1.1 (2026-12-11). The study reanalyses 107 paired patients in five GEO series and six treatment units. This repository contains final aggregate statistical results and reproducibility code. Original analysis code is licensed under the MIT License. See LICENSE, LICENSE_SCOPE.md and docs/DATA_RIGHTS.md for the applicable licensing terms and third-party data restrictions.

## Contents
- `code/`: data retrieval, analysis, meta-analysis, sensitivity and figure scripts.
- `inputs/input_manifest.csv`: exact SHA-256 fingerprints and retrieval locations; only author-curated module JSON is included.
- `RA_final_statistics/tables/`, `RA_final_statistics_v32/tables/`: locked aggregate outputs (use `*_v321` for gene-level and multiplicity results); corrected preprocessing audit is in the latter.
- `results/v3/`, `results/v32/`: selected aggregate inputs/outputs for refitting and plotting.
- `figures/submitted/`: reference main figures and aggregate supplementary figures. SFig3 uses participant-level coordinates and is not distributed here. Original response Fig5 is SFig4.
- `tests/verify_locked.py`: accounting, locked result checks and BH reconstruction.

## Environment
Original reported environment: Python 3.13.12, R 4.3.3, metafor 4.8.0. Python library versions were not fully recorded; requirements.txt gives minimum compatible versions rather than a claimed original lock. Install using `python -m venv .venv` and `python -m pip install -r requirements.txt` after activation. Install R and metafor separately (prefer the reported version). See docs/VALIDATION.md for actual test environment and limits.

## Level A — aggregate result verification and plots (no source matrices or R)
From the repository root:
```sh
python tests/verify_locked.py
python code/ra_v3_figures.py
python code/RA_Figure5_source.py
```
The v3 figure script generates the former response Fig5; it corresponds to SFig4 in the submitted manuscript. It no longer generates the obsolete SFig3. Plot rendering is not model refitting.

## Level B — independent R meta-analysis from locked unit-level estimates
```sh
python run_aggregate_meta.py
```
This runs the original metafor script for five input/output pairs and compares estimates, intervals, P values and heterogeneity against locked outputs. Requires R and metafor. The R meta-analysis was subsequently rerun by the study team, who confirmed agreement with the locked statistical results. See docs/VALIDATION.md for the validation record.

## Level C — full rebuild from deposited expression matrices (not FASTQ)
Download GEO series matrices with `python code/00_fetch_inputs.py`. Obtain the two supplementary count matrices, original BioMart probe mapping and Hallmark file using the sources in `inputs/input_manifest.csv`. Rename to the listed filenames. Original BioMart query: human Ensembl genes, attributes affy_hg_u133_plus_2 and hgnc_symbol. No fabricated direct supplementary file URLs are provided.

If you already possess the original author-provided `Reproducibility_Package.zip`, restore the exact local input snapshots with:
```sh
python code/verify_inputs.py --restore-from /path/to/Reproducibility_Package.zip
```
Otherwise verify the files with `python code/verify_inputs.py`. A mismatch is a changed snapshot, not proof of identical inputs; resolve it before claiming exact reproduction. The restore archive itself is **not** part of this release.

Run in a new, private directory (outside the public Git working tree):
```sh
python run_full.py /path/to/new_private_run
```
The wrapper checks input hashes and R, executes preprocessing, the primary and sensitivity models, response-label repair, gene decomposition, multiplicity and figures. It does not seed the run with locked outputs. Generated patient-level files stay local. Compare fresh results with the locked tables before claiming end-to-end reproduction. See docs/VALIDATION.md; full execution not yet independently verified. Do not publish the private run directory wholesale.

## Interpretation and attribution
Scores are means of within-series standardized gene expression and represent bulk tissue signals, not measured cell proportions or cell-state transitions. Primary inference is immune-minus-stromal change; other families are sensitivity or exploratory analyses. The 17-gene analysis uses 61 pairs for HLA-DRA and 107 for the other 16 genes. The anti-TNF response analysis reuses the published Wang cohort. Source study accession numbers and methodological references are in the manuscript and data dictionary. Cite the final article and archival DOI once available.

## Verified execution summary
The private input snapshots were restored and all ten SHA-256 checks passed. Pre-R Python computations matched the locked 107 patient-module changes (19 scores each), 287 main meta-input rows, 102 gene-unit rows, 101 gene meta-input rows, 30 MHC-II unit/score rows, 55 MHC-II meta-input rows, and corrected response/decoupling results. For precise reconstruction by an external reader, the original mapping and gene-set snapshot need to be made available under applicable terms or their exact versions established; the source and hash information alone is not a guarantee of future identical downloads.

Table S11 is the updated descriptive multiplicity map; Table S16 (`*_v321`) is the authoritative numerical audit. Replace the old map in the submission supplement before uploading if present.
