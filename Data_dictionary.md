# Data dictionary — RA manuscript (statistics v3.1-final)

Written for the scientific-writing step. It defines the quantities, their units
and the exact file each number comes from, so that text can be drafted without
returning to the code. Anything not listed here should not be quoted.

## 1. Scoring model (applies to every module and marker set)

1. Within one treatment-comparison unit, each gene is z-scored **across the
   samples of that unit** (baseline and follow-up together, one value per
   sample): z = (x − mean)/SD over samples.
2. A module score is the **unweighted mean of the available gene z-scores** for
   that sample.
3. A set is scored only if **at least two genes** are present; missing genes are
   skipped, never imputed.
4. Scores are therefore in **within-cohort standard-deviation units**, not
   fold changes and not comparable in absolute value between cohorts.
5. A patient's change is Δ = score(post) − score(pre) for that patient.
6. The contrast is **Δimmune − Δstroma** (per patient), and a **negative** value
   means the immune programme fell more than the stromal programme. The same
   convention is used in Methods, Results, tables and figure legends.

Consequence for interpretation: a change in a marker-set score cannot be read as
a change in the number of that fibroblast state. Bulk scores mix composition and
per-cell expression.

## 2. Cohort and label definitions

| Term | Definition |
|---|---|
| treatment comparison unit | one therapy within one series; GSE45867 contributes two units (tocilizumab, methotrexate) nested in one series |
| analysed sample | a baseline/follow-up pair used in the models |
| paired patient | one patient with both time points; the unit of all within-patient statistics |
| responder (GSE198520) | deposited `status` of Responder or Mod-Responder (the dichotomy used by the original report); Non-Responder is the comparison group |
| responder (GSE24742) | deposited `response` of EULAR Good-responder; Moderate and Poor are the comparison group |
| EULAR good | ΔDAS28 > 1.2 and achieved DAS28 ≤ 3.2 |
| EULAR moderate | ΔDAS28 > 1.2 with achieved DAS28 > 3.2, **or** 0.6 < ΔDAS28 ≤ 1.2 with achieved DAS28 ≤ 5.1 |
| EULAR poor | ΔDAS28 ≤ 0.6, or 0.6 < ΔDAS28 ≤ 1.2 with achieved DAS28 > 5.1 |
| responder (GSE172188, GSE45867) | EULAR good or moderate; non-responder = poor |
| not estimable | fewer than two patients in a response group; reported, never tested |

The EULAR rule is applied to DAS28-CRP (GSE172188: `das28crp w0`, `das28crp w16`;
GSE45867: `disease activity score (das)-28crp` pre and post; GSE198520: `das28
score` pre and post, used only for the continuous ΔDAS28 association).

## 3. Tables

### Table1_sample_accounting.csv
Grain: one row per treatment comparison unit (6 rows).
Columns: `unit`, `series`, `arm`, `platform`, `downloaded_samples_series`
(GSE45867's 40 arrays are shared by both arms), `samples_in_analysis`,
`independent_patients`, `pre_post_pairs`.
Totals: 214 analysed samples, 107 pairs, 5 series, 6 units.

### Table2_meta_primary.csv
Grain: contrast × estimator (28 rows). `analysis` names the contrast
(`immune_vs_stromal_composite`, `immune_vs_fibroblast`, `immune_vs_LIT_*`),
`method` is `REML_HK` (primary), `FE_IVW_z`, `DL_HK`, `DL_t`.
Columns: `k` (units), `estimate`, `se`, `ci_lo`, `ci_hi`, `stat`, `p`, `tau2`,
`I2` (%), `H2`, `Q`, `Q_df`, `Q_p`, `design` (`6unit`).

### Table2b_meta_5study_sensitivity.csv
Same columns; `design = 5study`, i.e. the two GSE45867 arms collapsed into one
series-level estimate before pooling.

### Table2c_unit_effects.csv
Grain: contrast × unit (42 rows). `n` patients, `mean`, `sd`, `se`, paired t
`ci_lo`/`ci_hi`, `t`, `p`, and `p_bh` (BH within contrast across the six units).

### Table3_subtype_meta.csv
Grain: marker set × estimator (20 rows). `analysis` is `6unit|<marker_set>`;
this is the pooled within-patient Δ of that marker set.

### Table3b_subtype_delta_by_unit.csv
Grain: marker set × unit (30 rows). Per-unit mean Δ with paired t interval.
Use for "in unit X the set changed by …", not for pooling.

### Table4_response_by_unit.csv
Grain: unit × marker set, estimable units only (20 rows).
`n_responder`, `n_nonresponder`, Hedges `g` (responder minus non-responder),
`se`, `ci_lo`, `ci_hi`, `p_welch`, `p_mw`, `q_bh` (BH within unit across the five
sets). Negative g means a larger decline in responders.

### Table5_direct_differences_by_unit.csv / Table5b_direct_differences_meta.csv
Grain: difference contrast (four of them) × unit, and × estimator. The
difference is computed **within the same patient** before any pooling, e.g.
Δ(HLA-DRhi) − Δ(CD34+).

### TableS1_leave_one_gene_out.csv
Grain: marker set × dropped gene (20 rows). Columns: `fe_estimate` (fixed-effect
contrast with that gene removed), `unit_min`/`unit_max` (range across units).
The POSTN-high set has two genes and cannot be reduced below two, so it is
absent.

### TableS2_leave_one_unit_out.csv
Grain: contrast × estimator × dropped unit (168 rows). `analysis` encodes
`loco_excl_<unit>`; the all-unit row is retained for comparison.

### TableS3_marker_specificity.csv
Grain: unit × marker set (30 rows). `rho_with_immune_delta` is the Spearman
correlation between that set's Δ and the immune Δ across patients in the unit;
high values mean the set carries immune signal. Used for the HLA-DRA/CD74 caveat.

### TableS4_module_coverage.csv / TableS10_coverage_summary.csv
Per-module gene coverage by unit (95 rows) and its summary per unit (5 units;
GSE45867's two arms share a matrix so they have identical coverage).

### TableS5_module_definitions.csv
Compartment, number of modules, and their names. The gene lists themselves are in
`data/signatures_complete_v3.tsv` (`module`, `gene`, `source`, `doi`) and
`inputs/inhouse_fibro_modules.json`.

### TableS5b_HLADRhi_without_MHCII.csv
Per-unit Δ of the HLA-DRhi set scored on CXCL12 + IL6 only. Compare with
`Table3b_subtype_delta_by_unit.csv` for the four-gene version.

### TableS6_marker_vs_inhouse_overlap.csv
Grain: literature marker set × in-house fibroblast module (15 rows). `genes` is
the intersection, `jaccard` and `frac_marker_covered` quantify the overlap.

### TableS7_decoupling_association.csv
Grain: unit × test (19 rows). Tests: `mean decoupling index` (one-sample t
against 0), `spearman ordinal response vs decoupling`, `spearman delta DAS28 vs
decoupling`, `responder vs non-responder (Hedges g)`. `estimable = FALSE` marks
units with fewer than two patients in a group (tocilizumab; GSE97165 has no
labels). `p_bh` is BH within test type across units.

### TableS7b_decoupling_index_by_patient.csv
Grain: patient (107 rows). `delta_immune`, `delta_stroma`, `decoupling_index`
(= delta_immune − delta_stroma), `group`, `eular_category`, `das_delta`
(pre − post; positive = improvement; empty where DAS28 is not deposited).

### TableS8_response_label_audit.csv
Grain: labelled patient (88 rows). `deposited_label` where the submitter supplied
one; `das_pre`, `das_post`, `das_delta`; `eular_old` and `eular_new` (before and
after the moderate-rule correction); `group_new`, `group_old`,
`group_deposited`, `group_final` (the group actually used).
Only three patients change category: GSE172188 patient 4, GSE45867 TCZ_6 and
TCZ_10, all Poor → Moderate.

### TableS9_rnaseq_input_audit.csv / TableS13_preprocessing_audit.json
Deposited data type, integer fraction, zero fraction, library-size range and the
transformation applied, plus the probe-collapse and scale decisions per series.

### TableS11_multiple_testing_families.csv
Which correction was applied to which file, how many tests, and the rationale.
Read this before describing any P value as corrected.

### TableS12_response_estimability.csv
Per unit: number of labelled patients, group sizes, whether the unit entered the
response analysis and, if not, why.

## 4. Figures

`RA_final_statistics/figures/` holds PNG and PDF of:

| File | Content |
|---|---|
| Fig1_immune_vs_stroma_forest | per-unit and pooled contrast, composite (a) and fibroblast-only (b) |
| Fig2_subtype_delta_heterogeneity | per-unit Δ of the five marker sets plus pooled estimate |
| Fig3_subtype_direct_differences | three panels of within-patient state-to-state differences |
| Fig4_leave_one_gene_out | effect of dropping each gene |
| Fig5_response_associations | responder minus non-responder g by unit (tocilizumab omitted) |
| SFig1_leave_one_unit_out | leave-one-unit-out pooled estimates |
| SFig2_marker_specificity | correlation with the immune programme; HLA-DRhi with and without MHC-II genes |
| SFig3_decoupling_index | decoupling mean per unit, against ΔDAS28, and by response |

All panels are drawn from the CSVs above; no value is typed into the plotting
code.

## 5. Code and inputs

| File | Role |
|---|---|
| `code/ra_v3_pipeline.py` | full pipeline: loading, scale detection, probe collapse, scoring, contrasts, meta (via R), response, decoupling-free outputs |
| `code/ra_meta_v3.R` | `metafor` REML + Hartung–Knapp; called by the pipeline |
| `code/ra_final_extras.py` | label audit, decoupling index and associations, RNA-seq audit, coverage and multiplicity maps |
| `code/ra_v3_figures.py` | all figures |
| `code/build_RA_final.py` | collects tables/figures, writes MANIFEST and VERSION |
| `code/verify_RA_final_numbers.py` | checks that every number in Final_numbers.md traces to a table |
| `inputs/` | the nine bundled input files, so the pipeline runs without phase2–phase4 |

`RA_STRICT_INPUTS=1 python3 code/ra_v3_pipeline.py` fails if any bundled input is
missing; it currently runs to completion, which is the self-containment test.
The pipeline needs R with `metafor` installed.

## 6. Boundaries a writer must respect

- The design is observational and re-analyses public data. Nothing here
  identifies a causal mechanism, and stromal preservation must not be described
  as an established resistance mechanism.
- The anti-TNF responder result is a **re-analysis of the cohort published by
  Wang et al.**, not an independent validation, and the other units do not
  reproduce it.
- Marker sets are literature-derived short gene sets, not validated signatures.
- The decoupling index is unrelated to response in every estimable unit; the old
  ρ = 0.031 (P = 0.84) is withdrawn.
- 107 is the number of analysed pairs; cross-series patient identity cannot be
  verified from de-identified records.

Public-release note: participant-level tables are deliberately omitted and are generated locally by the full workflow. The dictionary may also describe archived variables not distributed in this release.
