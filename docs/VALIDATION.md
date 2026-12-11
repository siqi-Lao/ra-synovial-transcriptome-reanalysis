# Validation performed during packaging

Python 3.13.5; numpy 2.3.5; pandas 2.2.3; scipy 1.17.0; matplotlib 3.10.8. Rscript not available in this environment. No R meta-model was independently fitted and no complete matrix-to-results execution is claimed. The full-run wrapper is provided for author testing.

```text
All Python sources compile.

$ tests/verify_locked.py
Exit 0
family
F1     5
F2     4
F3    20
F4     6
F5    17
PASS: 5 series, 6 units, 107 pairs, 214 samples
PASS: locked primary estimate and P agree with submission lock (not an R refit)
PASS: 102 unit-gene rows; 17 genes; actual contributing pairs
PASS: 3/9 rituximab response grouping; TCZ excluded from group comparison
PASS: all 52 multiplicity rows; BH recomputed from locked nominal P values



$ code/ra_v3_figures.py
Exit 0
Aggregate figures written to <repository>/figures/v3

<repository>/code/ra_v3_figures.py:141: UserWarning: This figure includes Axes that are not compatible with tight_layout, so results might be incorrect.
  fig.tight_layout()


$ code/RA_Figure5_source.py
Exit 0


```

## Private clean-directory execution with original input snapshots

The original v1.1 archive was used solely in a separate temporary directory. The actual code in this release was executed; results below were compared with the original locked CSVs after sorting by the relevant identifiers, using numeric tolerances rtol=1e-8 and atol=1e-10 (NaNs compared as equal). No patient-level files from these tests are in the public package.

| Check | Actual result |
|---|---|
| All 10 input files SHA-256 compared to manifest | Match |
| v3 main pipeline: six patient-module delta matrices | All 107 paired rows × 19 scores match across six files |
| v3 main pipeline: meta-analysis input table | All 287 rows, yi and vi match |
| v3.2.1 gene decomposition: unit-gene table | All 102 rows match |
| v3.2.1 gene coverage | All 85 series-gene rows match |
| v3.2.1 gene meta-analysis inputs | All 101 estimable rows match |
| v3.2 response-label summary | All five rows match |
| v3.2 decoupling index | All 107 patient rows match |
| v3.2 decoupling association | All 21 rows match |
| v3.2 MHC-II direct contrasts | All 30 unit/score rows and all 55 meta-input rows match |
| Corrected supplementary Figure 3 plotting | Executed successfully using regenerated private inputs; six units in panel a |

Main pipeline, gene decomposition and MHC-II scripts each reached their first R call and stopped because `Rscript` is unavailable. The R fitting stage and downstream stages requiring fresh R results were not independently executed. The standalone BH script was executed on locked P values; it is not evidence of independent R refitting. Figure generation succeeded; generated figures were not asserted to be pixel-identical across software versions. The warnings from matplotlib do not change the statistical results. Full release readiness still requires the author's data-rights approval and an independent complete R run.
