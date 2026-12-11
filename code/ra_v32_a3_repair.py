#!/usr/bin/env python3
"""RA v3.2 — Part A3 residual confirmed issues.

1. CD34 leave-one-gene-out range: −0.621 (drop PI16) to −0.574 (drop MFAP5),
   NOT −0.613 to −0.574. Written to a corrected summary and to Final_numbers_v3.2.
2. MHC-II removal: report actual per-unit effect + P from TableS5b (anti-TNF and
   TCZ lose significance; RTX gains 0.0276). No blanket 'all attenuated' claim.
3. GSE198520 library depth: replace stale aggregate JSON string
   '2.7-3.5e7 / ~88% integer' with the per-series audited values (TableS9).
4. IFN-α module: it IS computed and coverage-audited but enters no contrast;
   documented explicitly to reconcile 19 scored vs 18 non-duplicate modules.
5. Full module-change summary table (19 modules × 6 units) from the V3 patient
   module deltas, so the Direction claims are checkable inside tables/.
6. JSON absolute paths -> relative identifiers.
Outputs: results/v32/ + RA_final_statistics_v32/tables/.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats as sps

MS = Path(__file__).resolve().parent.parent
RES = MS / "results" / "v32"
TAB = MS / "RA_final_statistics_v32" / "tables"
DAT = MS / "data"
SRC = MS / "results" / "v3"
(TAB).mkdir(parents=True, exist_ok=True)

UNITS = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]

# ------------------------------------------------------------------ 1+2: LOGO & MHC-II
logo = pd.read_csv(SRC / "v3_leave_one_gene_out.csv")
cd34 = logo[logo.marker_set.str.contains("CD34", na=False)].copy()
cd34.to_csv(TAB / "TableS1_leave_one_gene_out_corrected.csv", index=False)
lo_row = cd34.loc[cd34["fe_estimate"].idxmin()]
hi_row = cd34.loc[cd34["fe_estimate"].idxmax()]
logo_summary = pd.DataFrame([
    dict(contrast="immune − CD34/MFAP5", dropped="none", estimate=float(cd34[cd34.dropped_gene == "none"].fe_estimate.iloc[0])),
    dict(contrast="immune − CD34/MFAP5", dropped="PI16 (lowest)", estimate=float(lo_row.fe_estimate)),
    dict(contrast="immune − CD34/MFAP5", dropped="MFAP5 (highest)", estimate=float(hi_row.fe_estimate)),
])
logo_summary.to_csv(RES / "v32_cd34_logo_range.csv", index=False)
print("CD34 LOGO range: %.4f (drop %s) .. %.4f (drop %s)" %
      (lo_row.fe_estimate, lo_row.dropped_gene, hi_row.fe_estimate, hi_row.dropped_gene))

mhc = pd.read_csv(SRC / "v3_HLADRhi_no_MHCII_delta.csv").set_index("unit").loc[UNITS]
mhc["ci_includes_zero"] = ~((mhc.ci_lo > 0) | (mhc.ci_hi < 0))
mhc.to_csv(TAB / "TableS5b_HLADRhi_without_MHCII_annotated.csv")
print("\nMHC-II removal:")
print(mhc[["mean", "ci_lo", "ci_hi", "p", "ci_includes_zero"]].round(4).to_string())

# ------------------------------------------------------------------ 3+4: JSON repair
src_json = json.loads((SRC / "v3_preprocessing_audit.json").read_text())


def rel(p):
    s = str(p)
    for marker in ("/inputs/", "/data/"):
        if marker in s:
            return marker.lstrip("/") + s.split(marker)[1]
    return Path(s).name


if "input_paths" in src_json:
    src_json["input_paths"] = {k: rel(v) for k, v in src_json["input_paths"].items()}
src_json["rna_seq_input"] = (
    "GSE198520 = featureCounts integer counts (100% integer-valued; library sizes "
    "0.36-4.64 M); GSE97165 = RSEM expected counts (88.4% integer-valued; library "
    "sizes 27.2-55.9 M). Both transformed once to log2(CPM+1). "
    "See TableS9_rnaseq_input_audit.csv for the per-series records."
)
src_json["module_accounting"] = (
    "19 modules are scored and coverage-audited; HALL_Interferon_Alpha_Response is "
    "computed but enters no contrast, so 18 non-duplicate modules appear in the "
    "contrast definitions (TableS5_module_definitions.csv)."
)
src_json["v32_repairs"] = [
    "A1: GSE24742 response grouping fixed to Good(3) vs Moderate+Poor(9); 9/3 moved to a separate sensitivity table.",
    "A2: mean decoupling index emitted for all six units irrespective of response estimability.",
    "A3: CD34 LOGO range corrected; MHC-II per-unit results annotated; stale RNA-seq aggregate replaced; absolute paths removed.",
]
(TAB / "TableS13_preprocessing_audit_v32.json").write_text(json.dumps(src_json, indent=2, ensure_ascii=False))

# ------------------------------------------------------------------ 5: module-change summary
rows = []
for u in UNITS:
    d = pd.read_csv(DAT / f"v3_patient_module_delta_{u}.csv", index_col=0)
    for m in d.columns:
        v = d[m].dropna()
        rows.append(dict(unit=u, module=m, n_patients=len(v),
                         mean_delta=float(v.mean()), sd=float(v.std(ddof=1)),
                         se=float(v.std(ddof=1) / np.sqrt(len(v))),
                         ci_lo=float(v.mean() - 1.96 * v.std(ddof=1) / np.sqrt(len(v))),
                         ci_hi=float(v.mean() + 1.96 * v.std(ddof=1) / np.sqrt(len(v))),
                         t=float(sps.ttest_1samp(v, 0).statistic),
                         p_nominal=float(sps.ttest_1samp(v, 0).pvalue)))
mod = pd.DataFrame(rows)
mod["in_primary_contrast"] = mod.module.isin(
    ["T_cell", "B_cell_plasma", "Myeloid", "HLA_class_II",
     "HALL_Inflammatory_Response", "HALL_Interferon_Gamma_Response",
     "HALL_TNFalpha_Signaling_via_NFkB",
     "Fibro_pathogenic_activated", "Fibro_fibrogenic_COMP", "Fibro_structural_ECM",
     "HALL_Epithelial_Mesenchymal_Transition", "HALL_Angiogenesis", "HALL_Hypoxia"])
mod["role"] = np.where(mod.module == "HALL_Interferon_Alpha_Response",
                       "scored+coverage-audited, no contrast",
                       np.where(mod.module.str.startswith("LIT_"), "secondary marker set",
                                "contrast module"))
# BH within unit across the 13 contrast modules only
mod["q_bh_contrast_family"] = np.nan
for u, g in mod.groupby("unit"):
    sel = g[g.in_primary_contrast].dropna(subset=["p_nominal"])
    from scipy.stats import false_discovery_control
    mod.loc[sel.index, "q_bh_contrast_family"] = false_discovery_control(sel.p_nominal.values, method="bh")
mod.to_csv(TAB / "TableS4b_module_change_summary.csv", index=False)
print("\nModule-change summary: %d rows (%d modules x %d units)" % (len(mod), mod.module.nunique(), len(UNITS)))
print("Direction audit (mean across units):")
piv = mod.pivot(index="module", columns="unit", values="mean_delta")
print(piv.round(3).to_string())
