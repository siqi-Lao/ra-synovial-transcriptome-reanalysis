#!/usr/bin/env python3
"""
BIOINFO-001 RA v3.2 — Part A1 + A2 fix.

A1: GSE24742 deposited EULAR labels are Good / Moderate / Poor (3 / 6 / 3).
    The primary grouping follows the original pipeline (ra_v3_pipeline.py L710):
    Good = responder, Moderate + Poor = non-responder (3/9).
    The old extras dep_group() mapped Moderate -> responder (9/3) and was
    inconsistent with Table4 / TableS12. Fixed here. A secondary 9/3
    (Good+Moderate vs Poor) sensitivity is written to a SEPARATE file and is
    never mixed into the primary result.

A2: The 'mean decoupling index' row was emitted AFTER a `continue` that fires
    when a response group has <2 patients. Hence TCZ and tDMARD lost their mean
    decoupling row. The mean row is now computed for ALL SIX units,
    independently of response estimability.

Inputs: bundled inputs/ + data/v3_patient_module_delta_*.csv (v3.1-final).
Outputs: results/v32/ with v32_ prefix. Nothing in v3.1 is overwritten.
"""
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps

MS = Path(__file__).resolve().parent.parent
RES = MS / "results" / "v32"
DAT = MS / "data"
INP = MS / "inputs"
FIN = MS / "RA_final_statistics" / "tables"
RES.mkdir(parents=True, exist_ok=True)


def inp(name, fallback):
    p = INP / name
    return p if p.exists() else fallback


SERIES = {
    "GSE198520": inp("GSE198520_series_matrix.txt.gz", MS.parent / "phase2" / "data" / "GSE198520_series_matrix.txt.gz"),
    "GSE97165": inp("GSE97165_series_matrix.txt.gz", MS.parent / "phase2" / "data" / "GSE97165_series_matrix.txt.gz"),
    "GSE24742": inp("GSE24742_series_matrix.txt.gz", MS.parent / "phase5" / "data" / "GSE24742_series_matrix.txt.gz"),
    "GSE172188": inp("GSE172188_series_matrix.txt.gz", MS.parent / "phase5" / "data" / "GSE172188_series_matrix.txt.gz"),
    "GSE45867": inp("GSE45867_series_matrix.txt.gz", MS.parent / "phase5" / "data" / "GSE45867_series_matrix.txt.gz"),
}
IMMUNE_MODULES = ["T_cell", "B_cell_plasma", "Myeloid", "HLA_class_II",
                  "HALL_Inflammatory_Response", "HALL_Interferon_Gamma_Response",
                  "HALL_TNFalpha_Signaling_via_NFkB"]
STROMA_COMPOSITE = ["Fibro_pathogenic_activated", "Fibro_fibrogenic_COMP",
                    "Fibro_structural_ECM", "HALL_Epithelial_Mesenchymal_Transition",
                    "HALL_Angiogenesis", "HALL_Hypoxia"]
UNITS = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]


def series_meta(path):
    titles, chars = None, []
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    out = {t: {} for t in titles}
    for arr in chars:
        for t, v in zip(titles, arr):
            if ":" in v:
                k, val = v.split(":", 1)
                out[t][k.strip()] = val.strip()
    return titles, out


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def eular_new(d0, d1):
    if not (np.isfinite(d0) and np.isfinite(d1)):
        return "NA"
    dd = d0 - d1
    if dd > 1.2 and d1 <= 3.2:
        return "Good"
    if dd > 1.2:
        return "Moderate"
    if dd > 0.6 and d1 <= 5.1:
        return "Moderate"
    return "Poor"


def hedges_g(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return dict(n1=n1, n2=n2, g=np.nan, ci_lo=np.nan, ci_hi=np.nan, p_welch=np.nan)
    s1, s2 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    d = (a.mean() - b.mean()) / sp if sp > 0 else np.nan
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    g = d * J
    se = np.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2 - 2)))
    return dict(n1=n1, n2=n2, g=float(g), ci_lo=float(g - 1.96 * se),
                ci_hi=float(g + 1.96 * se),
                p_welch=float(sps.ttest_ind(a, b, equal_var=False).pvalue))


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.full(n, np.nan)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        val = min(prev, p[i] * n / (rank + 1))
        q[i] = val
        prev = val
    return q


def dep_group_primary(row):
    """A1 FIX: GSE24742 Good = responder; Moderate and Poor = non-responder."""
    v = str(row.deposited_label).lower()
    if not v or v == "nan":
        return "NA"
    if "non" in v or "poor" in v or "moderate" in v:
        return "non-responder"
    if any(k in v for k in ("good", "responder")):
        return "responder"
    return "NA"


def dep_group_sensitivity(row):
    """Separate 9/3 sensitivity: Good+Moderate = responder, Poor = non-responder."""
    v = str(row.deposited_label).lower()
    if not v or v == "nan":
        return "NA"
    if "non" in v or "poor" in v:
        return "non-responder"
    if any(k in v for k in ("good", "moderate", "responder")):
        return "responder"
    return "NA"


# ------------------------------------------------------------ A. labels
audit_rows = []
titles, cl = series_meta(SERIES["GSE198520"])
das = {t: num(cl[t].get("das28 score")) for t in titles}
st = {t: cl[t].get("status", "NA") for t in titles}
for t in titles:
    if not t.endswith("_post"):
        continue
    p = t[:-5]
    audit_rows.append(dict(unit="GSE198520", patient=p,
                           deposited_label=st.get(t, "NA"),
                           das_pre=das.get(p + "_pre", np.nan), das_post=das.get(t, np.nan),
                           label_source="deposited status field (Responder / Mod-Responder / Non-Responder)"))

titles, cl = series_meta(SERIES["GSE24742"])
for t in titles:
    if "T12" not in t:
        continue
    p = re.match(r"RTX(\d+)", t).group(1)
    audit_rows.append(dict(unit="GSE24742", patient=p,
                           deposited_label=cl[t].get("response", "NA"),
                           das_pre=np.nan, das_post=np.nan,
                           label_source="deposited response field (EULAR Good / Moderate / Poor-responder)"))

titles, cl = series_meta(SERIES["GSE172188"])
pat = {}
for t in titles:
    pid = cl[t].get("patient")
    pat[pid] = (num(cl[t].get("das28crp w0")), num(cl[t].get("das28crp w16")))
for pid, (d0, d1) in sorted(pat.items(), key=lambda x: int(x[0])):
    audit_rows.append(dict(unit="GSE172188", patient=str(pid), deposited_label="",
                           das_pre=d0, das_post=d1,
                           label_source="derived from deposited DAS28-CRP (week 0 / week 16) using the EULAR rule"))

titles, cl = series_meta(SERIES["GSE45867"])
per_arm = {"GSE45867_TCZ": {}, "GSE45867_MTX": {}}
for t in titles:
    arm = "TCZ" if "Tocilizumab" in t else "MTX"
    n = re.search(r"repl (\d+)", t).group(1)
    role = "pre" if "prior to" in t else "post"
    per_arm[f"GSE45867_{arm}"].setdefault(n, {})[role] = num(cl[t].get("disease activity score (das)-28crp"))
for u, d in per_arm.items():
    for n, rec in sorted(d.items(), key=lambda x: int(x[0])):
        if "pre" in rec and "post" in rec:
            audit_rows.append(dict(unit=u, patient=f"{u.split('_')[1]}_{n}", deposited_label="",
                                   das_pre=rec["pre"], das_post=rec["post"],
                                   label_source="derived from deposited DAS28-CRP (pre / post) using the EULAR rule"))

lab = pd.DataFrame(audit_rows)
lab["das_delta"] = lab.das_pre - lab.das_post
derived = lab.label_source.str.startswith("derived")
lab["eular_new"] = [eular_new(a, b) if d else "NA" for a, b, d in zip(lab.das_pre, lab.das_post, derived)]
lab["group_new"] = np.where(lab.eular_new.isin(["Good", "Moderate"]), "responder",
                            np.where(lab.eular_new.eq("Poor"), "non-responder", "NA"))
lab["group_deposited_primary"] = lab.apply(dep_group_primary, axis=1)     # 3/9
lab["group_deposited_sensitivity"] = lab.apply(dep_group_sensitivity, axis=1)  # 9/3
lab["group_final"] = np.where(lab.group_deposited_primary.ne("NA"),
                              lab.group_deposited_primary, lab.group_new)
lab.to_csv(RES / "v32_response_label_audit.csv", index=False)

summary = []
for u, g in lab.groupby("unit"):
    g93 = pd.Series(np.where(g.group_deposited_sensitivity.ne("NA"),
                             g.group_deposited_sensitivity, g.group_new), index=g.index)
    summary.append(dict(unit=u, n_patients=len(g),
                        n_deposited=int(g.group_deposited_primary.ne("NA").sum()),
                        n_derived=int(g.eular_new.ne("NA").sum()),
                        responder_final=int(g.group_final.eq("responder").sum()),
                        nonresponder_final=int(g.group_final.eq("non-responder").sum()),
                        responder_93_sensitivity=int(g93.eq("responder").sum()),
                        nonresponder_93_sensitivity=int(g93.eq("non-responder").sum())))
pd.DataFrame(summary).to_csv(RES / "v32_response_label_summary.csv", index=False)

# ------------------------------------------------------------ B. decoupling (A2 fix)
dec_rows = []
for u in UNITS:
    d = pd.read_csv(DAT / f"v3_patient_module_delta_{u}.csv", index_col=0)
    imm = d[[c for c in IMMUNE_MODULES if c in d.columns]].mean(axis=1, skipna=True)
    stc = d[[c for c in STROMA_COMPOSITE if c in d.columns]].mean(axis=1, skipna=True)
    for p in d.index:
        rec = dict(unit=u, patient=p, delta_immune=float(imm[p]), delta_stroma=float(stc[p]),
                   decoupling_index=float(imm[p] - stc[p]))
        g = lab[(lab.unit == u) & (lab.patient.astype(str) == str(p))]
        if len(g):
            rec["group"] = g.group_final.iloc[0]
            rec["group_93_sensitivity"] = np.where(
                g.group_deposited_sensitivity.iloc[0] != "NA",
                g.group_deposited_sensitivity.iloc[0], g.group_new.iloc[0])
            rec["eular_category"] = g.eular_new.iloc[0] if g.eular_new.iloc[0] != "NA" else g.deposited_label.iloc[0]
            rec["das_delta"] = g.das_delta.iloc[0]
        else:
            rec.update(group="NA", group_93_sensitivity="NA", eular_category="NA", das_delta=np.nan)
        dec_rows.append(rec)
dec = pd.DataFrame(dec_rows)
dec.to_csv(RES / "v32_decoupling_index.csv", index=False)

ORD = {"Responder": 3, "Mod-Responder": 2, "Non-Responder": 1,
       "EULAR Good-responder": 3, "EULAR Moderate-responder": 2, "EULAR Poor-responder": 1,
       "Good": 3, "Moderate": 2, "Poor": 1}
out = []
for u, g in dec.groupby("unit"):
    g = g.copy()
    # A2: mean row FIRST and unconditionally for all six units
    gv = g.decoupling_index.dropna()
    out.append(dict(unit=u, test="mean decoupling index", n=len(gv),
                    stat=float(gv.mean()), p=float(sps.ttest_1samp(gv, 0).pvalue),
                    estimable=True, note="all six units; independent of response group sizes"))
    g["ord"] = g.eular_category.map(ORD)
    v = g.dropna(subset=["ord"])
    if len(v) >= 5 and v.ord.nunique() >= 2:
        rho, p = sps.spearmanr(v.ord, v.decoupling_index)
        out.append(dict(unit=u, test="spearman ordinal response vs decoupling", n=len(v), stat=rho, p=p))
    v2 = g.dropna(subset=["das_delta"])
    if len(v2) >= 5:
        rho, p = sps.spearmanr(v2.das_delta, v2.decoupling_index)
        out.append(dict(unit=u, test="spearman delta DAS28 vs decoupling", n=len(v2), stat=rho, p=p))
    r = g[g.group == "responder"].decoupling_index.values
    nr = g[g.group == "non-responder"].decoupling_index.values
    if len(r) < 2 or len(nr) < 2:
        out.append(dict(unit=u, test="responder vs non-responder (Hedges g)", n=len(g),
                        stat=np.nan, p=np.nan, n_responder=len(r), n_nonresponder=len(nr),
                        estimable=False, note="fewer than 2 patients in a response group"))
    else:
        h = hedges_g(r, nr)
        out.append(dict(unit=u, test="responder vs non-responder (Hedges g)", n=len(g),
                        stat=h["g"], p=h["p_welch"], n_responder=h["n1"], n_nonresponder=h["n2"],
                        ci_lo=h["ci_lo"], ci_hi=h["ci_hi"], estimable=True, note=""))
res = pd.DataFrame(out)
res["p_bh"] = np.nan
for t, idx in res.groupby("test").groups.items():
    sel = res.loc[idx].dropna(subset=["p"])
    res.loc[sel.index, "p_bh"] = bh(sel.p.values)
res.to_csv(RES / "v32_decoupling_association.csv", index=False)

# 9/3 sensitivity — separate file, never mixed with primary
sens = []
for u, g in dec.groupby("unit"):
    r = g[g.group_93_sensitivity == "responder"].decoupling_index.values
    nr = g[g.group_93_sensitivity == "non-responder"].decoupling_index.values
    if len(r) >= 2 and len(nr) >= 2:
        h = hedges_g(r, nr)
        sens.append(dict(unit=u, test="SENSITIVITY 9/3 responder vs non-responder (Hedges g)",
                         n=len(g), stat=h["g"], p=h["p_welch"], n_responder=h["n1"],
                         n_nonresponder=h["n2"], estimable=True,
                         note="Secondary only: Good+Moderate vs Poor. Not comparable with primary 3/9."))
    else:
        sens.append(dict(unit=u, test="SENSITIVITY 9/3 responder vs non-responder (Hedges g)",
                         n=len(g), stat=np.nan, p=np.nan, n_responder=len(r), n_nonresponder=len(nr),
                         estimable=False, note="Secondary 9/3; group too small"))
pd.DataFrame(sens).to_csv(RES / "v32_decoupling_sensitivity_93.csv", index=False)

print("=== v32 label summary ===")
print(pd.read_csv(RES / "v32_response_label_summary.csv").to_string(index=False))
print("\n=== v32 decoupling (mean rows) ===")
m = res[res.test == "mean decoupling index"]
print(m[["unit", "n", "stat", "p", "p_bh"]].to_string(index=False))
print("\n=== 9/3 sensitivity ===")
print(pd.read_csv(RES / "v32_decoupling_sensitivity_93.csv")[["unit", "stat", "p", "estimable"]].to_string(index=False))
