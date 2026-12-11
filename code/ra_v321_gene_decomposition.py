#!/usr/bin/env python3
"""RA v3.2.1 - fixed gene-level decomposition of the five literature marker sets.

Fixes vs ra_v32_b2_gene_decomposition.py
----------------------------------------
1. Root cause of the GSE172188 failure: in the v3.2 script the GSE45867 branch
   used ``units.append(...)`` without ever initialising ``units``.  Because
   GSE45867 is the LAST series in SERIES, that list still held the GSE172188
   unit tuple from the previous loop iteration.  The loop then re-assigned
   ``z_by_unit["GSE172188"]`` with the GSE45867 z-matrix while keeping the
   GSE172188 pair labels.  The two sample-name universes do not overlap
   (verified: 0 shared titles), so every ``pre in z.columns`` test failed and
   all 17 genes had n_pairs_with_gene = 0 in GSE172188.  Here every series uses
   a fresh ``units_here`` list, exactly as in ra_v3_pipeline.py (lines 435-462)
   and ra_v32_b1_mhcii_direct.py (lines 205-220).
2. ``gene_present = 1`` only meant "row exists in the matrix".  A gene whose
   across-sample standard deviation is zero (HLA-DRA in GSE198520: all 92
   samples have raw count 0) yields all-NaN z-scores and is NOT estimable.
   We now report ``gene_estimable``, ``n_finite_samples`` and ``missing_reason``
   so that "present" is no longer confused with "analysable".
3. Gene count is 17 (not 18) throughout: 4+4+4+3+2 = 17 constituent genes.
4. Adds a global BH family across all 17 pooled genes as a sensitivity
   analysis, while retaining the original within-set BH q values and all
   nominal P values.

Inputs are read from the locked v3.2 workspace (no historical phase2/3/4
intermediate results are used for outputs).  Outputs go to RA_fix/tables.
"""
from __future__ import annotations

import gzip
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "reproduction_v321"
TAB = OUT / "tables"
TAB.mkdir(parents=True, exist_ok=True)

V32 = HERE.parent
MS = V32
DAT = MS / "data"
INP = MS / "inputs"
P5 = V32
P2 = V32.parent / "phase2"
P5D = P5 / "data"
RTAB = MS / "RA_final_statistics_v32" / "tables"

LIT = {
    "LIT_HLADRhi_CXCL12": ["CXCL12", "HLA-DRA", "CD74", "IL6"],
    "LIT_CD34_MFAP5": ["CD34", "MFAP5", "PI16", "DPP4"],
    "LIT_PRG4_lining": ["PRG4", "CRTAC1", "MMP1", "MMP3"],
    "LIT_DKK3_COMP": ["COMP", "DKK3", "FMOD"],
    "LIT_POSTN_high": ["POSTN", "COL1A1"],
}
ALLGENES = sorted({g for gs in LIT.values() for g in gs})
assert len(ALLGENES) == 17, f"expected 17 constituent genes, got {len(ALLGENES)}"
UNITS = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]
UNIT_SERIES = {u: ("GSE45867" if u.startswith("GSE45867") else u) for u in UNITS}


def inp(name, fallback=None):
    p = INP / name
    if not p.is_file():
        raise FileNotFoundError(f"Required local input missing: {p}")
    return p



def read_sm(path):
    rows, vals, titles = [], [], None
    in_tab = False
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                p = line.rstrip("\n").split("\t")
                h = p[0].strip().strip('"')
                if h.startswith("ID_REF") or h.startswith("!") or h.startswith("GSM"):
                    continue
                rows.append(h)
                vals.append(p[1:])
    return pd.DataFrame(vals, index=rows, columns=titles, dtype=float), titles


def detect_scale(mat):
    v = mat.to_numpy(float)
    mn, med, mx = np.nanmin(v), np.nanmedian(v), np.nanmax(v)
    if mn < 0 or (med < 5 and mx < 30):
        return mat
    return np.log2(mat.clip(lower=0) + 1)


def collapse(mat, pmap):
    g = pd.Series([pmap.get(i, i) for i in mat.index], index=mat.index)
    idx = pd.Series(mat.mean(axis=1).values, index=mat.index).groupby(g.values).idxmax()
    out = mat.loc[idx.values].copy()
    out.index = idx.index
    return out[~out.index.duplicated()]


def gene_z(mat):
    """Per-gene z across samples within one source series (GSE45867 arms together)."""
    sub = mat.loc[[g for g in ALLGENES if g in mat.index]]
    sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
    return sub.sub(sub.mean(axis=1), axis=0).div(sd, axis=0)


def paired_row(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        return dict(n=n, mean=float(np.mean(x)) if n else np.nan, sd=np.nan,
                    se=np.nan, lo=np.nan, hi=np.nan, t=np.nan, p=np.nan)
    m, sd = float(np.mean(x)), float(np.std(x, ddof=1))
    se = sd / np.sqrt(n)
    tc = sps.t.ppf(0.975, n - 1)
    tv = m / se if se > 0 else np.nan
    return dict(n=n, mean=m, sd=sd, se=se, lo=m - tc * se, hi=m + tc * se,
                t=tv, p=float(2 * sps.t.sf(abs(tv), n - 1)) if se > 0 else np.nan)


# ---------------------------------------------------------------- inputs
bm = pd.read_csv(inp("GPL570_biomart.tsv", P5D / "GPL570_biomart.tsv"),
                 sep="\t", header=None, names=["probe", "gene"], dtype=str,
                 low_memory=False).dropna()
bm["probe"] = bm.probe.astype(str)
bm = bm.sort_values("gene").groupby("probe", as_index=False).first()
pmap = dict(zip(bm.probe, bm.gene))

SERIES = {
    "GSE198520": inp("GSE198520_series_matrix.txt.gz", P2 / "data" / "GSE198520_series_matrix.txt.gz"),
    "GSE97165": inp("GSE97165_series_matrix.txt.gz", P2 / "data" / "GSE97165_series_matrix.txt.gz"),
    "GSE24742": inp("GSE24742_series_matrix.txt.gz", P5D / "GSE24742_series_matrix.txt.gz"),
    "GSE172188": inp("GSE172188_series_matrix.txt.gz", P5D / "GSE172188_series_matrix.txt.gz"),
    "GSE45867": inp("GSE45867_series_matrix.txt.gz", P5D / "GSE45867_series_matrix.txt.gz"),
}
COUNTS = {
    "GSE198520": inp("GSE198520_counts.txt.gz", P2 / "data" / "GSE198520_counts.txt.gz"),
    "GSE97165": inp("GSE97165_counts.txt.gz", P2 / "data" / "GSE97165_counts.txt.gz"),
}

# ---------------------------------------------------------------- build per-series z + pairs
z_by_unit, pairs_by_unit, coverage_rows = {}, {}, []
for tag, path in SERIES.items():
    if tag in COUNTS:
        c = pd.read_csv(COUNTS[tag], sep="\t", index_col=0)
        c.columns = [x.replace("_bx", "") for x in c.columns]
        lc = np.log2(c.div(c.sum(axis=0), axis=1) * 1e6 + 1)
    else:
        mat, _ = read_sm(path)
        lc = collapse(detect_scale(mat), pmap)
    z = gene_z(lc)
    finite_counts = {g: int(z.loc[g].notna().sum()) if g in z.index else 0
                     for g in ALLGENES}
    for g in ALLGENES:
        coverage_rows.append(dict(series=tag, gene=g,
                                  gene_present=int(g in z.index),
                                  n_finite_samples=finite_counts[g],
                                  gene_estimable=int(finite_counts[g] > 0),
                                  missing_reason=("absent_from_matrix" if g not in z.index
                                                  else ("zero_variance" if finite_counts[g] == 0
                                                        else ""))))
    # FIX: a fresh list for every series.  The v3.2 bug reused the previous
    # series' list in the GSE45867 branch via units.append().
    units_here = []
    if tag in COUNTS:
        pm = {}
        for x in c.columns:
            base = x.replace("_pre", "").replace("_post", "").strip()
            role = "pre" if "_pre" in x else ("post" if "_post" in x else None)
            if role:
                pm.setdefault(base, {})[role] = x
        units_here.append((tag, [(p, d["pre"], d["post"])
                                 for p, d in sorted(pm.items())
                                 if "pre" in d and "post" in d]))
    elif tag == "GSE45867":
        _, titles = read_sm(path)
        info = {}
        for t in titles:
            arm = "TCZ" if "Tocilizumab" in t else "MTX"
            n = re.search(r"repl (\d+)", t).group(1)
            info[t] = (f"{arm}_{n}", "pre" if "prior to" in t else "post")
        for arm in ("TCZ", "MTX"):
            pm = {}
            for t in titles:
                if info[t][0].startswith(arm):
                    pm.setdefault(info[t][0], {})[info[t][1]] = t
            units_here.append((f"GSE45867_{arm}",
                               [(p, d["pre"], d["post"])
                                for p, d in sorted(pm.items())
                                if "pre" in d and "post" in d]))
    else:
        _, titles = read_sm(path)
        if tag == "GSE24742":
            info = {t: (re.match(r"RTX(\d+)", t).group(1),
                        "pre" if "T0" in t else "post") for t in titles}
        else:  # GSE172188
            info = {t: (re.search(r"patient\s+(\d+)", t).group(1),
                        "pre" if "W0" in t else "post") for t in titles}
        pm = {}
        for t in titles:
            pm.setdefault(info[t][0], {})[info[t][1]] = t
        units_here.append((tag, [(p, d["pre"], d["post"])
                                 for p, d in sorted(pm.items())
                                 if "pre" in d and "post" in d]))
    for u, pairs in units_here:
        z_by_unit[u] = z
        pairs_by_unit[u] = pairs
        print(f"{u}: {len(pairs)} pairs, {z.shape[0]} genes scored")

# sanity: every unit's pair labels must exist in its own z matrix
for u, pairs in pairs_by_unit.items():
    z = z_by_unit[u]
    n_ok = sum(1 for _, pre, post in pairs if pre in z.columns and post in z.columns)
    print(f"  CHECK {u}: {n_ok}/{len(pairs)} pair labels found in z columns")
    assert n_ok == len(pairs), f"pair/z sample-name mismatch in {u}"

# ---------------------------------------------------------------- per gene per unit
rows, meta = [], []
for u in UNITS:
    z = z_by_unit[u]
    for ps, genes in LIT.items():
        for g in genes:
            present = g in z.index
            estimable = present and int(z.loc[g].notna().sum()) > 0
            if estimable:
                vals = [float(z.loc[g, post] - z.loc[g, pre])
                        for _, pre, post in pairs_by_unit[u]
                        if pre in z.columns and post in z.columns
                        and np.isfinite(z.loc[g, post]) and np.isfinite(z.loc[g, pre])]
                reason = "" if len(vals) else "no_finite_pair"
            else:
                vals = []
                reason = ("absent_from_matrix" if not present else "zero_variance")
            st = paired_row(vals)
            rows.append(dict(unit=u, series=UNIT_SERIES[u], marker_set=ps, gene=g,
                             gene_present=int(present),
                             gene_estimable=int(estimable),
                             n_finite_samples=int(z.loc[g].notna().sum()) if present else 0,
                             n_paired=len(pairs_by_unit[u]),
                             n_pairs_with_gene=st["n"],
                             missing_reason=reason,
                             mean_delta=st["mean"], sd=st["sd"], se=st["se"],
                             ci_lo=st["lo"], ci_hi=st["hi"], t=st["t"],
                             p_nominal=st["p"]))
            if st["n"] >= 2 and np.isfinite(st["se"]) and st["se"] > 0:
                meta.append(dict(analysis=f"{ps}|{g}", study=u,
                                 yi=st["mean"], vi=st["se"] ** 2))
gene_unit = pd.DataFrame(rows)
gene_unit.to_csv(TAB / "TableS14_gene_decomposition_by_unit_v321.csv", index=False)
pd.DataFrame(coverage_rows).to_csv(TAB / "TableS14b_gene_coverage_v321.csv", index=False)
print("\n=== gene x unit included-patient counts (n_pairs_with_gene) ===")
print(gene_unit.pivot_table(index="gene", columns="unit",
                            values="n_pairs_with_gene").fillna(0).astype(int).to_string())
print("\n=== GSE172188 check ===")
print(gene_unit[gene_unit.unit == "GSE172188"][
    ["gene", "gene_present", "gene_estimable", "n_paired", "n_pairs_with_gene"]].to_string(index=False))

# ---------------------------------------------------------------- REML+HK pooled
mi = pd.DataFrame(meta)
mi.to_csv(TAB / "TableS15a_gene_meta_input_v321.csv", index=False)
r_out = TAB / "TableS15b_gene_meta_output_v321.csv"
proc = subprocess.run(["Rscript", MS / "code" / "ra_meta_v3.R",
                       str(TAB / "TableS15a_gene_meta_input_v321.csv"), str(r_out)],
                      capture_output=True, text=True)
if proc.returncode != 0:
    raise RuntimeError(proc.stderr[-1500:])
mo = pd.read_csv(r_out)
hkm = mo[mo.method == "REML_HK"].copy()
hkm[["marker_set", "gene"]] = hkm.analysis.str.split("|", expand=True)
# within-set BH (original family)
hkm["q_bh_within_set"] = np.nan
for ps, idx in hkm.groupby("marker_set").groups.items():
    sel = hkm.loc[idx].dropna(subset=["p"])
    hkm.loc[sel.index, "q_bh_within_set"] = false_discovery_control(sel.p.values, method="bh")
# global 17-gene BH sensitivity (post hoc)
ghkm = hkm.dropna(subset=["p"]).copy()
ghkm["q_bh_global_17genes"] = false_discovery_control(ghkm.p.values, method="bh")
hkm.loc[ghkm.index, "q_bh_global_17genes"] = ghkm.q_bh_global_17genes.values
# actual number of units / patients contributing to each pooled gene
contrib = gene_unit[gene_unit.n_pairs_with_gene > 0].groupby("gene").agg(
    n_units_contributing=("unit", "nunique"),
    n_patients_total=("n_pairs_with_gene", "sum")).reset_index()
hkm = hkm.merge(contrib, on="gene", how="left")
hkm.to_csv(TAB / "TableS15_gene_decomposition_meta_v321.csv", index=False)
print("\n=== pooled gene-level changes (REML+HK), 17 genes ===")
print(hkm[["marker_set", "gene", "k", "n_units_contributing", "n_patients_total",
           "estimate", "ci_lo", "ci_hi", "p", "q_bh_within_set", "q_bh_global_17genes"]]
      .round(4).to_string(index=False))
print(f"\npooled genes: {len(hkm)} (expected <= 17; genes with no variance are omitted)")
