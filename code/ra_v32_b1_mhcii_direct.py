#!/usr/bin/env python3
"""RA v3.2 — Part B1: direct comparison after removing MHC-II genes.

HLA-DRhi/CXCL12 four-gene set minus HLA-DRA and CD74 -> CXCL12 + IL6 only.
Everything else (series-wise z-scoring, GSE45867 two arms standardised together
before splitting, patient-level post-pre deltas, REML+HK meta) follows the
original v3 pipeline exactly. Full results reported regardless of significance.

Outputs: results/v32/v32_mhcii_* and RA_final_statistics_v32/tables/TableS5c_*.
"""
import gzip
import re
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats as sps

MS = Path(__file__).resolve().parent.parent
RES = MS / "results" / "v32"
DAT = MS / "data"
INP = MS / "inputs"
TAB = MS / "RA_final_statistics_v32" / "tables"
RES.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

P5 = MS.parent
ROOT = P5.parent
P2 = ROOT / "phase2"
P5D = P5 / "data"


def inp(name, fallback=None):
    p = INP / name
    if not p.is_file():
        raise FileNotFoundError(f"Required local input missing: {p}")
    return p



SERIES_FILES = {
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
UNITS = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]
UNIT_SERIES = {u: ("GSE45867" if u.startswith("GSE45867") else u) for u in UNITS}
IMMUNE_MODULES = ["T_cell", "B_cell_plasma", "Myeloid", "HLA_class_II",
                  "HALL_Inflammatory_Response", "HALL_Interferon_Gamma_Response",
                  "HALL_TNFalpha_Signaling_via_NFkB"]


def read_sm_matrix(path):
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
                head = p[0].strip().strip('"')
                if head.startswith("ID_REF") or head.startswith("!") or head.startswith("GSM"):
                    continue
                rows.append(head)
                vals.append(p[1:])
    return pd.DataFrame(vals, index=rows, columns=titles, dtype=float), titles


def detect_scale(mat):
    v = mat.to_numpy(dtype=float)
    mn, med, mx = np.nanmin(v), np.nanmedian(v), np.nanmax(v)
    if mn < 0 or (med < 5 and mx < 30):
        return mat, f"already log2 (min={mn:.2f}, median={med:.2f}, max={mx:.1f}); used as deposited"
    out = np.log2(mat.clip(lower=0) + 1)
    return out, (f"linear intensity (min={mn:.2f}, median={med:.2f}, max={mx:.1f}); "
                 f"log2(x+1) applied once")


def collapse_probes(mat, pmap):
    g = pd.Series([pmap.get(i, i) for i in mat.index], index=mat.index)
    keep = g.groupby(g).idxmax() if False else None
    # Reproduce v3: highest mean-expression probe per gene, positional selection
    idx = pd.Series(mat.mean(axis=1).values, index=mat.index).groupby(g.values).idxmax()
    out = mat.loc[idx.values].copy()
    out.index = idx.index
    assert out.index.is_unique
    return out, dict(n_probes_in=int(mat.shape[0]), n_genes_out=int(out.shape[0]))


def module_z(mat_log, sig, min_genes=2):
    out = {}
    for name, genes in sig.items():
        present = [g for g in genes if g in mat_log.index]
        if len(present) < min_genes:
            continue
        sub = mat_log.loc[present].dropna(axis=0, how="all")
        if len(sub) < min_genes:
            continue
        sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
        z = sub.sub(sub.mean(axis=1), axis=0).div(sd, axis=0)
        out[name] = z.mean(axis=0, skipna=True)
    return pd.DataFrame(out)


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


def paired_row(delta):
    x = np.asarray(delta, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        return dict(n=n, mean=float(np.mean(x)) if n else np.nan, sd=np.nan, se=np.nan,
                    ci_lo=np.nan, ci_hi=np.nan, t=np.nan, p=np.nan)
    m, sd = float(np.mean(x)), float(np.std(x, ddof=1))
    se = sd / np.sqrt(n)
    tcrit = sps.t.ppf(0.975, n - 1)
    tval = m / se if se > 0 else np.nan
    p = float(2 * sps.t.sf(abs(tval), n - 1)) if se > 0 else np.nan
    return dict(n=n, mean=m, sd=sd, se=se, ci_lo=m - tcrit * se, ci_hi=m + tcrit * se,
                t=tval, p=p)


# --------------------------------------------------------- matrix -> scores
bm = pd.read_csv(inp("GPL570_biomart.tsv", P5D / "GPL570_biomart.tsv"), sep="\t", header=None,
                 names=["probe", "gene"], dtype=str, low_memory=False).dropna()
bm["probe"] = bm.probe.astype(str)
bm = bm.sort_values("gene").groupby("probe", as_index=False).first()
pmap = dict(zip(bm.probe, bm.gene))

SIG = {
    "LIT_HLADRhi_noMHCII": ["CXCL12", "IL6"],
    "LIT_CD34_MFAP5": ["CD34", "MFAP5", "PI16", "DPP4"],
    "LIT_HLADRhi_full": ["CXCL12", "HLA-DRA", "CD74", "IL6"],
    "IMMUNE_MEAN": IMMUNE_MODULES,
}
score_by_unit, pairs_by_unit = {}, {}
coverage_rows = []
for tag, path in SERIES_FILES.items():
    score_by_unit[tag] = {}  # placeholder, replaced below
    if tag in ("GSE198520", "GSE97165"):
        c = pd.read_csv(COUNTS[tag], sep="\t", index_col=0)
        c.columns = [x.replace("_bx", "") for x in c.columns]
        cpm = c.div(c.sum(axis=0), axis=1) * 1e6
        mat_log = np.log2(cpm + 1)
        cols = list(c.columns)
        score = module_z(mat_log, {k: v for k, v in SIG.items() if k != "IMMUNE_MEAN"})
        for name, genes in SIG.items():
            if name == "IMMUNE_MEAN":
                continue
            k = sum(g in mat_log.index for g in genes)
            coverage_rows.append(dict(series=tag, set=name, genes_present=k, genes_total=len(genes)))
        pm = {}
        for x in cols:
            base = x.replace("_pre", "").replace("_post", "").strip()
            role = "pre" if "_pre" in x else ("post" if "_post" in x else None)
            if role:
                pm.setdefault(base, {})[role] = x
        pairs = [(p, d["pre"], d["post"]) for p, d in sorted(pm.items()) if "pre" in d and "post" in d]
        pairs_by_unit[tag] = pairs
        score_by_unit[tag] = score
        continue
    mat, titles = read_sm_matrix(path)
    mat_log, decision = detect_scale(mat)
    mat_log, ca = collapse_probes(mat_log, pmap)
    score = module_z(mat_log, {k: v for k, v in SIG.items() if k != "IMMUNE_MEAN"})
    for name, genes in SIG.items():
        if name == "IMMUNE_MEAN":
            continue
        k = sum(g in mat_log.index for g in genes)
        coverage_rows.append(dict(series=tag, set=name, genes_present=k, genes_total=len(genes)))
    titles2, chars = series_meta(path)
    out = {t: {} for t in titles2}
    for arr in chars:
        for t, v in zip(titles2, arr):
            if ":" in v:
                k, val = v.split(":", 1)
                out[t][k.strip()] = val.strip()
    if tag == "GSE24742":
        units_here = ["GSE24742"]
        pinfo = {t: (re.match(r"RTX(\d+)", t).group(1), "pre" if "T0" in t else "post") for t in titles}
    elif tag == "GSE172188":
        units_here = ["GSE172188"]
        # Patient number is embedded in the sample title; use it directly
        # (the deposited 'patient' characteristic is inconsistent across rows).
        pinfo = {t: (re.search(r"patient\s+(\d+)", t).group(1), "pre" if "W0" in t else "post")
                 for t in titles}
    elif tag == "GSE45867":
        units_here = ["GSE45867_TCZ", "GSE45867_MTX"]
        pinfo = {}
        for t in titles:
            arm = "TCZ" if "Tocilizumab" in t else "MTX"
            n = re.search(r"repl (\d+)", t).group(1)
            pinfo[t] = (f"{arm}_{n}", "pre" if "prior to" in t else "post")
    for u in units_here:
        want_arm = u.split("_")[-1]
        sel = [t for t in titles if (pinfo[t][0].startswith(want_arm)
               if tag == "GSE45867" else True)]
        pmu = {}
        for t in sel:
            pmu.setdefault(pinfo[t][0], {})[pinfo[t][1]] = t
        pairs = [(p, d["pre"], d["post"]) for p, d in sorted(pmu.items()) if "pre" in d and "post" in d]
        pairs_by_unit[u] = pairs
        score_by_unit[u] = score
print("score matrices ready; coverage:", pd.DataFrame(coverage_rows).to_string(index=False))

# --------------------------------------------------------- patient deltas
deltas = {}
for u in UNITS:
    sc = score_by_unit[u]
    rows = {}
    for p, pre, post in pairs_by_unit[u]:
        if pre not in sc.index or post not in sc.index:
            continue
        rows[p] = sc.loc[post] - sc.loc[pre]
    deltas[u] = pd.DataFrame(rows).T
    deltas[u].index.name = "patient"

# --------------------------------------------------------- unit-level estimates
unit_rows = []
for u in UNITS:
    d = deltas[u]
    for c in ["LIT_HLADRhi_full", "LIT_HLADRhi_noMHCII", "LIT_CD34_MFAP5"]:
        st = paired_row(d[c].values)
        unit_rows.append(dict(unit=u, series=UNIT_SERIES[u], score=c, **st))
    # direct ΔHLA − ΔCD34, both definitions
    for label, a in [("full", "LIT_HLADRhi_full"), ("noMHCII", "LIT_HLADRhi_noMHCII")]:
        diff = (d[a] - d["LIT_CD34_MFAP5"]).dropna()
        st = paired_row(diff.values)
        unit_rows.append(dict(unit=u, series=UNIT_SERIES[u],
                              score=f"delta_{a}_minus_CD34", **st))
unit = pd.DataFrame(unit_rows)
unit.to_csv(RES / "v32_mhcii_unit_effects.csv", index=False)
unit.to_csv(TAB / "TableS5c_MHCII_direct_unit_effects.csv", index=False)
print("\n=== unit effects: no-MHCII score and direct difference ===")
print(unit[unit.score.isin(["LIT_HLADRhi_noMHCII", "delta_LIT_HLADRhi_noMHCII_minus_CD34"])]
      [["unit", "n", "mean", "se", "ci_lo", "ci_hi", "p"]].round(4).to_string(index=False))

# --------------------------------------------------------- REML+HK via metafor
meta = []
for c in ["LIT_HLADRhi_full", "LIT_HLADRhi_noMHCII", "LIT_CD34_MFAP5",
          "delta_LIT_HLADRhi_full_minus_CD34", "delta_LIT_HLADRhi_noMHCII_minus_CD34"]:
    for _, r in unit[unit.score == c].iterrows():
        if np.isfinite(r.se) and r.se > 0:
            meta.append(dict(analysis=f"6unit|{c}", study=r.unit, yi=r["mean"], vi=r.se ** 2))
    # five-series: combine the two GSE45867 arms by inverse variance
    sub = unit[(unit.score == c) & (~unit.unit.str.startswith("GSE45867"))]
    for _, r in sub.iterrows():
        if np.isfinite(r.se) and r.se > 0:
            meta.append(dict(analysis=f"5study|{c}", study=r.unit, yi=r["mean"], vi=r.se ** 2))
    arms = unit[(unit.score == c) & (unit.unit.str.startswith("GSE45867"))]
    if len(arms) == 2 and all(np.isfinite(arms.se)):
        w = 1 / arms.se.to_numpy() ** 2
        y = arms["mean"].to_numpy()
        mu, se = float((w * y).sum() / w.sum()), float(np.sqrt(1 / w.sum()))
        meta.append(dict(analysis=f"5study|{c}", study="GSE45867_combined", yi=mu, vi=se ** 2))
meta_in = pd.DataFrame(meta)
meta_in.to_csv(RES / "v32_mhcii_meta_input.csv", index=False)
rscript = MS / "code" / "ra_meta_v3.R"
proc = subprocess.run(["Rscript", str(rscript), str(RES / "v32_mhcii_meta_input.csv"),
                       str(RES / "v32_mhcii_meta_output.csv")], capture_output=True, text=True)
if proc.returncode != 0:
    raise RuntimeError(proc.stderr[-1500:])
mo = pd.read_csv(RES / "v32_mhcii_meta_output.csv")
mo.to_csv(TAB / "TableS5d_MHCII_direct_meta.csv", index=False)
print("\n=== REML+HK pooled ===")
print(mo[mo.method == "REML_HK"][["analysis", "k", "estimate", "ci_lo", "ci_hi", "p", "I2"]].round(4).to_string(index=False))
