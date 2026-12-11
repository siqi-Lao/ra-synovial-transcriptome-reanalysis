#!/usr/bin/env python3
"""
BIOINFO-001 Manuscript 1 (RA) - V3 pipeline.

Fixes relative to v2 (all recomputed from deposited inputs, nothing hard-coded):
  F1. Probe collapse is positional. v2 did ``mat.index = genes`` then
      ``mat.loc[keep]`` where ``keep`` held *gene names*, so every row with that
      gene label was re-selected: the index stayed duplicated and genes with many
      probes were weighted more than once. v3 selects one probe per gene by
      positional argmax of the row mean and asserts a unique gene index.
  F2. Platform scale is detected per series instead of blindly applying
      log2(x+1). GSE24742 is on the raw intensity scale; GSE172188 and GSE45867
      are already log2 (they contain negative values) and v2's extra log2(x+1)
      both compressed them and produced NaN for x < -1.
  F3. Random-effects meta-analysis is fitted with metafor: REML tau^2 with
      Hartung-Knapp (knha) as primary. v2 used the ordinary random-effects SE and
      only swapped the t critical value, which is not Hartung-Knapp.
  F4. Study-level sensitivity: the two GSE45867 arms are combined into one
      series-level estimate (five studies), in addition to the six-unit analysis.
  F5. Literature-derived fibroblast-state marker sets are handled as marker sets
      (not "validated signatures"), with leave-one-gene-out sensitivity and an
      explicit HLA-DRA/CD74 non-specificity check.
  F6. Everything downstream is recomputed: per-patient deltas, per-unit effects,
      subtype contrasts, subtype-to-subtype differences, response associations,
      heterogeneity, leave-one-unit-out.
"""
import gzip, json, re, ast, os, sys, subprocess, warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats as sps

MS = Path(__file__).resolve().parent.parent
P5 = MS.parent
ROOT = P5.parent
P2, P3, P4 = ROOT / "phase2", ROOT / "phase3", ROOT / "phase4"
INP = MS / "inputs"
STRICT = os.environ.get("RA_STRICT_INPUTS") == "1"


def inp(name, fallback=None):
    p = INP / name
    if not p.is_file():
        raise FileNotFoundError(f"Required local input missing: {p}")
    return p


RES = MS / "results" / "v3"
TAB = MS / "tables" / "v3"
FIG = MS / "figures" / "v3"
DAT = MS / "data"
for d in (RES, TAB, FIG, DAT):
    d.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------ signatures
fib_json = inp("inhouse_fibro_modules.json", None)
if fib_json is not None:
    INHOUSE_FIBRO = json.loads(fib_json.read_text())
else:
    raise FileNotFoundError("Missing local curated module definitions")
HALL = {}
for line in open(inp("hallmark_enrichr.txt", P3 / "data" / "hallmark_enrichr.txt"), errors="ignore"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2 and p[0].strip():
        HALL[p[0].strip()] = [g.strip() for g in p[1:] if g.strip()]

BASE_MODULES = dict(INHOUSE_FIBRO)
BASE_MODULES.update({
    "T_cell": ["CD3D", "CD3E", "CD2", "IL7R", "CD8A", "CD4", "FOXP3"],
    "B_cell_plasma": ["MS4A1", "CD79A", "CD79B", "CD19", "MZB1", "JCHAIN", "IGHG1", "IGKC"],
    "Myeloid": ["CD68", "CD163", "FCGR3A", "S100A8", "S100A9", "CD14", "IL1B"],
    "HLA_class_II": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"],
})
for hk in ["Epithelial Mesenchymal Transition", "Inflammatory Response",
           "Interferon Gamma Response", "Interferon Alpha Response",
           "TNF-alpha Signaling via NF-kB", "Angiogenesis", "Hypoxia"]:
    if hk in HALL:
        BASE_MODULES["HALL_" + hk.replace(" ", "_").replace("-", "")] = HALL[hk]

# Literature-derived fibroblast-state marker sets (NOT complete validated signatures).
# Every gene below is named explicitly in the cited article text; the complete
# cluster-defining gene lists were not recoverable, so these are marker sets.
LIT_SETS = {
    "LIT_HLADRhi_CXCL12": dict(
        genes=["CXCL12", "HLA-DRA", "CD74", "IL6"],
        state="HLA-DRhi / CXCL12+ sublining",
        source="Zhang 2019 Nat Immunol; Weinand 2024 Nat Commun (chromatin class SA-0)",
        doi="10.1038/s41590-019-0378-1; 10.1038/s41467-024-48620-7",
        caveat="HLA-DRA and CD74 are MHC-II genes expressed by myeloid cells and B cells as well"),
    "LIT_CD34_MFAP5": dict(
        genes=["CD34", "MFAP5", "PI16", "DPP4"],
        state="CD34+ / MFAP5+ sublining",
        source="Weinand 2024 Nat Commun",
        doi="10.1038/s41467-024-48620-7",
        caveat="none of the four genes is entirely fibroblast-exclusive"),
    "LIT_PRG4_lining": dict(
        genes=["PRG4", "CRTAC1", "MMP1", "MMP3"],
        state="PRG4+ lining",
        source="Weinand 2024 Nat Commun (chromatin class SA-1)",
        doi="10.1038/s41467-024-48620-7",
        caveat="MMP1/MMP3 are also induced in macrophages"),
    "LIT_DKK3_COMP": dict(
        genes=["COMP", "DKK3", "FMOD"],
        state="DKK3+ / COMP-high fibrogenic",
        source="Bhamidipati 2026 Nat Immunol",
        doi="10.1038/s41590-025-02386-2",
        caveat="three-gene subset of a larger figure-only score"),
    "LIT_POSTN_high": dict(
        genes=["POSTN", "COL1A1"],
        state="POSTN-high fibrogenic",
        source="Bhamidipati 2026 Nat Immunol",
        doi="10.1038/s41590-025-02386-2",
        caveat="POSTN and COL1A1 are pan-fibroblast/ECM genes, not state-specific"),
}
SIGNATURES = dict(BASE_MODULES)
for k, v in LIT_SETS.items():
    SIGNATURES[k] = v["genes"]

IMMUNE_MODULES = ["T_cell", "B_cell_plasma", "Myeloid", "HLA_class_II",
                  "HALL_Inflammatory_Response", "HALL_Interferon_Gamma_Response",
                  "HALL_TNFalpha_Signaling_via_NFkB"]
STROMA_COMPOSITE = ["Fibro_pathogenic_activated", "Fibro_fibrogenic_COMP",
                    "Fibro_structural_ECM", "HALL_Epithelial_Mesenchymal_Transition",
                    "HALL_Angiogenesis", "HALL_Hypoxia"]
FIBRO_MODULES = ["Fibro_pathogenic_activated", "Fibro_fibrogenic_COMP", "Fibro_structural_ECM"]
LIT_ORDER = list(LIT_SETS)

# ------------------------------------------------------------------ unit config
UNITS = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]
UNIT_INFO = {
    "GSE198520": dict(series="GSE198520", arm="anti-TNF", platform="RNA-seq",
                      treatment="anti-TNF (etanercept/certolizumab), 12 weeks"),
    "GSE97165": dict(series="GSE97165", arm="triple-DMARD", platform="RNA-seq",
                     treatment="MTX + SSZ + HCQ, 6 months"),
    "GSE24742": dict(series="GSE24742", arm="rituximab", platform="GPL570",
                     treatment="rituximab, 12 weeks"),
    "GSE172188": dict(series="GSE172188", arm="abatacept", platform="GPL570",
                      treatment="abatacept, 16 weeks"),
    "GSE45867_TCZ": dict(series="GSE45867", arm="tocilizumab", platform="GPL570",
                         treatment="tocilizumab, 12 weeks"),
    "GSE45867_MTX": dict(series="GSE45867", arm="methotrexate", platform="GPL570",
                         treatment="methotrexate, 12 weeks"),
}
SERIES_FILES = {
    "GSE198520": inp("GSE198520_series_matrix.txt.gz", P2 / "data" / "GSE198520_series_matrix.txt.gz"),
    "GSE97165": inp("GSE97165_series_matrix.txt.gz", P2 / "data" / "GSE97165_series_matrix.txt.gz"),
    "GSE24742": inp("GSE24742_series_matrix.txt.gz", P5 / "data" / "GSE24742_series_matrix.txt.gz"),
    "GSE172188": inp("GSE172188_series_matrix.txt.gz", P5 / "data" / "GSE172188_series_matrix.txt.gz"),
    "GSE45867": inp("GSE45867_series_matrix.txt.gz", P5 / "data" / "GSE45867_series_matrix.txt.gz"),
}

# ------------------------------------------------------------------ helpers
def read_counts(path):
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = [str(x).strip().strip('"') for x in df.index]
    df = df[~df.index.duplicated(keep="first")]
    return df.apply(pd.to_numeric, errors="coerce").fillna(0)


def log2cpm(df):
    tot = df.sum(0).replace(0, np.nan)
    return np.log2(df.div(tot, axis=1) * 1e6 + 1)


def series_meta(path):
    titles = None
    chars = []
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    return titles, chars


def char_lookup(titles, chars):
    out = {t: {} for t in titles}
    for arr in chars:
        for t, v in zip(titles, arr):
            if ":" in v:
                k, val = v.split(":", 1)
                out[t][k.strip()] = val.strip()
    return out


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
    """Return (matrix_in_log_space, decision_string)."""
    v = mat.to_numpy(dtype=float)
    mn, med, mx = np.nanmin(v), np.nanmedian(v), np.nanmax(v)
    if mn < 0 or (med < 5 and mx < 30):
        return mat, f"already log2 (min={mn:.2f}, median={med:.2f}, max={mx:.1f}); used as deposited"
    out = np.log2(mat.clip(lower=0) + 1)
    return out, (f"linear intensity (min={mn:.2f}, median={med:.2f}, max={mx:.1f}); "
                 f"log2(x+1) applied once")


def collapse_probes(mat, pmap):
    """One probe per gene: highest mean expression, selected positionally.

    Returns (matrix with a unique gene index, audit dict).
    """
    genes = pd.Series([pmap.get(p) for p in mat.index], index=np.arange(len(mat.index)))
    ok = genes.notna().to_numpy()
    m = mat.iloc[np.where(ok)[0]]
    g = genes.to_numpy()[ok]
    rowmean = m.mean(axis=1).to_numpy()
    order = np.argsort(-rowmean, kind="stable")
    seen, keep = set(), []
    for i in order:
        if g[i] not in seen:
            seen.add(g[i])
            keep.append(i)
    keep = np.array(sorted(keep))
    out = m.iloc[keep]
    out.index = g[keep]
    assert out.index.is_unique, "gene index is not unique after collapse"
    audit = dict(n_probe_rows_in=len(mat), n_probe_rows_mapped=int(ok.sum()),
                 n_unique_genes=int(out.shape[0]),
                 n_probes_discarded=int(ok.sum() - out.shape[0]),
                 max_probes_per_gene=int(pd.Series(g).value_counts().max()))
    return out, audit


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


def coverage(mat_log, sig):
    return {k: (sum(g in mat_log.index for g in v), len(v)) for k, v in sig.items()}


def eular(d0, d1):
    """EULAR DAS28 response categories (van Gestel 1996; EULAR definition).

    Good      : delta > 1.2 and achieved DAS28 <= 3.2
    Moderate  : (delta > 1.2 and DAS28 > 3.2) OR (0.6 < delta <= 1.2 and DAS28 <= 5.1)
    Poor      : delta <= 0.6 OR (0.6 < delta <= 1.2 and DAS28 > 5.1)

    v3.1 fix: the previous version returned "Poor" for delta > 1.2 with
    DAS28 > 3.2. Under EULAR that is a Moderate response, because the change
    exceeds 1.2 even though low disease activity was not reached.
    """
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


def eular_legacy(d0, d1):
    """Superseded v3 rule, retained only so the label audit can show the change."""
    if not (np.isfinite(d0) and np.isfinite(d1)):
        return "NA"
    dd = d0 - d1
    if dd > 1.2 and d1 <= 3.2:
        return "Good"
    if dd > 0.6 and dd <= 1.2 and d1 <= 5.1:
        return "Moderate"
    return "Poor"


def paired_row(delta):
    x = np.asarray(delta, dtype=float)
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


def hedges_g(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return dict(n1=n1, n2=n2, g=np.nan, se=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    p_welch=np.nan, p_mw=np.nan)
    s1, s2 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    d = (np.mean(a) - np.mean(b)) / sp if sp > 0 else np.nan
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    g = d * J
    se = np.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2 - 2)))
    p_w = float(sps.ttest_ind(a, b, equal_var=False).pvalue)
    p_mw = float(sps.mannwhitneyu(a, b, alternative="two-sided").pvalue)
    return dict(n1=n1, n2=n2, g=float(g), se=float(se),
                ci_lo=float(g - 1.96 * se), ci_hi=float(g + 1.96 * se),
                p_welch=p_w, p_mw=p_mw)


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


# ------------------------------------------------------------------ load series
audit = {"probe_collapse": {}, "scale": {}}
score_by_unit, pairs_by_unit, resp_by_unit, sample_sheets = {}, {}, {}, {}
coverage_rows = []

# RNA-seq
for tag in ["GSE198520", "GSE97165"]:
    c = read_counts(inp(f"{tag}_counts.txt.gz", P2 / "data" / f"{tag}_counts.txt.gz"))
    c.columns = [x.replace("_bx", "") for x in c.columns]
    titles, chars = series_meta(SERIES_FILES[tag])
    cl = char_lookup(titles, chars)
    status = {}
    for t, d in cl.items():
        for k in ("status", "response"):
            if k in d:
                status[t] = d[k]
    pm = {}
    for x in c.columns:
        base = x.replace("_pre", "").replace("_post", "").strip()
        role = "pre" if "_pre" in x else ("post" if "_post" in x else None)
        if role:
            pm.setdefault(base, {})[role] = x
    pairs = [(p, d["pre"], d["post"]) for p, d in sorted(pm.items()) if "pre" in d and "post" in d]
    pairs_by_unit[tag] = pairs
    resp_by_unit[tag] = {p: status.get(post, "NA") for p, _, post in pairs}
    cols = [x for _, a, b in pairs for x in (a, b)]
    lc = log2cpm(c[cols])
    sc = module_z(lc, SIGNATURES)
    score_by_unit[tag] = sc
    for m, (k, tot) in coverage(lc, SIGNATURES).items():
        coverage_rows.append(dict(unit=tag, module=m, genes_present=k, genes_in_set=tot,
                                  frac=k / tot))
    sample_sheets[tag] = pd.DataFrame([
        dict(unit=tag, series=tag, patient=p, pre=a, post=b,
             response=resp_by_unit[tag].get(p, "NA")) for p, a, b in pairs])
    _dep = {"GSE198520": "featureCounts gene counts (Subread 1.4.5, GRCh38.85)",
            "GSE97165": "RSEM expected counts (RSEM 1.2.14, hg19)"}[tag]
    _v = c.to_numpy(float)
    _lib = c.sum(axis=0).to_numpy()
    audit["scale"][tag] = (
        f"{_dep}; {100 * np.mean(np.isclose(_v, np.round(_v))):.1f}% of values integer; "
        f"library size {_lib.min() / 1e6:.2f}-{_lib.max() / 1e6:.2f} M per sample "
        f"(median {np.median(_lib) / 1e6:.2f} M); transformed to log2(CPM+1), no TMM, "
        f"no quantile normalisation, no gene filtering")

# GPL570
bm = pd.read_csv(inp("GPL570_biomart.tsv", P5 / "data" / "GPL570_biomart.tsv"), sep="\t", header=None,
                 names=["probe", "gene"], dtype=str, low_memory=False).dropna()
bm["probe"] = bm["probe"].astype(str)
bm = bm.sort_values("gene").groupby("probe", as_index=False).first()
pmap = dict(zip(bm.probe, bm.gene))

for tag in ["GSE24742", "GSE172188", "GSE45867"]:
    mat, titles = read_sm_matrix(SERIES_FILES[tag])
    mat_log, decision = detect_scale(mat)
    audit["scale"][tag] = decision
    mat2, ca = collapse_probes(mat_log, pmap)
    audit["probe_collapse"][tag] = ca
    score = module_z(mat2, SIGNATURES)
    for m, (k, tot) in coverage(mat2, SIGNATURES).items():
        coverage_rows.append(dict(unit=tag, module=m, genes_present=k, genes_in_set=tot,
                                  frac=k / tot))
    titles2, chars = series_meta(SERIES_FILES[tag])
    cl = char_lookup(titles2, chars)
    das = {}
    for t, d in cl.items():
        for k in ("das28crp w0", "das28crp w16", "disease activity score (das)-28crp"):
            if k in d:
                das[t] = d[k]
    info = {}
    if tag == "GSE24742":
        units_here = ["GSE24742"]
        for t in titles:
            pid = re.match(r"RTX(\d+)", t).group(1)
            info[t] = dict(pid=pid, time=("pre" if "T0" in t else "post"),
                           resp=cl[t].get("response", "NA"))
    elif tag == "GSE172188":
        units_here = ["GSE172188"]
        pat = {}
        for t in titles:
            pid = cl[t].get("patient", "NA")
            pat.setdefault(pid, {})
            for k in ("das28crp w0", "das28crp w16"):
                if k in cl[t]:
                    pat[pid][k] = cl[t][k]
        for t in titles:
            pid = cl[t].get("patient", "NA")
            d0 = pd.to_numeric(pat[pid].get("das28crp w0", np.nan), errors="coerce")
            d1 = pd.to_numeric(pat[pid].get("das28crp w16", np.nan), errors="coerce")
            info[t] = dict(pid=pid, time=("pre" if "W0" in t else "post"),
                           resp=eular(d0, d1))
    else:
        units_here = ["GSE45867_TCZ", "GSE45867_MTX"]
        for t in titles:
            arm = "TCZ" if "Tocilizumab" in t else "MTX"
            n = re.search(r"repl (\d+)", t).group(1)
            info[t] = dict(pid=f"{arm}_{n}", time=("pre" if "prior to" in t else "post"),
                           resp=float(das[t]) if t in das else np.nan, arm=arm)
    for u in units_here:
        if tag == "GSE45867":
            want = "MTX" if u.endswith("_MTX") else "TCZ"
            sel = [t for t in titles if info[t].get("arm") == want]
        else:
            sel = titles
        pmu = {}
        for t in sel:
            pmu.setdefault(info[t]["pid"], {})[info[t]["time"]] = t
        pairs = [(p, d["pre"], d["post"]) for p, d in sorted(pmu.items())
                 if "pre" in d and "post" in d]
        pairs_by_unit[u] = pairs
        if tag == "GSE45867":
            resp = {}
            for p, d in pmu.items():
                pre, post = d.get("pre"), d.get("post")
                if pre and post and np.isfinite(info[pre]["resp"]) and np.isfinite(info[post]["resp"]):
                    resp[p] = eular(info[pre]["resp"], info[post]["resp"])
            resp_by_unit[u] = resp
        else:
            resp_by_unit[u] = {p: info[d["post"]]["resp"] for p, d in pmu.items() if "post" in d}
        score_by_unit[u] = score
        sample_sheets[u] = pd.DataFrame([
            dict(unit=u, series=tag, patient=p, pre=a, post=b,
                 response=resp_by_unit[u].get(p, "NA")) for p, a, b in pairs])

# ------------------------------------------------------------------ patient deltas
delta_by_unit, delta_by_unit_lit = {}, {}
for u in UNITS:
    sc = score_by_unit[u]
    rows, rows_lit = {}, {}
    for p, pre, post in pairs_by_unit[u]:
        if pre not in sc.index or post not in sc.index:
            continue
        rows[p] = sc.loc[post] - sc.loc[pre]
        rows_lit[p] = rows[p]
    delta_by_unit[u] = pd.DataFrame(rows).T
    delta_by_unit[u].index.name = "patient"

for u in UNITS:
    delta_by_unit[u].to_csv(DAT / f"v3_patient_module_delta_{u}.csv")

# ------------------------------------------------------------------ module counts
module_counts = pd.DataFrame([
    dict(compartment="immune", n_modules=len(IMMUNE_MODULES), modules=";".join(IMMUNE_MODULES)),
    dict(compartment="stromal_composite", n_modules=len(STROMA_COMPOSITE),
         modules=";".join(STROMA_COMPOSITE)),
    dict(compartment="fibroblast_inhouse", n_modules=len(FIBRO_MODULES),
         modules=";".join(FIBRO_MODULES)),
    dict(compartment="literature_marker_sets", n_modules=len(LIT_SETS),
         modules=";".join(LIT_SETS)),
])
module_counts.to_csv(RES / "v3_module_counts.csv", index=False)
pd.DataFrame(coverage_rows).to_csv(RES / "v3_module_coverage.csv", index=False)

# ------------------------------------------------------------------ contrasts
CONTRASTS = {}
CONTRASTS["immune_vs_stromal_composite"] = ("immune", STROMA_COMPOSITE)
CONTRASTS["immune_vs_fibroblast"] = ("immune", FIBRO_MODULES)
for s in LIT_ORDER:
    CONTRASTS[f"immune_vs_{s}"] = ("immune", [s])

patient_contrast = {}
for cname, (_, rhs) in CONTRASTS.items():
    rows = {}
    for u in UNITS:
        d = delta_by_unit[u]
        if not all(m in d.columns for m in IMMUNE_MODULES):
            continue
        rhs_present = [m for m in rhs if m in d.columns]
        if not rhs_present:
            continue
        imm = d[IMMUNE_MODULES].mean(axis=1, skipna=True)
        st = d[rhs_present].mean(axis=1, skipna=True)
        rows[u] = (imm - st).dropna()
    patient_contrast[cname] = rows

# ------------------------------------------------------------------ meta input
META = []
def add_meta(analysis, units_rows):
    for u, s in units_rows.items():
        st = paired_row(s.values)
        if np.isfinite(st["se"]) and st["se"] > 0:
            META.append(dict(analysis=analysis, study=u, yi=st["mean"], vi=st["se"] ** 2))

for cname, rows in patient_contrast.items():
    add_meta(f"6unit|{cname}", rows)

# five-study sensitivity: combine the two GSE45867 arms into one series estimate
five = {}
for cname, rows in patient_contrast.items():
    comp = {}
    for u in rows:
        if u.startswith("GSE45867"):
            continue
        comp[u] = rows[u]
    arm_tcz = rows.get("GSE45867_TCZ")
    arm_mtx = rows.get("GSE45867_MTX")
    if arm_tcz is not None and arm_mtx is not None:
        a, b = paired_row(arm_tcz.values), paired_row(arm_mtx.values)
        w = np.array([1 / a["se"] ** 2, 1 / b["se"] ** 2])
        y = np.array([a["mean"], b["mean"]])
        mu = float((w * y).sum() / w.sum())
        se = float(np.sqrt(1 / w.sum()))
        # store as a pseudo-series with its combined precision
        comp["GSE45867_combined"] = pd.Series([mu] + [np.nan] * 0)  # placeholder
        five[cname] = (comp, dict(mean=mu, se=se))
    else:
        five[cname] = (comp, None)

for cname, (comp, comb) in five.items():
    for u, s in comp.items():
        if u == "GSE45867_combined":
            continue
        st = paired_row(s.values)
        if np.isfinite(st["se"]) and st["se"] > 0:
            META.append(dict(analysis=f"5study|{cname}", study=u, yi=st["mean"], vi=st["se"] ** 2))
    if comb:
        META.append(dict(analysis=f"5study|{cname}", study="GSE45867_combined",
                         yi=comb["mean"], vi=comb["se"] ** 2))

# leave-one-unit-out for the two primary contrasts
for cname in ["immune_vs_stromal_composite", "immune_vs_fibroblast"] + [f"immune_vs_{s}" for s in LIT_ORDER]:
    rows = patient_contrast[cname]
    for excl in rows:
        keep = {u: s for u, s in rows.items() if u != excl}
        add_meta(f"loco_excl_{excl}|{cname}", keep)

meta_in = pd.DataFrame(META)
meta_in.to_csv(RES / "v3_meta_input.csv", index=False)

rscript = MS / "code" / "ra_meta_v3.R"
proc = subprocess.run(["Rscript", str(rscript), str(RES / "v3_meta_input.csv"),
                       str(RES / "v3_meta_output.csv")],
                      capture_output=True, text=True)
print(proc.stdout[-500:], proc.stderr[-800:])
if proc.returncode != 0:
    raise RuntimeError(proc.stderr)
meta_out = pd.read_csv(RES / "v3_meta_output.csv")
meta_out["contrast"] = meta_out.analysis.str.split("|", regex=False).str[1]
meta_out["design"] = meta_out.analysis.str.split("|", regex=False).str[0]
meta_out.to_csv(RES / "v3_meta_all.csv", index=False)

primary = meta_out[meta_out.analysis.str.startswith("6unit|")].copy()
primary.to_csv(RES / "v3_meta_primary.csv", index=False)
five_out = meta_out[meta_out.analysis.str.startswith("5study|")].copy()
five_out.to_csv(RES / "v3_meta_5study.csv", index=False)
loco_out = meta_out[meta_out.analysis.str.startswith("loco_excl_")].copy()
loco_out.to_csv(RES / "v3_meta_loco.csv", index=False)

# ------------------------------------------------------------------ unit table
unit_rows = []
for cname, rows in patient_contrast.items():
    for u, s in rows.items():
        st = paired_row(s.values)
        unit_rows.append(dict(contrast=cname, unit=u, series=UNIT_INFO[u]["series"],
                              arm=UNIT_INFO[u]["arm"], **st))
unit_df = pd.DataFrame(unit_rows)
unit_df["p_bh"] = np.nan
for cname, idx in unit_df.groupby("contrast").groups.items():
    unit_df.loc[idx, "p_bh"] = bh(unit_df.loc[idx, "p"].values)
unit_df.to_csv(RES / "v3_unit_effects.csv", index=False)

# ------------------------------------------------------------------ subtype deltas
sd_rows, pair_rows = [], []
for s in LIT_ORDER:
    for u in UNITS:
        d = delta_by_unit[u]
        if s not in d.columns:
            continue
        st = paired_row(d[s].values)
        sd_rows.append(dict(marker_set=s, unit=u, series=UNIT_INFO[u]["series"],
                            arm=UNIT_INFO[u]["arm"], **st))
        for p, v in d[s].items():
            pair_rows.append(dict(marker_set=s, unit=u, patient=p, delta=v))
sub_delta = pd.DataFrame(sd_rows)
sub_delta.to_csv(RES / "v3_subtype_delta.csv", index=False)

# meta for subtype deltas
META2 = []
for s in LIT_ORDER:
    rows = {u: delta_by_unit[u][s].dropna() for u in UNITS if s in delta_by_unit[u].columns}
    for u, x in rows.items():
        st = paired_row(x.values)
        if np.isfinite(st["se"]) and st["se"] > 0:
            META2.append(dict(analysis=f"6unit|{s}", study=u, yi=st["mean"], vi=st["se"] ** 2))
pd.DataFrame(META2).to_csv(RES / "v3_subtype_meta_input.csv", index=False)
proc2 = subprocess.run(["Rscript", str(rscript), str(RES / "v3_subtype_meta_input.csv"),
                        str(RES / "v3_subtype_meta_output.csv")],
                       capture_output=True, text=True)
print(proc2.stdout[-300:], proc2.stderr[-500:])
if proc2.returncode != 0:
    raise RuntimeError(proc2.stderr)
sub_meta = pd.read_csv(RES / "v3_subtype_meta_output.csv")
sub_meta.to_csv(RES / "v3_subtype_meta.csv", index=False)

# ------------------------------------------------------------------ direct differences
DIFFS = [("LIT_HLADRhi_CXCL12", "LIT_CD34_MFAP5"),
         ("LIT_CD34_MFAP5", "LIT_PRG4_lining"),
         ("LIT_DKK3_COMP", "LIT_PRG4_lining"),
         ("LIT_HLADRhi_CXCL12", "LIT_DKK3_COMP")]
diff_rows, diff_pat = [], []
for a, b in DIFFS:
    for u in UNITS:
        d = delta_by_unit[u]
        if a not in d.columns or b not in d.columns:
            continue
        x = (d[a] - d[b]).dropna()
        st = paired_row(x.values)
        diff_rows.append(dict(contrast=f"{a}_minus_{b}", unit=u, **st))
        for p, v in x.items():
            diff_pat.append(dict(contrast=f"{a}_minus_{b}", unit=u, patient=p, value=v))
diff_df = pd.DataFrame(diff_rows)
diff_df["p_bh"] = np.nan
for cname, idx in diff_df.groupby("contrast").groups.items():
    diff_df.loc[idx, "p_bh"] = bh(diff_df.loc[idx, "p"].values)
diff_df.to_csv(RES / "v3_subtype_direct_differences.csv", index=False)

META3 = []
for a, b in DIFFS:
    rows = {}
    for u in UNITS:
        d = delta_by_unit[u]
        if a in d.columns and b in d.columns:
            rows[u] = (d[a] - d[b]).dropna()
    for u, x in rows.items():
        st = paired_row(x.values)
        if np.isfinite(st["se"]) and st["se"] > 0:
            META3.append(dict(analysis=f"6unit|{a}_minus_{b}", study=u, yi=st["mean"], vi=st["se"] ** 2))
pd.DataFrame(META3).to_csv(RES / "v3_diff_meta_input.csv", index=False)
proc3 = subprocess.run(["Rscript", str(rscript), str(RES / "v3_diff_meta_input.csv"),
                        str(RES / "v3_diff_meta_output.csv")],
                       capture_output=True, text=True)
print(proc3.stdout[-300:], proc3.stderr[-500:])
if proc3.returncode != 0:
    raise RuntimeError(proc3.stderr)
diff_meta = pd.read_csv(RES / "v3_diff_meta_output.csv")
diff_meta.to_csv(RES / "v3_diff_meta.csv", index=False)

# ------------------------------------------------------------------ response
RESP_UNITS = [u for u in UNITS if any(v not in ("NA", "nan", "") for v in resp_by_unit[u].values())]
resp_rows = []
estimability = []

for u in RESP_UNITS:
    d = delta_by_unit[u]
    lab = pd.Series(resp_by_unit[u])
    common = d.index.intersection(lab.index)
    if len(common) < 4:
        continue
    lab = lab.loc[common]
    if u == "GSE198520":
        isresp = lab.str.contains("Responder", case=False, na=False) & ~lab.str.contains("Non", case=False, na=False)
    elif u == "GSE24742":
        isresp = lab.str.contains("Good", case=False, na=False)
    else:
        isresp = lab.isin(["Good", "Moderate"])
    r = common[isresp.values]
    nr = common[~isresp.values]
    if len(r) < 2 or len(nr) < 2:
        estimability.append(dict(unit=u, n_labeled=int(len(common)), n_responder=int(len(r)),
                                 n_nonresponder=int(len(nr)), included=False,
                                 reason="fewer than 2 patients in a response group; between-group effect not estimable"))
        continue
    estimability.append(dict(unit=u, n_labeled=int(len(common)), n_responder=int(len(r)),
                             n_nonresponder=int(len(nr)), included=True, reason=""))
    for s in LIT_ORDER:
        if s not in d.columns:
            continue
        h = hedges_g(d.loc[r, s].values, d.loc[nr, s].values)
        resp_rows.append(dict(unit=u, marker_set=s, n_responder=len(r), n_nonresponder=len(nr), **h))
resp_df = pd.DataFrame(resp_rows)
if len(resp_df):
    resp_df["q_bh"] = np.nan
    for u, idx in resp_df.groupby("unit").groups.items():
        resp_df.loc[idx, "q_bh"] = bh(resp_df.loc[idx, "p_welch"].values)
    resp_df.to_csv(RES / "v3_subtype_response.csv", index=False)

# immune modules response (context)
resp_imm = []
for u in RESP_UNITS:
    d = delta_by_unit[u]
    lab = pd.Series(resp_by_unit[u])
    common = d.index.intersection(lab.index)
    lab = lab.loc[common]
    if u == "GSE198520":
        isresp = lab.str.contains("Responder", case=False, na=False) & ~lab.str.contains("Non", case=False, na=False)
    elif u == "GSE24742":
        isresp = lab.str.contains("Good", case=False, na=False)
    else:
        isresp = lab.isin(["Good", "Moderate"])
    r = common[isresp.values]; nr = common[~isresp.values]
    if len(r) < 2 or len(nr) < 2:
        continue
    for m in IMMUNE_MODULES + FIBRO_MODULES + LIT_ORDER:
        if m not in d.columns:
            continue
        h = hedges_g(d.loc[r, m].values, d.loc[nr, m].values)
        resp_imm.append(dict(unit=u, module=m, n_responder=len(r), n_nonresponder=len(nr), **h))
resp_imm_df = pd.DataFrame(resp_imm)
if len(resp_imm_df):
    resp_imm_df["q_bh"] = bh(resp_imm_df["p_welch"].values)
    resp_imm_df.to_csv(RES / "v3_module_response.csv", index=False)

pd.DataFrame(estimability).to_csv(RES / "v3_response_estimability.csv", index=False)

# ------------------------------------------------------------------ leave-one-gene-out
loo_rows = []

# gene-level matrices for leave-one-gene-out rescoring
GENE_MAT = {}
for tag in ["GSE198520", "GSE97165"]:
    c = read_counts(inp(f"{tag}_counts.txt.gz", P2 / "data" / f"{tag}_counts.txt.gz"))
    c.columns = [x.replace("_bx", "") for x in c.columns]
    cols = [x for _, a, b in pairs_by_unit[tag] for x in (a, b)]
    GENE_MAT[tag] = log2cpm(c[cols])
for tag in ["GSE24742", "GSE172188", "GSE45867"]:
    mat, _ = read_sm_matrix(SERIES_FILES[tag])
    ml, _ = detect_scale(mat)
    m2, _ = collapse_probes(ml, pmap)
    GENE_MAT[tag] = m2

unit_series = {u: UNIT_INFO[u]["series"] for u in UNITS}
gene_delta = {}
for u in UNITS:
    g = GENE_MAT[unit_series[u]]
    d = {}
    for p, pre, post in pairs_by_unit[u]:
        if pre in g.columns and post in g.columns:
            d[p] = g[post] - g[pre]
    gene_delta[u] = pd.DataFrame(d).T

for s in LIT_ORDER:
    genes = LIT_SETS[s]["genes"]
    for drop in [None] + genes:
        keep = [g for g in genes if g != drop]
        if len(keep) < 2:
            continue
        rows = {}
        for u in UNITS:
            deltas = gene_delta[u]
            # GENE_MAT is genes x samples; transpose to samples x genes here
            g = GENE_MAT[unit_series[u]].T
            present = [x for x in keep if x in g.columns]
            if len(present) < 2:
                continue
            sub = g[present]                      # samples x genes
            sd = sub.std(axis=0, ddof=1).replace(0, np.nan)
            z = sub.sub(sub.mean(axis=0), axis=1).div(sd, axis=1)   # per-gene z across samples
            score = z.mean(axis=1, skipna=True)   # per-sample score
            v = {}
            for p, pre, post in pairs_by_unit[u]:
                if pre in score.index and post in score.index:
                    v[p] = score[post] - score[pre]
            imm = delta_by_unit[u][IMMUNE_MODULES].mean(axis=1, skipna=True)
            common = pd.Index(list(v)).intersection(imm.index)
            if len(common) < 3:
                continue
            rows[u] = pd.Series(imm.loc[common].values - np.array([v[p] for p in common]),
                                index=common).dropna()
        vals = {u: paired_row(x.values) for u, x in rows.items()}
        y = np.array([vals[u]["mean"] for u in vals if np.isfinite(vals[u]["se"])])
        se = np.array([vals[u]["se"] for u in vals if np.isfinite(vals[u]["se"])])
        if len(y) >= 2:
            w = 1 / se ** 2
            mu = float((w * y).sum() / w.sum())
            loo_rows.append(dict(marker_set=s, dropped_gene=(drop or "none"),
                                 n_units=len(y), fe_estimate=mu,
                                 unit_min=float(y.min()), unit_max=float(y.max())))
loo_df = pd.DataFrame(loo_rows)
loo_df.to_csv(RES / "v3_leave_one_gene_out.csv", index=False)

# ------------------------------------------------------------------ specificity
spec_rows = []
for u in UNITS:
    d = delta_by_unit[u]
    if "LIT_HLADRhi_CXCL12" not in d.columns:
        continue
    imm = d[IMMUNE_MODULES].mean(axis=1, skipna=True)
    for s in LIT_ORDER:
        if s not in d.columns:
            continue
        common = imm.index.intersection(d[s].dropna().index)
        if len(common) < 4:
            continue
        rho, p = sps.spearmanr(imm.loc[common], d[s].loc[common])
        spec_rows.append(dict(unit=u, marker_set=s, rho_with_immune_delta=rho, p=p, n=len(common)))
spec_df = pd.DataFrame(spec_rows)
spec_df.to_csv(RES / "v3_marker_specificity.csv", index=False)

# HLA-DRA/CD74 excluded variant of the HLA-DRhi set
hla_rows = []
for u in UNITS:
    g = GENE_MAT[unit_series[u]].T  # samples x genes
    keep = [x for x in ["CXCL12", "IL6"] if x in g.columns]
    sub = g[keep]                            # samples x genes
    z = sub.sub(sub.mean(axis=0), axis=1).div(
        sub.std(axis=0, ddof=1).replace(0, np.nan), axis=1)
    score = z.mean(axis=1, skipna=True)
    v = {}
    for p, pre, post in pairs_by_unit[u]:
        if pre in score.index and post in score.index:
            v[p] = score[post] - score[pre]
    hla_rows.append(dict(unit=u, **paired_row(np.array(list(v.values())))))
pd.DataFrame(hla_rows).to_csv(RES / "v3_HLADRhi_no_MHCII_delta.csv", index=False)

# ------------------------------------------------------------------ accounting
acc_rows = []
for u in UNITS:
    n_pair = len(pairs_by_unit[u])
    acc_rows.append(dict(unit=u, series=UNIT_INFO[u]["series"], arm=UNIT_INFO[u]["arm"],
                         platform=UNIT_INFO[u]["platform"],
                         downloaded_samples_series=len(series_meta(SERIES_FILES[UNIT_INFO[u]["series"]])[0]),
                         samples_in_analysis=2 * n_pair,
                         independent_patients=n_pair,
                         pre_post_pairs=n_pair))
acc = pd.DataFrame(acc_rows)
acc.to_csv(RES / "v3_sample_accounting.csv", index=False)

acc_json = dict(
    n_series=len(set(UNIT_INFO[u]["series"] for u in UNITS)),
    n_units=len(UNITS),
    total_downloaded=int(acc.downloaded_samples_series.sum()),
    total_samples_in_analysis=int(acc.samples_in_analysis.sum()),
    total_independent_patients=int(acc.independent_patients.sum()),
    note=("Downloaded counts are series-level, so GSE45867's 40 samples appear twice "
          "(once per arm). Independent patients = paired patients; GSE45867 patient IDs "
          "are arm-qualified."),
    per_unit=acc.to_dict(orient="records"))
(RES / "v3_sample_accounting.json").write_text(json.dumps(acc_json, indent=2))

# ------------------------------------------------------------------ audit json
audit["series"] = {k: "inputs/" + v.name for k, v in SERIES_FILES.items()}
audit["gene_index_unique_after_collapse"] = True
audit["rna_seq_input"] = ("GSE198520 and GSE97165: deposited count-like matrices "
                          "(integer-valued for ~88% of entries, library sizes 2.7-3.5e7) "
                          "converted once to log2(CPM+1)")
audit["meta_engine"] = "metafor 4.x: REML + Hartung-Knapp (primary); DL + HK; DL + t; FE"
(RES / "v3_preprocessing_audit.json").write_text(json.dumps(audit, indent=2, default=str))

print("done")
