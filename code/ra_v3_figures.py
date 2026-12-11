#!/usr/bin/env python3
"""RA manuscript V3 figures. All panels are drawn from the real CSVs in results/v3."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

MS = Path(__file__).resolve().parent.parent
RES = MS / "results" / "v3"
FIG = MS / "figures" / "v3"
if not FIG.exists():
    FIG.mkdir(parents=True)

plt.rcParams.update({
    "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "figure.dpi": 300, "savefig.bbox": "tight",
    "font.family": "DejaVu Sans",
})
C_IMM = "#B03A2E"
C_FIB = "#1F618D"
C_META = "#111111"
C_ALT = "#7F8C8D"

UNIT_LABEL = {
    "GSE198520": "anti-TNF\n(GSE198520)",
    "GSE97165": "triple DMARD\n(GSE97165)",
    "GSE24742": "rituximab\n(GSE24742)",
    "GSE172188": "abatacept\n(GSE172188)",
    "GSE45867_TCZ": "tocilizumab\n(GSE45867)",
    "GSE45867_MTX": "methotrexate\n(GSE45867)",
}


def forest(ax, rows, pooled, xlabel, title=None, xlim=None):
    y = np.arange(len(rows))[::-1]
    for yy, r in zip(y, rows):
        ax.plot([r["ci_lo"], r["ci_hi"]], [yy, yy], color=C_FIB, lw=1.2)
        ax.plot(r["mean"], yy, "o", ms=4, color=C_FIB)
    labels = [r["label"] for r in rows]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7)
    ax.axvline(0, color="0.6", lw=0.8, ls="--")
    if xlim:
        ax.set_xlim(*xlim)
    # pooled
    y0 = min(y) - 1.1
    ax.plot([pooled["ci_lo"], pooled["ci_hi"]], [y0, y0], color=C_META, lw=1.8)
    ax.plot(pooled["estimate"], y0, "D", ms=5, color=C_META)
    ax.set_yticks(list(y) + [y0])
    ax.set_yticklabels(labels + ["Pooled (REML, HK)"], fontsize=7)
    ax.set_ylim(y0 - 1.0, max(y) + 0.8)
    ax.set_xlabel(xlabel, fontsize=7.5)
    if title:
        ax.set_title(title, fontsize=8, loc="left", pad=6)


def save(fig, name):
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)


# ------------------------------------------------------------------ Fig 1
meta = pd.read_csv(RES / "v3_meta_primary.csv")
unit = pd.read_csv(RES / "v3_unit_effects.csv")

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=False)
for ax, cname, ttl in [
        (axes[0], "immune_vs_stromal_composite",
         "a  Immune programme − stromal composite"),
        (axes[1], "immune_vs_fibroblast",
         "b  Immune programme − fibroblast modules")]:
    u = unit[unit.contrast == cname].copy()
    u["label"] = u.unit.map(UNIT_LABEL)
    rows = [dict(label=r.label, mean=r["mean"], ci_lo=r.ci_lo, ci_hi=r.ci_hi)
            for _, r in u.iterrows()]
    for ax_ in [ax]:
        ax_.axvline(0, color="0.6", lw=0.8, ls="--")
    pool = meta[(meta.contrast == cname) & (meta.method == "REML_HK")].iloc[0]
    forest(ax, rows, pool, r"$\Delta$immune − $\Delta$stroma (z units)", ttl,
           xlim=(-1.9, 0.6))
    ax.text(0.02, 0.03, f"k = {int(pool.k)} units; p = {pool.p:.3f}",
            transform=ax.transAxes, fontsize=6.5, color=C_META)
fig.tight_layout()
save(fig, "Fig1_immune_vs_stroma_forest")

# ------------------------------------------------------------------ Fig 2
sub_meta = pd.read_csv(RES / "v3_subtype_meta.csv")
sub_delta = pd.read_csv(RES / "v3_subtype_delta.csv")
SET_LABEL = {
    "LIT_HLADRhi_CXCL12": "HLA-DRhi / CXCL12+",
    "LIT_CD34_MFAP5": "CD34+ / MFAP5+",
    "LIT_PRG4_lining": "PRG4+ lining",
    "LIT_DKK3_COMP": "DKK3+ / COMP-high",
    "LIT_POSTN_high": "POSTN-high",
}
order = ["LIT_HLADRhi_CXCL12", "LIT_PRG4_lining", "LIT_DKK3_COMP",
         "LIT_CD34_MFAP5", "LIT_POSTN_high"]
units = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]

fig, (ax, axp) = plt.subplots(2, 1, figsize=(7.2, 3.6), sharex=True,
                              gridspec_kw=dict(height_ratios=[3.0, 1.0], hspace=0.08))
for i, s in enumerate(order):
    for j, u in enumerate(units):
        r = sub_delta[(sub_delta.marker_set == s) & (sub_delta.unit == u)]
        if not len(r):
            continue
        r = r.iloc[0]
        x = i + (j - 2.5) * 0.11
        ax.plot([x, x], [r.ci_lo, r.ci_hi], color="0.6", lw=0.9)
        ax.plot(x, r["mean"], "o", ms=3.4,
                color=("#B03A2E" if r["mean"] < 0 else "#1F618D"))
    m = sub_meta[(sub_meta.analysis == f"6unit|{s}") & (sub_meta.method == "REML_HK")].iloc[0]
    axp.plot([m.ci_lo, m.ci_hi], [0, 0], color="0.25", lw=1.4)
    axp.plot(m.estimate, 0, "D", ms=4.5, color=C_META)
ax.axhline(0, color="0.6", lw=0.8, ls="--")
axp.axhline(0, color="0.6", lw=0.8, ls="--")
axp.set_yticks([0])
axp.set_yticklabels(["Pooled\n(REML, HK)"], fontsize=6.6)
axp.set_xlabel("Within-patient change, post − pre (gene-set z units)", fontsize=7.5)
ax.set_ylabel("Within-patient change\n(post − pre, z units)", fontsize=7.5)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([SET_LABEL[s] for s in order], fontsize=7)
axp.set_xticks(range(len(order)))
axp.set_xticklabels([SET_LABEL[s] for s in order], fontsize=7)
for i, s in enumerate(order):
    m = sub_meta[(sub_meta.analysis == f"6unit|{s}") & (sub_meta.method == "REML_HK")].iloc[0]
    axp.annotate(f"{m.estimate:+.2f} (p={m.p:.3f})", xy=(i, 0), xytext=(0, 9),
                 textcoords="offset points", ha="center", fontsize=6.2)
ax.set_title("Fibroblast-state marker sets respond differently to the same therapies",
             fontsize=8, loc="left")
ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylim(-1.5, 2.0)
ax.legend(handles=[
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#B03A2E", ms=4, label="decline"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#1F618D", ms=4, label="increase")],
    fontsize=6, frameon=False, loc="upper left", ncol=2)
fig.tight_layout()
save(fig, "Fig2_subtype_delta_heterogeneity")

# ------------------------------------------------------------------ Fig 3
diff = pd.read_csv(RES / "v3_subtype_direct_differences.csv")
dmeta = pd.read_csv(RES / "v3_diff_meta.csv")
pairs = ["LIT_HLADRhi_CXCL12_minus_LIT_CD34_MFAP5",
         "LIT_CD34_MFAP5_minus_LIT_PRG4_lining",
         "LIT_DKK3_COMP_minus_LIT_PRG4_lining"]
fig, axes = plt.subplots(1, len(pairs), figsize=(7.6, 2.8), sharey=True)
fig.subplots_adjust(wspace=0.38)
for ax, pr in zip(axes, pairs):
    d = diff[diff.contrast == pr]
    rows = [dict(label=UNIT_LABEL[r.unit].split("\n")[0],
                 mean=r["mean"], ci_lo=r.ci_lo, ci_hi=r.ci_hi) for _, r in d.iterrows()]
    m = dmeta[(dmeta.analysis == f"6unit|{pr}") & (dmeta.method == "REML_HK")].iloc[0]
    forest(ax, rows, m, "Difference in Δ (z units)", None, xlim=(-2.2, 2.4))
    a, b = pr.split("_minus_")
    ax.set_title(f"{SET_LABEL.get(a, a)}\n− {SET_LABEL.get(b, b)}", fontsize=7.2, loc="left")
fig.suptitle("Within-patient differences between fibroblast-state programmes", fontsize=8, x=0.02, ha="left")
fig.tight_layout()
save(fig, "Fig3_subtype_direct_differences")

# ------------------------------------------------------------------ Fig 4 (LOO-gene)
loo = pd.read_csv(RES / "v3_leave_one_gene_out.csv")
fig, ax = plt.subplots(figsize=(6.4, 2.6))
sets = [s for s in order if (loo.marker_set == s).any()]
for i, s in enumerate(sets):
    g = loo[loo.marker_set == s].copy()
    base = g[g.dropped_gene == "none"].fe_estimate.iloc[0]
    g = g[g.dropped_gene != "none"]
    xs = np.linspace(i - 0.22, i + 0.22, len(g))
    ax.plot([i - 0.3, i + 0.3], [base, base], color=C_META, lw=2)
    ax.plot(xs, g.fe_estimate, "o", ms=4, color=C_FIB)
ax.axhline(0, color="0.6", lw=0.8, ls="--")
ax.set_xticks(range(len(sets)))
ax.set_xticklabels([SET_LABEL[s] for s in sets], fontsize=7)
ax.set_ylabel("Fixed-effect contrast after\ndropping one gene", fontsize=7.5)
ax.set_title("Leave-one-gene-out sensitivity of the immune-vs-marker-set contrast",
             fontsize=8, loc="left")
fig.tight_layout()
save(fig, "Fig4_leave_one_gene_out")

# ------------------------------------------------------------------ Fig 5 (response)
resp = pd.read_csv(RES / "v3_subtype_response.csv")
units_r = [u for u in ["GSE198520", "GSE24742", "GSE172188", "GSE45867_MTX", "GSE45867_TCZ"]
           if u in set(resp.unit)]
fig, ax = plt.subplots(figsize=(6.8, 2.9))
MKS = ["o", "s", "^", "v", "D"]
MKL = {"GSE198520": "anti-TNF", "GSE45867_TCZ": "tocilizumab",
       "GSE45867_MTX": "methotrexate", "GSE24742": "rituximab",
       "GSE172188": "abatacept"}
for i, s in enumerate(order):
    for j, u in enumerate(units_r):
        r = resp[(resp.marker_set == s) & (resp.unit == u)]
        if not len(r):
            continue
        r = r.iloc[0]
        x = i + (j - 2) * 0.13
        ax.plot([x, x], [r.ci_lo, r.ci_hi], color="0.6", lw=0.9)
        col = "#B03A2E" if r.g < 0 else "#1F618D"
        filled = r.q_bh < 0.05
        ax.plot(x, r.g, MKS[j], ms=4.4, color=col,
                markerfacecolor=(col if filled else "white"),
                markeredgecolor=col, markeredgewidth=1.0)
ax.axhline(0, color="0.6", lw=0.8, ls="--")
ax.set_xticks(range(len(order)))
ax.set_xticklabels([SET_LABEL[s] for s in order], fontsize=7)
ax.set_ylabel("Responder − non-responder\n(Hedges g)", fontsize=7.5)
ax.set_title("Clinical-response associations are exploratory and cohort-specific",
             fontsize=8, loc="left")
fig.text(0.01, -0.16,
         "tocilizumab omitted: after the EULAR rule correction 11 of 12 patients are responders, so the between-group effect is not estimable.",
         ha="left", va="top", fontsize=5.6, color="0.35")
leg1 = ax.legend(handles=[
    Line2D([0], [0], marker="o", color="w", markerfacecolor="0.2", ms=5, label="BH q < 0.05"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="white",
           markeredgecolor="0.2", ms=5, label="not significant")],
    fontsize=6, frameon=False, loc="upper right", title="fill", title_fontsize=6)
ax.add_artist(leg1)
ax.legend(handles=[Line2D([0], [0], marker=MKS[j], color="0.3", ls="none", ms=4,
                          label=MKL[u]) for j, u in enumerate(units_r)],
          fontsize=5.8, frameon=False, loc="lower right", ncol=2,
          title="marker shape = unit", title_fontsize=5.8)
fig.tight_layout()
save(fig, "Fig5_response_associations")

# ------------------------------------------------------------------ SFig 1
loco = pd.read_csv(RES / "v3_meta_loco.csv")
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.4), sharey=True)
for ax, cname, ttl in [(axes[0], "immune_vs_stromal_composite", "stromal composite"),
                       (axes[1], "immune_vs_fibroblast", "fibroblast modules")]:
    l = loco[(loco.contrast == cname) & (loco.method == "REML_HK")].copy()
    l["label"] = l.analysis.str.replace("loco_excl_", "", regex=False)
    rows = [dict(label=(UNIT_LABEL.get(r.label, r.label).replace("\n", " ") if r.label != "none"
                        else "all units"), mean=r.estimate, ci_lo=r.ci_lo, ci_hi=r.ci_hi)
            for _, r in l.iterrows()]
    ax.axvline(0, color="0.6", lw=0.8, ls="--")
    y = np.arange(len(rows))[::-1]
    for yy, r in zip(y, rows):
        ax.plot([r["ci_lo"], r["ci_hi"]], [yy, yy], color=C_ALT, lw=1.1)
        ax.plot(r["mean"], yy, "o", ms=3.6, color=C_ALT)
    ax.set_yticks(y)
    ax.set_yticklabels([r["label"] for r in rows], fontsize=6.5)
    ax.set_xlabel("Pooled estimate (z units)", fontsize=7)
    ax.set_title(ttl, fontsize=7.5, loc="left")
fig.suptitle("Leave-one-treatment-unit-out meta-analysis", fontsize=8, x=0.02, ha="left")
fig.tight_layout()
save(fig, "SFig1_leave_one_unit_out")

# ------------------------------------------------------------------ SFig 2
spec = pd.read_csv(RES / "v3_marker_specificity.csv")
hla = pd.read_csv(RES / "v3_HLADRhi_no_MHCII_delta.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.5))
ax = axes[0]
for s in order:
    g = spec[spec.marker_set == s]
    ax.plot(np.arange(len(g)), g.rho_with_immune_delta, "o-", ms=3, lw=0.9,
            label=SET_LABEL[s])
ax.axhline(0, color="0.6", lw=0.8, ls="--")
ax.set_xticks(range(len(units)))
ax.set_xticklabels([UNIT_LABEL[u].split("\n")[0] for u in units], rotation=40,
                   ha="right", fontsize=6)
ax.set_ylabel("Spearman ρ with immune Δ", fontsize=7)
ax.set_title("a  Co-variation with the immune programme", fontsize=7.5, loc="left")
ax.legend(fontsize=5.4, frameon=False, ncol=2)

ax = axes[1]
x = np.arange(len(hla))
ax.bar(x - 0.18, hla["mean"], 0.36, color=C_FIB, label="CXCL12+IL6 only")
h = pd.read_csv(RES / "v3_subtype_delta.csv")
h = h[h.marker_set == "LIT_HLADRhi_CXCL12"].set_index("unit").loc[hla.unit]
ax.bar(x + 0.18, h["mean"], 0.36, color=C_IMM, label="CXCL12+HLA-DRA+CD74+IL6")
ax.axhline(0, color="0.4", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels([UNIT_LABEL[u].split("\n")[0] for u in hla.unit], rotation=40,
                   ha="right", fontsize=6)
ax.set_ylabel("Δ (post − pre, z units)", fontsize=7)
ax.set_title("b  Effect of removing the MHC-II genes", fontsize=7.5, loc="left")
ax.legend(fontsize=5.6, frameon=False)
fig.tight_layout()
save(fig, "SFig2_marker_specificity")

print("Aggregate figures written to", FIG)
