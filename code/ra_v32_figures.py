#!/usr/bin/env python3
"""RA v3.2 — redraw SFig3 (decoupling) from the FIXED v32 tables.

Part A2: panel (a) must show all six units including TCZ and triple DMARD;
panel (c) response groups use the primary 3/9 GSE24742 grouping.
Only presentation is changed; every statistic is read from the v32 result tables.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MS = Path(__file__).resolve().parent.parent
RES = MS / "results" / "v32"
OUT = MS / "figures" / "v32"
OUT.mkdir(parents=True, exist_ok=True)

C_IMM = "#2C7FB8"
C_FIB = "#D35400"
UNIT_LABEL = {
    "GSE198520": "anti-TNF\n(46)",
    "GSE97165": "triple DMARD\n(19)",
    "GSE24742": "rituximab\n(12)",
    "GSE172188": "abatacept\n(10)",
    "GSE45867_TCZ": "tocilizumab\n(12)",
    "GSE45867_MTX": "methotrexate\n(8)",
}
ORDER = ["GSE198520", "GSE97165", "GSE24742", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"]


def save(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


dec = pd.read_csv(RES / "v32_decoupling_index.csv")
assoc = pd.read_csv(RES / "v32_decoupling_association.csv")

fig, axes = plt.subplots(1, 3, figsize=(8.0, 2.5))
ax = axes[0]
m = assoc[assoc.test == "mean decoupling index"].set_index("unit").loc[ORDER]
y = np.arange(len(m))[::-1]
se = dec.groupby("unit").decoupling_index.apply(lambda x: x.std(ddof=1) / np.sqrt(len(x)))
for yy, (u, r) in zip(y, m.iterrows()):
    lo, hi = r["stat"] - 1.96 * se[u], r["stat"] + 1.96 * se[u]
    ax.plot([lo, hi], [yy, yy], color=C_IMM, lw=1.2)
    ax.plot(r["stat"], yy, "o", ms=3.8, color=C_IMM)
ax.axvline(0, color="0.6", lw=0.8, ls="--")
ax.set_yticks(y)
ax.set_yticklabels([UNIT_LABEL[u].replace("\n", " ") for u in m.index], fontsize=6.4)
ax.set_xlabel("Decoupling index, mean (95% CI)", fontsize=7)
ax.set_title("a  All six units included", fontsize=7.4, loc="left")

ax = axes[1]
for u, mk in zip(["GSE198520", "GSE172188", "GSE45867_TCZ", "GSE45867_MTX"],
                 ["o", "s", "^", "v"]):
    g = dec[(dec.unit == u)].dropna(subset=["das_delta"])
    if not len(g):
        continue
    ax.plot(g.das_delta, g.decoupling_index, mk, ms=3.2, alpha=0.85,
            label=UNIT_LABEL[u].split("\n")[0])
ax.axhline(0, color="0.6", lw=0.8, ls="--")
ax.axvline(0, color="0.6", lw=0.8, ls="--")
ax.set_xlabel("ΔDAS28 (pre − post)", fontsize=7)
ax.set_ylabel("Decoupling index", fontsize=7)
ax.set_title("b  No clinical association (BH q ≥ 0.25)", fontsize=7.4, loc="left")
ax.set_ylim(-2.35, 1.95)
ax.legend(fontsize=5.0, frameon=False, loc="upper left", ncol=2,
          handletextpad=0.4, columnspacing=0.8)

ax = axes[2]
gg = assoc[assoc.test.str.startswith("responder")].dropna(subset=["stat"])
gg = gg.set_index("unit").loc[[u for u in ORDER if u in set(gg.unit)]].reset_index()
y = np.arange(len(gg))[::-1]
for yy, (_, r) in zip(y, gg.iterrows()):
    ax.plot([r.ci_lo, r.ci_hi], [yy, yy], color=C_FIB, lw=1.1)
    ax.plot(r["stat"], yy, "o", ms=3.4, color=C_FIB)
ax.axvline(0, color="0.6", lw=0.8, ls="--")
ax.set_yticks(y)
ax.set_yticklabels([f"{UNIT_LABEL[r.unit].split(chr(10))[0]} ({int(r.n_responder)}/{int(r.n_nonresponder)})"
                    for _, r in gg.iterrows()], fontsize=6.4)
ax.set_xlabel("Responder − non-responder (Hedges g)", fontsize=7)
ax.set_title("c  GSE24742 = 3/9 primary", fontsize=7.4, loc="left")
fig.tight_layout(w_pad=2.4)
save(fig, "SFig3_decoupling_index_v32")
print("wrote SFig3_decoupling_index_v32.{png,pdf,svg}; panel a units:", list(m.index))
