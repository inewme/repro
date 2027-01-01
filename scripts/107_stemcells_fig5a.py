"""STEM CELLS Fig. 5a: human PFC myeloid atlas (re-rendered with print-legible fonts).

Data/statistics unchanged from the round-2 version:
  - donor-level n are unique donors with >=20 cells per type (H 90, M 283, R 23);
  - within-cohort Spearman rho/p shown for all three cohorts;
  - panel C uses 'cell type | cohort' labels.

Revision: legends for panels A/B moved below the x-axis (outside the scatter
axes) and set 20% smaller (5.5 pt) so they no longer obscure data points.
Output: figures/fig_human_pfc_myeloid_aging.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

m = pd.read_csv(rf"{RES}\cxg_myeloid_cellmeta.csv.gz")
ct = m.groupby(["donor_id", "cell_type"]).size().reset_index(name="n")
mv = m.merge(ct[ct.n >= 20], on=["donor_id", "cell_type"], how="inner")
don = (mv.groupby(["donor_id", "cell_type"], as_index=False)
       .agg(age=("age", "first"), Source=("Source", "first"), score=("score", "mean")))
da = (don.groupby(["donor_id", "Source"], as_index=False)
      .agg(age=("age", "first"), score=("score", "mean")))


def fmt_p(p):
    if p >= 0.001:
        return f"{p:.2f}"
    mant, exp = f"{p:.1e}".split("e-")
    return f"{mant}e-{int(exp)}"


plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.0,
    "axes.labelsize": 8.0,
    "axes.titlesize": 8.0,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "legend.fontsize": 5.5,
    "axes.linewidth": 0.8,
})

fig = plt.figure(figsize=(6.45, 2.82), dpi=240)
# Explicit panel rectangles (inches -> figure fractions): A/B scatter frames
# enlarged ~20% and all three panels share the same top/bottom baseline.
W, H = 6.45, 2.82
axA = fig.add_axes([0.50 / W, 0.625 / H, 1.69 / W, 1.75 / H])
axB = fig.add_axes([2.75 / W, 0.625 / H, 1.69 / W, 1.75 / H])
axC = fig.add_axes([5.18 / W, 0.625 / H, 1.21 / W, 1.75 / H])
legA = fig.add_axes([0.50 / W, 0.035 / H, 1.69 / W, 0.36 / H]); legA.axis("off")
legB = fig.add_axes([2.75 / W, 0.035 / H, 1.69 / W, 0.36 / H]); legB.axis("off")
cmap = {"H": "#3b7bb8", "M": "#c0392b", "R": "#e0973f"}

# A: all myeloid cells pooled, one point per unique donor
for src, c in cmap.items():
    g = da[da["Source"] == src]
    r, p = spearmanr(g["score"], g["age"])
    axA.scatter(g["age"], g["score"], s=10, alpha=0.62, color=c, lw=0,
                label=f"{src} (n={len(g)}): \u03c1={r:.2f}, p={fmt_p(p)}")
axA.set_xlabel("Donor age (years)")
axA.set_ylabel("Mouse aging signature\n(donor mean)")
axA.set_title("A  All myeloid cells\n    (donor level)", loc="left",
              fontweight="bold")
axA.spines[["top", "right"]].set_visible(False)
h, l = axA.get_legend_handles_labels()
legA.legend(h, l, loc="center", frameon=True, framealpha=1.0,
            borderpad=0.3, labelspacing=0.35, handletextpad=0.35,
            handlelength=0.8, borderaxespad=0.0, fancybox=False,
            edgecolor="#bbbbbb")

# B: microglia only, per cohort
mi = don[don["cell_type"] == "microglial cell"]
for src, c in cmap.items():
    g = mi[mi["Source"] == src]
    r, p = spearmanr(g["score"], g["age"])
    axB.scatter(g["age"], g["score"], s=10, alpha=0.62, color=c, lw=0,
                label=f"{src} (n={len(g)}): \u03c1={r:.2f}, p={fmt_p(p)}")
    if len(g) > 3:
        coef = np.polyfit(g["age"], g["score"], 1)
        xs = np.linspace(g["age"].min(), g["age"].max(), 50)
        axB.plot(xs, np.polyval(coef, xs), color=c, lw=1.0, ls="--", alpha=0.8)
axB.set_xlabel("Donor age (years)")
axB.set_ylabel("Signature score")
axB.set_title("B  Microglia by cohort\n    (signal driven by M)", loc="left",
              fontweight="bold")
axB.spines[["top", "right"]].set_visible(False)
h, l = axB.get_legend_handles_labels()
legB.legend(h, l, loc="center", frameon=True, framealpha=1.0,
            borderpad=0.3, labelspacing=0.35, handletextpad=0.35,
            handlelength=0.8, borderaxespad=0.0, fancybox=False,
            edgecolor="#bbbbbb")

# C: per type x cohort bars
dfr = pd.read_csv(rf"{RES}\gse291605human_pfc_myeloid_aging.csv")
d2 = dfr.dropna(subset=["donor_rho"]).sort_values(["cell_type", "Source"])
y = np.arange(len(d2))
axC.barh(y, d2["donor_rho"], color=[cmap.get(s, "#999") for s in d2["Source"]])
labels = [f"{('microglia' if a == 'microglial cell' else 'PVM')} | {s}\n(n={int(n)})"
          for a, s, n in zip(d2["cell_type"], d2["Source"], d2["n_donors"])]
axC.set_yticks(y, labels, fontsize=6.5)
for _lbl in axC.get_yticklabels():
    _lbl.set_linespacing(1.0)
axC.axvline(0, color="k", lw=0.7)
axC.set_xlabel("Donor-level Spearman \u03c1")
axC.set_title("C  Type \u00d7 cohort\n    (n donors)", loc="left",
              fontweight="bold")
axC.spines[["top", "right"]].set_visible(False)

fig.savefig(rf"{FIG}\fig_human_pfc_myeloid_aging.png", bbox_inches="tight",
            pad_inches=0.03)
print("saved", rf"{FIG}\fig_human_pfc_myeloid_aging.png")
