"""STEM CELLS round-2: redraw Fig. 5a (human PFC myeloid atlas) from cached scores.

Fixes the figure/text mismatch:
  - donor-level n are unique donors with >=20 cells per type (H 90, M 283, R 23; total 396
    of 423 donors in the frozen atlas), not donor x cell-type rows;
  - within-cohort Spearman results are printed on the figure for the M cohort as well
    (the source of the pooled Stouffer z = 2.93, p = 3.4e-3);
  - panel C uses readable 'cell type | cohort' labels.
Output: figures/fig_human_pfc_myeloid_aging.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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

plt.rcParams["font.size"] = 9
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), dpi=120)
cmap = {"H": "#3b7bb8", "M": "#c0392b", "R": "#e0973f"}

# A: all myeloid cells pooled, one point per unique donor
ax = axes[0]
for src, c in cmap.items():
    g = da[da["Source"] == src]
    r, p = spearmanr(g["score"], g["age"])
    ax.scatter(g["age"], g["score"], s=16, alpha=0.65, color=c,
               label=f"{src} (n={len(g)}): ρ={r:.2f}, p={p:.1e}")
ax.set_xlabel("Donor age (years)")
ax.set_ylabel("Mouse brain aging signature (donor mean)")
ax.legend(title="Cohort", fontsize=7, title_fontsize=7)
ax.set_title("A. All myeloid cells, donor level (unique donors)")

# B: microglia only, per cohort
ax = axes[1]
mi = don[don["cell_type"] == "microglial cell"]
for src, c in cmap.items():
    g = mi[mi["Source"] == src]
    r, p = spearmanr(g["score"], g["age"])
    ax.scatter(g["age"], g["score"], s=16, alpha=0.65, color=c,
               label=f"{src} (n={len(g)}): ρ={r:.2f}, p={p:.1e}")
    if len(g) > 3:
        coef = np.polyfit(g["age"], g["score"], 1)
        xs = np.linspace(g["age"].min(), g["age"].max(), 50)
        ax.plot(xs, np.polyval(coef, xs), color=c, lw=1.0, ls="--", alpha=0.8)
ax.set_xlabel("Donor age (years)")
ax.set_ylabel("Signature score")
ax.legend(title="Microglia", fontsize=7, title_fontsize=7)
ax.set_title("B. Microglia per cohort (signal driven by M)")

# C: per type x cohort bars
ax = axes[2]
dfr = pd.read_csv(rf"{RES}\gse291605human_pfc_myeloid_aging.csv")
d2 = dfr.dropna(subset=["donor_rho"]).sort_values(["cell_type", "Source"])
y = np.arange(len(d2))
ax.barh(y, d2["donor_rho"], color=[cmap.get(s, "#999") for s in d2["Source"]])
labels = [f"{('microglia' if a=='microglial cell' else 'PVM')} | {s} (n={int(n)})"
          for a, s, n in zip(d2["cell_type"], d2["Source"], d2["n_donors"])]
ax.set_yticks(y, labels, fontsize=7)
ax.axvline(0, color="k", lw=0.7)
ax.set_xlabel("Donor-level Spearman ρ (within cohort)")
ax.set_title("C. Per type × cohort (n = donors)")

fig.suptitle("Human PFC myeloid atlas (423 donors; 396 with ≥20 cells/type): "
             "mouse brain signature tracks age in the M cohort", fontsize=11.5,
             fontweight="bold", y=1.0)
fig.tight_layout()
fig.savefig(rf"{FIG}\fig_human_pfc_myeloid_aging.png", dpi=200, bbox_inches="tight")
print("saved", rf"{FIG}\fig_human_pfc_myeloid_aging.png")
