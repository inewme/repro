"""STEM CELLS revision: redraw main Fig. 3 from frozen tables.

Panels:
  a  mouse-level primary A-axis effect with Welch 95% CI (8 estimable of 12 types)
  b  operational window: A-axis shift vs identity cost (11 types, cell-level descriptive)
  c  raw module-score differences (reprogrammed - old control; not A-axis oriented)
  d  candidate target genes: aging correlation vs maximum OSKM log-fold change

Output: figures_restructure/new_main_fig3.png (and docs/submission_STEMCELLS copy is
updated by the submission build step).
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
OUT = rf"{DIR}\figures_restructure\new_main_fig3.png"

plt.rcParams["font.size"] = 8
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["legend.fontsize"] = 7

fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.2), dpi=110)
(ax_a, ax_b), (ax_c, ax_d) = axes

# ---- a: mouse-level primary forest ----
m = pd.read_csv(rf"{RES}\m15_animal_level_primary.csv")
est = m[m["animal_level_shift_SD"].notna()].copy()
est = est.sort_values("animal_level_shift_SD")
y = np.arange(len(est))
lo = est["animal_ci95_lo"].to_numpy()
hi = est["animal_ci95_hi"].to_numpy()
eff = est["animal_level_shift_SD"].to_numpy()
cols = ["#27ae60" if (q < 0.05) else "#7fb3d5" for q in est["bh_q"].fillna(1)]
ax_a.barh(y, eff, color=cols, edgecolor="k", lw=0.5, height=0.65)
ax_a.errorbar(eff, y, xerr=[np.maximum(0, eff - lo), np.maximum(0, hi - eff)],
              fmt="none", ecolor="#333333", elinewidth=1.0, capsize=2)
ax_a.axvline(0, color="k", lw=0.8)
ax_a.set_yticks(y, [f"{t} (q={q:.2f})" if pd.notna(q) else t
                    for t, q in zip(est["cell_type"], est["bh_q"])], fontsize=7.5)
ax_a.set_xlabel("Mouse-level A-axis shift (SD; negative = youngward)")
ax_a.set_title("a  Primary endpoint: mouse-level effect with 95% CI",
               fontweight="bold", fontsize=10, loc="left", pad=4)
ax_a.text(0.02, 0.04,
          "Not estimable at >=3 animals/group:\naNSC/NPC, ependymal, neuron, OPC\n"
          "Significant after BH-FDR: microglia only",
          transform=ax_a.transAxes, fontsize=6.8, va="bottom",
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#aaaaaa", alpha=0.9))

# ---- b: operational window (cell-level descriptive coordinates) ----
cv = pd.read_csv(rf"{RES}\crossintervention_quant_map_singlecell.csv")
cv = cv[cv["intervention"] == "OSKM_pulse_SVZ"].copy()
cmap = {"safe": "#27ae60", "identity_break": "#c0392b", "non_reset": "#95a5a6"}
ax_b.add_patch(Rectangle((-1.0, 0), 1.0, 0.5, facecolor="#27ae60",
                         alpha=0.12, edgecolor="none", zorder=0))
LBL_OFF_B = {"neuroblast": (8, -16), "proliferating": (-38, 10), "aNSC_NPC": (-46, 2),
             "qNSC": (4, 4), "microglia": (4, 4), "astrocyte": (-30, 8),
             "endothelial": (8, -12), "mural": (4, 4), "ependymal": (4, 4),
             "oligodendrocyte": (4, -10), "neuron": (4, 4)}
for j, r in cv.iterrows():
    jd = str(r["judgment"])
    ax_b.scatter(r["A_shift_SD"], r["identity_cost"], s=42,
                 color=cmap.get(jd, "#95a5a6"), edgecolor="k", lw=0.5, zorder=3)
    u = str(r["unit"])
    off = LBL_OFF_B.get(u, (3, 3))
    ax_b.annotate(u, (r["A_shift_SD"], r["identity_cost"]),
                  xytext=off, textcoords="offset points", fontsize=6.5,
                  arrowprops=dict(arrowstyle="-", lw=0.4, color="#666666")
                  if u in ("neuroblast", "proliferating", "aNSC_NPC", "endothelial") else None)
ax_b.axvline(0, color="k", lw=0.8, ls="--")
ax_b.axhline(0.5, color="#27ae60", lw=0.9, ls="--")
ax_b.set_xlim(-0.75, 0.35)
ax_b.set_ylim(0, 1.15)
ax_b.set_xlabel("A-axis shift (SD; negative = youngward)")
ax_b.set_ylabel("Identity cost (old-control SD)")
ax_b.set_title("b  Operational window (descriptive cell-level coordinates)",
               fontweight="bold", fontsize=10, loc="left", pad=4)
ax_b.text(0.02, 0.96, "shaded: youngward A-axis shift, cost <0.5 SD",
          transform=ax_b.transAxes, fontsize=6.8, va="top", color="#1e8449")

# ---- c: raw module-score differences ----
sd = pd.read_csv(rf"{RES}\gse224438_signatures_diff.csv").set_index("signature")
order = ["sig_inflammation_ifn", "sig_proliferation", "sig_heterochromatin",
         "sig_nfkb_ap1", "sig_senescence"]
labels = ["Interferon", "Proliferation", "Heterochromatin", "NF-kB/AP-1", "Senescence"]
vals = [float(sd.loc[k, "delta"]) for k in order]
ps = [float(sd.loc[k, "p_mw"]) for k in order]
ax_c.bar(labels, vals, color=["#c0392b", "#e67e22", "#8e44ad", "#2980b9", "#95a5a6"],
         edgecolor="k", lw=0.6)
ax_c.axhline(0, color="k", lw=0.8)
ax_c.set_ylabel("Module-score difference (reprogrammed - old control, z)")
ax_c.set_title("c  Module shifts (raw signed; modules not oriented as A)",
               fontweight="bold", fontsize=10, loc="left", pad=4)
ax_c.tick_params(axis="x", rotation=20)
for i, (v, p) in enumerate(zip(vals, ps)):
    plab = "p<1e-16" if p < 1e-16 else f"p={p:.1e}"
    ax_c.text(i, v + (0.003 if v >= 0 else -0.006), plab,
              ha="center", va="bottom" if v >= 0 else "top", fontsize=6.2)
ax_c.set_ylim(min(vals) - 0.03, max(vals) + 0.03)

# ---- d: candidate target genes ----
ct = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")
passes = ct["passes"].astype(bool)
ax_d.scatter(ct.loc[~passes, "rho_resid_age"], ct.loc[~passes, "reprog_max_abs_lfc"],
             s=14, color="#bdc3c7", edgecolor="none", label="not passing filters")
ax_d.scatter(ct.loc[passes, "rho_resid_age"], ct.loc[passes, "reprog_max_abs_lfc"],
             s=42, color="#c0392b", edgecolor="k", lw=0.5, label="passing (immune/MHC-II)")
for _, r in ct[passes].iterrows():
    ax_d.annotate(str(r["gene"]), (r["rho_resid_age"], r["reprog_max_abs_lfc"]),
                  xytext=(3, 3), textcoords="offset points", fontsize=5.8)
ax_d.axvline(0, color="k", lw=0.7, ls="--")
ax_d.set_xlabel("Aging-signature correlation (M-residualised rho)")
ax_d.set_ylabel("Maximum |OSKM log-fold change|")
ax_d.set_title("d  Candidate targets: aging correlation vs OSKM response",
               fontweight="bold", fontsize=10, loc="left", pad=4)
ax_d.legend(loc="upper left", frameon=False, fontsize=6.5)

fig.suptitle("Fig. 3 | Transient OSKM pulses associate with A-axis shift in a targeted cohort",
             fontsize=13, fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(OUT, dpi=160, bbox_inches="tight")
print("saved", OUT)
