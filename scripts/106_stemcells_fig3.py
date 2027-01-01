"""STEM CELLS revision: redraw main Fig. 3 from frozen tables (larger fonts).

Panels:
  a  mouse-level primary A-axis effect with Welch 95% CI (8 estimable of 12 types)
  b  operational window: A-axis shift vs identity cost (11 types, cell-level descriptive)
  c  raw module-score differences (reprogrammed - old control; not A-axis oriented)
  d  candidate target genes: aging correlation vs maximum OSKM log-fold change

Output: figures_restructure/new_main_fig3.png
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

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.labelsize": 8.4,
    "axes.titlesize": 9.2,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.4,
    "axes.linewidth": 0.8,
})

fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.9), dpi=250)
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
ax_a.set_yticks(y, [f"{t}\nq={q:.2f}" if pd.notna(q) else t
                    for t, q in zip(est["cell_type"], est["bh_q"])], fontsize=7.2)
for _lbl in ax_a.get_yticklabels():
    _lbl.set_linespacing(1.0)
ax_a.set_ylim(-0.6, 9.4)
ax_a.set_xlabel("Mouse-level A-axis shift (SD; negative = youngward)")
ax_a.set_title("a  Primary endpoint: mouse-level effect\n    with 95% CI",
               fontweight="bold", fontsize=9.2, loc="left", pad=3)
ax_a.text(0.98, 0.985,
          "Not estimable at >=3 animals/group:\naNSC/NPC, ependymal, neuron, OPC\n"
          "Significant after BH-FDR: microglia only",
          transform=ax_a.transAxes, fontsize=7.0, va="top", ha="right",
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#aaaaaa", alpha=0.9))

# ---- b: operational window (cell-level descriptive coordinates) ----
cv = pd.read_csv(rf"{RES}\crossintervention_quant_map_singlecell.csv")
cv = cv[cv["intervention"] == "OSKM_pulse_SVZ"].copy()
cmap = {"safe": "#27ae60", "identity_break": "#c0392b", "non_reset": "#95a5a6"}
ax_b.add_patch(Rectangle((-1.0, 0), 1.0, 0.5, facecolor="#27ae60",
                         alpha=0.12, edgecolor="none", zorder=0))
LBL_OFF_B = {"neuroblast": (10, 2), "proliferating": (-52, -3), "aNSC_NPC": (-48, 0),
             "qNSC": (4, 4), "microglia": (6, 3), "astrocyte": (-40, 6),
             "endothelial": (12, -10), "mural": (5, 2), "ependymal": (5, 2),
             "oligodendrocyte": (6, -6), "neuron": (4, 4)}
for j, r in cv.iterrows():
    jd = str(r["judgment"])
    ax_b.scatter(r["A_shift_SD"], r["identity_cost"], s=42,
                 color=cmap.get(jd, "#95a5a6"), edgecolor="k", lw=0.5, zorder=3)
    u = str(r["unit"])
    off = LBL_OFF_B.get(u, (3, 3))
    ax_b.annotate(u, (r["A_shift_SD"], r["identity_cost"]),
                  xytext=off, textcoords="offset points", fontsize=7.4,
                  arrowprops=dict(arrowstyle="-", lw=0.4, color="#666666")
                  if u in ("proliferating", "aNSC_NPC", "endothelial") else None)
ax_b.axvline(0, color="k", lw=0.8, ls="--")
ax_b.axhline(0.5, color="#27ae60", lw=0.9, ls="--")
ax_b.set_xlim(-0.75, 0.35)
ax_b.set_ylim(-0.09, 1.15)
ax_b.set_xlabel("A-axis shift (SD; negative = youngward)")
ax_b.set_ylabel("Identity cost (old-control SD)")
ax_b.set_title("b  Operational window (descriptive\n    cell-level coordinates)",
               fontweight="bold", fontsize=9.2, loc="left", pad=3)
ax_b.text(0.02, 0.96, "shaded: youngward A-axis shift, cost <0.5 SD",
          transform=ax_b.transAxes, fontsize=7.2, va="top", color="#1e8449")
ax_b.text(-0.73, 1.00, "qNSC off-scale\n(shift \u22121.25, cost 1.05)",
          fontsize=6.5, color="#666666", va="top", ha="left",
          bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
ax_b.text(0.33, 1.00, "neuron off-scale\n(shift +1.48, cost \u22120.23)",
          fontsize=6.5, color="#666666", va="top", ha="right",
          bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))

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
ax_c.set_ylabel("Module-score difference\n(reprogrammed - old control, z)")
ax_c.set_title("c  Module shifts (raw signed;\n    modules not oriented as A)",
               fontweight="bold", fontsize=9.2, loc="left", pad=3)
ax_c.tick_params(axis="x", rotation=15)
for i, (v, p) in enumerate(zip(vals, ps)):
    plab = "p<1e-16" if p < 1e-16 else f"p={p:.1e}"
    ax_c.text(i, v + (0.002 if v >= 0 else -0.004), plab,
              ha="center", va="bottom" if v >= 0 else "top", fontsize=7.0,
              rotation=90)
ax_c.set_ylim(min(vals) - 0.022, max(vals) + 0.024)

# ---- d: candidate target genes ----
ct = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")
passes = ct["passes"].astype(bool)
ax_d.scatter(ct.loc[~passes, "rho_resid_age"], ct.loc[~passes, "reprog_max_abs_lfc"],
             s=12, color="#bdc3c7", edgecolor="none", label="not passing filters")
ax_d.scatter(ct.loc[passes, "rho_resid_age"], ct.loc[passes, "reprog_max_abs_lfc"],
             s=36, color="#c0392b", edgecolor="k", lw=0.5, label="passing (immune/MHC-II)")
GENE_OFF = {"Gch1": (5, 2), "Ltb": (-34, 3), "Rgs1": (-44, 8), "H2-Aa": (5, 1),
            "H2-Eb1": (-50, -10), "H2-Ab1": (5, -8), "Lgals3": (5, -2),
            "Ms4a6c": (5, 1), "Tspan33": (-52, -2), "Tap1": (5, -8)}
for _, r in ct[passes].iterrows():
    off = GENE_OFF.get(str(r["gene"]), (4, 3))
    ax_d.annotate(str(r["gene"]), (r["rho_resid_age"], r["reprog_max_abs_lfc"]),
                  xytext=off, textcoords="offset points", fontsize=7.4)
ax_d.axvline(0, color="k", lw=0.7, ls="--")
ax_d.set_xlim(-0.80, 0.02)
ax_d.set_xlabel("Aging-signature correlation (M-residualised rho)")
ax_d.set_ylabel("Maximum |OSKM log-fold change|")
ax_d.set_title("d  Candidate targets: aging correlation\n    vs OSKM response",
               fontweight="bold", fontsize=9.2, loc="left", pad=3)
ax_d.legend(loc="upper left", frameon=False, fontsize=7.2)

fig.suptitle("Fig. 3 | Transient OSKM pulses associate with A-axis shift in a targeted cohort",
             fontsize=10.8, fontweight="bold", y=0.988)
fig.tight_layout(rect=[0, 0, 1, 0.965])
fig.savefig(OUT, dpi=250)
print("saved", OUT)
