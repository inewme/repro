"""Fig 5 (main_fig6_human_validation.png): human validation, 3-row layout.

  a  Human PFC myeloid atlas (raster panel, script 107)
  b  Human IMR90: age drift + D125 OSK reversal inset
  c  Plasma proteome (raster panel, script 110)
  d  TMS kidney clock benchmark

Fonts enlarged for the 7.2 in canvas (displayed at 5.83 in in the DOCX).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
FIG = rf"{DIR}\figures"; RES = rf"{DIR}\results"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "axes.labelsize": 8.2,
    "axes.titlesize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.2,
    "axes.linewidth": 0.8,
})

fig = plt.figure(figsize=(7.2, 9.15), dpi=250)
# rows 1-2 share the full content width; panel a is placed so its raster
# spans the same left/right content edges as the bottom rows.
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.369, wspace=0.22,
                    left=0.105, right=0.985, top=0.575082, bottom=0.054645,
                    height_ratios=[2.206, 1.814],
                    width_ratios=[0.9, 1.1])

# a  human PFC myeloid atlas
ax_a = fig.add_axes([0.05 / 7.2, 5.763 / 9.15, 7.05 / 7.2, 2.853 / 9.15])
ax_a.imshow(Image.open(rf"{FIG}\fig_human_pfc_myeloid_aging.png")); ax_a.axis("off")
ax_a.set_title("a  Human PFC myeloid atlas: age tracking in M cohort",
               fontweight="bold", fontsize=8.8, loc="left", pad=2)

# b  IMR90: drift rho (three axes) + D125 OSK IFN inset
ax_b = fig.add_subplot(outer[0, 0])
xb = [0.0, 0.8, 1.6]
ax_b.bar(xb, [0.98, 0.93, 0.83], width=0.5,
         color=["#c0392b", "#e67e22", "#27ae60"], edgecolor="k", lw=0.6)
ax_b.set_xticks(xb, ["IFN\naxis", "MHC-II\naxis", "Candidate\ntargets"])
ax_b.tick_params(axis="x", labelsize=7.0)
ax_b.set_xlim(-0.5, 3.35)
ax_b.set_ylabel("Spearman \u03c1 with\nreplicative age")
ax_b.set_ylim(0, 1.05)
ax_b.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax_b.set_title("b  Human IMR90: age drift and\n    D125 OSK reversal",
               fontweight="bold", fontsize=8.8, loc="left", pad=2)
ax_in = ax_b.inset_axes([0.655, 0.17, 0.32, 0.55])
ax_in.bar([0, 1], [1.832, -0.293], color=["#95a5a6", "#27ae60"],
          edgecolor="k", lw=0.5)
ax_in.axhline(0, color="k", lw=0.5)
ax_in.axhline(-0.758, color="#555555", ls="--", lw=0.8)
ax_in.text(0.98, -0.758, "D20 baseline", fontsize=5.8, ha="right", va="bottom",
           color="#555555")
ax_in.set_ylim(-1.0, 2.0)
ax_in.set_yticks([-0.758, 0, 1.832])
ax_in.set_yticklabels(["\u22120.76", "0", "1.83"], fontsize=6.2)
ax_in.set_xticks([0, 1], ["D125\nGFP", "D125\nOSK"], fontsize=6.1)
ax_in.tick_params(axis="y", labelsize=6.2)
ax_in.set_title("IFN score: \u0394=\u22122.13 SD\n(n=2v2, descriptive)", fontsize=6.2, pad=2)

# c  plasma proteome (raster panel from script 110)
ax_c = fig.add_subplot(outer[0, 1])
ax_c.imshow(Image.open(rf"{FIG}\fig_plasma_proteome_axis.png")); ax_c.axis("off")
ax_c.set_title("c  Plasma proteome: MHC-II rises\n    with age (n=5,676)",
               fontweight="bold", fontsize=8.8, loc="left", pad=2)

# d  clock benchmark
ax_d = fig.add_subplot(outer[1, :])
_pd = ax_d.get_position()
_wd = 4.2 / 7.2
ax_d.set_position([(1 - _wd) / 2, _pd.y0, _wd, _pd.height])
cb = pd.read_csv(rf"{RES}\clock_benchmark_tms_kidney.csv")
cbv = {(r.model, r.metric): float(r.value) for r in cb.itertuples()}
models = ["elastic_net_all_genes", "A_axis_signature_score"]
mlab = ["ElasticNet\n(OOF)", "A signature\nscore"]
rho = [cbv[("elastic_net_all_genes", "age_spearman_oof")],
       cbv[("A_axis_signature_score", "age_spearman")]]
eta = [cbv[("elastic_net_all_genes", "identity_leakage_eta2")],
       cbv[("A_axis_signature_score", "identity_leakage_eta2")]]
xx = np.arange(2)
ax_d.bar(xx - 0.18, rho, width=0.34, color="#2980b9", edgecolor="k", lw=0.6,
         label="Age Spearman \u03c1")
ax_d.bar(xx + 0.18, eta, width=0.34, color="#e67e22", edgecolor="k", lw=0.6,
         label="Identity leakage \u03b7\u00b2 (cell type)")
for i in range(2):
    ax_d.text(xx[i] - 0.18, rho[i] + 0.025, f"{rho[i]:.2f}", ha="center", fontsize=8.0)
    ax_d.text(xx[i] + 0.18, eta[i] + 0.025, f"{eta[i]:.2f}", ha="center", fontsize=8.0)
ax_d.set_xticks(xx, mlab)
ax_d.set_xlim(-0.6, 1.6)
ax_d.set_ylim(0.0, 1.12)
ax_d.set_ylabel("Metric value")
ax_d.legend(fontsize=7.4, frameon=False, loc="upper right")
ax_d.set_title("d  TMS kidney: ElasticNet predicts age better, both leak cell type",
               fontweight="bold", fontsize=8.8, loc="left", pad=2)

fig.suptitle("Fig. 5 | A conserved interferon/MHC-II drift axis and human cell validation",
             fontsize=10.8, fontweight="bold", y=0.982)
fig.savefig(rf"{FIG}\main_fig6_human_validation.png", dpi=250)
plt.close(fig)
print("main_fig6 saved")
