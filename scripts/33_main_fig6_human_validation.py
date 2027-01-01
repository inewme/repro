"""Fig 6: 人验证（2x2，CXG 微胶 + IMR90 + 血浆 + benchmark）。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"; FIG = rf"{DIR}\figures"; RES = rf"{DIR}\results"
plt.rcParams["font.size"] = 8

fig = plt.figure(figsize=(14.0, 15.6), dpi=110)
outer = gs.GridSpec(3, 2, figure=fig, hspace=0.34, wspace=0.24,
                    left=0.07, right=0.97, top=0.93, bottom=0.05,
                    height_ratios=[1.0, 1.25, 1.15])

# a 人 PFC 微胶鼠签名年龄上行（跨整行以便读出独立供体 n）
ax_a = fig.add_subplot(outer[0, :])
ax_a.imshow(Image.open(rf"{FIG}\fig_human_pfc_myeloid_aging.png")); ax_a.axis("off")
ax_a.set_title("a  Human PFC myeloid atlas: age tracking in M cohort",
               fontweight="bold", fontsize=9.5, loc="left", pad=3)

# b IMR90：漂移 rho（三轴） + D125 OSK 的 IFN 前/后 inset
ax_b = fig.add_subplot(outer[1, 0])
xb = [0.0, 0.8, 1.6]
ax_b.bar(xb, [0.98, 0.93, 0.83], width=0.5,
         color=["#c0392b", "#e67e22", "#27ae60"], edgecolor="k", lw=0.6)
ax_b.set_xticks(xb, ["IFN axis", "MHC-II axis", "Candidate targets"])
ax_b.set_xlim(-0.5, 3.35)
ax_b.set_ylabel("Spearman ρ with replicative age (IMR90)")
ax_b.set_ylim(0, 1)
ax_b.set_title("b  Human IMR90: age drift and D125 OSK reversal",
               fontweight="bold", fontsize=9.5, loc="left", pad=3)
ax_in = ax_b.inset_axes([0.69, 0.16, 0.28, 0.56])
ax_in.bar([0, 1], [1.832, -0.293], color=["#95a5a6", "#27ae60"],
          edgecolor="k", lw=0.5)
ax_in.axhline(0, color="k", lw=0.5)
ax_in.axhline(-0.758, color="#555555", ls="--", lw=0.8)
ax_in.text(0.98, -0.758, "D20 baseline", fontsize=5.2, ha="right", va="bottom",
           color="#555555")
ax_in.set_ylim(-1.0, 2.0)
ax_in.set_xticks([0, 1], ["D125\nGFP", "D125\nOSK"], fontsize=6.5)
ax_in.set_ylabel("IFN score", fontsize=6.5)
ax_in.tick_params(labelsize=6)
ax_in.set_title("IFN: Δ=−2.13 SD\n(n=2v2, descriptive)", fontsize=6.5, pad=2)


# c 血浆蛋白轴（fig_plasma_proteome_axis 复用）
ax_c = fig.add_subplot(outer[1, 1])
ax_c.imshow(Image.open(rf"{FIG}\fig_plasma_proteome_axis.png")); ax_c.axis("off")
ax_c.set_title("c  Plasma proteome: MHC-II rises with age (n=5,676)",
               fontweight="bold", fontsize=9.5, loc="left", pad=3)

# d clock benchmark：从 CSV 重画（age ρ 与 identity leakage η²）
ax_d = fig.add_subplot(outer[2, :])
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
         label="Age Spearman ρ")
ax_d.bar(xx + 0.18, eta, width=0.34, color="#e67e22", edgecolor="k", lw=0.6,
         label="Identity leakage η² (cell type)")
for i in range(2):
    ax_d.text(xx[i] - 0.18, rho[i] + 0.02, f"{rho[i]:.2f}", ha="center", fontsize=7)
    ax_d.text(xx[i] + 0.18, eta[i] + 0.02, f"{eta[i]:.2f}", ha="center", fontsize=7)
ax_d.set_xticks(xx, mlab)
ax_d.set_ylim(0, 1)
ax_d.set_ylabel("Metric value")
ax_d.legend(fontsize=6.5, frameon=False, loc="upper right")
ax_d.set_title("d  TMS kidney: ElasticNet predicts age better, both leak cell type",
               fontweight="bold", fontsize=9.5, loc="left", pad=3)

fig.suptitle("Fig. 5 | A conserved interferon/MHC-II drift axis and human cell validation",
             fontsize=13, fontweight="bold", y=0.985)
fig.savefig(rf"{FIG}\main_fig6_human_validation.png", dpi=160, bbox_inches="tight")
print("main_fig6 saved")
