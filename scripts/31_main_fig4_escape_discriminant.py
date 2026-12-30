"""Fig 4: M 轴逃逸阈值 + GSE144600 判别性验证（2x2）。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"; FIG = rf"{DIR}\figures"

fig = plt.figure(figsize=(13.5, 10.2), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.22,
                    left=0.07, right=0.97, top=0.97, bottom=0.05)

# a 全重编程 M 逃逸曲线
ax_a = fig.add_subplot(outer[0, 0])
ax_a.imshow(Image.open(rf"{FIG}\fig_mescape_gse106340.png")); ax_a.axis("off")
ax_a.set_title("a  M-axis escape in full reprogramming (MEF → iPSC)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# b 20% 阈值线（简化条形：每个时间点的逃逸中位）
ax_b = fig.add_subplot(outer[0, 1])
df = pd.read_csv(rf"{DIR}\results\m_escape_gse106340.csv")
for route, col in zip(["serum", "2i"], ["#c0392b", "#27ae60"]):
    g = df[df["route"] == route]
    ax_b.plot(g["tp"], g["escape_median"], marker="o", ms=5, lw=1.4,
              color=col, label=route)
ax_b.axhline(0.67, color="#e67e22", ls="--", lw=1.0,
             label="20% of iPSC displacement = 0.67 z")
ax_b.axhline(1.41, color="#95a5a6", ls=":", lw=0.8, label="D0 baseline dispersion")
ax_b.set_xlabel("reprogramming day"); ax_b.set_ylabel("M-axis L2 from D0 centroid (z)")
ax_b.legend(fontsize=6.5)
ax_b.set_title("b  20% escape rule threshold",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# c GSE144600 identity_cost 条形（判别：4/4 identity_break）
ax_c = fig.add_subplot(outer[1, 0])
g14 = pd.read_csv(rf"{DIR}\results\gse144600_liver_validation.csv")
x = np.arange(len(g14))
ax_c.bar(x, g14["identity_cost"], color="#c0392b", edgecolor="k", lw=0.6)
ax_c.axhline(0.5, color="#e67e22", ls="--", lw=1.0, label="safety threshold 0.5 SD")
ax_c.set_xticks(x, g14["ct"], rotation=18, fontsize=7)
ax_c.set_ylabel("identity cost (SD units)")
ax_c.legend(fontsize=7)
ax_c.set_title("c  Sustained 4F: 4/4 exceed identity threshold",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# d 判别散点：OSKM safe_window vs 4F identity_break
ax_d = fig.add_subplot(outer[1, 1])
dfok = pd.read_csv(rf"{DIR}\results\score_system_v1.csv")
keep = ["aNSC_NPC", "endothelial", "microglia", "mural", "neuroblast",
        "oligodendrocyte", "proliferating", "astrocyte", "ependymal",
        "qNSC", "neuron"]
dfok = dfok[dfok["ct"].isin(keep)]
ax_d.scatter(dfok["shift_to_young"], dfok["identity_cost"],
             s=80, color="#27ae60", edgecolor="k", label="OSKM pulse")
ax_d.scatter(g14["A_axis_shift_SD"], g14["identity_cost"],
             s=90, color="#c0392b", edgecolor="k", marker="X", label="4F sustained")
ax_d.axhline(0.5, color="#e67e22", ls="--", lw=0.8)
ax_d.axvline(0, color="k", ls=":", lw=0.6)
ax_d.set_xlabel("A-axis shift (negative = younger)")
ax_d.set_ylabel("identity cost (SD)")
ax_d.legend(fontsize=7)
ax_d.set_title("d  Safety frontier",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 4 | Reprogramming boundary and discrimination of identity-breaking interventions",
             fontsize=13, fontweight="bold", y=0.995)
fig.savefig(rf"{FIG}\main_fig4_escape_discriminant.png", dpi=160, bbox_inches="tight")
print("main_fig4 saved")
