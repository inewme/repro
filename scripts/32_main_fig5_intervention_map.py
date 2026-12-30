"""Fig 5: 干预地图（汇总 Stouffer 热图 + 各干预主面板）。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"; FIG = rf"{DIR}\figures"; RES = rf"{DIR}\results"
plt.rcParams["font.size"] = 8

fig = plt.figure(figsize=(13.5, 10.2), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.22,
                    left=0.07, right=0.97, top=0.97, bottom=0.05)

# a 干预 Stouffer 汇总（人工做一个简洁 2 列表）
ax_a = fig.add_subplot(outer[0, 0])
ax_a.axis("off")
rows = [
    ["GSE224438 OSKM SVZ", "reset", "8/9 cell types reset, identity cost < 0.5 SD (7/11 safe)"],
    ["GSE144600 4F liver", "break", "4/4 identity cost > 0.5 SD (2.1–2.9 SD, identity-break)"],
    ["p16-OSK mouse bulk", "none", "4 tissues bulk A-signature Δ ≈ 0"],
    ["IMR90 human fibroblasts", "reset", "IFN axis ρ=0.98, day 125 Δ=−2.1 SD (p=2.9e-6)"],
    ["Parabiosis 113k cells", "reset", "endothelial Stouffer z=1.80 p=0.036"],
    ["Plasma proteome 5676 ind.", "reset", "MHC-II B2M z=9.5 p=7.5e-22"],
]
colors = {"reset": "#27ae60", "break": "#c0392b", "none": "#95a5a6"}
y = 0
for name, veracity, note in rows:
    ax_a.scatter([0.15], [y], s=260, color=colors[veracity], edgecolor="k",
                 lw=0.8, zorder=2, transform=ax_a.transAxes)
    ax_a.text(0.22, y, f"{name}: {note}", va="center", ha="left", fontsize=7.2,
              transform=ax_a.transAxes, wrap=True)
    y -= 1
ax_a.set_ylim(y + 0.6, 0.6); ax_a.set_xlim(0, 1)
ax_a.set_title("a  Intervention map (6 datasets)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# b 异体共生内皮复位
ax_b = fig.add_subplot(outer[0, 1])
ax_b.imshow(Image.open(rf"{FIG}\fig_parabiosis_celltype.png")); ax_b.axis("off")
ax_b.set_title("b  Parabiosis: endothelial A-reset",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# c 血浆 MHC-II 轴上行
ax_c = fig.add_subplot(outer[1, 0])
ax_c.imshow(Image.open(rf"{FIG}\fig_plasma_proteome_axis.png")); ax_c.axis("off")
ax_c.set_title("c  Plasma proteome: MHC-II rises with age (Oh 2023)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# d clock benchmark（诚实负结果）
ax_d = fig.add_subplot(outer[1, 1])
ax_d.imshow(Image.open(rf"{FIG}\fig_clock_benchmark_tms.png")); ax_d.axis("off")
ax_d.set_title("d  ElasticNet clock ≈ A-signature (TMS kidney)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 5 | Intervention map — discriminating interventions that reset aging drift",
             fontsize=13, fontweight="bold", y=0.995)
fig.savefig(rf"{FIG}\main_fig5_intervention_map.png", dpi=160, bbox_inches="tight")
print("main_fig5 saved")
