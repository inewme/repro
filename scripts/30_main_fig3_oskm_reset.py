"""Fig 3: 体内 OSKM 脉冲复位（2x2，复用 reprogram + safe_window + targets 面板）。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
FIG = rf"{DIR}\figures"

fig = plt.figure(figsize=(13.5, 10.2), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.22,
                    left=0.07, right=0.97, top=0.97, bottom=0.05)

# a A 轴复位类型条形
ax_a = fig.add_subplot(outer[0, 0])
ax_a.imshow(Image.open(rf"{FIG}\fig_reprogram_a_axis_v1.png")); ax_a.axis("off")
ax_a.set_title("a  A-axis shift toward young by cell type",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# b 安全窗口
ax_b = fig.add_subplot(outer[0, 1])
ax_b.imshow(Image.open(rf"{FIG}\fig_safe_window_v1.png")); ax_b.axis("off")
ax_b.set_title("b  Safe window: A-reset达标 & identity cost < 0.5 SD",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# c 通路级 IFN 复位（从 signatures_diff 重画）
ax_c = fig.add_subplot(outer[1, 0])
df = pd.read_csv(rf"{DIR}\results\gse224438_signatures_diff.csv")
df = df.sort_values("delta")
colors = ["#27ae60" if v > 0 else "#c0392b" for v in df["delta"]]
y = np.arange(len(df))
ax_c.barh(y, df["delta"], color=colors, edgecolor="k", lw=0.5)
ax_c.set_yticks(y, df["signature"])
ax_c.axvline(0, color="k", lw=0.7)
ax_c.set_xlabel("shift (reprogrammed − old control, z)")
ax_c.set_title("c  Pathway-level reset",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# d 候选靶点轴
ax_d = fig.add_subplot(outer[1, 1])
ax_d.imshow(Image.open(rf"{FIG}\fig_targets_v1.png")); ax_d.axis("off")
ax_d.set_title("d  Conserved candidate targets (MHC-II / IFN)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 3 | Transient OSKM pulses reset aging drift while preserving identity",
             fontsize=13, fontweight="bold", y=0.995)
fig.savefig(rf"{FIG}\main_fig3_oskm_reset.png", dpi=160, bbox_inches="tight")
print("main_fig3 saved")
