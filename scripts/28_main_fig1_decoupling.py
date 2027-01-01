"""Fig 1 拼版：双轴解耦总览（3x2，1500x1100 单 PNG）。

布局：
  a 框架示意图（新画，M/A 双轴 + SM 锚点 + 安全窗 + 判别性三态，matplotlib schematic）
  b M/A 发育-衰老 two-phase 轨迹（基于 TMS 数据从 results 直接画）
  c 轴独立性热图（fig_ma_corr_heatmap_v3 重绘，0-14 vs A1-A10）
  d GO 四域（fig_go_dualaxis 现有）
  （原 withdrawn kidney ATAC drift-peak panel 已移除，不再进入主图）

注：直接复用现有单图（Image.open 拼版），b/c 从 CSV 重画以保证尺寸/字体统一。
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

plt.rcParams["font.size"] = 8
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["legend.fontsize"] = 7

# ---------- Fig 1a: 框架示意 ----------
def draw_schematic(ax):
    """Operational M/A framework schematic (boxes, no overlapping labels)."""
    ax.set_xlim(0, 10); ax.set_ylim(0, 6)
    ax.axis("off")
    ax.set_title("a  Operational framework", fontweight="bold", fontsize=10,
                 loc="left", pad=6)
    # two measurement axes
    ax.add_patch(plt.Rectangle((0.2, 3.6), 4.1, 1.9, fc="#eaf2f8", ec="#2c3e50", lw=1.0))
    ax.text(2.25, 5.05, "Maturation axis (M)", ha="center", fontsize=8.5, fontweight="bold")
    ax.text(2.25, 4.45, "embryonic → naive → mature\nplateaus at the sexual-maturity\n(SM) steady state",
            ha="center", va="center", fontsize=7.2)
    ax.add_patch(plt.Rectangle((5.6, 3.6), 4.2, 1.9, fc="#fdedec", ec="#c0392b", lw=1.0))
    ax.text(7.7, 5.05, "Aging axis (A)", ha="center", fontsize=8.5, fontweight="bold")
    ax.text(7.7, 4.45, "post-maturity drift\ncontinues to rise after\nthe SM plateau",
            ha="center", va="center", fontsize=7.2)
    # operational window
    ax.add_patch(plt.Rectangle((0.2, 0.5), 4.1, 2.3, fc="#eafaf1", ec="#27ae60",
                               lw=1.2, ls="--"))
    ax.text(2.25, 2.45, "Operational safety window", ha="center", fontsize=8.2,
            fontweight="bold", color="#1e8449")
    ax.text(2.25, 1.45, "Youngward A-axis shift\nAND identity cost < 0.5 SD\n(post-hoc operational criterion)",
            ha="center", va="center", fontsize=7.2)
    # three intervention states
    states = [("#27ae60", "o", "OSKM pulse in window", 3.05),
              ("#c0392b", "X", "Sustained 4F: identity break", 1.85),
              ("#95a5a6", "s", "Bulk OSK / parabiosis: no reset", 0.65)]
    for col, mk, txt, yy in states:
        ax.scatter([5.7], [yy], s=55, color=col, marker=mk, zorder=4)
        ax.text(6.0, yy, txt, va="center", fontsize=7.2)
    ax.annotate("", xy=(4.45, 1.65), xytext=(5.45, 1.65),
                arrowprops=dict(arrowstyle="->", lw=1.1, color="#555555"))


# ---------- Fig 1c: 轴独立性热图 ----------
def draw_independence(ax):
    df = pd.read_csv(rf"{RES}\axis_independence_kidney_v3.csv", index_col=0)
    im = ax.imshow(df.values, cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    ax.set_xticks(range(df.shape[1]))
    ax.set_xticklabels(df.columns, fontsize=6.5, rotation=45, ha="right")
    ax.set_yticks(range(df.shape[0]))
    ax.set_yticklabels(df.index, fontsize=6.5)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.tick_params(labelsize=6.5)
    for ri, r in enumerate(df.index):
        if r in ["M0", "M1", "M3", "M8", "M10"]:
            ax.add_patch(plt.Rectangle((-0.5, ri - 0.5), df.shape[1], 1,
                                       fill=False, ec="#e67e22", lw=2.6, zorder=6))
    ax.set_title("c  All 15 latent dims (M0–M14) × A components (A1–A10);\n"
                 "    orange boxes = 5-dim M subspace; max residual |r| = 0.31",
                 fontweight="bold", fontsize=9.5, loc="left", pad=6)


# ---------- 主拼版 ----------
fig = plt.figure(figsize=(14.5, 12.0), dpi=110)
outer = gs.GridSpec(3, 2, figure=fig, hspace=0.42, wspace=0.28,
                    left=0.06, right=0.97, top=0.92, bottom=0.05)

# a 框架示意（占 2 列）
ax_a = fig.add_subplot(outer[0, :])
draw_schematic(ax_a)

# b M 轴 two-phase 轨迹（fig_m_plateau_v1 复用）
ax_b = fig.add_subplot(outer[1, 0])
ax_b.imshow(Image.open(rf"{FIG}\fig_m_plateau_v1.png")); ax_b.axis("off")
ax_b.set_title("b  M-axis two-phase life course (kidney)", fontweight="bold",
               fontsize=10, loc="left", pad=4)

# c 轴独立性（axis_independence 矩阵）
ax_c = fig.add_subplot(outer[1, 1])
draw_independence(ax_c)

# d GO (span full width; withdrawn kidney ATAC drift-peak panel removed)
ax_d = fig.add_subplot(outer[2, :])
ax_d.imshow(Image.open(rf"{FIG}\fig_go_dualaxis.png")); ax_d.axis("off")
ax_d.set_title("d  GO programmes of the four axis gene sets",
               fontweight="bold", fontsize=10, loc="left", pad=4)

fig.suptitle("Fig. 1 | A separable maturation–aging decomposition",
             fontsize=13, fontweight="bold", y=0.985)
fig.savefig(rf"{FIG}\main_fig1_decoupling.png", dpi=160, bbox_inches="tight")
print("main_fig1 saved")
