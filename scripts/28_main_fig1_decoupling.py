"""Fig 1 拼版：双轴解耦总览（3x2，主图字体按 7.2 in 画布放大）。

布局：
  a 框架示意图（M/A 双轴 + SM 锚点 + 安全窗 + 判别性三态）
  b M/A 发育-衰老 two-phase 轨迹（fig_m_plateau_v1，110 脚本重渲染）
  c 轴独立性热图（0-14 vs A1-A10）
  d GO 四域（fig_go_dualaxis，110 脚本重渲染；每集 top 6 项）
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.labelsize": 8.4,
    "axes.titlesize": 9.0,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.4,
    "axes.linewidth": 0.8,
})


def draw_schematic(ax):
    """Operational M/A framework schematic (boxes, no overlapping labels)."""
    ax.set_xlim(0, 10); ax.set_ylim(0, 5.15)
    ax.axis("off")
    ax.set_title("a  Operational framework", fontweight="bold", fontsize=9.5,
                 loc="left", pad=2)
    ax.add_patch(plt.Rectangle((0.1, 3.20), 4.65, 1.85, fc="#eaf2f8", ec="#2c3e50", lw=0.9))
    ax.text(2.42, 4.93, "Maturation axis (M)", ha="center", va="top",
            fontsize=8.8, fontweight="bold")
    ax.text(2.42, 3.92, "embryonic \u2192 naive \u2192 mature\nplateaus at the sexual-maturity\n(SM) steady state",
            ha="center", va="center", fontsize=7.8, linespacing=1.15)
    ax.add_patch(plt.Rectangle((5.25, 3.20), 4.65, 1.85, fc="#fdedec", ec="#c0392b", lw=0.9))
    ax.text(7.58, 4.93, "Aging axis (A)", ha="center", va="top",
            fontsize=8.8, fontweight="bold")
    ax.text(7.58, 3.92, "post-maturity drift continues\nto rise after the SM plateau",
            ha="center", va="center", fontsize=7.8, linespacing=1.15)
    ax.add_patch(plt.Rectangle((0.1, 0.20), 4.65, 2.50, fc="#eafaf1", ec="#27ae60",
                               lw=1.0, ls="--"))
    ax.text(2.42, 2.55, "Operational safety window", ha="center", va="top",
            fontsize=8.8, fontweight="bold", color="#1e8449")
    ax.text(2.42, 1.32, "Youngward A-axis shift\nAND identity cost < 0.5 SD\n(post-hoc operational criterion)",
            ha="center", va="center", fontsize=7.8, linespacing=1.15)
    states = [("#27ae60", "o", "OSKM pulse in window", 2.35),
              ("#c0392b", "X", "Sustained 4F: identity break", 1.45),
              ("#95a5a6", "s", "Bulk OSK / parabiosis: no reset", 0.55)]
    for col, mk, txt, yy in states:
        ax.scatter([5.5], [yy], s=52, color=col, marker=mk, zorder=4)
        ax.text(5.85, yy, txt, va="center", fontsize=7.8)
    ax.annotate("", xy=(5.38, 1.45), xytext=(4.82, 1.45),
                arrowprops=dict(arrowstyle="->", lw=1.0, color="#555555"))


def draw_independence(ax):
    df = pd.read_csv(rf"{RES}\axis_independence_kidney_v3.csv", index_col=0)
    im = ax.imshow(df.values, cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    ax.set_xticks(range(df.shape[1]))
    ax.set_xticklabels(df.columns, fontsize=7.2, rotation=45, ha="right")
    ax.set_yticks(range(df.shape[0]))
    ax.set_yticklabels(df.index, fontsize=7.2)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=7.0)
    for ri, r in enumerate(df.index):
        if r in ["M0", "M1", "M3", "M8", "M10"]:
            ax.add_patch(plt.Rectangle((-0.5, ri - 0.5), df.shape[1], 1,
                                       fill=False, ec="#e67e22", lw=2.2, zorder=6))
    ax.set_title("c  M dims \u00d7 A components (15 \u00d7 10)\norange boxes = 5-dim M subspace\nmax residual |r| = 0.31",
                 fontweight="bold", fontsize=8.6, loc="left", pad=3)


fig = plt.figure(figsize=(7.2, 9.35), dpi=250)
outer = gs.GridSpec(3, 2, figure=fig, height_ratios=[1.02, 1.22, 2.36],
                    hspace=0.28, wspace=0.26,
                    left=0.075, right=0.94, top=0.95, bottom=0.012)

ax_a = fig.add_subplot(outer[0, :])
draw_schematic(ax_a)

ax_b = fig.add_subplot(outer[1, 0])
ax_b.imshow(Image.open(rf"{FIG}\fig_m_plateau_v1.png")); ax_b.axis("off")
ax_b.set_title("b  M-axis two-phase life course (kidney)", fontweight="bold",
               fontsize=8.8, loc="left", pad=2)

ax_c = fig.add_subplot(outer[1, 1])
draw_independence(ax_c)

ax_d = fig.add_subplot(outer[2, :])
ax_d.imshow(Image.open(rf"{FIG}\fig_go_dualaxis.png")); ax_d.axis("off")
ax_d.set_title("d  GO programmes of the four axis gene sets (top 6 terms each)",
               fontweight="bold", fontsize=8.8, loc="left", pad=2)

fig.suptitle("Fig. 1 | A separable maturation\u2013aging decomposition",
             fontsize=11.5, fontweight="bold", y=0.982)
fig.savefig(rf"{FIG}\main_fig1_decoupling.png", dpi=250)
plt.close(fig)
print("main_fig1 saved")
