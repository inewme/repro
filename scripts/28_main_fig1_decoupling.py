"""Fig 1 拼版：双轴解耦总览（3x2，1500x1100 单 PNG）。

布局：
  a 框架示意图（新画，M/A 双轴 + SM 锚点 + 安全窗 + 判别性三态，matplotlib schematic）
  b M/A 发育-衰老 √ 形轨迹（基于 TMS 数据从 results 直接画）
  c 轴独立性热图（fig_ma_corr_heatmap_v3 重绘，0-14 vs A1-A10）
  d GO 四域（fig_go_dualaxis 现有）
  e ATAC 身份峰/漂移峰距离对照（fig_atac_rho_dist 现有）
  f ATAC 年龄 LSI（fig_atac_lsi_age 现有）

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
    """M/A 正交双轴 + √ 形生命轨迹 + SM 锚点 + 安全窗 + 判别性三态。"""
    # 轴：M（发育→成熟）水平、A（年龄→衰老）斜；用极简化示意
    ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    ax.set_aspect("equal"); ax.axis("off")
    ax.annotate("", xy=(10, 4), xytext=(0.5, 4),
                arrowprops=dict(arrowstyle="->", lw=1.4, color="#2c3e50"))
    ax.annotate("Maturation axis (M)", xy=(9.5, 4.3), fontsize=9, ha="right")
    ax.annotate("", xy=(4.2, 9.5), xytext=(4.2, 0.5),
                arrowprops=dict(arrowstyle="->", lw=1.4, color="#c0392b"))
    ax.annotate("Aging axis (A)", xy=(4.5, 9.0), fontsize=9, ha="left", color="#c0392b")
    # √ 形生命轨迹（示意）
    t = np.linspace(0, 1, 120)
    M = 1.0 + 8.5 * t + 3.5 * np.exp(-((t - 0.35) ** 2) / 0.02)   # 发育下降到成熟平台
    A = 0.5 + 8.0 * t ** 1.8                                        # 衰老上升
    ax.plot(M, A, lw=1.8, color="#34495e", label="life trajectory")
    # SM 锚点（M 平台期 + A 上升起点，成熟拐点）
    idx = np.argmin(M[60:80]) + 60
    ax.scatter([M[idx]], [A[idx]], s=90, marker="*", color="#e67e22", zorder=5, label="SM anchor")
    ax.annotate("sexual-maturity\nsteady-state",
                xy=(M[idx], A[idx]), xytext=(M[idx] + 1.4, A[idx] - 2.5),
                fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.7), color="#8e44ad")
    # 安全窗：A 复位（↓）且 identity_cost<0.5SD（虚线框）
    ax.add_patch(plt.Rectangle((2.2, 3.5), 3.0, 2.6, linestyle="--",
                               lw=1.0, ec="#27ae60", fill=False))
    ax.text(3.7, 2.9, "safety window\n(A-reset &\nidentity-cost < 0.5 SD)",
            ha="center", fontsize=7.5, color="#27ae60")
    # 干预三态圆点（示意）
    ax.scatter([6.5], [4.5], s=70, color="#27ae60", label="OSKM pulse (safe)")
    ax.scatter([8.8], [4.0], s=70, color="#c0392b", label="4F sustained (identity-break)")
    ax.scatter([6.5], [7.2], s=70, marker="x", color="#95a5a6", lw=1.5,
               label="bulk OSK / parabiosis (ineffective)")
    ax.legend(loc="upper left", fontsize=6.5, handletextpad=0.3, borderpad=0.4)
    ax.set_title("a  Framework", fontweight="bold", fontsize=10, loc="left", pad=6)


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
                                       fill=False, ec="#2c3e50", lw=1.2))
    ax.set_title("c  M-subspace × A-axis correlation", fontweight="bold",
                 fontsize=10, loc="left", pad=6)


# ---------- 主拼版 ----------
fig = plt.figure(figsize=(14.5, 11.2), dpi=110)
outer = gs.GridSpec(3, 2, figure=fig, hspace=0.36, wspace=0.28,
                    left=0.06, right=0.97, top=0.97, bottom=0.04)

# a 框架示意（占 2 列）
ax_a = fig.add_subplot(outer[0, :])
draw_schematic(ax_a)

# b M 轴 √ 形轨迹（fig_m_plateau_v1 复用）
ax_b = fig.add_subplot(outer[1, 0])
ax_b.imshow(Image.open(rf"{FIG}\fig_m_plateau_v1.png")); ax_b.axis("off")
ax_b.set_title("b  M-axis √ life course (kidney)", fontweight="bold",
               fontsize=10, loc="left", pad=4)

# c 轴独立性（axis_independence 矩阵）
ax_c = fig.add_subplot(outer[1, 1])
draw_independence(ax_c)

# d GO
ax_d = fig.add_subplot(outer[2, 0])
ax_d.imshow(Image.open(rf"{FIG}\fig_go_dualaxis.png")); ax_d.axis("off")
ax_d.set_title("d  GO: 4 functionally distinct programs",
               fontweight="bold", fontsize=10, loc="left", pad=4)

# e ATAC distance（fig_atac_rho_dist）
ax_e = fig.add_subplot(outer[2, 1])
ax_e.imshow(Image.open(rf"{FIG}\fig_atac_rho_dist.png")); ax_e.axis("off")
ax_e.set_title("e  ATAC: age-drift vs identity peak distance",
               fontweight="bold", fontsize=10, loc="left", pad=4)

fig.suptitle("Fig 1 | Maturation and aging are separable transcriptomic axes",
             fontsize=13, fontweight="bold", y=0.995)
fig.savefig(rf"{FIG}\main_fig1_decoupling.png", dpi=160, bbox_inches="tight")
print("main_fig1 saved")
