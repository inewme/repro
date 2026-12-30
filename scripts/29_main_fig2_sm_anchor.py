"""Fig 2: SM 稳态锚点（2x2，肾/肝复现 + bulk 全寿命四组织 rho）。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"; FIG = rf"{DIR}\figures"

plt.rcParams["font.size"] = 8

fig = plt.figure(figsize=(13.5, 10.2), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.22,
                    left=0.07, right=0.97, top=0.97, bottom=0.05)

# a 肾 SM 锚点（fig_sm_score_stage_v1 复用）
ax_a = fig.add_subplot(outer[0, 0])
ax_a.imshow(Image.open(rf"{FIG}\fig_sm_score_stage_v1.png")); ax_a.axis("off")
ax_a.set_title("a  Kidney: SM score across lifespan", fontweight="bold",
               fontsize=10, loc="left", pad=3)

# b 肝 SM 锚点
ax_b = fig.add_subplot(outer[0, 1])
ax_b.imshow(Image.open(rf"{FIG}\fig_sm_anchor_liver.png")); ax_b.axis("off")
ax_b.set_title("b  Liver: M-coordinate trajectories", fontweight="bold",
               fontsize=10, loc="left", pad=3)

# c SM 判据条形（肾 4/10 + 肝 5/6）
ax_c = fig.add_subplot(outer[1, 0])
ax_c.set_axisbelow(True); ax_c.grid(axis="y", alpha=0.3, lw=0.5)
dfk = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
ax_c.bar(["kidney SM (4/10)", "liver SM (5/6)"], [4/10, 5/6],
         color=["#2980b9", "#27ae60"], edgecolor="k", lw=0.8)
ax_c.set_ylim(0, 1); ax_c.set_ylabel("fraction meeting SM criterion")
ax_c.set_title("c  SM criterion met (slope ratio < 0.5 & SD < 0.25)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# d bulk 全寿命四组织 rho（A 轴，a_set）
ax_d = fig.add_subplot(outer[1, 1])
df = pd.read_csv(rf"{RES}\bulk_geneset_check_by_age.csv")
dfa = df[df["a_set"].astype(str).str.contains("A_") | df["m_set"].astype(str).str.contains("A_")]
# file 里 a_set 列直接是 "A" / "M" 标签
dfa = df[df["a_set"].astype(str).str.len() > 0]   # 非空都保留
dfa = dfa.sort_values("spearman", ascending=True)
colors = ["#c0392b" if r >= 0.5 else "#e67e22" if r >= 0.3 else "#3498db"
          for r in dfa["spearman"]]
y = np.arange(len(dfa))
ax_d.barh(y, dfa["spearman"], color=colors, edgecolor="k", lw=0.5)
ax_d.set_yticks(y, [f"{t[:6]}" for t in dfa["organ"]])
ax_d.axvline(0, color="k", lw=0.7)
ax_d.set_xlabel("Spearman ρ with age (bulk, whole lifespan)")
ax_d.set_title("d  Bulk validation across tissues",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 2 | Sexual-maturity steady-state anchors across organs",
             fontsize=13, fontweight="bold", y=0.995)
fig.savefig(rf"{FIG}\main_fig2_sm_anchor.png", dpi=160, bbox_inches="tight")
print("main_fig2 saved")
