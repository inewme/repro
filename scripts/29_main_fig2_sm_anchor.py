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
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.22,
                    left=0.07, right=0.97, top=0.91, bottom=0.05)

# a 肾 SM 锚点（fig_sm_score_stage_v1 复用）
ax_a = fig.add_subplot(outer[0, 0])
ax_a.imshow(Image.open(rf"{FIG}\fig_sm_score_stage_v1.png")); ax_a.axis("off")
ax_a.set_title("a  Kidney: SM score across lifespan", fontweight="bold",
               fontsize=10, loc="left", pad=3)

# b 肝 SM 锚点（3 个采样阶段重画；12 周 SM 窗仅作参考，数据止于 P56=8 周）
ax_b = fig.add_subplot(outer[0, 1])
liv = pd.read_csv(rf"{RES}\gse171993_liver_mcoord.csv")
xw = [0.14, 3.0, 8.0]
for _, r in liv.iterrows():
    ax_b.plot(xw, [r.M_P1, r.M_3w, r.M_P56], marker="o", lw=1.2, ms=4,
              label=str(r.ct))
ax_b.axvline(12, color="#555555", lw=0.9, ls="--")
ax_b.text(12.1, ax_b.get_ylim()[1] * 0.95, "SM window\n(12 wk; not sampled)",
          fontsize=6.5, va="top")
ax_b.set_xlim(0, 14)
ax_b.set_xlabel("Postnatal age (weeks; P1, 3 wk, P56 = 8 wk)")
ax_b.set_ylabel("Projected M coordinate")
ax_b.set_title("b  Liver: projected M at 3 sampled stages (5/6 plateau)",
               fontweight="bold", fontsize=9.5, loc="left", pad=3)
ax_b.legend(fontsize=6, frameon=False, ncol=2, loc="lower left")

# c SM 判据条形（肾 4/10 + 肝 projected/intrinsic + 心组合）
ax_c = fig.add_subplot(outer[1, 0])
ax_c.set_axisbelow(True); ax_c.grid(axis="y", alpha=0.3, lw=0.5)
liv_i = pd.read_csv(rf"{RES}\m8_intrinsic_gradient_liver.csv")
dfk = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
hb = pd.read_csv(rf"{RES}\heart_sm_anchor_v1.csv")
hb_est = hb[hb["ratio"].notna()]
hb_uniq = hb_est.groupby("ct")["plateau"].any()
vals = [dfk["anchor_pass"].sum() / len(dfk),
        liv["plateau_ok"].sum() / len(liv),
        liv_i["plateau_ok"].sum() / len(liv_i),
        liv_i["sm_anchor_ok"].sum() / len(liv_i),
        hb_uniq.sum() / len(hb_uniq)]
labs = ["Kidney\nfull\n(4/10)", "Liver\nprojected\n(5/6)", "Liver\nintrinsic\nslope-ratio (6/6)",
        "Liver intrinsic\n2 criteria\n(5/6; 12 wk NA)", "Heart unique\ntypes (4/4)"]
ax_c.bar(labs, vals, color=["#2980b9", "#27ae60", "#7dcea0", "#52be80", "#8e44ad"],
         edgecolor="k", lw=0.8)
ax_c.set_ylim(0, 1); ax_c.set_ylabel("fraction meeting criterion")
ax_c.tick_params(axis="x", labelsize=6.8)
ax_c.set_title("c  SM criteria met (slope ratio <0.5; stability SD <0.25;\n"
               "    liver 12-week window not sampled)",
               fontweight="bold", fontsize=8.8, loc="left", pad=3)

# d bulk 全寿命四组织 rho（A 轴，a_set）：按器官汇总，避免 204 行标签重叠
ax_d = fig.add_subplot(outer[1, 1])
df = pd.read_csv(rf"{RES}\bulk_geneset_check_by_age.csv")
dfa = df[df["a_set"].astype(str).str.len() > 0].copy()
g = (dfa.groupby("organ")["spearman"]
     .agg(["median", "min", "max", "count"])
     .sort_values("median", ascending=True))
colors = ["#c0392b" if r >= 0.3 else "#e67e22" if r >= 0.0 else "#3498db"
          for r in g["median"]]
y = np.arange(len(g))
ax_d.barh(y, g["median"], color=colors, edgecolor="k", lw=0.5)
ax_d.errorbar(g["median"], y,
              xerr=[g["median"] - g["min"], g["max"] - g["median"]],
              fmt="none", ecolor="#555555", elinewidth=0.8, capsize=1.5)
ax_d.set_yticks(y, [f"{t} (12 pairs)" for t in g.index],
                fontsize=6.5)
ax_d.axvline(0, color="k", lw=0.7)
ax_d.set_xlabel("Spearman ρ with age (bulk, whole lifespan; median and range\nof 12 M×A gene-set pairs, not independent datasets)")
ax_d.set_title("d  Bulk validation across tissues",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig. 2 | Sexual-maturity steady state: cross-organ support and limits",
             fontsize=13, fontweight="bold", y=0.985)
fig.savefig(rf"{FIG}\main_fig2_sm_anchor.png", dpi=160, bbox_inches="tight")
print("main_fig2 saved")
