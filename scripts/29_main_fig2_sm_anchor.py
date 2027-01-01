"""Fig 2: SM 稳态锚点（2x2，肾/肝复现 + bulk 全寿命四组织 rho；主图字号放大）。"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
import anndata as ad
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"; FIG = rf"{DIR}\figures"
H5 = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
STAGE_ORDER = ["embryo_E16.5", "newborn_P0", "juvenile_3w",
               "mature_12w", "middle_52w", "aged_92w"]
STAGE_SHORT = ["E16.5", "P0", "3w", "12w", "52w", "92w"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.labelsize": 8.4,
    "axes.titlesize": 9.0,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.2,
    "axes.linewidth": 0.8,
})

fig = plt.figure(figsize=(7.2, 5.75), dpi=250)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.44, wspace=0.26,
                    left=0.08, right=0.985, top=0.905, bottom=0.12)

# a 肾 SM 锚点（直接绘制，使图框与其余面板同尺寸）
ax_a = fig.add_subplot(outer[0, 0])
obs = ad.read_h5ad(H5, backed="r").obs[["ct", "stage", "sm_score"]].copy()
grp = (obs.groupby(["ct", "stage"], observed=True)
       .agg(n=("sm_score", "size"), val=("sm_score", "median"))
       .reset_index())
grp = grp[grp["n"] >= 200]
dfk = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
for ct in dfk["ct"]:
    g = grp[grp["ct"] == ct].set_index("stage")
    order = [s for s in STAGE_ORDER if s in g.index]
    xs = [STAGE_ORDER.index(s) for s in order]
    ax_a.plot(xs, g.loc[order, "val"], marker="o", ms=3.4, lw=1.1, alpha=0.72)
ax_a.axvline(3, ls="--", c="gray", lw=0.8)
ax_a.set_xticks(range(len(STAGE_ORDER)), STAGE_SHORT)
ax_a.set_xticklabels(STAGE_SHORT, rotation=30, ha="right")
ax_a.set_ylabel("SM functional score (median)")
ax_a.set_title("a  Kidney: SM score across lifespan", fontweight="bold",
               fontsize=9.0, loc="left", pad=2)

# b 肝 SM 锚点（3 个采样阶段重画；12 周 SM 窗仅作参考，数据止于 P56=8 周）
ax_b = fig.add_subplot(outer[0, 1])
liv = pd.read_csv(rf"{RES}\gse171993_liver_mcoord.csv")
xw = [0.14, 3.0, 8.0]
for _, r in liv.iterrows():
    ax_b.plot(xw, [r.M_P1, r.M_3w, r.M_P56], marker="o", lw=1.2, ms=4,
              label=str(r.ct))
ax_b.axvline(12, color="#555555", lw=0.9, ls="--")
ax_b.text(8.3, ax_b.get_ylim()[1] * 0.96, "SM window\n(12 wk; not sampled)",
          fontsize=7.0, va="top", ha="left")
ax_b.set_xlim(0, 14)
ax_b.set_xlabel("Postnatal age (weeks; P1, 3 wk, P56 = 8 wk)")
ax_b.set_ylabel("Projected M coordinate")
ax_b.set_title("b  Liver: M at 3 stages (5/6 plateau)",
               fontweight="bold", fontsize=8.9, loc="left", pad=2)
ax_b.legend(fontsize=7.0, frameon=False, ncol=2, loc="lower left",
            handlelength=1.4, columnspacing=0.8)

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
labs = ["Kidney\n4/10", "Liver proj.\n5/6", "Liver intr.\nslope 6/6",
        "Liver intr.\n2 criteria\n5/6", "Heart\n4/4"]
ax_c.bar(labs, vals, width=0.45,
         color=["#2980b9", "#27ae60", "#7dcea0", "#52be80", "#8e44ad"],
         edgecolor="k", lw=0.8)
ax_c.set_ylim(0, 1); ax_c.set_ylabel("fraction meeting criterion")
ax_c.tick_params(axis="x", labelsize=7.4)
ax_c.set_title("c  SM criteria met (slope ratio <0.5;\n    stability SD <0.25; liver 12 wk NA)",
               fontweight="bold", fontsize=8.6, loc="left", pad=2)

# d bulk 全寿命多组织 rho（A 轴，a_set）：按器官汇总，避免 204 行标签重叠
ax_d = fig.add_subplot(outer[1, 1])
df = pd.read_csv(rf"{RES}\bulk_geneset_check_by_age.csv")
dfa = df[df["a_set"].astype(str).str.len() > 0].copy()
g = (dfa.groupby("organ")["spearman"]
     .agg(["median", "min", "max", "count"])
     .sort_values("median", ascending=True))
colors = ["#c0392b" if r >= 0.3 else "#e67e22" if r >= 0.0 else "#3498db"
          for r in g["median"]]
y = np.arange(len(g))
ax_d.barh(y, g["median"], color=colors, edgecolor="k", lw=0.5, height=0.72)
ax_d.errorbar(g["median"], y,
              xerr=[g["median"] - g["min"], g["max"] - g["median"]],
              fmt="none", ecolor="#555555", elinewidth=0.8, capsize=1.5)
ax_d.set_yticks(y, [str(t).replace("_", " ") for t in g.index], fontsize=7.2)
ax_d.axvline(0, color="k", lw=0.7)
ax_d.set_xlabel("Spearman \u03c1 with age (bulk, whole lifespan;\n12 M\u00d7A gene-set pairs per tissue)",
                fontsize=8.2)
ax_d.set_title("d  Bulk validation across tissues",
               fontweight="bold", fontsize=9.0, loc="left", pad=2)

fig.suptitle("Fig. 2 | Sexual-maturity steady state: cross-organ support and limits",
             fontsize=11.2, fontweight="bold", y=0.985)
fig.savefig(rf"{FIG}\main_fig2_sm_anchor.png", dpi=250)
plt.close(fig)
print("main_fig2 saved")
