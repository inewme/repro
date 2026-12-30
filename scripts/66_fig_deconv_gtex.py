# -*- coding: utf-8 -*-
"""task51 脚本 66：GTEx 反卷积主图（fig_deconv_gtex）+ 判读汇总打印。

冻结判定（kernel 内已算）：N_fit=0 → D1/D2/D3 = NO-FIT-UNITS
（z 空间 rel_resid 0.94-0.99 普遍 >0.5 gate；预注册阴性可能条款触发）。
本脚本 = 归档 + BH q + descriptive post-hoc 汇总 + 主图。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
KO = os.path.join(DIR, "kaggle_output", "task51_gtex_deconv")
RES = os.path.join(DIR, "results")

S = pd.read_csv(os.path.join(KO, "gtex_deconv_summary.csv"))
T = pd.read_csv(os.path.join(KO, "gtex_deconv_types.csv"))
S.to_csv(os.path.join(RES, "gtex_deconv_summary.csv"), index=False)
T.to_csv(os.path.join(RES, "gtex_deconv_types.csv"), index=False)

# BH q（E1 免疫占比，46 单元）
ps = S["p_immune"].values
n = len(ps)
idx = np.argsort(ps)
qs = np.empty(n)
prev = 1.0
for r, i in enumerate(idx[::-1]):
    rank = n - r
    prev = min(prev, ps[i] * n / rank)
    qs[i] = prev
S["q_immune"] = qs
S.to_csv(os.path.join(RES, "gtex_deconv_summary.csv"), index=False)

# ---- descriptive post-hoc 汇总（明确标注）----
brain = S[S["smts"] == "Brain"]
gi = S[S["smtsd"].isin(["Colon - Transverse", "Colon - Sigmoid",
                        "Esophagus - Mucosa", "Small Intestine - Terminal Ileum"])]
cov = S[S["coverage"] == "covered"]
print("=== 冻结判定 ===")
print("N_fit=0（rel_resid 中位 %.2f-%.2f 普遍 >0.5 且 sd_pred/obs %.2f-%.2f <0.1）"
      % (S["rel_resid_med"].min(), S["rel_resid_med"].max(),
         S["sd_pred_over_obs"].min(), S["sd_pred_over_obs"].max()))
print("D1/D2/D3 = NO-FIT-UNITS（不可识别，阴性可能条款触发）")
print("\n=== post-hoc descriptive（不进判定）===")
b_sig = brain[(brain["q_immune"] < 0.05) & (brain["rho_age_immune"] > 0)]
print(f"脑区: immune 正显著 {len(b_sig)}/{len(brain)}；"
      f"immune rho 全正 {int((brain['rho_age_immune']>0).sum())}/{len(brain)}")
same = np.sign(brain["rho_age_fitted"]) == np.sign(brain["rho_age_a_obs"])
ratio_ok = brain["ratio"] >= 0.5
print(f"脑区 fitted/obs 同号 {int(same.sum())}/{len(brain)}；"
      f"ratio>=0.5 {int((same & ratio_ok).sum())}/{len(brain)}")
g_same = np.sign(gi["rho_age_fitted"]) == np.sign(gi["rho_age_a_obs"])
g_ratio = gi["ratio"] >= 0.5
print(f"GI 负向 4 单元: 同号 {int(g_same.sum())}/4, ratio>=0.5 {int(g_ratio.sum())}/4, "
      f"ratio 中位 {gi['ratio'].median():.2f}, immune 负显著 "
      f"{int(((gi['q_immune']<0.05)&(gi['rho_age_immune']<0)).sum())}/4")
c_same = np.sign(cov["rho_age_fitted"]) == np.sign(cov["rho_age_a_obs"])
print(f"covered {len(cov)} 单元: 同号 {int(c_same.sum())}/{len(cov)}, "
      f"ratio 中位 {cov['ratio'].median():.2f}")
all_ratio = S[S["ratio"] < 5]
print(f"全 46 单元（ratio<5 剔 4 个近零分母）: 同号 "
      f"{int((np.sign(all_ratio['rho_age_fitted'])==np.sign(all_ratio['rho_age_a_obs'])).sum())}/{len(all_ratio)}")

# ---- 主图 ----
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
ax = axes[0]
masks = [("Brain", brain, "#8e44ad"), ("GI neg", gi, "#2c7fb8"),
         ("covered", cov, "#c0392b")]
plot_bg = S.drop(brain.index).drop(gi.index).drop(cov.index)
ax.scatter(plot_bg["rho_age_a_obs"], plot_bg["rho_age_fitted"],
           facecolors="none", edgecolors="#bbbbbb", s=30, lw=1, label="other")
for name, d, c in masks:
    ax.scatter(d["rho_age_a_obs"], d["rho_age_fitted"], color=c, s=46,
               label=name, zorder=3)
lim = [-0.42, 0.42]
ax.plot(lim, lim, "--", color="#aaaaaa", lw=1)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.axhline(0, color="#dddddd", lw=0.8); ax.axvline(0, color="#dddddd", lw=0.8)
ax.set_xlabel(r"$\rho$(age, $A_{obs}$)  [task44 v4 frozen]")
ax.set_ylabel(r"$\rho$(age, composition-fitted)")
ax.set_title("A", loc="left", fontweight="bold")
ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.text(0.03, 0.97, "46 units; hard-control PASS (rho=v4)",
        transform=ax.transAxes, va="top", fontsize=8.5)

ax = axes[1]
Ss = S.sort_values("rho_age_immune")
cols = ["#c0392b" if (q < 0.05 and v > 0) else
        "#3465a4" if (q < 0.05 and v < 0) else "#cccccc"
        for v, q in zip(Ss["rho_age_immune"], Ss["q_immune"])]
ax.barh(np.arange(len(Ss)), Ss["rho_age_immune"], color=cols, height=0.72)
ax.set_yticks(np.arange(len(Ss)))
labels = [t if t.startswith(("Brain", "Colon", "Esophagus - Mucosa",
                             "Small Intestine", "Artery", "Liver", "Lung",
                             "Muscle", "Nerve")) else ""
          for t in Ss["smtsd"]]
ax.set_yticklabels(labels, fontsize=6.5)
ax.axvline(0, color="#555555", lw=0.8)
ax.set_xlabel(r"$\rho$(age, immune fraction)   [colored: BH q<0.05]")
ax.set_title("B", loc="left", fontweight="bold")
nb = len(b_sig)
ax.text(0.97, 0.97, f"Brain immune-up sig {nb}/11; GI immune-down sig "
        f"{int(((gi['q_immune']<0.05)&(gi['rho_age_immune']<0)).sum())}/4",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.5)

fig.suptitle("GTEx bulk A-axis deconvolution (TMS pan-organ ref, frozen "
             "gate NOT IDENTIFIABLE; panels descriptive/post-hoc)",
             fontsize=10, y=1.01)
fig.tight_layout()
out = os.path.join(DIR, "figures", "fig_deconv_gtex.png")
fig.savefig(out, dpi=200, bbox_inches="tight")
print("\nsaved:", out)
