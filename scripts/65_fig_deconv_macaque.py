# -*- coding: utf-8 -*-
"""task51 脚本 65：猴反卷积 ED 图（ED_fig13）。

面板 A：逐组织 rho(age, A_obs) vs rho(age, composition-fitted) 散点
        （covered 实心 / coverage_limited 空心，对角线=完全组成解释）。
面板 B：逐组织 immune 占比 vs age 的 rho 条形图（正红负蓝）。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
S = pd.read_csv(os.path.join(DIR, "results", "macaque_deconv_summary.csv"))

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

ax = axes[0]
cov = S["coverage"] == "covered"
ax.scatter(S.loc[~cov, "rho_age_a_obs"], S.loc[~cov, "rho_age_fitted"],
           facecolors="none", edgecolors="#999999", s=42, lw=1.1,
           label="coverage-limited (n=24)")
ax.scatter(S.loc[cov, "rho_age_a_obs"], S.loc[cov, "rho_age_fitted"],
           color="#c0392b", s=52, label="covered (n=8)")
lim = [-0.55, 1.05]
ax.plot(lim, lim, "--", color="#bbbbbb", lw=1)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.axhline(0, color="#dddddd", lw=0.8); ax.axvline(0, color="#dddddd", lw=0.8)
ax.set_xlabel(r"$\rho$(age, $A_{obs}$)")
ax.set_ylabel(r"$\rho$(age, composition-fitted)")
ax.set_title("A", loc="left", fontweight="bold")
ax.legend(frameon=False, fontsize=8.5)
r_med = S["ratio"].median()
ax.text(0.03, 0.95, f"median ratio={r_med:.2f}\nsame-sign {int((np.sign(S['rho_age_fitted'])==np.sign(S['rho_age_a_obs'])).sum())}/{len(S)}",
        transform=ax.transAxes, va="top", fontsize=8.5)

ax = axes[1]
Ss = S.sort_values("rho_age_immune")
colors = ["#c0392b" if v > 0 else "#3465a4" for v in Ss["rho_age_immune"]]
ax.barh(np.arange(len(Ss)), Ss["rho_age_immune"], color=colors, height=0.72)
ax.set_yticks(np.arange(len(Ss)))
ax.set_yticklabels(Ss["tissue"], fontsize=6.5)
ax.axvline(0, color="#555555", lw=0.8)
ax.set_xlabel(r"$\rho$(age, immune fraction)")
ax.set_title("B", loc="left", fontweight="bold")
npos = int((S["rho_age_immune"] > 0).sum())
ax.text(0.97, 0.97, f"pos {npos}/{len(S)} (binomial p=0.007)",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.5)

fig.suptitle("Macaque bulk A-axis: composition vs intrinsic deconvolution "
             "(TMS pan-organ reference, 32 tissues x 17 monkeys)",
             fontsize=10, y=1.005)
fig.tight_layout()
out = os.path.join(DIR, "figures", "ED_fig13_deconv_macaque.png")
fig.savefig(out, dpi=200, bbox_inches="tight")
print("saved:", out)
