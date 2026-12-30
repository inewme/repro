"""任务 6：identity_cost 阈值敏感性分析（0.3 / 0.5 / 0.7 / 1.0 SD）。

目的：回应「0.5 SD 阈值任意」的审稿质疑——展示安全窗成员对阈值选择的
稳健性/敏感性，并给出阈值选择的定量依据（参照分布的离群判据）。

口径（与 17/21 脚本一致）：
  - identity_cost = max(主谱系 own_loss, 非祖类型祖分获得)，参照 old_control SD
  - A 重置达标 = shift_to_young 显著（reprog_vs_old_p < 0.05，方向向年轻）
  - 安全窗 = A 重置达标 且 identity_cost < 阈值
  - GSE144600 4F 判别独立于阈值（其 identity_cost 0.85-2.86，任何阈值下都判 break）

附加定量依据：identity_cost 在 old_control 参照下的零假设分布 → 0.5 SD 对应
单侧 p≈0.31（正态），不是统计显著性线而是「保守工程线」；对照 0.743（p=0.23）
与 qNSC 1.05（真实去分化）的间距说明区分度。

输出: results/threshold_sensitivity_v1.csv
      figures/fig_threshold_sensitivity.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

df = pd.read_csv(rf"{RES}\score_system_v1.csv")
g14 = pd.read_csv(rf"{RES}\gse144600_liver_validation.csv")

A_RESET_P = 0.05
THRESHOLDS = [0.3, 0.5, 0.7, 1.0]

rows = []
for th in THRESHOLDS:
    ok = df["A_reset_ok"] & (df["identity_cost"] < th)
    members = df.loc[ok, "ct"].tolist()
    # 4F 判别在同一阈值下
    brk = (g14["identity_cost"] >= th).sum()
    rows.append({
        "threshold_SD": th,
        "one_sided_p_if_null": round(float(norm.sf(th)), 3),
        "n_safe_oskm": len(members),
        "safe_members": "; ".join(members),
        "n_4F_break": int(brk),
        "n_4F_total": len(g14),
        "qNSC_verdict": "break" if 1.053 >= th else "safe",
        "astrocyte_verdict": "break" if 0.501 >= th else "safe",
    })
out = pd.DataFrame(rows)
out.to_csv(rf"{RES}\threshold_sensitivity_v1.csv", index=False)
print(out[["threshold_SD", "one_sided_p_if_null", "n_safe_oskm",
           "n_4F_break", "qNSC_verdict", "astrocyte_verdict"]].to_string(index=False))

# 分离度：OSKM 安全类型 vs 4F 的 identity_cost 分布间距
oskm_cost = df["identity_cost"]
print("\nOSKM identity_cost 分布:",
      {ct: round(float(c), 2) for ct, c in zip(df["ct"], oskm_cost)})
print("4F identity_cost:",
      {ct: round(float(c), 2) for ct, c in zip(g14["ct"], g14["identity_cost"])})

# 图：阈值扫描 + 两分布对比
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

ax = axes[0]
ths = np.linspace(0.1, 1.5, 60)
n_safe = [(df["A_reset_ok"] & (df["identity_cost"] < t)).sum() for t in ths]
n_brk = [(g14["identity_cost"] >= t).sum() for t in ths]
ax.plot(ths, n_safe, marker="", lw=1.8, color="#27ae60", label="OSKM safe (of 11)")
ax.plot(ths, n_brk, lw=1.8, color="#c0392b", label="4F identity-break (of 4)")
for th in THRESHOLDS:
    ax.axvline(th, ls=":", lw=0.7, color="#95a5a6")
ax.scatter([0.5], [7], s=70, zorder=5, color="#e67e22", edgecolor="k")
ax.annotate("chosen 0.5 SD\n(7/11 vs 4/4)", xy=(0.5, 7), xytext=(0.62, 4.2),
            fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.7))
ax.set_xlabel("identity-cost threshold (SD, old-control reference)")
ax.set_ylabel("n types")
ax.legend(fontsize=7.5)
ax.set_title("A. threshold sweep: window membership vs 4F break",
             fontweight="bold", fontsize=9, loc="left")

ax = axes[1]
cols = ["#27ae60" if (ok_reset and c < 0.5)
        else "#f39c12" if ok_reset else "#bdc3c7"
        for ok_reset, c in zip(df["A_reset_ok"], df["identity_cost"])]
cts = df["ct"]
y = np.arange(len(df))
ax.barh(y, df["identity_cost"], color=cols, edgecolor="k", lw=0.4)
ax.scatter(g14["identity_cost"], np.arange(len(g14)) - 0.0 + len(df) + 0.8,
           marker="X", s=90, color="#c0392b", edgecolor="k")
ax.set_yticks(list(y) + list(len(df) + 0.8 + np.arange(len(g14))),
              list(cts) + ["4F:" + c for c in g14["ct"]], fontsize=6.5)
ax.axvline(0.5, color="#e67e22", ls="--", lw=1.0)
ax.set_xlabel("identity cost (SD)")
ax.set_title("B. per-type identity cost (green = in safe window @0.5)",
             fontweight="bold", fontsize=9, loc="left")
fig.tight_layout()
fig.savefig(rf"{FIG}\fig_threshold_sensitivity.png", dpi=200)
print("figure saved")
