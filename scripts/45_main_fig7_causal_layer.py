"""Fig 7: 因果层（Perturb-seq 盲判 + 置换/CI 证据 + 机制闭环 + LINCS）。2x2 组合主图。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"; RES = rf"{DIR}\results"; FIG = rf"{DIR}\figures"
plt.rcParams["font.size"] = 8

C_SAFE, C_BREAK, C_NR = "#27ae60", "#c0392b", "#95a5a6"
VALID = ["CRI_ZFX", "CRA_E2F3", "CRA_EZH2", "CRI_STAT3"]
VALID_LBL = {"CRI_ZFX": "CRI-ZFX", "CRA_E2F3": "CRA-E2F3",
             "CRA_EZH2": "CRA-EZH2", "CRI_STAT3": "CRI-STAT3"}

fig = plt.figure(figsize=(13.5, 10.2), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.24,
                    left=0.07, right=0.97, top=0.94, bottom=0.06)

# ---------------- a  盲判散点：A-shift vs identity cost ----------------
ax_a = fig.add_subplot(outer[0, 0])
m = pd.read_csv(rf"{RES}\perturbseq_tf_framework_map.csv")
sig = m[m["safety_call"] != "no_reset"]
ax_a.scatter(m.loc[m.safety_call == "no_reset", "identity_cost"],
             m.loc[m.safety_call == "no_reset", "A_shift"],
             s=10, c=C_NR, alpha=0.45, lw=0, label="no reset (n=323)")
ax_a.scatter(sig.loc[sig.safety_call == "safe", "identity_cost"],
             sig.loc[sig.safety_call == "safe", "A_shift"],
             s=26, c=C_SAFE, lw=0.4, edgecolors="k", label="safe window (n=42)")
ax_a.scatter(sig.loc[sig.safety_call == "identity_break", "identity_cost"],
             sig.loc[sig.safety_call == "identity_break", "A_shift"],
             s=26, c=C_BREAK, marker="^", lw=0.4, edgecolors="k",
             label="identity-breaking (n=6)")
ax_a.axvspan(0, 0.5, ymin=0, ymax=0.5, color=C_SAFE, alpha=0.10, zorder=0)
ax_a.axhline(0, color="k", lw=0.6, ls="--"); ax_a.axvline(0.5, color="k", lw=0.6, ls="--")
ax_a.text(0.02, -0.02, "safe window\n(A-shift < 0, cost < 0.5 SD)", fontsize=6.5,
          color="#1e8449", va="top")
LBL_OFF = {"CRI_ZFX": (-30, -26), "CRA_E2F3": (-58, -14),
           "CRA_EZH2": (-14, 12), "CRI_STAT3": (10, -4)}
for _, r in m[m.pert.isin(VALID)].iterrows():
    ax_a.scatter(r.identity_cost, r.A_shift, s=90, marker="*", c="#8e44ad",
                 edgecolors="k", lw=0.5, zorder=5)
    ax_a.annotate(f"{VALID_LBL[r.pert]} ({r.A_shift:.2f}, {r.identity_cost:.2f})",
                  (r.identity_cost, r.A_shift), textcoords="offset points",
                  xytext=LBL_OFF[r.pert], fontsize=6.5, color="#8e44ad",
                  fontweight="bold",
                  arrowprops=dict(arrowstyle="-", color="#8e44ad", lw=0.5))
ax_a.set_xlabel("Identity cost (SD, same-library NT reference)")
ax_a.set_ylabel("A-axis shift (SD; negative = youngward)")
ax_a.set_ylim(-0.75, 0.75)
ax_a.legend(fontsize=6.5, loc="upper right", framealpha=0.9)
ax_a.set_title("a  Blind-call scatter: 371 TF perturbations, 4/4 validated hits in window",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- b  验证 TF 森林图：bootstrap 95% CI ----------------
ax_b = fig.add_subplot(outer[0, 1])
st = pd.read_csv(rf"{RES}\perturbseq_tf_framework_stats.csv")
v = st[st.pert.isin(VALID)].copy()
v["order"] = v.pert.map({p: i for i, p in enumerate(VALID)})
v = v.sort_values("order", ascending=False)
y = np.arange(len(v))
for i, (_, r) in enumerate(v.iterrows()):
    ax_b.plot([r.boot_lo, r.boot_hi], [i, i], color="#8e44ad", lw=2, solid_capstyle="round")
    ax_b.scatter(r.A_shift, i, s=40, c="#8e44ad", zorder=3, edgecolors="k", lw=0.4)
ax_b.axvline(0, color="k", lw=0.8, ls="--")
ax_b.set_yticks(y); ax_b.set_yticklabels([VALID_LBL[p] for p in v.pert])
for i, (_, r) in enumerate(v.iterrows()):
    ax_b.text(r.boot_hi + 0.03, i,
              f"perm p={r.A_perm_p:.3f}, q={min(r.q_perm, r.q_mwu):.3f}, n={r.n_cells}",
              fontsize=6.5, va="center")
ax_b.set_xlabel("A-axis shift (SD) with bootstrap 95% CI (1,000 resamples)")
ax_b.set_xlim(-1.0, 0.45)
ax_b.set_title("b  Experimentally validated rejuvenating TFs: CIs exclude zero",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- c  机制闭环：safe vs no_reset 三轴位移 ----------------
ax_c = fig.add_subplot(outer[1, 0])
ar = pd.read_csv(rf"{RES}\perturbseq_axis_response.csv")
axes_lab = [("IFN", "Interferon axis"), ("MHC2", "MHC-II axis"), ("TARGET", "Target axis")]
x = np.arange(3); w = 0.38
stats_txt = ["MWU p = 3.8e-4", "MWU p = 0.47", "CRI-STAT3: −0.215 (strongest of 371)"]
for k, (ax_key, lab) in enumerate(axes_lab):
    sub = ar[ar.axis == ax_key]
    s = sub[sub.safety_call_fdr == "safe"].axis_shift      # n=29 safe
    nr = sub[sub.safety_call_fdr == "no_reset"].axis_shift
    ax_c.bar(k - w/2, s.mean(), w, color=C_SAFE, edgecolor="k", lw=0.5,
             label="safe TFs (n=29)" if k == 0 else None)
    ax_c.bar(k + w/2, nr.mean(), w, color=C_NR, edgecolor="k", lw=0.5,
             label="non-resetting TFs (n=336)" if k == 0 else None)
    ax_c.errorbar(k - w/2, s.mean(), yerr=s.std()/np.sqrt(len(s)), color="k", lw=0.8, capsize=2)
    ax_c.errorbar(k + w/2, nr.mean(), yerr=nr.std()/np.sqrt(len(nr)), color="k", lw=0.8, capsize=2)
    ax_c.text(k, max(s.mean(), nr.mean(), 0) + 0.006, stats_txt[k], ha="center", fontsize=6.5)
st3 = ar[(ar.pert == "CRI_STAT3") & (ar.axis == "TARGET")]
ax_c.scatter(2 - w/2, st3.axis_shift.iloc[0], s=90, marker="*", c="#8e44ad",
             edgecolors="k", lw=0.5, zorder=5)
ax_c.axhline(0, color="k", lw=0.6)
ax_c.set_xticks(x); ax_c.set_xticklabels([lab for _, lab in axes_lab])
ax_c.set_ylabel("Axis shift vs same-library NT (log1p-CPM units)")
ax_c.legend(fontsize=6.5, loc="lower left")
ax_c.set_title("c  Mechanism loop: safe TFs suppress IFN; CRI-STAT3 suppresses target axis",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- d  LINCS 逆转 top15 ----------------
ax_d = fig.add_subplot(outer[1, 1])
l = pd.read_csv(rf"{RES}\lincs_aaxis_reversal_top.csv").head(15).iloc[::-1]
P38 = {"SB-203580", "doramapimod", "TAK-715", "SB-239063"}
JAK = {"ruxolitinib"}
colors = ["#c0392b" if n in P38 else ("#e67e22" if n in JAK else "#95a5a6")
          for n in l.pert_iname]
ax_d.barh(np.arange(len(l)), l.conn_median, color=colors, edgecolor="k", lw=0.4)
ax_d.set_yticks(np.arange(len(l))); ax_d.set_yticklabels(l.pert_iname, fontsize=7)
ax_d.axvline(0, color="k", lw=0.8)
ax_d.set_xlabel("Median connectivity (young direction < 0; plate-controlled z)")
from matplotlib.patches import Patch
ax_d.legend(handles=[Patch(fc="#c0392b", label="p38α/MAPK14 inhibitors"),
                     Patch(fc="#e67e22", label="JAK1/2 inhibitor")],
            fontsize=6.5, loc="lower right")
ax_d.text(0.03, 0.05,
          "4/4 p38α inhibitors in top 12 (hypergeom. p = 2.2e-6)\n"
          "8/13 MAPK/JAK family in top 20 (p = 1.9e-7)\n"
          "rapalogs rank 209/218 — aging direction (negative control)",
          transform=ax_d.transAxes, fontsize=6.5,
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999", alpha=0.9))
ax_d.set_title("d  LINCS L1000: pharmacological reversal converges on inflammatory axis",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 7 | Causal layer — Perturb-seq blind calls, mechanism loop, and drug reversal",
             fontsize=13, fontweight="bold", y=0.99)
fig.savefig(rf"{FIG}\main_fig7_causal_layer.png", dpi=160, bbox_inches="tight")
print("main_fig7 saved")
