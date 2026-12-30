"""Fig 8: 跨物种泛化与前瞻预测卡总览。2x2 组合主图。
a GTEx 46 单元 A 轴 rho（按组织群着色，脑高亮）；b 恒河猴 32 组织同款；
c P18-P21 前瞻预测判定卡；d 预测矩阵（21 条）分层总览。"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch

DIR = r"D:\code\bioinformatics\repro"; RES = rf"{DIR}\results"; FIG = rf"{DIR}\figures"
plt.rcParams["font.size"] = 8

C_BRAIN, C_GI, C_SAFE, C_PART, C_BREAK, C_NR = "#8e44ad", "#e67e22", "#27ae60", "#f39c12", "#c0392b", "#b0b0b0"
VERDICT_C = {"支持": C_SAFE, "部分": C_PART, "证伪/不可判定": C_BREAK}
VERDICT_EN = {"支持": "SUPPORTED", "部分": "PARTIAL", "证伪/不可判定": "FALSIFIED"}

fig = plt.figure(figsize=(13.5, 11.0), dpi=110)
outer = gs.GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.30,
                    left=0.16, right=0.97, top=0.92, bottom=0.05)

# ---------------- a  GTEx 46 单元 rho ----------------
ax_a = fig.add_subplot(outer[0, 0])
g = pd.read_csv(rf"{RES}\gtex_tissue_rhos.csv").sort_values("rho").reset_index(drop=True)
y = np.arange(len(g))
GI = {"Esophagus", "Colon", "Stomach", "Small Intestine"}
def _color_a(r):
    if r.smts == "Brain": return C_BRAIN
    if r.smts in GI: return C_GI
    return "#7f8c8d"
cols = np.array([_color_a(r) for _, r in g.iterrows()])
sig = (g.q < 0.05).values
ax_a.scatter(g.rho.values[~sig], y[~sig], s=22, c=cols[~sig], alpha=0.40, lw=0, zorder=2)
ax_a.scatter(g.rho.values[sig], y[sig], s=30, c=cols[sig], alpha=1.0, lw=0.5,
             edgecolors="k", zorder=3)
ax_a.axvline(0, color="k", lw=0.8, ls="--")
ax_a.set_yticks(y); ax_a.set_yticklabels(g.smtsd, fontsize=6)
for lbl, smts in zip(ax_a.get_yticklabels(), g.smts):
    if smts == "Brain": lbl.set_color(C_BRAIN); lbl.set_fontweight("bold")
    elif smts in GI: lbl.set_color(C_GI)
ax_a.set_xlabel("A-axis signature vs donor age, Spearman ρ (GTEx, 980 donors, 6 age bins)")
ax_a.set_xlim(-0.40, 0.48)
ax_a.text(0.97, 0.04,
          "Brain (11 regions): all positive, 9 significant — Stouffer z = 10.65\n"
          "GI high-turnover units concordantly negative (filled = q<0.05)",
          transform=ax_a.transAxes, fontsize=6.5, ha="right",
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999", alpha=0.9))
ax_a.set_title("a  P18 | GTEx: mouse core tracks age across 46 human units",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- b  恒河猴 32 组织 rho ----------------
ax_b = fig.add_subplot(outer[0, 1])
m = pd.read_csv(rf"{RES}\task47_tissue_rhos.csv").sort_values("rho").reset_index(drop=True)
y = np.arange(len(m))
BRAIN_M = {"Frontal_pole", "Hippocampus", "Hypothalamus",
           "Superior_temporal_gyrus", "Supramarginal_gyrus"}
def _color_b(r):
    if r.tissue in BRAIN_M: return C_BRAIN
    return "#7f8c8d"
cols = np.array([_color_b(r) for _, r in m.iterrows()])
sig = (m.q < 0.05).values
ax_b.scatter(m.rho.values[~sig], y[~sig], s=22, c=cols[~sig], alpha=0.40, lw=0, zorder=2)
ax_b.scatter(m.rho.values[sig], y[sig], s=30, c=cols[sig], alpha=1.0, lw=0.5,
             edgecolors="k", zorder=3)
ax_b.axvline(0, color="k", lw=0.8, ls="--")
ax_b.set_yticks(y); ax_b.set_yticklabels([t.replace("_", " ") for t in m.tissue], fontsize=6)
for lbl, t in zip(ax_b.get_yticklabels(), m.tissue):
    if t in BRAIN_M: lbl.set_color(C_BRAIN); lbl.set_fontweight("bold")
ax_b.set_xlabel("A-axis signature vs age, Spearman ρ (rhesus macaque, 17 females, 3–27 y)")
ax_b.set_xlim(-0.55, 1.05)
ax_b.text(0.97, 0.04,
          "Pan-tissue drift conserved: 26/32 positive, 14 significant\n"
          "Brain (5 regions) does not replicate the human brain pattern —\n"
          "tissue-level organization is species-specific",
          transform=ax_b.transAxes, fontsize=6.5, ha="right",
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999", alpha=0.9))
ax_b.set_title("b  P21 | Macaque: drift conserved, brain discordant",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- c  P18-P21 前瞻判定卡 ----------------
ax_c = fig.add_subplot(outer[1, 0])
ax_c.set_xlim(0, 1); ax_c.set_ylim(0, 1); ax_c.axis("off")
cards = [
    ("P18", "Mouse pan-organ core signature tracks donor age\nacross human GTEx tissues (pre-registered)",
     "SUPPORTED", C_SAFE, "46 units; brain 11/11 positive, 9 significant"),
    ("P19", "Dietary restriction resets the A axis in mouse\nbulk tissues (prospective, frozen before run)",
     "FALSIFIED", C_BREAK, "aging replicated 8/8, but DR: LTDR z = −0.554, STDR oldward"),
    ("P20", "Human MPTR falls in the OSK reset band;\niPSC does not reset (prospective)",
     "FALSIFIED", C_BREAK, "MPTR pooled d = −0.045; iPSC non-reset confirmed (+0.166)"),
    ("P21", "Macaque pan-tissue A-axis drift is positive\nand brain-concordant (prospective)",
     "PARTIAL", C_PART, "26/32 positive, 14 significant; brain 5 regions discordant"),
]
ys = [0.80, 0.56, 0.32, 0.08]
for (pid, pred, verdict, vc, ev), ytop in zip(cards, ys):
    ax_c.add_patch(FancyBboxPatch((0.02, ytop), 0.96, 0.20,
                                  boxstyle="round,pad=0.008", fc="#fafafa", ec="#aaaaaa", lw=0.8))
    ax_c.text(0.05, ytop + 0.155, pid, fontsize=10, fontweight="bold", color="#2c3e50")
    ax_c.text(0.13, ytop + 0.155, pred, fontsize=7, va="top")
    ax_c.text(0.96, ytop + 0.165, verdict, fontsize=8.5, fontweight="bold",
              color=vc, ha="right")
    ax_c.text(0.13, ytop + 0.028, ev, fontsize=6.5, color="#555555", va="bottom")
ax_c.set_title("c  Prospective prediction cards (criteria frozen before data were examined)",
               fontweight="bold", fontsize=10, loc="left", pad=3)

# ---------------- d  预测矩阵分层总览 ----------------
ax_d = fig.add_subplot(outer[1, 1])
pm = pd.read_csv(rf"{RES}\prediction_matrix.csv", encoding="utf-8-sig")
pm["verdict"] = pm["verdict"].str.strip()
LAYERS = ["构造", "干预", "机制", "外推"]
LAYER_EN = {"构造": "Construction", "干预": "Intervention", "机制": "Mechanism", "外推": "Extrapolation"}
VCATS = ["支持", "部分", "证伪/不可判定"]
counts = {v: [int(((pm.layer == L) & (pm.verdict == v)).sum()) for L in LAYERS] for v in VCATS}
left = np.zeros(len(LAYERS))
for v in VCATS:
    vals = np.array(counts[v], dtype=float)
    ax_d.barh(np.arange(len(LAYERS))[::-1], vals, left=left, color=VERDICT_C[v],
              edgecolor="k", lw=0.5, label=VERDICT_EN[v])
    for i, val in enumerate(vals):
        if val > 0:
            ax_d.text(left[i] + val / 2, (len(LAYERS) - 1 - i), str(int(val)),
                      ha="center", va="center", fontsize=8, fontweight="bold", color="white")
    left += vals
ax_d.set_yticks(np.arange(len(LAYERS))[::-1])
ax_d.set_yticklabels([LAYER_EN[L] for L in LAYERS], fontsize=8)
ax_d.set_xlabel("Number of pre-registered predictions")
tot = {v: int((pm.verdict == v).sum()) for v in VCATS}
ax_d.set_xlim(0, max(left) + 0.5)
ax_d.text(0.97, 0.93,
          f"21 predictions: {tot['支持']} SUPPORTED / {tot['部分']} PARTIAL / {tot['证伪/不可判定']} FALSIFIED\n"
          "falsifications include prospective cards (P19, P20) —\n"
          "the framework discriminates, it does not confirm everything",
          transform=ax_d.transAxes, fontsize=6.5, ha="right",
          bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999", alpha=0.9))
ax_d.legend(fontsize=6.5, loc="lower right", framealpha=0.9)
ax_d.set_title("d  Prediction matrix overview by framework layer",
               fontweight="bold", fontsize=10, loc="left", pad=3)

fig.suptitle("Fig 8 | Cross-species conservation and forward prediction of the two-axis framework",
             fontsize=13, fontweight="bold", y=0.985)
fig.savefig(rf"{FIG}\main_fig8_crossspecies_predictions.png", dpi=160, bbox_inches="tight")
print("main_fig8 saved")
