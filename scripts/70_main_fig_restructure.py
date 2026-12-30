"""Reviewer response M11: compress 8 main figures -> 6 (figures_restructure/).

Mapping (old submission_NatureAging/main_figN -> figures_restructure/new_main_figN):
  new 1 <- old 1 (decoupling / construction)          [byte copy]
  new 2 <- old 2 (SM anchor)                          [byte copy]
  new 3 <- old 3 (OSKM reset)                         [byte copy]
  new 4 <- old 4 (escape discriminant) + old 5 (intervention map), panels a-h
          -> re-rendered here (also fixes the broken text-table panel "a" of old fig5)
  new 5 <- old 6 (human validation / cross-species)   [byte copy]
  new 6 <- old 7 (causal layer) + old 8 (cross-species predictions), panels a-h
          -> re-rendered here

Nothing under figures/ or submission_NatureAging/ is modified.
Sources: figures/*.png panels + results/*.csv (same inputs as scripts 28-33/45/67).
"""
from __future__ import annotations

import os
import shutil
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch
from PIL import Image

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
SUB = FIG
OUT = rf"{DIR}\figures_restructure"
os.makedirs(OUT, exist_ok=True)

plt.rcParams["font.size"] = 8
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["legend.fontsize"] = 7

C_SAFE, C_BREAK, C_NR = "#27ae60", "#c0392b", "#95a5a6"
C_BRAIN, C_GI, C_PART = "#8e44ad", "#e67e22", "#f39c12"
VERDICT_C = {"支持": C_SAFE, "部分": C_PART, "证伪/不可判定": C_BREAK}
VERDICT_EN = {"支持": "SUPPORTED", "部分": "PARTIAL", "证伪/不可判定": "FALSIFIED"}


def imshow_panel(ax, path, title):
    ax.imshow(Image.open(path))
    ax.axis("off")
    ax.set_title(title, fontweight="bold", fontsize=10, loc="left", pad=3)


# =====================================================================
# 1-3, 5: byte copies of existing finished figures (no re-render)
# =====================================================================
COPIES = [
    ("main_fig1_decoupling.png", "new_main_fig1.png"),
    ("main_fig2_sm_anchor.png", "new_main_fig2.png"),
    ("main_fig3_oskm_reset.png", "new_main_fig3.png"),
    ("main_fig6_human_validation.png", "new_main_fig5.png"),
]
for src, dst in COPIES:
    shutil.copyfile(os.path.join(SUB, src), os.path.join(OUT, dst))
    print(f"copied {src} -> {dst}")


# =====================================================================
# new_main_fig4 = old Fig 4 (a-d) + old Fig 5 (e-h)
# =====================================================================
def new_fig4():
    fig = plt.figure(figsize=(13.5, 19.0), dpi=110)
    outer = gs.GridSpec(4, 2, figure=fig, hspace=0.34, wspace=0.24,
                        left=0.08, right=0.96, top=0.955, bottom=0.04)

    # ---- a  M-axis escape (panel PNG, as in script 31) ----
    ax_a = fig.add_subplot(outer[0, 0])
    imshow_panel(ax_a, rf"{FIG}\fig_mescape_gse106340.png",
                 "a  M-axis escape in full reprogramming (MEF \u2192 iPSC)")

    # ---- b  20% escape threshold (redrawn from CSV, script 31) ----
    ax_b = fig.add_subplot(outer[0, 1])
    df = pd.read_csv(rf"{RES}\m_escape_gse106340.csv")
    order = ["D0", "D2", "D4", "D6", "D8", "D9", "D10", "D11", "D12", "D16", "iPSC"]
    pos = {t: i for i, t in enumerate(order)}
    for route, col in zip(["serum", "2i"], ["#c0392b", "#27ae60"]):
        g = df[df["route"] == route].copy()
        g["x"] = g["tp"].map(pos)
        g = g.sort_values("x")
        ax_b.plot(g["x"], g["escape_median"], marker="o", ms=5, lw=1.4,
                  color=col, label=route)
    ax_b.axhline(0.67, color="#e67e22", ls="--", lw=1.0,
                 label="20% of iPSC displacement = 0.67 z")
    ax_b.axhline(1.41, color="#95a5a6", ls=":", lw=0.8,
                 label="D0 baseline dispersion")
    ax_b.set_xticks(range(len(order)), order, rotation=35, ha="right", fontsize=6.5)
    ax_b.set_xlabel("reprogramming day")
    ax_b.set_ylabel("M-axis L2 from D0 centroid (z)")
    ax_b.legend(fontsize=6.5)
    ax_b.set_title("b  20% escape rule threshold", fontweight="bold",
                   fontsize=10, loc="left", pad=3)

    # ---- c  sustained 4F identity cost (script 31) ----
    ax_c = fig.add_subplot(outer[1, 0])
    g14 = pd.read_csv(rf"{RES}\gse144600_liver_validation.csv")
    x = np.arange(len(g14))
    ax_c.bar(x, g14["identity_cost"], color="#c0392b", edgecolor="k", lw=0.6)
    ax_c.axhline(0.5, color="#e67e22", ls="--", lw=1.0,
                 label="safety threshold 0.5 SD")
    ax_c.set_xticks(x, g14["ct"], rotation=18, fontsize=7)
    ax_c.set_ylabel("identity cost (SD units)")
    ax_c.legend(fontsize=7)
    ax_c.set_title("c  Sustained 4F: 4/4 exceed identity threshold",
                   fontweight="bold", fontsize=10, loc="left", pad=3)

    # ---- d  safety frontier scatter (script 31) ----
    ax_d = fig.add_subplot(outer[1, 1])
    dfok = pd.read_csv(rf"{RES}\score_system_v1.csv")
    keep = ["aNSC_NPC", "endothelial", "microglia", "mural", "neuroblast",
            "oligodendrocyte", "proliferating", "astrocyte", "ependymal",
            "qNSC", "neuron"]
    dfok = dfok[dfok["ct"].isin(keep)]
    ax_d.scatter(dfok["shift_to_young"], dfok["identity_cost"],
                 s=80, color="#27ae60", edgecolor="k", label="OSKM pulse")
    ax_d.scatter(g14["A_axis_shift_SD"], g14["identity_cost"],
                 s=90, color="#c0392b", edgecolor="k", marker="X",
                 label="4F sustained")
    ax_d.axhline(0.5, color="#e67e22", ls="--", lw=0.8)
    ax_d.axvline(0, color="k", ls=":", lw=0.6)
    ax_d.set_xlabel("A-axis shift (negative = younger)")
    ax_d.set_ylabel("identity cost (SD)")
    ax_d.legend(fontsize=7)
    ax_d.set_title("d  Safety frontier", fontweight="bold",
                   fontsize=10, loc="left", pad=3)

    # ---- e  intervention map table (script 32 panel a, re-rendered cleanly:
    #         manual textwrap instead of wrap=True, which broke in the last render) ----
    ax_e = fig.add_subplot(outer[2, 0])
    ax_e.axis("off")
    rows = [
        ("GSE224438 OSKM SVZ", "reset",
         "8/9 cell types reset, identity cost < 0.5 SD (7/11 safe)"),
        ("GSE144600 4F liver", "break",
         "4/4 identity cost > 0.5 SD (2.1\u20132.9 SD, identity-break)"),
        ("p16-OSK mouse bulk", "none",
         "4 tissues bulk A-signature \u0394 \u2248 0"),
        ("IMR90 human fibroblasts", "reset",
         "IFN axis \u03c1=0.98, day 125 \u0394=\u22122.1 SD (p=2.9e-6)"),
        ("Parabiosis 113k cells", "reset",
         "endothelial Stouffer z=1.80 p=0.036"),
        ("Plasma proteome 5676 ind.", "reset",
         "MHC-II B2M z=9.5 p=7.5e-22"),
    ]
    colors = {"reset": "#27ae60", "break": "#c0392b", "none": "#95a5a6"}
    n = len(rows)
    for i, (name, veracity, note) in enumerate(rows):
        y = 1.0 - (i + 0.5) / n
        ax_e.scatter([0.03], [y], s=140, color=colors[veracity], edgecolor="k",
                     lw=0.8, zorder=2, transform=ax_e.transAxes,
                     clip_on=False)
        txt = textwrap.fill(f"{name}: {note}", width=52)
        ax_e.text(0.09, y, txt, va="center", ha="left", fontsize=7.0,
                  transform=ax_e.transAxes, linespacing=1.25)
    ax_e.set_xlim(0, 1); ax_e.set_ylim(0, 1)
    ax_e.set_title("e  Intervention map (6 datasets)", fontweight="bold",
                   fontsize=10, loc="left", pad=3)

    # ---- f/g/h  panel PNGs from script 32 ----
    ax_f = fig.add_subplot(outer[2, 1])
    imshow_panel(ax_f, rf"{FIG}\fig_parabiosis_celltype.png",
                 "f  Parabiosis: endothelial A-reset")
    ax_g = fig.add_subplot(outer[3, :])
    imshow_panel(ax_g, rf"{FIG}\fig_plasma_proteome_axis.png",
                 "g  Plasma proteome: MHC-II rises with age (Oh 2023)")
    # panel h (ElasticNet clock benchmark) removed here: it duplicates Fig. 5d.

    fig.suptitle("Fig 4 | Intervention map \u2014 reprogramming boundary, "
                 "identity calibration and systemic interventions",
                 fontsize=13, fontweight="bold", y=0.978)
    fig.savefig(rf"{OUT}\new_main_fig4.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("new_main_fig4 saved")


# =====================================================================
# new_main_fig6 = old Fig 7 (a-d) + old Fig 8 (e-h)
# =====================================================================
def new_fig6():
    VALID = ["CRI_ZFX", "CRA_E2F3", "CRA_EZH2", "CRI_STAT3"]
    VALID_LBL = {"CRI_ZFX": "CRI-ZFX", "CRA_E2F3": "CRA-E2F3",
                 "CRA_EZH2": "CRA-EZH2", "CRI_STAT3": "CRI-STAT3"}

    fig = plt.figure(figsize=(13.5, 19.0), dpi=110)
    outer = gs.GridSpec(4, 2, figure=fig, hspace=0.36, wspace=0.30,
                        left=0.17, right=0.96, top=0.955, bottom=0.04)

    # ---- a  blind-call scatter (script 45) ----
    ax_a = fig.add_subplot(outer[0, 0])
    m = pd.read_csv(rf"{RES}\perturbseq_tf_framework_map.csv")
    sig = m[m["safety_call"] != "no_reset"]
    ax_a.scatter(m.loc[m.safety_call == "no_reset", "identity_cost"],
                 m.loc[m.safety_call == "no_reset", "A_shift"],
                 s=10, c=C_NR, alpha=0.45, lw=0, label="no reset (n=323)")
    ax_a.scatter(sig.loc[sig.safety_call == "safe", "identity_cost"],
                 sig.loc[sig.safety_call == "safe", "A_shift"],
                 s=26, c=C_SAFE, lw=0.4, edgecolors="k",
                 label="safe window (n=42)")
    ax_a.scatter(sig.loc[sig.safety_call == "identity_break", "identity_cost"],
                 sig.loc[sig.safety_call == "identity_break", "A_shift"],
                 s=26, c=C_BREAK, marker="^", lw=0.4, edgecolors="k",
                 label="identity-breaking (n=6)")
    ax_a.axvspan(0, 0.5, ymin=0, ymax=0.5, color=C_SAFE, alpha=0.10, zorder=0)
    ax_a.axhline(0, color="k", lw=0.6, ls="--")
    ax_a.axvline(0.5, color="k", lw=0.6, ls="--")
    ax_a.text(0.02, -0.02, "safe window\n(A-shift < 0, cost < 0.5 SD)",
              fontsize=6.5, color="#1e8449", va="top")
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
    ax_a.set_title("a  Blind-call scatter: 371 TF perturbations, "
                   "4/4 validated hits in window", fontweight="bold",
                   fontsize=10, loc="left", pad=3)

    # ---- b  bootstrap CIs (script 45) ----
    ax_b = fig.add_subplot(outer[0, 1])
    st = pd.read_csv(rf"{RES}\perturbseq_tf_framework_stats.csv")
    v = st[st.pert.isin(VALID)].copy()
    v["order"] = v.pert.map({p: i for i, p in enumerate(VALID)})
    v = v.sort_values("order", ascending=False)
    y = np.arange(len(v))
    for i, (_, r) in enumerate(v.iterrows()):
        ax_b.plot([r.boot_lo, r.boot_hi], [i, i], color="#8e44ad", lw=2,
                  solid_capstyle="round")
        ax_b.scatter(r.A_shift, i, s=40, c="#8e44ad", zorder=3,
                     edgecolors="k", lw=0.4)
    ax_b.axvline(0, color="k", lw=0.8, ls="--")
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([VALID_LBL[p] for p in v.pert])
    for i, (_, r) in enumerate(v.iterrows()):
        ax_b.text(r.boot_hi + 0.03, i,
                  f"perm p={r.A_perm_p:.3f}, q={min(r.q_perm, r.q_mwu):.3f}, "
                  f"n={r.n_cells}", fontsize=6.5, va="center")
    ax_b.set_xlabel("A-axis shift (SD) with bootstrap 95% CI (1,000 resamples)")
    ax_b.set_xlim(-1.0, 0.45)
    ax_b.set_title("b  Experimentally validated rejuvenating TFs: "
                   "CIs exclude zero", fontweight="bold", fontsize=10,
                   loc="left", pad=3)

    # ---- c  mechanism loop (script 45) ----
    ax_c = fig.add_subplot(outer[1, 0])
    ar = pd.read_csv(rf"{RES}\perturbseq_axis_response.csv")
    axes_lab = [("IFN", "Interferon axis"), ("MHC2", "MHC-II axis"),
                ("TARGET", "Target axis")]
    x = np.arange(3); w = 0.38
    stats_txt = ["MWU p = 3.8e-4", "MWU p = 0.47",
                 "CRI-STAT3: \u22120.215 (strongest of 371)"]
    for k, (ax_key, lab) in enumerate(axes_lab):
        sub = ar[ar.axis == ax_key]
        s = sub[sub.safety_call_fdr == "safe"].axis_shift
        nr = sub[sub.safety_call_fdr == "no_reset"].axis_shift
        ax_c.bar(k - w / 2, s.mean(), w, color=C_SAFE, edgecolor="k", lw=0.5,
                 label="safe TFs (n=29)" if k == 0 else None)
        ax_c.bar(k + w / 2, nr.mean(), w, color=C_NR, edgecolor="k", lw=0.5,
                 label="non-resetting TFs (n=336)" if k == 0 else None)
        ax_c.errorbar(k - w / 2, s.mean(), yerr=s.std() / np.sqrt(len(s)),
                      color="k", lw=0.8, capsize=2)
        ax_c.errorbar(k + w / 2, nr.mean(), yerr=nr.std() / np.sqrt(len(nr)),
                      color="k", lw=0.8, capsize=2)
        ax_c.text(k, max(s.mean(), nr.mean(), 0) + 0.006, stats_txt[k],
                  ha="center", fontsize=6.5)
    st3 = ar[(ar.pert == "CRI_STAT3") & (ar.axis == "TARGET")]
    ax_c.scatter(2 - w / 2, st3.axis_shift.iloc[0], s=90, marker="*",
                 c="#8e44ad", edgecolors="k", lw=0.5, zorder=5)
    ax_c.axhline(0, color="k", lw=0.6)
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([lab for _, lab in axes_lab])
    ax_c.set_ylabel("Axis shift vs same-library NT (log1p-CPM units)")
    ax_c.legend(fontsize=6.5, loc="lower left")
    ax_c.set_title("c  Mechanism loop: safe TFs suppress IFN; "
                   "CRI-STAT3 suppresses target axis", fontweight="bold",
                   fontsize=10, loc="left", pad=3)

    # ---- d  LINCS reversal (script 45) ----
    ax_d = fig.add_subplot(outer[1, 1])
    l = pd.read_csv(rf"{RES}\lincs_aaxis_reversal_top.csv").head(15).iloc[::-1]
    P38 = {"SB-203580", "doramapimod", "TAK-715", "SB-239063"}
    JAK = {"ruxolitinib"}
    cols = ["#c0392b" if n in P38 else ("#e67e22" if n in JAK else "#95a5a6")
            for n in l.pert_iname]
    ax_d.barh(np.arange(len(l)), l.conn_median, color=cols, edgecolor="k", lw=0.4)
    ax_d.set_yticks(np.arange(len(l)))
    ax_d.set_yticklabels(l.pert_iname, fontsize=7)
    ax_d.axvline(0, color="k", lw=0.8)
    ax_d.set_xlabel("Median connectivity (young direction < 0; plate-controlled z)")
    ax_d.legend(handles=[Patch(fc="#c0392b", label="p38\u03b1/MAPK14 inhibitors"),
                         Patch(fc="#e67e22", label="JAK1/2 inhibitor")],
                fontsize=6.5, loc="lower right")
    ax_d.text(0.03, 0.05,
              "4/4 p38\u03b1 inhibitors in top 12 (hypergeom. p = 2.2e-6)\n"
              "8/13 MAPK/JAK family in top 20 (p = 1.9e-7)\n"
              "rapalogs rank 209/218 \u2014 aging direction (negative control)",
              transform=ax_d.transAxes, fontsize=6.5,
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999",
                        alpha=0.9))
    ax_d.set_title("d  LINCS L1000: pharmacological reversal converges "
                   "on inflammatory axis", fontweight="bold", fontsize=10,
                   loc="left", pad=3)

    # ---- e  GTEx (script 67) ----
    ax_e = fig.add_subplot(outer[2, 0])
    g = pd.read_csv(rf"{RES}\gtex_tissue_rhos.csv").sort_values("rho").reset_index(drop=True)
    y = np.arange(len(g))
    GI = {"Esophagus", "Colon", "Stomach", "Small Intestine"}

    def _color_e(r):
        if r.smts == "Brain":
            return C_BRAIN
        if r.smts in GI:
            return C_GI
        return "#7f8c8d"

    cols = np.array([_color_e(r) for _, r in g.iterrows()])
    sigm = (g.q < 0.05).values
    ax_e.scatter(g.rho.values[~sigm], y[~sigm], s=22, c=cols[~sigm],
                 alpha=0.40, lw=0, zorder=2)
    ax_e.scatter(g.rho.values[sigm], y[sigm], s=30, c=cols[sigm], alpha=1.0,
                 lw=0.5, edgecolors="k", zorder=3)
    ax_e.axvline(0, color="k", lw=0.8, ls="--")
    ax_e.set_yticks(y)
    ax_e.set_yticklabels(g.smtsd, fontsize=6)
    for lbl, smts in zip(ax_e.get_yticklabels(), g.smts):
        if smts == "Brain":
            lbl.set_color(C_BRAIN); lbl.set_fontweight("bold")
        elif smts in GI:
            lbl.set_color(C_GI)
    ax_e.set_xlabel("A-axis signature vs donor age, Spearman \u03c1 "
                    "(GTEx, 980 donors, 6 age bins)")
    ax_e.set_xlim(-0.40, 0.48)
    ax_e.text(0.97, 0.04,
              "Brain (11 regions): all positive, 9 significant \u2014 "
              "Stouffer z = 10.65\nGI high-turnover units concordantly "
              "negative (filled = q<0.05)",
              transform=ax_e.transAxes, fontsize=6.5, ha="right",
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999",
                        alpha=0.9))
    ax_e.set_title("e  P18 | GTEx: mouse core tracks age across 46 human units",
                   fontweight="bold", fontsize=10, loc="left", pad=3)

    # ---- f  macaque (script 67) ----
    ax_f = fig.add_subplot(outer[2, 1])
    mm = pd.read_csv(rf"{RES}\task47_tissue_rhos.csv").sort_values("rho").reset_index(drop=True)
    y = np.arange(len(mm))
    BRAIN_M = {"Frontal_pole", "Hippocampus", "Hypothalamus",
               "Superior_temporal_gyrus", "Supramarginal_gyrus"}

    def _color_f(r):
        return C_BRAIN if r.tissue in BRAIN_M else "#7f8c8d"

    cols = np.array([_color_f(r) for _, r in mm.iterrows()])
    sigm = (mm.q < 0.05).values
    ax_f.scatter(mm.rho.values[~sigm], y[~sigm], s=22, c=cols[~sigm],
                 alpha=0.40, lw=0, zorder=2)
    ax_f.scatter(mm.rho.values[sigm], y[sigm], s=30, c=cols[sigm], alpha=1.0,
                 lw=0.5, edgecolors="k", zorder=3)
    ax_f.axvline(0, color="k", lw=0.8, ls="--")
    ax_f.set_yticks(y)
    ax_f.set_yticklabels([t.replace("_", " ") for t in mm.tissue], fontsize=6)
    for lbl, t in zip(ax_f.get_yticklabels(), mm.tissue):
        if t in BRAIN_M:
            lbl.set_color(C_BRAIN); lbl.set_fontweight("bold")
    ax_f.set_xlabel("A-axis signature vs age, Spearman \u03c1 "
                    "(rhesus macaque, 17 females, 3\u201327 y)")
    ax_f.set_xlim(-0.55, 1.05)
    ax_f.text(0.97, 0.04,
              "Pan-tissue drift conserved: 26/32 positive, 14 significant\n"
              "Brain (5 regions) does not replicate the human brain pattern \u2014\n"
              "tissue-level organization is species-specific",
              transform=ax_f.transAxes, fontsize=6.5, ha="right",
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#999999",
                        alpha=0.9))
    ax_f.set_title("f  P21 | Macaque: drift conserved, brain discordant",
                   fontweight="bold", fontsize=10, loc="left", pad=3)

    # ---- g  prospective prediction cards (script 67) ----
    ax_g = fig.add_subplot(outer[3, 0])
    ax_g.set_xlim(0, 1); ax_g.set_ylim(0, 1); ax_g.axis("off")
    cards = [
        ("P18", "Mouse pan-organ core signature tracks donor age\n"
                "across human GTEx tissues (pre-registered)",
         "SUPPORTED", C_SAFE, "46 units; brain 11/11 positive, 9 significant"),
        ("P19", "Dietary restriction resets the A axis in mouse\n"
                "bulk tissues (prospective, frozen before run)",
         "FALSIFIED", C_BREAK,
         "aging replicated 8/8, but DR: LTDR z = \u22120.554, STDR oldward"),
        ("P20", "Human MPTR falls in the OSK reset band;\n"
                "iPSC does not reset (prospective)",
         "FALSIFIED", C_BREAK,
         "MPTR pooled d = \u22120.045; iPSC non-reset confirmed (+0.166)"),
        ("P21", "Macaque pan-tissue A-axis drift is positive\n"
                "and brain-concordant (prospective)",
         "PARTIAL", C_PART,
         "26/32 positive, 14 significant; brain 5 regions discordant"),
    ]
    ys = [0.80, 0.56, 0.32, 0.08]
    for (pid, pred, verdict, vc, ev), ytop in zip(cards, ys):
        ax_g.add_patch(FancyBboxPatch((0.02, ytop), 0.96, 0.20,
                                      boxstyle="round,pad=0.008",
                                      fc="#fafafa", ec="#aaaaaa", lw=0.8))
        ax_g.text(0.05, ytop + 0.155, pid, fontsize=10, fontweight="bold",
                  color="#2c3e50")
        ax_g.text(0.13, ytop + 0.155, pred, fontsize=7, va="top")
        ax_g.text(0.96, ytop + 0.165, verdict, fontsize=8.5,
                  fontweight="bold", color=vc, ha="right")
        ax_g.text(0.13, ytop + 0.028, ev, fontsize=6.5, color="#555555",
                  va="bottom")
    ax_g.set_title("g  Prospective prediction cards "
                   "(criteria frozen before data were examined)",
                   fontweight="bold", fontsize=10, loc="left", pad=3)

    # ---- h  prediction matrix (script 67) ----
    ax_h = fig.add_subplot(outer[3, 1])
    pm = pd.read_csv(rf"{RES}\prediction_matrix.csv", encoding="utf-8-sig")
    pm["verdict"] = pm["verdict"].str.strip()
    LAYERS = ["构造", "干预", "机制", "外推"]
    LAYER_EN = {"构造": "Construction", "干预": "Intervention",
                "机制": "Mechanism", "外推": "Extrapolation"}
    VCATS = ["支持", "部分", "证伪/不可判定"]
    counts = {vv: [int(((pm.layer == L) & (pm.verdict == vv)).sum())
                   for L in LAYERS] for vv in VCATS}
    left = np.zeros(len(LAYERS))
    for vv in VCATS:
        vals = np.array(counts[vv], dtype=float)
        ax_h.barh(np.arange(len(LAYERS))[::-1], vals, left=left,
                  color=VERDICT_C[vv], edgecolor="k", lw=0.5,
                  label=VERDICT_EN[vv])
        for i, val in enumerate(vals):
            if val > 0:
                ax_h.text(left[i] + val / 2, (len(LAYERS) - 1 - i), str(int(val)),
                          ha="center", va="center", fontsize=8,
                          fontweight="bold", color="white")
        left += vals
    ax_h.set_yticks(np.arange(len(LAYERS))[::-1])
    ax_h.set_yticklabels([LAYER_EN[L] for L in LAYERS], fontsize=8)
    ax_h.set_xlabel("Number of pre-registered predictions")
    tot = {vv: int((pm.verdict == vv).sum()) for vv in VCATS}
    ax_h.set_xlim(0, max(left) + 0.5)
    ax_h.text(0.97, 0.99,
              f"21 predictions: {tot['支持']} SUPPORTED / {tot['部分']} PARTIAL / "
              f"{tot['证伪/不可判定']} FALSIFIED\n"
              "falsifications include prospective cards (P19, P20) \u2014\n"
              "the framework discriminates, it does not confirm everything",
              transform=ax_h.transAxes, fontsize=6.0, ha="right", va="top",
              bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#999999",
                        alpha=0.9))
    ax_h.legend(fontsize=6.5, loc="lower right", framealpha=0.9)
    ax_h.set_title("h  Prediction matrix overview by framework layer",
                   fontweight="bold", fontsize=10, loc="left", pad=3)

    fig.suptitle("Fig 6 | Blind tests and forward predictions \u2014 "
                 "Perturb-seq causal layer, cross-species conservation "
                 "and prediction matrix",
                 fontsize=13, fontweight="bold", y=0.978)
    fig.savefig(rf"{OUT}\new_main_fig6.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("new_main_fig6 saved")


if __name__ == "__main__":
    new_fig4()
    new_fig6()
    from PIL import Image as _I
    for f in sorted(os.listdir(OUT)):
        p = os.path.join(OUT, f)
        print(f, _I.open(p).size)
