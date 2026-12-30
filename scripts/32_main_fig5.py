"""Main Figure 5: intervention map - interventions without sufficient
plasticity are not certified by the framework.

Panels (GridSpec, a-d):
  a  p16-OSK aged mice bulk (GSE201710): A-signature delta OSK-Control in
     4 tissues (liver +0.006 / skin +0.002 / spleen -0.121 / marrow +0.356,
     all ns), cross-tissue Stouffer z = -0.06. MHC-II axis shown as second
     group (spleen reversal +0.453, p = 0.056, reported as observed).
  b  Heterochronic parabiosis pseudo-bulk forest (GSE193093, mouse x tissue):
     A-axis delta HA - IA per organ, 10/14 direction-consistent,
     Stouffer z = 1.149, p = 0.125 (honest trend, not significant).
  c  Parabiosis at cell-type resolution (25-script reanalysis):
     endothelial 7/8 organs, z = 1.80, p = 0.036 (significant); other
     lineages ns.
  d  Intervention x verdict summary table (text panel).

Output: figures/main_fig5.png (dpi 300, double-column 7.2 in).
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

BLUE = "#3b7bb8"
RED = "#c0392b"
ORANGE = "#e0973f"
GREEN = "#2e8b57"
GRAY = "#9a9a9a"

TISSUE_LAB = {"liver": "Liver", "skin": "Skin", "spleen": "Spleen",
              "bone_marrow": "Bone marrow"}
CT_LAB = {"Endothelial": "Endothelial", "Epithelial": "Epithelial",
          "Myeloid": "Myeloid", "B_cell": "B cell",
          "Mesenchymal": "Mesenchymal"}


def panel_letter(ax, s, dx=-0.09, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")


def fmt_p(p):
    if p >= 0.001:
        return f"p={p:.2f}"
    return f"p={p:.1e}"


def main():
    # ---------------- load data ----------------
    osk = pd.read_csv(rf"{RES}\intervention_validation_gse201710.csv")
    dual = pd.read_csv(rf"{RES}\gse193093_parabiosis_dualaxis.csv")
    ctsum = pd.read_csv(rf"{RES}\gse193093_parabiosis_celltype_summary.csv")

    fig = plt.figure(figsize=(7.2, 6.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.18],
                          height_ratios=[1.0, 1.12],
                          left=0.075, right=0.985, top=0.955, bottom=0.055,
                          wspace=0.34, hspace=0.42)

    # ---------------- panel a: p16-OSK mouse bulk ----------------
    ax = fig.add_subplot(gs[0, 0])
    tissues = ["liver", "skin", "spleen", "bone_marrow"]
    mods = ["A_signature_MACA", "MHC2_axis"]
    dA = {t: {} for t in tissues}
    for t in tissues:
        for m in mods:
            r = osk[(osk["tissue"] == t) & (osk["test"] == m)].iloc[0]
            dA[t][m] = (r["delta_osk_minus_ctrl"], r["p_welch"])
    x = np.arange(len(tissues))
    w = 0.36
    for k, (m, c, lab) in enumerate([("A_signature_MACA", BLUE, "A signature"),
                                     ("MHC2_axis", ORANGE, "MHC-II axis")]):
        vals = [dA[t][m][0] for t in tissues]
        ps = [dA[t][m][1] for t in tissues]
        ax.bar(x + (k - 0.5) * (w + 0.02), vals, w, color=c, label=lab,
               edgecolor="white", linewidth=0.4)
        for xi, (v, p) in enumerate(zip(vals, ps)):
            yy = v + (0.018 if v >= 0 else -0.030)
            ax.text(x[xi] + (k - 0.5) * (w + 0.02), yy, fmt_p(p),
                    ha="center", va="bottom" if v >= 0 else "top",
                    fontsize=5.6, color="#555555")
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([TISSUE_LAB[t] for t in tissues], fontsize=7)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylabel("Delta score (OSK $-$ Control, z)", fontsize=7.5)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    ax.set_title("p16-OSK, aged mice (bulk, GSE201710): no A reset",
                 fontsize=8, loc="left")
    ax.text(0.02, 0.045,
            "cross-tissue Stouffer z = $-$0.06 (no signal);\n"
            "MHC-II axis reverses in spleen (+0.45, p=0.056)",
            transform=ax.transAxes, fontsize=6.3, style="italic",
            color="#444444", va="bottom")
    ax.text(0.98, 0.045, "AAV transgene verified in liver only",
            transform=ax.transAxes, fontsize=6.0, color="#777777",
            ha="right", va="bottom")
    panel_letter(ax, "a")

    # ---------------- panel b: parabiosis pseudo-bulk forest ----------------
    ax = fig.add_subplot(gs[0, 1])
    b = dual[(dual["module"] == "A_axis") &
             (dual["test"] == "rejuv_HA_vs_IA")].copy()
    b = b.sort_values("delta_young_minus_old")
    n_ok = int(b["direction_ok"].sum())
    colors = [BLUE if ok else GRAY for ok in b["direction_ok"]]
    ypos = np.arange(len(b))
    ax.hlines(ypos, 0, b["delta_young_minus_old"], color=colors, lw=1.4,
              alpha=0.9)
    ax.scatter(b["delta_young_minus_old"], ypos, s=22, c=colors, zorder=3,
               edgecolor="white", linewidth=0.4)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels(b["tissue"], fontsize=6.4)
    ax.tick_params(axis="x", labelsize=7)
    ax.set_xlabel("A-axis $\\Delta$ (aged heterochronic $-$ aged isochronic)",
                  fontsize=7.5)
    ax.set_xlim(-0.20, 0.10)
    ax.set_title("Parabiosis pseudo-bulk (14 organs, GSE193093)",
                 fontsize=8, loc="left")
    ax.text(0.97, 0.10,
            f"{n_ok}/14 organs direction-consistent\n"
            "Stouffer z = 1.15, p = 0.125 (trend, ns)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.3", fc="#f2f2f2", ec="#cccccc"))
    ax.scatter([], [], c=BLUE, s=18, label="direction ok (youngening)")
    ax.scatter([], [], c=GRAY, s=18, label="reversed")
    ax.legend(fontsize=6.2, frameon=False, loc="lower right",
              bbox_to_anchor=(1.0, 0.32))
    panel_letter(ax, "b")

    # ---------------- panel c: cell-type resolution ----------------
    ax = fig.add_subplot(gs[1, 0])
    c = ctsum[(ctsum["module"] == "A_axis") &
              (ctsum["test"] == "rejuv_HA_vs_IA")].copy()
    c = c.sort_values("stouffer_z", ascending=False)
    ypos = np.arange(len(c))
    colors = [GREEN if t == "Endothelial" else GRAY for t in c["cell_type"]]
    ax.hlines(ypos, 0, c["stouffer_z"], color=colors, lw=1.6, alpha=0.9)
    ax.scatter(c["stouffer_z"], ypos, s=30, c=colors, zorder=3,
               edgecolor="white", linewidth=0.4)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels([CT_LAB[t] for t in c["cell_type"]], fontsize=7)
    ax.tick_params(axis="x", labelsize=7)
    ax.set_xlabel("cross-organ Stouffer z (A-axis youngening)", fontsize=7.5)
    ax.set_xlim(-0.5, 2.3)
    ax.set_title("Parabiosis, cell-type resolution: endothelial only",
                 fontsize=8, loc="left")
    for yi, (_, r) in enumerate(c.iterrows()):
        lab = (f"{int(round(r['frac_direction_ok'] * r['n_tissues']))}/"
               f"{int(r['n_tissues'])} organs, {fmt_p(r['p_stouffer'])}")
        fw = "bold" if r["cell_type"] == "Endothelial" else "normal"
        col = GREEN if r["cell_type"] == "Endothelial" else "#555555"
        ax.text(r["stouffer_z"] + (0.06 if r["stouffer_z"] >= 0 else -0.06),
                yi, lab, va="center",
                ha="left" if r["stouffer_z"] >= 0 else "right",
                fontsize=6.2, color=col, fontweight=fw)
    ax.text(0.02, 0.05,
            "pooled MWU ns (2 mice/condition): significance rests on\n"
            "cross-organ consistency; young partners show no drift (all ns)",
            transform=ax.transAxes, fontsize=6.0, style="italic",
            color="#444444", va="bottom")
    panel_letter(ax, "c")

    # ---------------- panel d: intervention x verdict table ----------------
    ax = fig.add_subplot(gs[1, 1])
    ax.axis("off")
    cols = ["Intervention", "Design", "A-axis outcome", "Identity", "Verdict"]
    rows = [
        ["OSKM pulse\n(GSE224438, SVZ)", "transient\n4-factor pulses",
         "reset, 8/9 types\nsignificant", "cost < 0.5 SD\n(7/11 in window)",
         "PASS\nsafe window"],
        ["Sustained 4F\n(GSE144600, liver)", "continuous\nDox induction",
         "shifts OLDER\n(+1.29 SD)", "break, 0.85-2.86 SD\n(4/4 types)",
         "FAIL\nidentity break"],
        ["p16-OSK\n(GSE201710, aged mice)", "AAV, 4 tissues\nbulk RNA-seq",
         "no reset\n(Stouffer z = $-$0.06)", "n/a",
         "FAIL\nno reset"],
        ["Heterochronic parabiosis\n(GSE193093, 20 organs)",
         "young$\\leftrightarrow$aged\ncirculation",
         "trend z=1.15 p=0.125;\nendothelial z=1.80 p=0.036", "n/a",
         "NOT CERTIFIED\n(localized)"],
    ]
    xw = [0.255, 0.155, 0.245, 0.185, 0.16]
    x0, y_top = 0.005, 0.93
    row_h = 0.225
    # header
    ax.add_patch(plt.Rectangle((x0, y_top), sum(xw), 0.065,
                               transform=ax.transAxes, fc="#3b3b3b",
                               ec="none"))
    cx = x0
    for wcol, name in zip(xw, cols):
        ax.text(cx + wcol / 2, y_top + 0.032, name, transform=ax.transAxes,
                ha="center", va="center", fontsize=7, color="white",
                fontweight="bold")
        cx += wcol
    verdict_style = {
        0: (GREEN, "PASS\nsafe window"),
        1: (RED, None), 2: (RED, None), 3: (ORANGE, None)}
    for i, row in enumerate(rows):
        yb = y_top - (i + 1) * row_h
        if i % 2 == 0:
            ax.add_patch(plt.Rectangle((x0, yb), sum(xw), row_h,
                                       transform=ax.transAxes, fc="#f4f6f8",
                                       ec="none"))
        vc, vtxt = verdict_style[i]
        cx = x0
        for j, (wcol, cell) in enumerate(zip(xw, row)):
            if j == len(row) - 1:
                col, fw = vc, "bold"
            else:
                col, fw = "#222222", "normal"
            ax.text(cx + 0.008, yb + row_h / 2, cell, transform=ax.transAxes,
                    ha="left", va="center", fontsize=6.3, color=col,
                    fontweight=fw)
            cx += wcol
        ax.add_patch(plt.Rectangle((cx - xw[-1] - 0.004, yb), xw[-1] + 0.004,
                                   row_h, transform=ax.transAxes, fill=False,
                                   ec="#dddddd", lw=0.6))
    ax.add_patch(plt.Rectangle((x0, y_top - 4 * row_h), sum(xw),
                               4 * row_h, transform=ax.transAxes,
                               fill=False, ec="#bbbbbb", lw=0.8))
    ax.set_title("Framework verdicts across intervention classes",
                 fontsize=8, loc="left")
    panel_letter(ax, "d", dx=0.0, dy=1.02)

    fig.savefig(rf"{FIG}\main_fig5.png", dpi=300)
    plt.close(fig)
    print("saved figures/main_fig5.png")
    print(f"panel a: OSK A-signature deltas "
          f"{ {t: round(dA[t]['A_signature_MACA'][0], 3) for t in tissues} }"
          f"; Stouffer z=-0.06")
    print(f"panel b: {n_ok}/14 direction ok, z=1.149 p=0.125")
    print("panel c: " + "; ".join(
        f"{CT_LAB[t]} z={z:.2f} p={p:.3f}" for t, z, p in
        zip(c["cell_type"], c["stouffer_z"], c["p_stouffer"])))


if __name__ == "__main__":
    main()
