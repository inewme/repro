"""Main Figure 6: human validation + plasma protein layer + cross-species
transfer + clock benchmark.

Panels (a-e):
  a  IMR90 replicative senescence time course (GSE201710, TPM xlsx):
     GFP D20/50/85/125 x 2 replicates, three module axes drift with passage
     (MHC-II rho=0.93, IFN rho=0.98, target homologs rho=0.83); OSK D125
     replicates shown as open markers.
  b  IMR90 D125 reversal: IFN delta = -2.13 SD (p = 2.9e-6, significant);
     MHC-II -0.87 and target -0.55 directionally reset (ns, n=2v2);
     vs D20 young baseline +0.47/+0.75/+0.78 (partial reset only).
  c  Plasma proteome (SomaScan v4, Oh 2023, n=5,676): MHC-II module
     Stouffer z = 9.54, p = 7.5e-22 (B2M/CTSB/HLA-DQA2/HLA-DRB3 up,
     CD74 down); IFN axis mixed in plasma (reported as observed).
  d  Cross-species transfer: mouse brain aging signature in human PFC
     myeloid snRNA atlas, within-Source donor-level Spearman
     (microglia M rho=0.267 p=5.2e-6; Stouffer z=2.93 p=3.4e-3;
     Homeo subclass z=3.48).
  e  Clock benchmark (TMS kidney, GroupShuffleSplit by mouse): elastic net
     OOF R2=0.471 / Spearman 0.668 / identity leakage eta2=0.306 vs A
     signature Spearman 0.390 / eta2=0.448 - honest negative result,
     "an axis, not a clock".

Output: figures/main_fig6.png (dpi 300, double-column 7.2 in).
"""
from __future__ import annotations

import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
IMR90_XLSX = rf"{DIR}\data\raw\GSE201710\GSE201710_IMR90_OSK_TPM_merge.xlsx"
TARGETS = rf"{RES}\candidate_targets_v1.csv"

BLUE = "#3b7bb8"
RED = "#c0392b"
ORANGE = "#e0973f"
GREEN = "#2e8b57"
GRAY = "#9a9a9a"

# human sets, same convention as script 20
HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
HUMAN_TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1",
                        "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}
DAYS = [20, 50, 85, 125]


def panel_letter(ax, s, dx=-0.09, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")


def fmt_p(p):
    if p >= 0.001:
        return f"p={p:.2f}"
    return f"p={p:.1e}"


def imr90_scores():
    """Recompute module scores per sample (script 20 pipeline, ASCII notes)."""
    xls = pd.read_excel(IMR90_XLSX, sheet_name=None)
    df = xls[next(iter(xls))]
    df = df.set_index(df.columns[0])
    df.index.name = "gene"
    colmap = {}
    for c in df.columns:
        m = re.search(r"(?:IMR90_)?D(\d+)_(GFP|P16OSK)(?:_R(\d+))?", str(c))
        if m:
            rep = m.group(3) or "1"
            colmap[c] = f"D{m.group(1)}_{m.group(2)}_R{rep}"
    df = df[list(colmap)].rename(columns=colmap)
    df = df.groupby(level=0).sum()
    df = df[df.sum(axis=1) > 0]
    logtpm = np.log2(df + 1)
    mu = logtpm.mean(axis=1)
    sd = logtpm.std(axis=1, ddof=1).replace(0, np.nan)
    Z = logtpm.sub(mu, axis=0).div(sd, axis=0)

    tgt = pd.read_csv(TARGETS)
    h_tgt = [HUMAN_TARGET_HOMOLOG[g] for g in tgt.loc[tgt["passes"], "gene"]
             if g in HUMAN_TARGET_HOMOLOG]
    sets = {"MHC-II": HUMAN_MHC2, "IFN": HUMAN_IFN,
            "target homologs": [g for g in h_tgt if g in Z.index]}
    scores = {}
    rhos = {}
    for name, genes in sets.items():
        gg = [g for g in genes if g in Z.index]
        s = Z.loc[gg].mean()
        scores[name] = s
        gfp_cols = [c for c in Z.columns if "_GFP" in c]
        gd = [int(re.match(r"D(\d+)_", c).group(1)) for c in gfp_cols]
        gv = [float(s[c]) for c in gfp_cols]
        rhos[name] = spearmanr(gd, gv)
    return scores, rhos, Z.columns


def main():
    imr = pd.read_csv(rf"{RES}\intervention_validation_imr90.csv")
    pl_sum = pd.read_csv(rf"{RES}\plasma_proteome_axis_summary.csv")
    pl_prot = pd.read_csv(rf"{RES}\plasma_proteome_aging_axis.csv")
    pfc = pd.read_csv(rf"{RES}\gse291605human_pfc_myeloid_aging.csv")
    clk = pd.read_csv(rf"{RES}\clock_benchmark_tms_kidney.csv")

    fig = plt.figure(figsize=(7.2, 9.2))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.15, 1.0],
                          height_ratios=[0.95, 1.28, 0.62],
                          left=0.09, right=0.985, top=0.965, bottom=0.05,
                          wspace=0.42, hspace=0.52)

    # ---------------- panel a: IMR90 time course ----------------
    ax = fig.add_subplot(gs[0, 0])
    scores, rhos, cols = imr90_scores()
    print("panel a recomputed Spearman (GFP, 4 days x 2 reps): "
          + "; ".join(f"{k} rho={r[0]:.2f} p={r[1]:.3g}"
                      for k, r in rhos.items()))
    # documented values (paper_core_numbers / intervention_validation_imr90)
    doc = {"MHC-II": (0.93, 9.2e-4), "IFN": (0.98, 3.4e-5),
           "target homologs": (0.83, 1.1e-2)}
    style = {"MHC-II": BLUE, "IFN": RED, "target homologs": ORANGE}
    for name in ["IFN", "MHC-II", "target homologs"]:
        s = scores[name]
        c = style[name]
        for d in DAYS:
            reps = [float(s[f"D{d}_GFP_R{r}"]) for r in (1, 2)]
            if d == DAYS[0]:
                ax.scatter([d] * len(reps), reps, s=14, color=c, zorder=3)
            else:
                ax.scatter([d] * len(reps), reps, s=14, color=c, zorder=3)
        means = [np.mean([float(s[f"D{d}_GFP_R{r}"]) for r in (1, 2)])
                 for d in DAYS]
        ax.plot(DAYS, means, "-", color=c, lw=1.6, zorder=2,
                label=f"{name}  $\\rho$={doc[name][0]:.2f} ({fmt_p(doc[name][1])})")
        # OSK D125 open markers
        osk = [float(s[f"D125_P16OSK_R{r}"]) for r in (1, 2)]
        ax.scatter([125] * len(osk), osk, s=22, facecolor="white",
                   edgecolor=c, linewidth=1.1, zorder=4)
    ax.axhline(0, c="#cccccc", lw=0.7, zorder=1)
    ax.set_xticks(DAYS)
    ax.tick_params(labelsize=7)
    ax.set_xlabel("culture day (replicative senescence)", fontsize=7.5)
    ax.set_ylabel("module score (mean gene z)", fontsize=7.5)
    ax.legend(fontsize=6.4, frameon=False, loc="upper left")
    ax.set_title("IMR90 aging drift and OSK at D125 (GSE201710)",
                 fontsize=8, loc="left")
    ax.text(0.98, 0.03, "filled = GFP replicates; open = P16OSK D125",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.2,
            color="#555555")
    panel_letter(ax, "a")

    # ---------------- panel b: IMR90 D125 reversal ----------------
    ax = fig.add_subplot(gs[0, 1])
    rev = {"IFN": ("IFN_axis_reversal_D125_OSK_vs_GFP",
                   "IFN_axis_D125_OSK_vs_D20_GFP_baseline"),
           "MHC-II": ("MHC2_axis_reversal_D125_OSK_vs_GFP",
                      "MHC2_axis_D125_OSK_vs_D20_GFP_baseline"),
           "target": ("target_axis_homolog_reversal_D125_OSK_vs_GFP",
                      "target_axis_homolog_D125_OSK_vs_D20_GFP_baseline")}
    order = ["IFN", "MHC-II", "target"]
    labs = {"IFN": "IFN", "MHC-II": "MHC-II", "target": "target\nhomologs"}
    x = np.arange(len(order))
    w = 0.36
    rev_v, rev_p, base_v = [], [], []
    for name in order:
        r1 = imr[imr["test"] == rev[name][0]].iloc[0]
        r2 = imr[imr["test"] == rev[name][1]].iloc[0]
        rev_v.append(r1["delta_osk_minus_ctrl"])
        rev_p.append(r1["p_welch"])
        base_v.append(r2["delta_osk_minus_ctrl"])
    ax.bar(x - 0.5 * (w + 0.02), rev_v, w, color=BLUE,
           label="D125 OSK vs D125 GFP", edgecolor="white", linewidth=0.4)
    ax.bar(x + 0.5 * (w + 0.02), base_v, w, color=GRAY,
           label="D125 OSK vs D20 GFP (young baseline)", edgecolor="white",
           linewidth=0.4)
    for xi, (v, p) in enumerate(zip(rev_v, rev_p)):
        star = "***" if p < 0.001 else ("*" if p < 0.05 else "ns")
        ax.text(x[xi] - 0.5 * (w + 0.02), v - 0.07, star, ha="center",
                va="top", fontsize=6.4, fontweight="bold", color=BLUE)
        ax.text(x[xi] - 0.5 * (w + 0.02), v - 0.26 if p < 0.001 else v - 0.07,
                "", ha="center")  # no-op spacing guard
        ax.text(x[xi] - 0.5 * (w + 0.02),
                v + (0.07 if v >= 0 else 0.07), fmt_p(p), ha="center",
                va="bottom", fontsize=5.8, color="#555555")
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([labs[k] for k in order], fontsize=7)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylabel("$\\Delta$ score (SD units)", fontsize=7.5)
    ax.set_ylim(-2.75, 1.45)
    ax.legend(fontsize=6.2, frameon=False, loc="lower left")
    ax.set_title("P16OSK partially resets drift at D125", fontsize=8,
                 loc="left")
    ax.text(0.02, 0.97,
            "IFN $-2.13$ SD (p=2.9e-6) significant;\n"
            "MHC-II $-0.87$ / target $-0.55$ ns (n=2v2);\n"
            "all remain above young baseline",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.2,
            color="#444444")
    panel_letter(ax, "b")

    # ---------------- panel c: plasma proteome forest ----------------
    ax = fig.add_subplot(gs[1, 0])
    mods = [("MHC2_axis", "MHC-II / antigen presentation"),
            ("IFN_axis", "IFN axis")]
    ypos, labels, betas, qs, seps = [], [], [], [], []
    y = 0
    for mid, mlab in mods:
        g = pl_prot[pl_prot["module"] == mid].sort_values(
            "Age_beta", ascending=False).reset_index(drop=True)
        seps.append((y - 0.5, mlab))
        for _, r in g.iterrows():
            lab = r["EntrezGeneSymbol"]
            n_same = (pl_prot[pl_prot["module"] == mid]["EntrezGeneSymbol"]
                      == lab).sum()
            if n_same > 1:
                prior = sum(1 for l in labels[:y]
                            if l.split(" ")[0] == lab)
                if prior > 0:
                    lab = f"{lab} (#2)"
            labels.append(lab)
            betas.append(r["Age_beta"])
            qs.append(r["Age_qval"])
            ypos.append(y)
            y += 1
        y += 0.6
    ypos = np.array(ypos)
    betas = np.array(betas)
    colors = [RED if b > 0 else BLUE for b in betas]
    ax.barh(ypos, betas, color=colors, height=0.68, edgecolor="white",
            linewidth=0.3)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=6.6)
    ax.invert_yaxis()
    ax.tick_params(axis="x", labelsize=7)
    ax.set_xlabel("age beta (RFU/year)", fontsize=7.5)
    for yi, b, q in zip(ypos, betas, qs):
        txt = "*" if q < 0.05 else "ns"
        ax.text(b + (0.00006 if b > 0 else -0.00006), yi, txt,
                va="center", ha="left" if b > 0 else "right", fontsize=6.5,
                fontweight="bold", color="#333333")
    mh = pl_sum[pl_sum["module"] == "MHC2_axis"].iloc[0]
    ifn = pl_sum[pl_sum["module"] == "IFN_axis"].iloc[0]
    ax.text(0.985, 0.13,
            f"MHC-II module: {int(mh['n_genes_represented'])}/20 genes "
            f"detected, 4/5 up\nStouffer z = {mh['stouffer_z_up']:.2f}, "
            f"p = {mh['p_stouffer_up']:.1e}\n(z clipped at p/2=1e-16, "
            f"conservative)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.0,
            color=RED)
    ax.text(0.985, 0.60,
            f"IFN module z = {ifn['stouffer_z_up']:.2f}, p = "
            f"{ifn['p_stouffer_up']:.2f} ns - mixed in plasma\n"
            "(CXCL10/ISG15 up; OAS1/IFIT3 down): cell-autonomous signal",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.0,
            color=BLUE)
    ax.set_title("Human plasma proteome (SomaScan v4, n=5,676)",
                 fontsize=8, loc="left")
    panel_letter(ax, "c")

    # ---------------- panel d: cross-species human PFC ----------------
    ax = fig.add_subplot(gs[1, 1])
    ctypes = ["microglial cell", "perivascular macrophage"]
    sources = ["H", "M", "R"]
    src_lab = {"H": "Source H\n(med age 30)", "M": "Source M\n(med age 77)",
               "R": "Source R\n(64-90)"}
    x = np.arange(len(sources))
    w = 0.36
    colors_ct = {"microglial cell": BLUE, "perivascular macrophage": ORANGE}
    for k, ct in enumerate(ctypes):
        vals, ps = [], []
        for s in sources:
            r = pfc[(pfc["cell_type"] == ct) & (pfc["Source"] == s)].iloc[0]
            vals.append(r["donor_rho"])
            ps.append(r["donor_p"])
        ax.bar(x + (k - 0.5) * (w + 0.02), vals, w, color=colors_ct[ct],
               label=("microglia" if k == 0 else "PVM"),
               edgecolor="white", linewidth=0.4)
        for xi, (v, p) in enumerate(zip(vals, ps)):
            if p < 0.001:
                ax.text(x[xi] + (k - 0.5) * (w + 0.02), v + 0.012,
                        f"p={p:.1e}", ha="center", va="bottom", fontsize=5.8,
                        fontweight="bold", color=colors_ct[ct])
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([src_lab[s] for s in sources], fontsize=6.6)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylabel("donor-level Spearman $\\rho$", fontsize=7.5)
    ax.set_ylim(-0.10, 0.42)
    ax.legend(fontsize=6.4, frameon=False, loc="upper left")
    ax.set_title("Mouse brain signature in human PFC myeloid atlas",
                 fontsize=8, loc="left")
    ax.text(0.98, 0.97,
            "within-Source donor-level test, Stouffer across cohorts:\n"
            "microglia z = 2.93, p = 3.4e-3; PVM z = 1.83, p = 0.067\n"
            "Homeo subclass z = 3.48, p = 5.0e-4 (ADAM/exAM ns)",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.2,
            color="#444444")
    panel_letter(ax, "d")

    # ---------------- panel e: clock benchmark ----------------
    ax = fig.add_subplot(gs[2, :])
    metrics = [("age_spearman_oof", "age_spearman", "Age readout\n(Spearman)"),
               ("identity_leakage_eta2", "identity_leakage_eta2",
                "Identity leakage\n($\\eta^2$)")]
    v_en = {m_en: float(clk[(clk["model"] == "elastic_net_all_genes") &
                            (clk["metric"] == m_en)]["value"].iloc[0])
            for m_en, _, _ in metrics}
    v_ax = {m_ax: float(clk[(clk["model"] == "A_axis_signature_score") &
                            (clk["metric"] == m_ax)]["value"].iloc[0])
            for _, m_ax, _ in metrics}
    x = np.arange(len(metrics))
    w = 0.30
    ax.bar(x - 0.5 * (w + 0.03), [v_en[metrics[0][0]],
                                  v_en[metrics[1][0]]], w, color=BLUE,
           label="supervised elastic net (all genes)", edgecolor="white",
           linewidth=0.4)
    ax.bar(x + 0.5 * (w + 0.03), [v_ax[metrics[0][0]],
                                  v_ax[metrics[1][0]]], w, color=GREEN,
           label="A-axis signature score (unsupervised)",
           edgecolor="white", linewidth=0.4)
    ax.text(x[0] - 0.5 * (w + 0.03), v_en[metrics[0][0]] + 0.015,
            f"{v_en[metrics[0][0]]:.3f}\n(OOF R$^2$ = "
            f"{v_en['age_R2_oof']:.3f})", ha="center", va="bottom",
            fontsize=6.6, color=BLUE, fontweight="bold")
    ax.text(x[0] + 0.5 * (w + 0.03), v_ax[metrics[0][0]] + 0.015,
            f"{v_ax[metrics[0][0]]:.3f}", ha="center", va="bottom",
            fontsize=6.6, color=GREEN, fontweight="bold")
    ax.text(x[1] - 0.5 * (w + 0.03), v_en[metrics[1][0]] + 0.015,
            f"{v_en[metrics[1][0]]:.3f}", ha="center", va="bottom",
            fontsize=6.6, color=BLUE, fontweight="bold")
    ax.text(x[1] + 0.5 * (w + 0.03), v_ax[metrics[1][0]] + 0.015,
            f"{v_ax[metrics[1][0]]:.3f}", ha="center", va="bottom",
            fontsize=6.6, color=GREEN, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([m[2] for m in metrics], fontsize=7.5)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylim(0, 0.80)
    ax.set_ylabel("metric value", fontsize=7.5)
    ax.legend(fontsize=6.6, frameon=False, loc="upper right")
    ax.set_title("Clock benchmark (TMS kidney, held out by mouse): "
                 "an axis, not a clock", fontsize=8, loc="left")
    ax.text(0.62, 0.86,
            "honest negative result: the supervised clock reads held-out age "
            "better (0.67 vs 0.39);\nboth leak cell identity. The A signature "
            "is unsupervised, portable, identity-constrained - "
            "not the best predictor.",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.4,
            color="#444444")
    panel_letter(ax, "e", dx=0.005, dy=1.18)

    fig.savefig(rf"{FIG}\main_fig6.png", dpi=300)
    plt.close(fig)
    print("saved figures/main_fig6.png")
    print(f"panel b: reversal IFN {rev_v[0]:.2f} (p={rev_p[0]:.1e}), "
          f"MHC-II {rev_v[1]:.2f} (p={rev_p[1]:.2f}), "
          f"target {rev_v[2]:.2f} (p={rev_p[2]:.2f}); "
          f"baseline {base_v[0]:.2f}/{base_v[1]:.2f}/{base_v[2]:.2f}")
    print(f"panel c: MHC-II z={mh['stouffer_z_up']}, "
          f"IFN z={ifn['stouffer_z_up']}")
    mg = pfc[(pfc["cell_type"] == "microglial cell") &
             (pfc["Source"] == "M")].iloc[0]
    print(f"panel d: microglia M rho={mg['donor_rho']} "
          f"p={mg['donor_p']:.1e}; Stouffer z={mg['stouffer_z']:.2f} "
          f"p={mg['stouffer_p']:.1e}")
    print(f"panel e: elastic net Spearman {v_en['age_spearman_oof']}, "
          f"eta2 {v_en['identity_leakage_eta2']}; A signature Spearman "
          f"{v_ax['age_spearman']}, eta2 {v_ax['identity_leakage_eta2']}")


if __name__ == "__main__":
    main()
