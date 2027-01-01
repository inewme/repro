"""Re-render raster sub-panels of the main figures at print-legible font sizes.

Used by the STEM CELLS main-figure assembly scripts (28, 29, 33, 70):
  figures/fig_m_plateau_v1.png          (Fig. 1b)
  figures/fig_sm_score_stage_v1.png     (Fig. 2a)
  figures/fig_mescape_gse106340.png     (Fig. 4a)
  figures/fig_go_dualaxis.png           (Fig. 1d)
  figures/fig_plasma_proteome_axis.png  (Fig. 5c)

All values are read from the same frozen result tables / processed objects as
the original analysis scripts (10, 16, 18, 26); only the figure typography and
layout change (larger fonts, tighter canvas).
"""
from __future__ import annotations

import textwrap

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
H5 = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
XLSX = rf"{DIR}\data\raw\Oh2023_MOESM5.xlsx"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.labelsize": 8.8,
    "axes.titlesize": 9.2,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.8,
    "axes.linewidth": 0.8,
    "savefig.dpi": 260,
})

STAGE_ORDER = ["embryo_E16.5", "newborn_P0", "juvenile_3w",
               "mature_12w", "middle_52w", "aged_92w"]
STAGE_SHORT = ["E16.5", "P0", "3w", "12w", "52w", "92w"]


def _kidney_stage_panel(metric: str, ylabel: str, out: str):
    obs = ad.read_h5ad(H5, backed="r").obs[["ct", "stage", metric]].copy()
    grp = (obs.groupby(["ct", "stage"], observed=True)
           .agg(n=(metric, "size"), val=(metric, "median"))
           .reset_index())
    grp = grp[grp["n"] >= 200]
    df = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
    fig, ax = plt.subplots(figsize=(3.08, 2.32))
    for ct in df["ct"]:
        g = grp[grp["ct"] == ct].set_index("stage")
        order = [s for s in STAGE_ORDER if s in g.index]
        xs = [STAGE_ORDER.index(s) for s in order]
        ax.plot(xs, g.loc[order, "val"], marker="o", ms=3.2, lw=1.1, alpha=0.72)
    ax.axvline(3, ls="--", c="gray", lw=0.8)
    ax.set_xticks(range(len(STAGE_ORDER)), STAGE_SHORT)
    ax.set_xticklabels(STAGE_SHORT, rotation=30, ha="right")
    ax.set_ylabel(ylabel)
    fig.tight_layout(pad=0.3)
    fig.savefig(out)
    plt.close(fig)


def fig1b_panel():
    _kidney_stage_panel("M_coord", "M-subspace coordinate (z)",
                        rf"{FIG}\fig_m_plateau_v1.png")
    print("saved fig_m_plateau_v1.png")


def fig2a_panel():
    _kidney_stage_panel("sm_score", "SM functional score (median)",
                        rf"{FIG}\fig_sm_score_stage_v1.png")
    print("saved fig_sm_score_stage_v1.png")


def fig4a_panel():
    df = pd.read_csv(rf"{RES}\m_escape_gse106340.csv")
    tp = ["D0", "D2", "D4", "D6", "D8", "D9", "D10", "D11", "D12", "D16", "iPSC"]
    fig, ax = plt.subplots(figsize=(3.08, 2.32))
    for route, colr, mk in [("serum", "#4c78a8", "o"), ("2i", "#d62728", "s")]:
        g = df[df["route"] == route].set_index("tp").reindex(tp)
        xs = range(len(tp))
        ax.plot(xs, g["escape_median"], marker=mk, color=colr, label=route,
                ms=3.6, lw=1.2)
        ax.fill_between(xs, g["escape_iqr_lo"], g["escape_iqr_hi"],
                        color=colr, alpha=0.15)
    thr = float(df["identity_loss_thresh_20pct_iPSC"].iloc[0])
    ax.axhline(thr, ls="--", c="gray", lw=0.9)
    ax.text(0.15, thr + 0.06, "identity-loss threshold (20% iPSC)",
            fontsize=7.0, va="bottom", color="#333333")
    ax.set_xticks(range(len(tp)), tp, rotation=45, ha="right", fontsize=7.6)
    ax.set_xlabel("reprogramming day")
    ax.set_ylabel("M-axis escape (z)")
    ax.legend(loc="upper left", frameon=False, handlelength=1.2)
    fig.tight_layout(pad=0.3)
    fig.savefig(rf"{FIG}\fig_mescape_gse106340.png")
    plt.close(fig)
    print("saved fig_mescape_gse106340.png")


def fig1d_panel():
    enr = pd.read_csv(rf"{RES}\go_enrich_dualaxis.csv")
    sets = ["M_mature_up", "M_immature_dn", "A_age_up", "A_age_dn"]
    fig, axes = plt.subplots(2, 2, figsize=(6.55, 4.15))
    for ax, name in zip(axes.ravel(), sets):
        d = enr[(enr["set"] == name) & (enr["Adjusted P-value"] < 0.05)]
        d = d.sort_values("Adjusted P-value").head(6).iloc[::-1]
        terms = [textwrap.fill(t.split(" (GO")[0], width=32) for t in d["Term"]]
        ax.barh(range(len(d)), -np.log10(d["Adjusted P-value"]), color="#4c78a8",
                height=0.62)
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels(terms, fontsize=7.4, linespacing=1.05)
        ax.tick_params(axis="x", labelsize=7.2)
        ax.set_title(name + "  (top 6)", fontsize=8.8, fontweight="bold", loc="left")
        ax.set_xlabel("−log10 adjusted P", fontsize=7.6)
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(pad=0.4, h_pad=0.9, w_pad=1.0)
    fig.savefig(rf"{FIG}\fig_go_dualaxis.png", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("saved fig_go_dualaxis.png")


def fig5c_panel():
    import openpyxl

    per = pd.read_csv(rf"{RES}\plasma_proteome_aging_axis.csv")
    summ = pd.read_csv(rf"{RES}\plasma_proteome_axis_summary.csv")
    mods = [("IFN_axis", "IFN axis"), ("MHC2_axis", "MHC-II axis"),
            ("target_homologs", "Targets")]

    # background distribution (same definition as script 26)
    wb = openpyxl.load_workbook(XLSX, read_only=True)
    rows = list(wb["ST25"].iter_rows(values_only=True))
    rows3 = list(wb["ST3"].iter_rows(values_only=True))
    wb.close()
    st25 = pd.DataFrame(rows[1:], columns=rows[0])
    st3 = pd.DataFrame(rows3[1:], columns=rows3[0])
    st25["Age_beta"] = pd.to_numeric(st25["Age_beta"], errors="coerce")
    st25["Age_pval"] = pd.to_numeric(st25["Age_pval"], errors="coerce")
    m = st25.merge(st3[["Somamer", "EntrezGeneSymbol", "TargetFullName"]],
                   on="Somamer", how="left")
    bg = m.dropna(subset=["Age_pval"]).drop_duplicates(subset=["Somamer"])
    bg_beta = bg.groupby("EntrezGeneSymbol")["Age_beta"].apply(
        lambda s: s.loc[s.abs().idxmax()])

    fig = plt.figure(figsize=(3.30, 2.28))
    gs = fig.add_gridspec(2, 3, height_ratios=[3.05, 1.0], hspace=0.85,
                          wspace=0.95, left=0.165, right=0.99,
                          top=0.87, bottom=0.17)
    xticks = {"IFN_axis": [0, 2], "MHC2_axis": [0, 2],
              "target_homologs": [-1, 0, 1]}
    for j, (key, lab) in enumerate(mods):
        ax = fig.add_subplot(gs[0, j])
        g = per[per["module"] == key].copy()
        g["absbeta"] = g["Age_beta"].abs()
        rep = (g.sort_values("absbeta", ascending=False)
               .drop_duplicates(subset=["EntrezGeneSymbol"])
               .sort_values("Age_beta"))
        beta = rep["Age_beta"].to_numpy() * 1000.0
        colors = ["#c44e52" if b > 0 else "#4c78a8" for b in beta]
        ax.barh(np.arange(len(rep)), beta, color=colors, height=0.68)
        for i, (b, q) in enumerate(zip(beta, rep["Age_qval"])):
            if q < 0.05:
                ax.text(b + (0.06 if b > 0 else -0.06), i, "*",
                        va="center", ha="left" if b > 0 else "right",
                        fontsize=8.0, fontweight="bold")
        ax.set_yticks(np.arange(len(rep)))
        ax.set_yticklabels(rep["EntrezGeneSymbol"], fontsize=7.2)
        ax.axvline(0, c="k", lw=0.7)
        ax.set_title(lab, fontsize=8.0, fontweight="bold", loc="left")
        ax.set_xticks(xticks[key])
        ax.tick_params(axis="x", labelsize=7.0)
        ax.spines[["top", "right"]].set_visible(False)
        ax.margins(x=0.28)
        if j == 0:
            ax.set_ylabel("")

    axb = fig.add_subplot(gs[1, :])
    axb.hist(bg_beta.values * 1000.0, bins=60, color="#cccccc")
    colors = ["#c44e52", "#dd8452", "#55a868"]
    for (key, _), color in zip(mods, colors):
        mb = summ.loc[summ["module"] == key, "mean_age_beta"].iloc[0] * 1000.0
        axb.axvline(mb, c=color, lw=1.3)
    axb.set_yticks([])
    axb.set_xticks([-5, 0, 5, 10])
    axb.tick_params(axis="x", labelsize=6.6)
    axb.set_title("All proteins (background); lines = module means",
                  fontsize=7.1, loc="left")
    axb.spines[["top", "right", "left"]].set_visible(False)
    fig.text(0.56, 0.035, "Age beta (\u00d710\u207b\u00b3 RFU/year)",
             ha="center", fontsize=7.4)
    fig.savefig(rf"{FIG}\fig_plasma_proteome_axis.png")
    plt.close(fig)
    print("saved fig_plasma_proteome_axis.png")


if __name__ == "__main__":
    fig1b_panel()
    fig2a_panel()
    fig4a_panel()
    fig1d_panel()
    fig5c_panel()
