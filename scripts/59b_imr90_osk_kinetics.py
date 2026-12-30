"""task35①b：IMR90 复制性衰老 × P16-OSK 时程的重置动力学（59b）。

GSE201710 IMR90 TPM xlsx（D20/50/85/125 × GFP/P16OSK，脚本 20 口径）。
指标：逐集合（MHC2/IFN/target homolog + 脑签名人同源 A_sig_homolog）
  - GFP 内 passage 漂移趋势（Spearman，漂移底物存在性）
  - 每个时间点 Δ(OSK−GFP)（重置深度曲线）+ Welch p
解读：重置深度随 OSK 诱导时程加深 = 动力学版"重置"；同时
A_sig_homolog 作探针（脑签名大写匹配人同源）。
输出: results/imr90_osk_kinetics.csv + figures/fig_imr90_kinetics.png
"""
from __future__ import annotations

import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_ind

DIR = r"D:\code\bioinformatics\repro"
G17 = rf"{DIR}\data\raw\GSE201710"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
TARGETS = rf"{RES}\candidate_targets_v1.csv"

HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
HUMAN_TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1",
                        "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}


def load_sets() -> dict[str, list[str]]:
    sets = {"MHC2_axis": HUMAN_MHC2, "IFN_axis": HUMAN_IFN}
    tgt = pd.read_csv(TARGETS)
    h_tgt = [HUMAN_TARGET_HOMOLOG[g] for g in tgt.loc[tgt["passes"], "gene"]
             if g in HUMAN_TARGET_HOMOLOG]
    sets["target_axis_homolog"] = h_tgt
    sig = pd.read_csv(rf"{RES}\brain_aging_signature.csv", index_col=0)
    rho = sig.iloc[:, 0]
    up = rho.sort_values(ascending=False).head(500).index.tolist()
    dn = rho.sort_values().head(500).index.tolist()
    sets["A_sig_homolog"] = [g.upper() for g in up] + \
                            [None]  # up/dn 需分侧打分，见下
    return sets, [g.upper() for g in up], [g.upper() for g in dn]


def main():
    _, up_h, dn_h = load_sets()
    xls = pd.read_excel(rf"{G17}\GSE201710_IMR90_OSK_TPM_merge.xlsx",
                        sheet_name=None)
    df = xls[next(iter(xls))].set_index(xls[next(iter(xls))].columns[0])
    df.index.name = "gene"
    colmap = {}
    for c in df.columns:
        m = re.search(r"(?:IMR90_)?D(\d+)_(GFP|P16OSK)(?:_R(\d+))?", str(c))
        if m:
            colmap[c] = f"D{m.group(1)}_{m.group(2)}_R{m.group(3) or '1'}"
    df = df[list(colmap)].rename(columns=colmap).groupby(level=0).sum()
    df = df[df.sum(axis=1) > 0].fillna(0.0)
    Z = df.apply(lambda r: (np.log2(r + 1) - np.log2(r + 1).mean())
                 / (np.log2(r + 1).std() + 1e-12), axis=1)
    days = sorted({int(re.match(r"D(\d+)_", c).group(1))
                   for c in df.columns})
    print(f"IMR90: {df.shape}, days={days}")

    def axis_score(genes_up, genes_dn, index):
        gu = [g for g in genes_up if g in index]
        gd = [g for g in genes_dn if g in index]
        s = Z.loc[gu].mean()
        if gd:
            s = s - Z.loc[gd].mean()
        return s, len(gu), len(gd)

    sig_up, sig_dn = up_h, dn_h
    modules = {
        "MHC2_axis": (HUMAN_MHC2, []),
        "IFN_axis": (HUMAN_IFN, []),
        "target_axis_homolog": (list(HUMAN_TARGET_HOMOLOG.values()), []),
        "A_sig_homolog": (sig_up, sig_dn),
    }
    gfp_cols = [c for c in df.columns if "GFP" in c]
    rows = []
    curves: dict[str, dict] = {}
    for name, (gu, gd) in modules.items():
        s, nu, nd = axis_score(gu, gd, Z.index)
        print(f"{name}: up {nu}/{len(gu)} dn {nd}/{len(gd)}")
        gd_ = [int(re.match(r"D(\d+)_", c).group(1)) for c in gfp_cols]
        rho, p = spearmanr(gd_, s[gfp_cols])
        rows.append({"set": name, "metric": "GFP_passage_drift",
                     "day": np.nan, "gfp_mean": round(
                         float(np.mean(s[gfp_cols])), 3),
                     "osk_mean": np.nan, "delta": np.nan, "p_welch": np.nan,
                     "rho_passage": round(float(rho), 3),
                     "p_passage": f"{p:.2g}", "n_up": nu, "n_dn": nd})
        curves[name] = {}
        for d in days:
            cg = [c for c in gfp_cols if c.startswith(f"D{d}_")]
            co = [c for c in df.columns if c.startswith(f"D{d}_P16OSK")]
            if not co:
                continue
            g_v, o_v = s[cg], s[co]
            t, pt = ttest_ind(o_v, g_v, equal_var=False)
            rows.append({"set": name, "metric": "OSK_vs_GFP", "day": d,
                         "gfp_mean": round(float(g_v.mean()), 3),
                         "osk_mean": round(float(o_v.mean()), 3),
                         "delta": round(float(o_v.mean() - g_v.mean()), 3),
                         "p_welch": f"{pt:.2g}",
                         "rho_passage": np.nan, "p_passage": np.nan,
                         "n_up": nu, "n_dn": nd})
            curves[name][d] = (float(g_v.mean()), float(o_v.mean()),
                               float(pt))
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\imr90_osk_kinetics.csv", index=False)

    # 图：各集合 GFP vs OSK 随 passage
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.4), sharex=True)
    for ax, name in zip(axes, modules):
        dd = sorted(curves[name])
        g = [curves[name][d][0] for d in dd]
        o = [curves[name][d][1] for d in dd]
        pv = [curves[name][d][2] for d in dd]
        ax.plot(dd, g, "o-", color="#555555", label="GFP")
        ax.plot(dd, o, "s-", color="#2ca02c", label="P16OSK")
        for d, pp in zip(dd, pv):
            if pp < 0.05:
                ax.annotate("*", (d, curves[name][d][1]), fontsize=11,
                            ha="center")
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("passage (day)")
    axes[0].set_ylabel("module score (z, log2TPM)")
    axes[0].legend(fontsize=8)
    fig.suptitle("IMR90 replicative senescence: OSK reset depth over "
                 "passage (GSE201710)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_imr90_kinetics.png")
    plt.close(fig)
    print(out.to_string(index=False))
    print(f"已存 {RES}\\imr90_osk_kinetics.csv")


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    main()
