"""GSE224438 衰老/重编程签名评分（模块5 打分体系雏形）。

对 QC 后数据计算 per-cell 签名得分：
  - 衰老漂移集（marepro.AGING_GENESETS：senescence / inflammation_ifn / nfkb_ap1）
  - OSKM 重编程因子表达
  - 增殖（Mki67/Top2a）
按 condition × celltype_rough 汇总，并做 reprogrammed vs old_control 差异。
输出: results/gse224438_signatures.csv + figures/GSE224438_signature_bars.png
"""
from __future__ import annotations

import sys

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
from marepro import AGING_GENESETS

IN = r"D:\code\bioinformatics\repro\data\processed\GSE224438_qc.h5ad"
OUT_CSV = r"D:\code\bioinformatics\repro\results\gse224438_signatures.csv"
OUT_FIG = r"D:\code\bioinformatics\repro\figures\GSE224438_signature_bars.png"

OSKM = {
    "oskm_factors": ["Pou5f1", "Sox2", "Klf4", "Myc"],
    "proliferation": ["Mki67", "Top2a", "Ccnd1", "Ccne1"],
}


def main():
    adata = ad.read_h5ad(IN)
    print(f"读入 {adata.shape}")

    sets = {**AGING_GENESETS, **OSKM}
    for name, genes in sets.items():
        valid = [g for g in genes if g in adata.var_names]
        missing = set(genes) - set(valid)
        if missing:
            print(f"[{name}] 缺失基因: {missing}")
        if valid:
            sc.tl.score_genes(adata, valid, score_name=f"sig_{name}",
                              use_raw=False)

    sig_cols = [c for c in adata.obs.columns if c.startswith("sig_")]
    obs = adata.obs[sig_cols + ["condition", "celltype_rough", "sample"]]

    # 汇总1：condition 均值（全部细胞）
    agg_cond = obs.groupby("condition", observed=True)[sig_cols].mean()
    # 汇总2：condition × celltype 均值
    agg_ct = (obs.groupby(["condition", "celltype_rough"], observed=True)
              [sig_cols].mean())
    agg_cond.to_csv(OUT_CSV)
    agg_ct.to_csv(OUT_CSV.replace(".csv", "_by_celltype.csv"))
    print(agg_cond.round(3))

    # 差异：reprogrammed vs old_control（配对 lane：3-3 vs 3-2, 3-6 vs 3-5）
    rep = obs[obs["condition"] == "old_reprogrammed"]
    ctl = obs[obs["condition"] == "old_control"]
    rows = []
    for c in sig_cols:
        diff = rep[c].mean() - ctl[c].mean()
        # Wilcoxon
        from scipy.stats import mannwhitneyu
        u, p = mannwhitneyu(rep[c].dropna(), ctl[c].dropna())
        rows.append({"signature": c, "delta": diff,
                     "reprogrammed": rep[c].mean(), "old_control": ctl[c].mean(),
                     "p_mw": p})
    diff_df = pd.DataFrame(rows)
    diff_df.to_csv(OUT_CSV.replace(".csv", "_diff.csv"), index=False)
    print("\n=== reprogrammed - old_control ===")
    print(diff_df.round(4))

    # 图：分条件条形图
    fig, axes = plt.subplots(1, len(sig_cols), figsize=(4 * len(sig_cols), 4),
                             sharey=False)
    conds = ["young_control", "old_control", "old_reprogrammed"]
    for ax, c in zip(np.atleast_1d(axes), sig_cols):
        vals = [obs.loc[obs["condition"] == k, c].mean() for k in conds]
        ax.bar(range(len(conds)), vals,
               color=["#4C72B0", "#DD8452", "#55A868"])
        ax.set_xticks(range(len(conds)))
        ax.set_xticklabels(["young", "old_ctl", "reprog"], fontsize=9)
        ax.set_title(c.replace("sig_", ""), fontsize=10)
    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=150)
    print(f"图已存 {OUT_FIG}")


if __name__ == "__main__":
    main()
