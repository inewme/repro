"""模块1-QC：GSE224438 SVZ 部分重编程数据质控与粗注释。

步骤：
1. QC 过滤（计划阈值：mt>15%、基因数<200 或 >6000；doublet 用 scanpy 简易评分）
2. HVG + PCA + 批次可见性检查（按 lane 着色的 UMAP）
3. SVZ 微环境 marker 粗注释（NSC/神经母细胞/星形/少突/小胶质/内皮/室管膜）

输出: data/processed/GSE224438_qc.h5ad + results/gse224438_qc_summary.csv
"""
from __future__ import annotations

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

# scanpy 1.11.5 兼容补丁：csr_array 缺少 getnnz（neighbors 计算路径需要）
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro  # noqa: F401  (确保基因集模块可用)

IN = r"D:\code\bioinformatics\repro\data\processed\GSE224438.h5ad"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE224438_qc.h5ad"
SUMMARY = r"D:\code\bioinformatics\repro\results\gse224438_qc_summary.csv"

# SVZ niche markers（Xu 2024 论文与 SVZ 文献共识）
SVZ_MARKERS = {
    "qNSC": ["Hes5", "Gfap", "Aldh1l1", "Id3", "Ptn"],
    "aNSC_NPC": ["Ascl1", "Tubb3", "Fxyd6", "Hes1", "Eomes"],
    "neuroblast": ["Dcx", "Tbr1", "Rmssa", "Stmn2", "Elavl3", "Insm1"],
    "neuron": ["Slc17a7", "Rbfox3", "Camk2a"],
    "astrocyte": ["Aqp4", "S100b", "Gfap", "Aldoc"],
    "oligodendrocyte": ["Mbp", "Plp1", "Mog", "Mag"],
    "opc": ["Pdgfra", "Cspg4", "Sox10"],
    "microglia": ["C1qa", "C1qb", "Ptpre", "Tmem119", "Sall1", "Hexb"],
    "endothelial": ["Cldn5", "Cdh5", "Kdr", "Apln"],
    "mural": ["Acta2", "Rgs5", "Pdgfrb"],
    "ependymal": ["Foxj1", "Tekt1", "Rfx2"],
    "tac1_tap": ["Mki67", "Top2a", "Ccnd1"],  # 增殖
}


def main():
    adata = ad.read_h5ad(IN)
    print(f"读入 {adata.shape}")

    # ---- QC ----
    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    adata.var["ribo"] = adata.var_names.str.match(r"^Rp[sl]")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None,
                               log1p=False, inplace=True)

    n0 = adata.n_obs
    keep = (
        (adata.obs["n_genes_by_counts"] >= 200)
        & (adata.obs["n_genes_by_counts"] <= 6000)
        & (adata.obs["pct_counts_mt"] <= 15)
    )
    adata = adata[keep].copy()
    n1 = adata.n_obs
    print(f"QC: {n0} -> {n1} 细胞 ({n1/n0:.1%})")

    # 简易 doublet 过滤：超高 UMI 的细胞
    log_umis = np.log10(adata.obs["total_counts"] + 1)
    ub = log_umis.mean() + 3 * log_umis.std()
    adata = adata[log_umis < ub].copy()
    print(f"doublet 粗过滤后: {adata.n_obs}")

    # ---- 归一化与嵌入 ----
    adata.layers["counts"] = adata.X.copy()
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="cell_ranger")
    sc.pp.pca(adata, n_comps=30, use_highly_variable=True, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, transformer="sklearn")
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=1.0, key_added="leiden", flavor="igraph",
                 n_iterations=2, directed=False)

    # ---- marker 粗打分 ----
    for ct, genes in SVZ_MARKERS.items():
        valid = [g for g in genes if g in adata.var_names]
        if valid:
            sc.tl.score_genes(adata, valid, score_name=f"score_{ct}",
                              use_raw=False)

    score_cols = [f"score_{ct}" for ct in SVZ_MARKERS
                  if f"score_{ct}" in adata.obs.columns]
    adata.obs["celltype_rough"] = (
        adata.obs[score_cols].idxmax(axis=1).str.replace("score_", "")
    )
    # 增殖判断优先
    adata.obs.loc[adata.obs["score_tac1_tap"] > 0.5, "celltype_rough"] = "proliferating"

    # ---- 汇总 ----
    summary = (
        adata.obs.groupby(["condition", "celltype_rough"], observed=True)
        .size().unstack(fill_value=0)
    )
    summary.to_csv(SUMMARY)
    print(summary)

    adata.write_h5ad(OUT)
    print(f"写出 {OUT}")


if __name__ == "__main__":
    main()
