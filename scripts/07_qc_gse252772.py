"""模块1-QC：GSE252772 肾 snRNA 子集质控与粗注释。

snRNA（核转录组）特点：线粒体比例天然低、胞质基因少，阈值放宽：
  min_genes=100, max_genes=8000, mt<=10%
粗注释用 marepro.IDENTITY_MARKERS["kidney"] + 附加肾脏 marker。
输出: data/processed/GSE252772_qc.h5ad + results/gse252772_qc_summary.csv
"""
from __future__ import annotations

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")

IN = r"D:\code\bioinformatics\repro\data\processed\GSE252772_kidney.h5ad"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE252772_qc.h5ad"
SUMMARY = r"D:\code\bioinformatics\repro\results\gse252772_qc_summary.csv"

MARKERS = {
    "podocyte": ["Nphs1", "Nphs2", "Podxl", "Synpo", "Mafb"],
    "pt_s1": ["Slc34a1", "Slc5a2", "Lrp2", "Havcr1", "Fxyd2"],
    "pt_s3": ["Akr1c19", "Slc7a13", "Oat1", "Slc22a8"],
    "talm": ["Slc12a1", "Umod", "Kcnj10", "Clcnka"],
    "dct": ["Slc12a3", "Calb1", "Trpv5", "SOSTDC1"],
    "cnt_cd": ["Aqp2", "Avpr2", "Krt18", "Wnt4", "Pou3f3"],
    "intercalated": ["Atp6v1g3", "Slc4a1", "Aqp6"],
    "endothelial": ["Cldn5", "Cdh5", "Kdr", "Pecam1", "Ptprb"],
    "mesangial": ["Pdgfrb", "Rgs5", "Acta2", "Des"],
    "fibroblast": ["Col1a1", "Col3a1", "Dcn", "Mme"],
    "macrophage": ["C1qa", "Lyz2", "F13a1", "H2-Aa"],
    "t_cell": ["Cd3d", "Cd3e", "Lef1"],
    "npc_nephron": ["Pax2", "Cited1", "Six2", "Wnt4", "Hoxd11"],  # 发育祖细胞
    "ureteric": ["Krt8", "Krt19", "Wnt7b", "Gata3"],  # 输尿管芽
    "stroma": ["Foxd1", "Pbx1", "Meis1"],
}


def main():
    adata = ad.read_h5ad(IN)
    print(f"读入 {adata.shape}")

    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    adata.var["ribo"] = adata.var_names.str.match(r"^Rp[sl]")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = adata.n_obs
    keep = ((adata.obs["n_genes_by_counts"] >= 100)
            & (adata.obs["n_genes_by_counts"] <= 8000)
            & (adata.obs["pct_counts_mt"] <= 10))
    adata = adata[keep].copy()
    print(f"QC: {n0} -> {adata.n_obs} ({adata.n_obs/n0:.1%})")

    log_umis = np.log10(adata.obs["total_counts"] + 1)
    adata = adata[log_umis < log_umis.mean() + 3 * log_umis.std()].copy()
    print(f"doublet 粗过滤后: {adata.n_obs}")

    # 内存友好管线：float32 + 原位归一化（避免 scanpy 多次大拷贝）
    adata.X = adata.X.astype(np.float32)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.layers["counts"] = adata.X.copy()
    tot = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    indptr = adata.X.indptr
    nnz_scale = np.repeat(scale, np.diff(indptr)).astype(np.float32)
    adata.X.data *= nnz_scale
    np.log1p(adata.X.data, out=adata.X.data)
    print("归一化完成（原位）")

    sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="cell_ranger")
    sc.pp.pca(adata, n_comps=30, use_highly_variable=True, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, transformer="sklearn")
    sc.tl.leiden(adata, resolution=1.0, key_added="leiden", flavor="igraph",
                 n_iterations=2, directed=False)

    for ct, genes in MARKERS.items():
        valid = [g for g in genes if g in adata.var_names]
        if valid:
            sc.tl.score_genes(adata, valid, score_name=f"score_{ct}",
                              use_raw=False)
    score_cols = [f"score_{ct}" for ct in MARKERS
                  if f"score_{ct}" in adata.obs.columns]
    adata.obs["celltype_rough"] = (
        adata.obs[score_cols].idxmax(axis=1).str.replace("score_", ""))

    summary = (adata.obs.groupby(["stage", "celltype_rough"], observed=True)
               .size().unstack(fill_value=0))
    summary.to_csv(SUMMARY)
    print(summary)

    adata.write_h5ad(OUT)
    print(f"写出 {OUT}: {adata.shape}")


if __name__ == "__main__":
    main()
