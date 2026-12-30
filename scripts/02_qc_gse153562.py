"""模块1-QC：GSE153562（MCA）kidney/brain 老年段子集质控与粗注释。

MCA 为 Drop-seq 数据，细胞 UMI/基因数偏低，阈值放宽：
  min_genes=100（计划 200 对 dropseq 偏严），max_genes=6000，mt<=15%
按组织分别做 HVG/PCA/UMAP/leiden，并用 marepro.IDENTITY_MARKERS 粗注释。

输出: data/processed/GSE153562_qc.h5ad + results/gse153562_qc_summary.csv
"""
from __future__ import annotations

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

# scanpy 1.11.5 兼容补丁
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro  # noqa: F401

IN = r"D:\code\bioinformatics\repro\data\processed\GSE153562_kidney_brain.h5ad"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE153562_qc.h5ad"
SUMMARY = r"D:\code\bioinformatics\repro\results\gse153562_qc_summary.csv"

TISSUE_MARKERS = {
    "brain": {
        "neuron_exc": ["Slc17a7", "Neurod2", "Camk2a", "Rbfox3"],
        "neuron_inh": ["Gad1", "Gad2", "Slc32a1"],
        "astrocyte": ["Aqp4", "Gfap", "Aldh1l1", "Aldoc"],
        "oligodendrocyte": ["Mbp", "Plp1", "Mog", "Mag"],
        "opc": ["Pdgfra", "Cspg4"],
        "microglia": ["C1qa", "Tmem119", "Hexb", "Sall1"],
        "endothelial": ["Cldn5", "Cdh5", "Kdr"],
        "ependymal": ["Foxj1", "Tekt1"],
    },
    "kidney": {
        "glomerular_podocyte": ["Nphs1", "Nphs2", "Podxl"],
        "pt_s1_s2": ["Slc34a1", "Slc5a2", "Lrp2", "Havcr1"],
        "talm_dct_cnt": ["Slc12a1", "Umod", "Aqp2", "Atp6v1g3"],
        "tloh": ["Pth1r", "Slc12a3", "Calb1"],
        "collecting_duct": ["Aqp2", "Krt8", "Krt18", "Wnt4"],
        "endothelial": ["Cldn5", "Cdh5", "Kdr", "Pecam1"],
        "fibroblast_pericyte": ["Col1a1", "Col3a1", "Rgs5", "Pdgfrb"],
        "immune": ["Ptprc", "Lyz2", "C1qa"],
    },
}


def process_tissue(a: ad.AnnData, tissue: str) -> ad.AnnData:
    a = a.copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="cell_ranger")
    sc.pp.pca(a, n_comps=30, use_highly_variable=True, svd_solver="arpack")
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=30, transformer="sklearn")
    sc.tl.umap(a)
    sc.tl.leiden(a, resolution=1.0, key_added="leiden", flavor="igraph",
                 n_iterations=2, directed=False)
    for ct, genes in TISSUE_MARKERS[tissue].items():
        valid = [g for g in genes if g in a.var_names]
        if valid:
            sc.tl.score_genes(a, valid, score_name=f"score_{ct}", use_raw=False)
    score_cols = [f"score_{ct}" for ct in TISSUE_MARKERS[tissue]
                  if f"score_{ct}" in a.obs.columns]
    a.obs["celltype_rough"] = a.obs[score_cols].idxmax(axis=1).str.replace(
        "score_", "")
    return a


def main():
    adata = ad.read_h5ad(IN)
    print(f"读入 {adata.shape}")

    # counts 层备份 + QC 指标
    adata.layers["counts"] = adata.X.copy()
    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    adata.var["ribo"] = adata.var_names.str.match(r"^Rp[sl]")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = adata.n_obs
    keep = (
        (adata.obs["n_genes_by_counts"] >= 100)
        & (adata.obs["n_genes_by_counts"] <= 6000)
        & (adata.obs["pct_counts_mt"] <= 15)
    )
    adata = adata[keep].copy()
    print(f"QC: {n0} -> {adata.n_obs} 细胞 ({adata.n_obs/n0:.1%})")

    # doublet 粗过滤
    log_umis = np.log10(adata.obs["total_counts"] + 1)
    adata = adata[log_umis < log_umis.mean() + 3 * log_umis.std()].copy()

    # 归一化
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # 按组织分别处理
    parts = []
    for tissue, sub in adata.obs.groupby("tissue", observed=True):
        a_t = adata[adata.obs["tissue"] == tissue].copy()
        print(f"--- {tissue}: {a_t.n_obs} 细胞, 年龄分布 "
              f"{dict(a_t.obs['age'].value_counts())}")
        a_t = process_tissue(a_t, tissue)
        parts.append(a_t)

        summary = (
            a_t.obs.groupby(["age", "celltype_rough"], observed=True)
            .size().unstack(fill_value=0)
        )
        print(summary)
        summary.to_csv(SUMMARY.replace(".csv", f"_{tissue}.csv"))

    merged = ad.concat(parts, join="outer", merge="same")
    merged.write_h5ad(OUT)
    print(f"写出 {OUT}: {merged.shape}")


if __name__ == "__main__":
    main()
