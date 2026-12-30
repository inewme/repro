"""模块2-Step1：M 轴（肾成熟轴）scVI 训练第一版。

数据：TMS droplet kidney 1m（幼年，≈4.3w）+ 3m（成熟，13w）。
方法：marepro.train_m_subspace —— 条件 scVI，cell_ontology_class 为条件变量，
      mouse.id 为 batch，捕获"身份成熟"变异。
检验：
  1. 1m vs 3m 在潜空间的分离（在线性探针上的可分性）
  2. 潜变量与"年龄"的关联强度（找出 M-subspace 候选维度）
  3. 潜变量与细胞类型条件的关联（应主要被条件吸收）
输出: results/m_axis_kidney_v1.csv, models/m_axis_kidney_v1/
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
import marepro
import scvi

IN = r"D:\code\bioinformatics\repro\data\processed\TMS_kidney.h5ad"
OUT_CSV = r"D:\code\bioinformatics\repro\results\m_axis_kidney_v1.csv"
MODEL_DIR = r"D:\code\bioinformatics\repro\models\m_axis_kidney_v1"

np.random.seed(0)


def main():
    a = ad.read_h5ad(IN)
    # 只留 1m/3m（M 轴训练区间），排除老年
    a = a[a.obs["age"].isin(["1m", "3m"])].copy()
    print(f"M 轴训练集: {a.shape}")
    print(a.obs["age"].value_counts())
    print(a.obs["cell_type"].value_counts().head(15))

    # QC
    a.var["mt"] = a.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    keep = ((a.obs["n_genes_by_counts"] >= 200)
            & (a.obs["n_genes_by_counts"] <= 6000)
            & (a.obs["pct_counts_mt"] <= 15))
    a = a[keep].copy()
    print(f"QC 后: {a.shape}")

    # 稀有类型合并防条件过碎
    ct_counts = a.obs["cell_type"].value_counts()
    rare = ct_counts[ct_counts < 30].index
    a.obs["m_condition"] = a.obs["cell_type"].astype(str)
    a.obs.loc[a.obs["m_condition"].isin(rare), "m_condition"] = "rare_others"
    a.obs["m_condition"] = a.obs["m_condition"].astype("category")
    print("条件分布:\n", a.obs["m_condition"].value_counts())

    # HVG（counts 层即 X）
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat_v3",
                                layer=None)
    a = a[:, a.var["highly_variable"]].copy()
    print(f"HVG 子集: {a.shape}")

    # X 此时是原始 counts，建 counts 层供 scVI 使用
    a.layers["counts"] = a.X.copy()

    # 训练
    model = marepro.train_m_subspace(
        a, condition_key="m_condition", batch_key="mouse_id",
        n_latent_m=10, epochs=200,
    )
    latent = model.get_latent_representation()
    model.save(MODEL_DIR, overwrite=True)

    # ---- 检验 ----
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import cross_val_score
    from sklearn.preprocessing import LabelEncoder

    age_num = a.obs["age"].map({"1m": 0.0, "3m": 1.0}).to_numpy()
    le = LabelEncoder()
    ct_enc = le.fit_transform(a.obs["m_condition"].astype(str))

    rows = []
    for j in range(latent.shape[1]):
        z = latent[:, j]
        r_age = np.corrcoef(z, age_num)[0, 1]
        # 与细胞类型的关系（ANOVA 式：类型探针上的重要性代理=类型间方差解释）
        acc_ct = cross_val_score(LogisticRegression(max_iter=300),
                                 z[:, None], ct_enc, cv=3).mean()
        rows.append({"latent_dim": j, "corr_age": r_age,
                     "ct_probe_acc": acc_ct})
    df = pd.DataFrame(rows)
    # 基线对照：原始数据的 top PCs
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.pca(a, n_comps=10, svd_solver="arpack")
    for j in range(10):
        pc = a.obsm["X_pca"][:, j]
        df.loc[len(df)] = {"latent_dim": f"PC{j+1}",
                           "corr_age": np.corrcoef(pc, age_num)[0, 1],
                           "ct_probe_acc": cross_val_score(
                               LogisticRegression(max_iter=300),
                               pc[:, None], ct_enc, cv=3).mean()}
    df.to_csv(OUT_CSV, index=False)
    print(df.round(3).to_string())

    # 1m/3m 整体可分性（全 latent）
    acc_all = cross_val_score(LogisticRegression(max_iter=500),
                              latent, age_num.astype(int), cv=3).mean()
    print(f"1m/3m 全 latent 线性可分性: {acc_all:.3f} (基线 0.5)")


if __name__ == "__main__":
    main()
