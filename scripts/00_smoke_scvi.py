"""scVI 冒烟测试：用 GSE224438 QC 数据验证 marepro.train_m_subspace 代码路径。

不产出正式结果，仅验证：
  1. scvi-tools 在 CPU + scanpy 兼容补丁下能正常 setup/train
  2. estimate 耗时，为后续 M 轴真实训练定参数
用 HVG 子集 + 抽样 10000 细胞，epochs 少量。
"""
from __future__ import annotations

import sys
import time

import anndata as ad
import scanpy as sc
import scipy.sparse as sp

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro
import scvi

IN = r"D:\code\bioinformatics\repro\data\processed\GSE224438_qc.h5ad"

adata = ad.read_h5ad(IN)
print(f"读入 {adata.shape}")

# 子集：HVG3000 + 抽 1 万细胞（分层按 condition）
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="cell_ranger")
adata = adata[:, adata.var["highly_variable"]].copy()
frac = 10000 / adata.n_obs
adata = adata[adata.obs.groupby("condition", observed=True)
              .sample(frac=min(1.0, frac), random_state=0).index].copy()
print(f"子集 {adata.shape}，条件分布:\n{adata.obs['condition'].value_counts()}")

t0 = time.time()
model = marepro.train_m_subspace(
    adata, condition_key="celltype_rough", batch_key="sample",
    n_latent_m=10, epochs=30,
)
t1 = time.time()
print(f"训练 30 epochs 用时 {t1-t0:.0f}s")

latent = model.get_latent_representation()
print(f"latent shape: {latent.shape}")
# 简单验证：latent 与 condition 的可分性（组间均值差）
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
clf = LogisticRegression(max_iter=500)
acc = cross_val_score(clf, latent, adata.obs["celltype_rough"], cv=3).mean()
print(f"latent→celltype 线性可分性(3折): {acc:.3f} (基线 1/{adata.obs['celltype_rough'].nunique()})")
print("SMOKE_OK")
