"""诊断：残差 PCA 50 成分与年龄/衰老基因集的相关分布。"""
import sys
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro

a = ad.read_h5ad(r"D:\code\bioinformatics\repro\data\processed\aging_kidney_dualaxis.h5ad")
print(a.shape, list(a.obs.columns))

# log1p 归一化（X 为 raw counts）
X = a.X
if not sp.issparse(X):
    X = sp.csr_matrix(X)
X = X.astype(np.float32)
tot = np.asarray(X.sum(axis=1)).ravel()
X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                    np.diff(X.indptr)).astype(np.float32)
np.log1p(X.data, out=X.data)
a.X = X

# HVG 面板（与 09 相同参数）
sc.pp.highly_variable_genes(a, n_top_genes=4000, flavor="cell_ranger")
panel = sorted(set(a.var_names[a.var["highly_variable"]])
               | {g for gs in marepro.AGING_GENESETS.values() for g in gs
                  if g in a.var_names})
av = a[:, panel].copy()
Xd = av.X.toarray() if sp.issparse(av.X) else av.X

m_cols = [c for c in a.obs.columns if c.startswith("m")]
M = a.obs[m_cols].to_numpy()
C = np.hstack([M, pd.get_dummies(a.obs["ct"], dtype=float).to_numpy(),
               pd.get_dummies(a.obs["src"], dtype=float).to_numpy(),
               np.ones((len(a), 1))])
coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
Xr = Xd - C @ coef

age = a.obs["age_num"].to_numpy()
from sklearn.decomposition import PCA
for ncomp in (50,):
    p = PCA(n_components=ncomp, random_state=0).fit(Xr)
    scores = p.transform(Xr)
    rows = []
    for i in range(ncomp):
        s = scores[:, i]
        rows.append({"PC": i + 1,
                     "var_ratio": round(float(p.explained_variance_ratio_[i]), 4),
                     "corr_age": round(float(np.corrcoef(s, age)[0, 1]), 3)})
    df = pd.DataFrame(rows)
    df["abs_corr"] = df["corr_age"].abs()
    print(df.to_string())
    print("max |corr_age| @50PC:", df["abs_corr"].max())

# 对照：直接用残差 X 与年龄的逐基因相关做监督式 A 轴签名
from scipy.stats import spearmanr
gcorr = np.array([spearmanr(Xr[:, j], age).statistic for j in range(Xr.shape[1])])
top_up = np.argsort(-np.abs(gcorr))[:200]
a_score_sup = Xr[:, top_up] @ gcorr[top_up]
print("监督式 A 轴(逐基因残差相关 top200 加权) Spearman vs age:",
      round(float(spearmanr(a_score_sup, age).statistic), 3))
sig = pd.Series(gcorr, index=av.var_names)
print("\n年龄正相关 top 基因:")
print(sig.sort_values(ascending=False).head(20))
print("\n年龄负相关 top 基因:")
print(sig.sort_values().head(20))
