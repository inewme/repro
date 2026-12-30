"""A 轴 v3：监督式提取。

诊断结论（09b）：残差方差被周期/应激噪声主导，衰老信号弥散在低方差成分中，
无监督 PCA 前 50 成分 max|corr_age| 仅 0.15；而监督式签名 Spearman 0.27。
因此 v3 改为：
  1) 在 TMS 细胞（1m→30m）上逐基因计算残差(去 M/ct/src)-年龄 Spearman；
  2) 取 |rho| top 500 为衰老签名基因；
  3) 在签名基因子空间内 PCA → A1..A10（符号对齐年龄）；
  4) held-out 验证：GSE153562 细胞上签名得分与年龄的相关；
  5) M/A 独立性 + 衰老基因集相关验证。
输出: results/a_axis_kidney_v3.csv, results/axis_independence_kidney_v3.csv,
      results/a_axis_signature_v3.csv, figures/fig_a1_age_v3.png,
      figures/fig_ma_corr_heatmap_v3.png, data/processed/aging_kidney_dualaxis.h5ad
"""
from __future__ import annotations

import gc
import sys

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scvi

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro

PTMS = r"D:\code\bioinformatics\repro\data\processed\TMS_kidney.h5ad"
P153 = r"D:\code\bioinformatics\repro\data\processed\GSE153562_qc.h5ad"
MODEL_DIR = r"D:\code\bioinformatics\repro\models\m_axis_kidney_v2"
RES_DIR = r"D:\code\bioinformatics\repro\results"
FIG_DIR = r"D:\code\bioinformatics\repro\figures"
OUT_H5 = r"D:\code\bioinformatics\repro\data\processed\aging_kidney_dualaxis.h5ad"

M_DIMS = [0, 3, 10, 8, 1]          # M-subspace 候选（08 结论）
CAP = 500
N_A_COMP = 10
N_HVG = 4000
N_SIG = 500                        # 签名基因数

GSE_MAP = {
    "pt_s1_s2": "PT",
    "talm_dct_cnt": "TAL",
    "tloh": "TAL",
    "collecting_duct": "CD_principal",
    "glomerular_podocyte": "podocyte",
    "endothelial": "endothelial",
    "fibroblast_pericyte": "fibroblast",
    "immune": "macrophage",
}
HARMONIZE = {
    "kidney proximal convoluted tubule epithelial cell": "PT",
    "epithelial cell of proximal tubule": "PT",
    "kidney proximal straight tubule epithelial cell": "PT",
    "kidney loop of Henle thick ascending limb epithelial cell": "TAL",
    "kidney loop of Henle ascending limb epithelial cell": "TAL",
    "kidney distal convoluted tubule epithelial cell": "DCT",
    "kidney collecting duct principal cell": "CD_principal",
    "kidney capillary endothelial cell": "endothelial",
    "kidney cortex artery cell": "endothelial",
    "fenestrated cell": "endothelial",
    "podocyte": "podocyte",
    "kidney mesangial cell": "mesangial",
    "macrophage": "macrophage",
    "lymphocyte": "lymphocyte",
    "T cell": "lymphocyte",
    "brush cell": "brush_cell",
}
AGE_NUM = {"1m": 1.0, "3m": 3.0, "1y": 12.0, "18m": 18.0,
           "21m": 21.0, "24m": 24.0, "30m": 30.0, "2y": 24.0}


def lognorm_inplace(adata: ad.AnnData):
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    X.data *= np.repeat(scale, np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    adata.X = X
    return adata


def load_aging() -> ad.AnnData:
    parts = []
    a = ad.read_h5ad(PTMS)
    a = a[a.obs["age"].isin(AGE_NUM)].copy()
    obs = a.obs
    parts.append(
        dict(X=a.X.astype(np.float32), var=a.var_names.astype(str),
             obs=pd.DataFrame({
                 "ct": obs["cell_type"].astype(str).map(HARMONIZE),
                 "age": obs["age"].astype(str),
                 "src": "TMS_kidney",
             }, index=obs.index)))
    del a
    gc.collect()
    b = ad.read_h5ad(P153)
    b = b[b.obs["tissue"] == "kidney"].copy()
    b = b[b.obs["age"].isin(AGE_NUM)].copy()
    parts.append(
        dict(X=b.layers["counts"].astype(np.float32), var=b.var_names.astype(str),
             obs=pd.DataFrame({
                 "ct": b.obs["celltype_rough"].astype(str).map(GSE_MAP),
                 "age": b.obs["age"].astype(str),
                 "src": "GSE153562",
             }, index=b.obs.index)))
    del b
    gc.collect()

    common = sorted(set(parts[0]["var"]) & set(parts[1]["var"]))
    print(f"两数据集共有基因: {len(common)}")
    blocks, obs_frames = [], []
    for p in parts:
        col_idx = pd.Index(p["var"]).get_indexer(common)
        blocks.append(sp.csr_matrix(p["X"][:, col_idx]))
        o = p["obs"].copy()
        o["ct"] = o["ct"].fillna("rare_others")
        o["age_num"] = o["age"].map(AGE_NUM).astype(float)
        o["dataset"] = "TMS"
        obs_frames.append(o)
    X = sp.vstack(blocks, format="csr")
    obs = pd.concat(obs_frames)
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=common))
    del blocks, obs_frames, parts
    gc.collect()

    rng = np.random.default_rng(0)
    idx = []
    for _, grp in adata.obs.groupby(["src", "age", "ct"], observed=True):
        n = len(grp)
        take = grp.index.to_numpy() if n <= CAP else rng.choice(
            grp.index.to_numpy(), CAP, replace=False)
        idx.append(take)
    adata = adata[pd.Index(np.concatenate(idx))].copy()
    print(f"合并(下采样): {adata.shape}")
    print(adata.obs.groupby(["src", "age"], observed=True).size())
    return adata


def main():
    adata = load_aging()
    adata.layers["counts"] = adata.X.copy()

    # ---------- 基因面板 ----------
    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="cell_ranger",
                                layer="counts")
    forced = [g for gs in (list(marepro.AGING_GENESETS.values())
                           + list(marepro.SM_GENESETS.values())
                           + [marepro.IDENTITY_MARKERS["kidney"]])
              for g in gs if g in adata.var_names]
    panel = sorted(set(adata.var_names[adata.var["highly_variable"]])
                   | set(forced))
    print(f"基因面板: {len(panel)} (HVG {N_HVG} + 强制 {len(set(forced))})")

    # ---------- scVI 投影 → M 坐标 ----------
    q = adata.copy()
    print("scArches 对齐到训练基因面板...")
    scvi.model.SCVI.prepare_query_anndata(q, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=q)
    lat = qm.get_latent_representation()
    del q, qm
    gc.collect()
    m_full = lat
    m_coord = lat[:, M_DIMS]
    for j, d in enumerate(M_DIMS):
        adata.obs[f"m{d}"] = lat[:, d].astype(np.float32)

    # ---------- 面板 log1p + 残差化（M/ct/src）----------
    a_view = adata[:, panel].copy()
    lognorm_inplace(a_view)
    Xd = a_view.X.toarray() if sp.issparse(a_view.X) else a_view.X
    cov = np.hstack([pd.get_dummies(adata.obs["ct"], dtype=float).to_numpy(),
                     pd.get_dummies(adata.obs["src"], dtype=float).to_numpy(),
                     np.ones((len(adata), 1))])
    C = np.hstack([np.asarray(m_coord, dtype=float), cov])
    coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr = Xd - C @ coef
    age = adata.obs["age_num"].to_numpy()
    is_tms = (adata.obs["src"] == "TMS_kidney").to_numpy()

    # ---------- 1) 签名发现（TMS 内部）----------
    arank = np.argsort(np.argsort(age))
    rho = np.zeros(Xr.shape[1])
    # 向量化 spearman：残差列秩
    order = np.argsort(Xr, axis=0, kind="stable")
    rnk = np.empty_like(Xr)
    rnk[order, np.arange(Xr.shape[1])[None, :]] = np.arange(len(Xr))[:, None]
    ar = np.argsort(arank, kind="stable")  # age 秩（单调）
    age_rank = np.empty(len(age))
    age_rank[ar] = np.arange(len(age))
    Xr_t = rnk[is_tms]
    age_r_t = age_rank[is_tms]
    Xt = Xr_t - Xr_t.mean(axis=0, keepdims=True)
    at = age_r_t - age_r_t.mean()
    rho = (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum()) + 1e-12)
    sig_all = pd.Series(rho, index=a_view.var_names)
    sig_genes = sig_all.reindex(
        sig_all.abs().sort_values(ascending=False).head(N_SIG).index).index
    print(f"签名基因 {len(sig_genes)}; TMS 内 |rho| range "
          f"{np.abs(sig_all.loc[sig_genes]).min():.3f}~"
          f"{np.abs(sig_all.loc[sig_genes]).max():.3f}")

    # ---------- 2) A 轴：签名基因子空间 PCA ----------
    gidx = a_view.var_names.get_indexer(sig_genes)
    Xs = Xr[:, gidx]
    from sklearn.decomposition import PCA
    p = PCA(n_components=N_A_COMP, random_state=0).fit(Xs)
    a_scores = p.transform(Xs)
    for j in range(N_A_COMP):
        if np.corrcoef(a_scores[:, j], age)[0, 1] < 0:
            a_scores[:, j] *= -1
    for j in range(N_A_COMP):
        adata.obs[f"A{j+1}"] = a_scores[:, j].astype(np.float32)
    print("A 轴提取完成")

    # ---------- 3) 验证 ----------
    set_scores = {}
    for name, genes in marepro.AGING_GENESETS.items():
        g = [x for x in genes if x in a_view.var_names]
        sc.tl.score_genes(a_view, g, score_name=f"s_{name}")
        set_scores[name] = a_view.obs[f"s_{name}"].to_numpy()
    sm = marepro.sm_anchor_score(a_view)
    set_scores["sm_score"] = sm.to_numpy()

    rows = []
    for j in range(N_A_COMP):
        s = a_scores[:, j]
        r = {"A_dim": f"A{j+1}",
             "corr_age_all": round(float(np.corrcoef(s, age)[0, 1]), 3),
             "corr_age_tms": round(float(np.corrcoef(s[is_tms], age[is_tms])[0, 1]), 3),
             "spearman_age_gse": None,
             "var_ratio": round(float(p.explained_variance_ratio_[j]), 4)}
        for nm, v in set_scores.items():
            r[f"corr_{nm}"] = round(float(np.corrcoef(s, v)[0, 1]), 3)
        rows.append(r)
    df_a = pd.DataFrame(rows)

    # held-out：GSE153562 上签名得分 vs 年龄（用 TMS rho 加权）
    gse_mask = ~is_tms
    w = sig_all.loc[sig_genes].to_numpy()
    sig_score_all = Xs @ (w / np.linalg.norm(w))
    rho_gse = spearman_vec(sig_score_all[gse_mask], age[gse_mask])
    rho_tms_ho = spearman_vec(sig_score_all[is_tms], age[is_tms])
    print(f"签名得分 Spearman vs age: TMS(训练)={rho_tms_ho:.3f}, "
          f"GSE153562(held-out)={rho_gse:.3f}")
    # held-out 的 A1 相关
    r_a1_gse = float(np.corrcoef(a_scores[gse_mask, 0], age[gse_mask])[0, 1])
    df_a.loc[df_a["A_dim"] == "A1", "spearman_age_gse"] = round(rho_gse, 3)
    df_a.to_csv(f"{RES_DIR}\\a_axis_kidney_v3.csv", index=False)
    print(df_a)
    sig_all.sort_values(key=np.abs, ascending=False).to_csv(
        f"{RES_DIR}\\a_axis_signature_v3.csv", header=["rho_resid_age"])

    # 独立性检验（全 15 维 M latent vs A）
    ind = marepro.axis_independence(m_full, a_scores)
    print(f"max |corr(M,A)| = {ind['max_abs_corr']:.3f}, "
          f"mean = {ind['mean_abs_corr']:.3f}")
    pd.DataFrame(ind["corr_matrix"],
                 index=[f"M{i}" for i in range(ind["corr_matrix"].shape[0])],
                 columns=[f"A{j+1}" for j in range(a_scores.shape[1])]
                 ).to_csv(f"{RES_DIR}\\axis_independence_kidney_v3.csv")
    msub = ind["corr_matrix"][[0, 3, 10, 8, 1]]
    print(f"M-subspace dims max |corr| = {np.abs(msub).max():.3f}")

    # ---------- 4) 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6, 3.5))
    order = ["1m", "3m", "1y", "18m", "21m", "24m", "30m"]
    labs = [g for g in order if (adata.obs["age"] == g).any()]
    vals = [adata.obs.loc[adata.obs["age"] == g, "A1"].to_numpy() for g in labs]
    ax.boxplot(vals, tick_labels=labs, showfliers=False)
    ax.set_xlabel("age"); ax.set_ylabel("A1 score")
    ax.set_title("A-axis component 1 across lifespan (kidney)")
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}\\fig_a1_age_v3.png")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(ind["corr_matrix"], cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    ax.set_yticks(range(ind["corr_matrix"].shape[0]),
                  [f"M{i}" for i in range(ind["corr_matrix"].shape[0])], fontsize=7)
    ax.set_xticks(range(a_scores.shape[1]),
                  [f"A{j+1}" for j in range(a_scores.shape[1])], fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.8)
    ax.set_title("M-A correlation matrix")
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}\\fig_ma_corr_heatmap_v3.png")
    plt.close(fig)

    # ---------- 5) 落盘 ----------
    loadings = pd.DataFrame(p.components_.T, index=sig_genes,
                            columns=[f"A{j+1}" for j in range(N_A_COMP)])
    loadings.to_csv(f"{RES_DIR}\\a_axis_loadings_kidney_v3.csv")
    del adata.layers["counts"]
    adata.obs["sig_score"] = sig_score_all.astype(np.float32)
    adata.write_h5ad(OUT_H5)
    print(f"已存 {OUT_H5}")


def spearman_vec(x, y):
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(rx, ry)[0, 1])


if __name__ == "__main__":
    main()
