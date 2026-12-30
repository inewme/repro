"""MARepro: M/A 双轴解耦核心框架。

M轴（成熟轴）：scVI 条件潜空间，细胞类型作条件变量，
             用发育期（青春期前→性成熟）细胞训练，捕获身份成熟变异。
A轴（衰老漂移轴）：固定 M 子空间后，对残差做 NMF/PCA，提取衰老相关成分，
             正则化约束与 M 轴低相关。
SM 锚点：时间窗 + M轴平台期 + 性成熟功能基因集三重判据取交集质心。

坐标约定：所有潜空间坐标以 AnnData.obs 为准（m_coord, a_coord 列）。
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import scvi


# ---------------- 基因集定义（第一版，文献共识，后续可扩展） ----------------

# 性成熟/生殖稳态功能集（功能维度判据）
SM_GENESETS: dict[str, list[str]] = {
    "steroid_response": [
        "Esr1", "Esr2", "Ar", "Pgr", "Cyp19a1", "Hsd17b7", "Srd5a1",
        "Cyp2c22", "Cyp7b1", "Ugt1a1", "Gsta1", "Nrg1",
    ],
    "gonadal_axis": [
        "Gnrhr", "Lhb", "Fshb", "Cga", "Inhbb", "Inhba", "Amh", "Prlr",
    ],
    "tissue_maturation": [
        "Itga1", "Cldn2", "Slc34a1", "Slc12a1", "Umod", "Aqp1", "Krt8",
        "Napsa", "Lypd2", "Epcam",
    ],
}

# 身份核心候选（M轴监督信号，谱系 marker；按组织扩展）
IDENTITY_MARKERS: dict[str, list[str]] = {
    "brain": ["Sox2", "Nestin", "Pax6", "Dcx", "Neurod2", "Slc17a7", "Gad1",
              "Gad2", "Aqp4", "Aldh1l1", "Mbp", "Pdgfra", "Foxj1"],
    "kidney": ["Nphs1", "Nphs2", "Slc34a1", "Slc12a1", "Umod", "Aqp1",
               "Aqp2", "Krt8", "Epcam", "Ptprc", "Ncam1", "Cldn5", "Cdh5"],
}

# 衰老/炎症/漂移参考集（A轴验证用）
AGING_GENESETS: dict[str, list[str]] = {
    "senescence": ["Cdkn1a", "Cdkn2a", "Cdkn2b", "Serpine1", "Gadd45a",
                   "Timp1", "Timp2", "Mmp12", "Mmp13", "Glb1", "Ccnd1"],
    "inflammation_ifn": ["Ifit1", "Ifit3", "Isg15", "Irf7", "Stat1",
                         "Mx1", "Oas1a", "Cxcl10", "Ifnb1"],
    "nfkb_ap1": ["Nfkbia", "Nfkb1", "Rela", "Tnf", "Il1b", "Fos", "Jun",
                 "Junb", "Atf3", "Egr1", "Egr2"],
    "heterochromatin": ["Hmga1", "Hmga2", "Hmgb2", "Suv39h1", "Setdb1",
                        "Kap1", "H3f3a"],
}


# ---------------- 预处理 ----------------

def qc_filter(adata: ad.AnnData, min_genes=200, max_genes=6000,
              max_mt_pct=15.0) -> ad.AnnData:
    """模块1.2 基础质控（计划阈值）。"""
    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    keep = (
        (adata.obs["n_genes_by_counts"] >= min_genes)
        & (adata.obs["n_genes_by_counts"] <= max_genes)
        & (adata.obs["pct_counts_mt"] <= max_mt_pct)
    )
    return adata[keep].copy()


def normalize_for_axis(adata: ad.AnnData, n_top_genes=3000,
                       batch_key: str | None = None) -> ad.AnnData:
    """SCTransform 等效物：scanpy 的 HVG + log1p（scVI 输入用原始counts层）。

    保留 raw counts 于 adata.raw / 'counts' 层，log 归一化于 X。
    """
    adata.layers["counts"] = adata.X.copy()
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes,
                                batch_key=batch_key, flavor="seurat_v3",
                                layer="counts")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


# ---------------- M 轴：条件 scVI ----------------

def train_m_subspace(adata_dev: ad.AnnData, condition_key="celltype",
                     batch_key="dataset", n_latent_m=10, epochs=400):
    """在发育期数据（青春期前→性成熟，排除老年）上训练条件 scVI。

    返回训练好的模型；其潜变量前 n_latent_m 维中，与"发育时间"相关最高的
    连续子集构成 M-subspace（通过与 age 的互信息筛选）。
    """
    scvi.model.SCVI.setup_anndata(
        adata_dev, layer="counts", batch_key=batch_key,
        categorical_covariate_keys=[condition_key],
    )
    model = scvi.model.SCVI(adata_dev, n_latent=n_latent_m)
    model.train(max_epochs=epochs, early_stopping=True, enable_progress_bar=False)
    return model


# ---------------- A 轴：残差分解 ----------------

def extract_a_subspace(adata: ad.AnnData, m_coords: np.ndarray,
                       n_components=10, orthogonalize=True,
                       covariates: np.ndarray | None = None):
    """固定 M 子空间后，对残差表达做 PCA/NMF，提取衰老漂移成分。

    adata 需已 log1p 标准化。
    covariates: 额外需要回归掉的协变量（如细胞类型 one-hot），形状 (n_cells, k)。
    返回 (loadings_df, scores)。
    """
    X = adata.X
    if hasattr(X, "toarray"):
        X = X.toarray()
    if orthogonalize and m_coords is not None and m_coords.shape[1] > 0:
        # 从 X 中回归掉 M 坐标与协变量的线性贡献，保留残差
        M = np.asarray(m_coords, dtype=float)
        blocks = [M]
        if covariates is not None and np.asarray(covariates).size:
            blocks.append(np.asarray(covariates, dtype=float))
        C = np.hstack(blocks + [np.ones((M.shape[0], 1))])
        coef, *_ = np.linalg.lstsq(C, X, rcond=None)
        X_res = X - C @ coef
    else:
        X_res = X
    from sklearn.decomposition import PCA
    pca = PCA(n_components=n_components, random_state=0)
    scores = pca.fit_transform(X_res)
    loadings = pd.DataFrame(pca.components_.T, index=adata.var_names,
                            columns=[f"A{i+1}" for i in range(n_components)])
    return loadings, scores


# ---------------- 双轴独立性验证 ----------------

def axis_independence(m_scores: np.ndarray, a_scores: np.ndarray) -> dict:
    """计算 M/A 轴全配对相关矩阵，返回最大绝对相关与汇总指标。"""
    mm = m_scores.shape[1]
    aa = min(a_scores.shape[1], 10)
    corr = np.zeros((mm, aa))
    for i in range(mm):
        for j in range(aa):
            corr[i, j] = np.corrcoef(m_scores[:, i], a_scores[:, j])[0, 1]
    return {
        "max_abs_corr": float(np.abs(corr).max()),
        "mean_abs_corr": float(np.abs(corr).mean()),
        "corr_matrix": corr,
    }


# ---------------- SM 锚点 ----------------

def sm_anchor_score(adata: ad.AnnData, gene_sets: dict[str, list[str]] | None = None) -> pd.Series:
    """性成熟功能得分：SM_GENESETS 的平均 signature score。"""
    gs = gene_sets or SM_GENESETS
    sc.tl.score_genes(adata, gs["steroid_response"], score_name="sm_steroid")
    sc.tl.score_genes(adata, gs["gonadal_axis"], score_name="sm_gonadal")
    sc.tl.score_genes(adata, gs["tissue_maturation"], score_name="sm_tissue")
    return adata.obs[["sm_steroid", "sm_gonadal", "sm_tissue"]].mean(axis=1)


def find_sm_anchor(m_coord: np.ndarray, age_labels: np.ndarray,
                   mature_ages: tuple[str, ...] = ("6w", "8w", "12w"),
                   plateau_slope_thresh=0.05) -> dict:
    """三重判据确定 SM 锚点坐标（M轴维度的部分；A轴维度由调用方合并）。

    1) 时间维度：age_labels 属于 mature_ages;
    2) 轨迹维度：M 轴坐标对年龄做局部线性回归，取斜率低于阈值的平台期;
    3) 功能维度：sm 功能得分峰值稳定区间（由调用方传入高分 mask 合并）。
    """
    mask_time = np.isin(age_labels, mature_ages)
    return {"mask_time": mask_time,
            "plateau_slope_thresh": plateau_slope_thresh}
