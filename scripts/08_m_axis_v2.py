"""M 轴 v2：联合 GSE252772（E16.5→P0→3w→12w）+ TMS 肾（1m/3m）训练条件 scVI。

相对 v1 的改进：
  - 真发育梯度覆盖胚胎期（v1 只有 1m/3m，信号弱的原因）
  - 细胞类型条件跨数据集调和（粗映射到统一类别）
  - 按 (数据集, 阶段, 类型) 分层下采样控制 CPU 训练规模
输出: models/m_axis_kidney_v2/ + results/m_axis_kidney_v2.csv + figures/
"""
from __future__ import annotations

import gc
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

P252 = r"D:\code\bioinformatics\repro\data\processed\GSE252772_qc.h5ad"
PTMS = r"D:\code\bioinformatics\repro\data\processed\TMS_kidney.h5ad"
MODEL_DIR = r"D:\code\bioinformatics\repro\models\m_axis_kidney_v2"
RES = r"D:\code\bioinformatics\repro\results\m_axis_kidney_v2.csv"

# 粗类型 → 统一类别
HARMONIZE = {
    "pt_s1": "PT", "pt_s3": "PT",
    "talm": "TAL", "dct": "DCT", "cnt_cd": "CD_principal",
    "intercalated": "intercalated", "podocyte": "podocyte",
    "endothelial": "endothelial", "mesangial": "mesangial",
    "fibroblast": "fibroblast", "macrophage": "macrophage",
    "t_cell": "lymphocyte", "npc_nephron": "nephron_progenitor",
    "ureteric": "ureteric_epithelium", "stroma": "stroma",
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
    "podocyte": "podocyte", "kidney mesangial cell": "mesangial",
    "macrophage": "macrophage", "lymphocyte": "lymphocyte",
    "T cell": "lymphocyte", "brush cell": "brush_cell",
}

TMS_AGE = {"1m": 1.0, "3m": 3.0}
DEV_STAGES_252 = ["embryo_E16.5", "newborn_P0", "juvenile_3w", "mature_12w"]
CAP = 400  # 每 (数据集, 阶段, 类型) 下采样上限


def load_252():
    a = ad.read_h5ad(P252)
    a = a[a.obs["stage"].isin(DEV_STAGES_252)].copy()
    a.obs["ct"] = a.obs["celltype_rough"].map(HARMONIZE).fillna("rare_others")
    amap = {"embryo_E16.5": -6.5, "newborn_P0": 0.0, "juvenile_3w": 0.75,
            "mature_12w": 3.0}
    a.obs["age_num"] = a.obs["stage"].map(amap).astype(float)
    a.obs["dataset"] = "GSE252772"
    a.obs["stage_lab"] = a.obs["stage"].astype(str)
    return a


def load_tms():
    a = ad.read_h5ad(PTMS)
    a = a[a.obs["age"].isin(TMS_AGE)].copy()
    a.obs["ct"] = a.obs["cell_type"].map(HARMONIZE).fillna("rare_others")
    a.obs["age_num"] = a.obs["age"].map(TMS_AGE).astype(float)
    a.obs["dataset"] = "TMS"
    a.obs["stage_lab"] = a.obs["age"].astype(str)
    # TMS X 为原始 counts；重算 QC 指标以沿用统一阈值
    a.var["mt"] = a.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    keep = ((a.obs["n_genes_by_counts"] >= 200)
            & (a.obs["pct_counts_mt"] <= 15))
    a = a[keep].copy()
    return a


def main():
    a1, a2 = load_252(), load_tms()
    print(f"GSE252772 {a1.shape}, TMS {a2.shape}")

    common = sorted(set(a1.var_names) & set(a2.var_names))
    print(f"共有基因: {len(common)}")
    parts = []
    for a in (a1, a2):
        b = a[:, common].copy()
        del a
        gc.collect()
        parts.append(b)
    del a1, a2
    gc.collect()

    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    del parts
    gc.collect()
    print(f"合并: {merged.shape}")

    # 分层下采样
    rng = np.random.default_rng(0)
    idx = []
    obs_df = merged.obs
    for key, grp in obs_df.groupby(["dataset", "stage_lab", "ct"], observed=True):
        n = len(grp)
        take = grp.index.to_numpy() if n <= CAP else rng.choice(
            grp.index.to_numpy(), CAP, replace=False)
        idx.append(take)
    sel = pd.Index(np.concatenate(idx))
    merged = merged[sel].copy()
    print(f"下采样后: {merged.shape}")
    print(merged.obs.groupby(["stage_lab"], observed=True).size())

    merged.layers["counts"] = merged.X.astype(np.float32).copy()
    sc.pp.highly_variable_genes(merged, n_top_genes=3000, flavor="cell_ranger")
    merged = merged[:, merged.var["highly_variable"]].copy()
    print(f"HVG: {merged.shape}")

    # 训练
    model = marepro.train_m_subspace(
        merged, condition_key="ct", batch_key="dataset",
        n_latent_m=15, epochs=200,
    )
    model.save(MODEL_DIR, overwrite=True)
    print(f"模型已存 {MODEL_DIR}")

    # 检验
    lat = model.get_latent_representation()
    obs = merged.obs.copy()
    obs["age_num"] = obs["age_num"].astype(float)
    ct_codes = pd.Categorical(obs["ct"]).codes
    rows = []
    for i in range(lat.shape[1]):
        c_age = np.corrcoef(lat[:, i], obs["age_num"])[0, 1]
        rows.append({"dim": i, "corr_age": round(float(c_age), 3)})
    # PC 基线
    Xl = np.log1p(merged.layers["counts"]).toarray() if sp.issparse(
        merged.layers["counts"]) else np.log1p(merged.layers["counts"])
    Xl = Xl - Xl.mean(axis=0, keepdims=True)
    from sklearn.decomposition import PCA
    pcs = PCA(n_components=10, random_state=0).fit_transform(Xl)
    for i in range(10):
        rows.append({"dim": f"PC{i+1}", "corr_age": round(
            float(np.corrcoef(pcs[:, i], obs["age_num"])[0, 1]), 3)})
    df = pd.DataFrame(rows)
    df.to_csv(RES, index=False)
    print(df)


if __name__ == "__main__":
    main()
