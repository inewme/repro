"""73（M8-2 / m6）：scArches 投影质量审计——kNN 标签保真率、kBET 风格批次混合、
投影 M 坐标-发育阶段相关。

审稿意见：
  M8(2)/m6：scArches 对外部数据集（liver、heart）投影的质量指标未报告
  （批次混合、最近邻一致性），要求补充。

口径（全部复刻已发表管线，只加指标，不改任何投影步骤）：
  - 参考空间：08 脚本训练集逐位复刻（GSE252772 E16.5/P0/3w/12w + TMS 肾 1m/3m，
    CAP=400，rng(0)，HVG3000 cell_ranger；缓存 data/processed/trainset_08repro.h5ad，
    首跑自动重建），用冻结模型 models/m_axis_kidney_v2 编码出 15 维 latent 作参考；
  - liver 投影：22 脚本口径逐位复刻（QC 阈值、marker argmax 粗类型、metadata
    timepoint join、(stage, ct_rough) CAP=8000 rng(0) 下采样、dataset="TMS"、
    ct 调和映射）。注：22 原口径的 counts 层为 log1p 后表达（22 脚本 107 行
    在 normalize+log1p 之后才存 counts 层），本审计如实按原口径复刻；
  - heart 投影：51 脚本口径逐位复刻（10x 成年段 3-30m、SS2 3/18/24m、
    log1p CPM→伪 counts（expm1+round）、CT_MAP_HEART 调和、GSE122706 P1-P14
    伪 bulk 发育段）。

指标：
  1) kNN 标签保真率（k=30）：
     a. ref-only：query 细胞在参考 latent 中的 30 近邻里，与该细胞映射后 ct
        相同的比例（标签迁移保真语义）；
     b. joint：ref+query 联合空间 30 近邻中"参考且同 ct"的比例（更严格）；
     c. query 内部：投影后 query 内 30 近邻中同"器官原始标签"比例
        （投影是否保持器官内类型结构）。
  2) per-cell-type 批次混合（kBET 风格）：同 (映射 ct, 年龄段) 池内，对每个
     query 细胞取池内 30 近邻，统计参考批次邻居数，对期望占比做卡方（df=1），
     接受率 = p>=0.05 的近邻域比例（kBET 惯例：接受率高=混合好）；期望计数
     <5 的池如实标 NA。
  3) 投影 M 坐标与发育阶段相关：liver = Mmean vs stage_w（合并 + 逐类型）；
     heart = 发育段伪 bulk M vs 胚龄（4 点）+ 成年段 M vs 月龄（漂移方向核对）。
     Mmean = latent[:, [0,3,10,8,1]].mean(axis=1)（冻结 M-subspace，同 22/51）。

输出:
  results/m8_projection_quality_knn_fidelity.csv
  results/m8_projection_quality_batch_mixing.csv
  results/m8_projection_m_stage_corr.csv
"""
from __future__ import annotations

import gc
import gzip
import os
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import chi2 as chi2_dist
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
TRAIN_CACHE = rf"{DIR}\data\processed\trainset_08repro.h5ad"
RES = rf"{DIR}\results"

M_DIMS = [0, 3, 10, 8, 1]
K = 30

# ---------- 08 训练集逐位复刻（与 08_m_axis_v2.py 一致） ----------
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
CAP = 400
P252 = rf"{DIR}\data\processed\GSE252772_qc.h5ad"
PTMS = rf"{DIR}\data\processed\TMS_kidney.h5ad"


def rebuild_trainset() -> ad.AnnData:
    """复刻 08 的训练集构建（load_252 + load_tms + 共有基因 + 下采样 + HVG）。"""
    if os.path.exists(TRAIN_CACHE):
        a = ad.read_h5ad(TRAIN_CACHE)
        print(f"训练集缓存: {a.shape}")
        return a
    a1, a2 = _load_252(), _load_tms()
    common = sorted(set(a1.var_names) & set(a2.var_names))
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
    rng = np.random.default_rng(0)
    idx = []
    for _, grp in merged.obs.groupby(["dataset", "stage_lab", "ct"],
                                     observed=True):
        n = len(grp)
        take = grp.index.to_numpy() if n <= CAP else rng.choice(
            grp.index.to_numpy(), CAP, replace=False)
        idx.append(take)
    merged = merged[pd.Index(np.concatenate(idx))].copy()
    merged.layers["counts"] = merged.X.astype(np.float32).copy()
    sc.pp.highly_variable_genes(merged, n_top_genes=3000, flavor="cell_ranger")
    merged = merged[:, merged.var["highly_variable"]].copy()
    print(f"训练集重建: {merged.shape} → 缓存 {TRAIN_CACHE}")
    merged.write_h5ad(TRAIN_CACHE)
    return merged


def _load_252() -> ad.AnnData:
    a = ad.read_h5ad(P252)
    a = a[a.obs["stage"].isin(DEV_STAGES_252)].copy()
    a.obs["ct"] = a.obs["celltype_rough"].map(HARMONIZE).fillna("rare_others")
    amap = {"embryo_E16.5": -6.5, "newborn_P0": 0.0, "juvenile_3w": 0.75,
            "mature_12w": 3.0}
    a.obs["age_num"] = a.obs["stage"].map(amap).astype(float)
    a.obs["dataset"] = "GSE252772"
    a.obs["stage_lab"] = a.obs["stage"].astype(str)
    return a


def _load_tms() -> ad.AnnData:
    a = ad.read_h5ad(PTMS)
    a = a[a.obs["age"].isin(TMS_AGE)].copy()
    a.obs["ct"] = a.obs["cell_type"].map(HARMONIZE).fillna("rare_others")
    a.obs["age_num"] = a.obs["age"].map(TMS_AGE).astype(float)
    a.obs["dataset"] = "TMS"
    a.obs["stage_lab"] = a.obs["age"].astype(str)
    a.var["mt"] = a.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    keep = ((a.obs["n_genes_by_counts"] >= 200)
            & (a.obs["pct_counts_mt"] <= 15))
    a = a[keep].copy()
    return a


def encode(model_dir: str, a: ad.AnnData) -> np.ndarray:
    """冻结模型编码（prepare_query_anndata 基因对齐后 load，同 09/22/51 口径）。"""
    import scvi
    b = a.copy()
    scvi.model.SCVI.prepare_query_anndata(b, model_dir)
    qm = scvi.model.SCVI.load(model_dir, adata=b)
    lat = qm.get_latent_representation()
    del qm, b
    gc.collect()
    return np.asarray(lat, dtype=np.float64)


# ---------- liver：22 脚本口径逐位复刻 ----------
LIVER_RAW = rf"{DIR}\data\raw\GSE171993\filtered_feature_bc_matrix.h5"
LIVER_MD = rf"{DIR}\data\raw\GSE171993\GSE171993_metadata.csv.gz"
STAGE_W = {"D1": 0.14, "D3": 0.43, "D7": 1.0, "D21": 3.0, "D56": 8.0}
CT_MAP_LIVER = {"hepatocyte": "PT", "cholangiocyte": "DCT",
                "stellate": "fibroblast", "kupffer": "macrophage",
                "lsec": "endothelial", "immune": "lymphocyte"}
MARKERS_LIVER = {
    "hepatocyte": ["Alb", "Ttr", "Apob", "Cyp2e1", "Asgr1", "Hnf4a"],
    "cholangiocyte": ["Krt19", "Krt7", "Sox9", "Epcam"],
    "stellate": ["Col1a1", "Dcn", "Acta2", "Rgs5"],
    "kupffer": ["C1qa", "C1qb", "Adgre1", "Cd68", "Lyz2"],
    "lsec": ["Pecam1", "Clec4g", "Stab1", "Cldn5"],
    "immune": ["Cd3e", "Coro1a", "Ms4a1", "Nkg7"],
}
CAP_LIVER = 8000


def load_liver() -> ad.AnnData:
    a = sc.read_10x_h5(LIVER_RAW)
    a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith(("mt-", "Mt-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    ng = a.obs["n_genes_by_counts"]
    a = a[(ng >= 200) & (ng <= 6000)
          & (a.obs["pct_counts_mt"] <= 15)].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for ct, genes in MARKERS_LIVER.items():
        gg = [g for g in genes if g in a.var_names]
        sc.tl.score_genes(a, gg, score_name=f"score_{ct}")
    score_cols = [f"score_{ct}" for ct in MARKERS_LIVER]
    idx = a.obs[score_cols].values.argmax(axis=1)
    a.obs["ct_rough"] = pd.Categorical([list(MARKERS_LIVER)[i] for i in idx])
    bc = pd.Series(a.obs_names.astype(str))
    md = pd.read_csv(LIVER_MD)
    key = [c for c in md.columns if c.lower() in
           ("unnamed: 0", "barcode", "cell", "cell_id")][0]
    md = md.set_index(key)
    stage = pd.Series(md["timepoint"].reindex(bc).values,
                      index=a.obs_names, dtype=object)
    a.obs["stage"] = pd.Categorical(stage)
    # 22 原口径：counts 层在此处为 log1p 后表达（复刻，如实披露）
    a.layers["counts"] = a.X.copy()
    rng = np.random.default_rng(0)
    keep_idx = []
    for (st, ct), grp in a.obs.groupby(["stage", "ct_rough"], observed=True):
        take = grp.index.to_numpy() if len(grp) <= CAP_LIVER else rng.choice(
            grp.index.to_numpy(), CAP_LIVER, replace=False)
        keep_idx.append(take)
    a = a[pd.Index(np.concatenate(keep_idx))].copy()
    a.obs["dataset"] = "TMS"
    a.obs["ct"] = a.obs["ct_rough"].astype(str).map(CT_MAP_LIVER)
    a.obs["stage_w"] = a.obs["stage"].astype(str).map(STAGE_W).astype(float)
    # 周→月换算（4.345 周/月），用于与参考年龄段对齐
    a.obs["age_months"] = a.obs["stage_w"].astype(float) / 4.345
    print(f"liver 投影子集（22 口径复刻）: {a.shape}")
    return a


# ---------- heart：51 脚本口径逐位复刻 ----------
HEART_10X = rf"{DIR}\data\raw\TMS\TMS_Heart_10x.h5ad"
HEART_SS2 = rf"{DIR}\data\raw\TMS\TMS_Heart_SS2.h5ad"
DEV_RAW = rf"{DIR}\data\raw\GSE122706"
ADULT_AGES = [3.0, 18.0, 21.0, 24.0, 30.0]
SS2_AGES = [3.0, 18.0, 24.0]
AGE_NUM = {"1m": 1.0, "3m": 3.0, "18m": 18.0, "21m": 21.0, "24m": 24.0,
           "30m": 30.0}
CT_MAP_HEART = {
    "cardiac muscle cell": "PT", "cardiac neuron": "rare_others",
    "endocardial cell": "endothelial",
    "endothelial cell of coronary artery": "endothelial",
    "erythrocyte": "rare_others",
    "fibroblast of cardiac tissue": "fibroblast",
    "leukocyte": "lymphocyte", "mast cell": "macrophage",
    "smooth muscle cell": "mesangial",
    "coronary vascular endothelial cell": "endothelial",
    "endothelial cell of endocardium": "endothelial",
    "atrial cardiomyocyte": "PT", "ventricular cardiomyocyte": "PT",
    "monocyte": "macrophage", "B cell": "lymphocyte", "T cell": "lymphocyte",
    "valve cell": "rare_others",
}


def from_log1p_cpm(a: ad.AnnData) -> ad.AnnData:
    """51 口径：X=log1p CPM → 伪 counts（expm1+round）。"""
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    cpm = X.copy()
    cpm.data = np.expm1(cpm.data)
    counts = cpm.copy()
    counts.data = np.round(counts.data)
    a.layers["counts"] = counts.astype(np.float32)
    return a


def load_heart_10x() -> ad.AnnData:
    a = ad.read_h5ad(HEART_10X)
    a.var_names = a.var["feature_name"].astype(str).values
    a.var_names_make_unique()
    a.obs["age_num"] = a.obs["age"].astype(str).map(AGE_NUM).astype(float)
    a = a[a.obs["age_num"].isin(ADULT_AGES)].copy()
    a = from_log1p_cpm(a)
    a.obs["ct"] = (a.obs["cell_type"].astype(str).map(CT_MAP_HEART)
                   .fillna("rare_others"))
    a.obs["orig_label"] = a.obs["cell_type"].astype(str)
    a.obs["dataset"] = "TMS"
    print(f"heart 10x 成年段: {a.shape}")
    return a


def load_heart_ss2() -> ad.AnnData:
    b = ad.read_h5ad(HEART_SS2)
    b.var_names = b.var["feature_name"].astype(str).values
    b.var_names_make_unique()
    b.obs["age_num"] = b.obs["age"].astype(str).map(AGE_NUM).astype(float)
    b = b[b.obs["age_num"].isin(SS2_AGES)].copy()
    b = from_log1p_cpm(b)
    b.obs["ct"] = (b.obs["free_annotation"].astype(str).map(CT_MAP_HEART)
                   .fillna("rare_others"))
    b.obs["orig_label"] = b.obs["free_annotation"].astype(str)
    b.obs["dataset"] = "TMS"
    print(f"heart SS2: {b.shape}")
    return b


def load_dev_bulk() -> pd.DataFrame:
    """51 口径：GSE122706 4 个 P 段 genematrix → 伪 bulk（行=stage）。"""
    th = ad.read_h5ad(HEART_10X, backed="r")
    ens2sym = pd.Series(th.var["feature_name"].astype(str).values,
                        index=th.var_names.astype(str))
    th.file.close()
    files = sorted(f for f in os.listdir(DEV_RAW)
                   if f.endswith("genematrix.csv.gz"))
    cols = {}
    for fp in files:
        day = re.search(r"_P(\d+)_", fp).group(1)
        with gzip.open(os.path.join(DEV_RAW, fp), "rt") as f:
            df = pd.read_csv(f, index_col=0)
        tot = df.sum(axis=0)
        tot.index = [ens2sym.get(e.split(".")[0]) for e in tot.index]
        tot = tot[tot.index.notna()]
        cols[f"P{day}"] = tot.groupby(level=0).sum()
    mat = pd.DataFrame(cols).T.fillna(0)
    mat.index.name = "sample"
    mat["stage"] = [s[1:] for s in mat.index]
    return mat


# ---------- 指标 ----------
def knn_metrics(ref_lat: np.ndarray, ref_ct: np.ndarray,
                q_lat: np.ndarray, q_ct: np.ndarray,
                q_orig: np.ndarray) -> pd.DataFrame:
    """k=30 三种 kNN 指标（ref-only / joint / query 内部）。

    注意：query 行同时在联合池中时，kneighbors(X) 会把自身（距离 0）计入
    近邻，故统一请求 k+1 并剔除自身索引后再取前 k 个。
    """
    n_ref = len(ref_lat)
    nn_ref = NearestNeighbors(n_neighbors=K, algorithm="auto",
                              metric="euclidean").fit(ref_lat)
    ind_ref = nn_ref.kneighbors(q_lat, return_distance=False)
    same_refonly = (ref_ct[ind_ref] == q_ct[:, None]).mean(axis=1)

    joint = np.vstack([ref_lat, q_lat])
    joint_ct = np.concatenate([ref_ct, q_ct])
    is_ref = np.concatenate([np.ones(n_ref, bool),
                             np.zeros(len(q_lat), bool)])
    nn_joint = NearestNeighbors(n_neighbors=K + 1, algorithm="auto",
                                metric="euclidean").fit(joint)
    ind_q = nn_joint.kneighbors(q_lat, return_distance=False)
    self_idx = n_ref + np.arange(len(q_lat))
    ind_q = np.array([np.concatenate([r[r != s], r[r == s]])[:K]
                      for r, s in zip(ind_q, self_idx)])
    nb_ref_same = (is_ref[ind_q] & (joint_ct[ind_q] == q_ct[:, None]))
    frac_joint_ref_same = nb_ref_same.mean(axis=1)

    nn_q = NearestNeighbors(n_neighbors=K + 1, algorithm="auto",
                            metric="euclidean").fit(q_lat)
    ind_qq = nn_q.kneighbors(q_lat, return_distance=False)
    ind_qq = np.array([np.concatenate([r[r != s], r[r == s]])[:K]
                       for r, s in zip(ind_qq, np.arange(len(q_lat)))])
    same_orig_qq = (q_orig[ind_qq] == q_orig[:, None]).mean(axis=1)

    df = pd.DataFrame({
        "ct": q_ct, "orig_label": q_orig,
        "knn30_refonly_same_ct": same_refonly,
        "knn30_joint_ref_same_ct": frac_joint_ref_same,
        "knn30_query_same_orig_label": same_orig_qq,
    })
    return df


def batch_mixing(ref_lat: np.ndarray, ref_ct: np.ndarray,
                 ref_band: np.ndarray,
                 q_lat: np.ndarray, q_ct: np.ndarray, q_band: np.ndarray,
                 organ: str) -> list[dict]:
    """kBET 风格：同 (ct, band) 池内 query 细胞 30 近邻的参考批次占比卡方检验。

    胚胎期参考细胞（age_num<0）无对应 query，不入混合池。
    """
    rows = []
    m_emb = ref_band != "__embryonic__"  # 占位，实际由 band_of 保证 E16.5 单独成带
    for ct in sorted(set(q_ct) & set(ref_ct)):
        for band in sorted(set(q_band) & set(ref_band)):
            mr = (ref_ct == ct) & (ref_band == band) & (ref_band != "embryonic")
            mq = (q_ct == ct) & (q_band == band)
            n_r, n_q = int(mr.sum()), int(mq.sum())
            if n_q < K or n_r < 10:
                continue
            pool = np.vstack([ref_lat[mr], q_lat[mq]])
            nn = NearestNeighbors(n_neighbors=K + 1, algorithm="auto",
                                  metric="euclidean").fit(pool)
            ind = nn.kneighbors(q_lat[mq], return_distance=False)
            self_idx = n_r + np.arange(n_q)
            ind = np.array([np.concatenate([r[r != s], r[r == s]])[:K]
                            for r, s in zip(ind, self_idx)])
            # 池内前 n_r 行为参考，其余为 query
            n_ref_nb = (ind < n_r).sum(axis=1).astype(float)
            p_ref = n_r / (n_r + n_q)
            exp = np.array([K * p_ref, K * (1 - p_ref)])
            rows.append({"organ": organ, "ct": ct, "band": band,
                         "n_ref": n_r, "n_query": n_q,
                         "expected_ref_frac": round(p_ref, 4),
                         "mean_obs_ref_frac": round(float(n_ref_nb.mean() / K), 4),
                         "min_expected_count": float(exp.min())})
            if exp.min() < 5:
                rows[-1].update({"kBET_accept_rate": None,
                                 "note": "expected<5, NA"})
                continue
            obs = np.stack([n_ref_nb, K - n_ref_nb], axis=1)
            # 逐细胞卡方（df=1）；向量化：chi2 = sum((obs-exp)^2/exp)
            chi2 = ((obs - exp[None, :]) ** 2 / exp[None, :]).sum(axis=1)
            pvals = chi2_dist.sf(chi2, df=1)
            rows[-1]["kBET_accept_rate"] = round(float((pvals >= 0.05).mean()), 4)
            rows[-1]["note"] = ""
    return rows


def main():
    # ---------- 0) 参考：训练集 + 冻结模型 ----------
    train = rebuild_trainset()
    ref_lat = encode(MODEL_DIR, train)
    ref_ct = train.obs["ct"].astype(str).to_numpy()
    ref_age = train.obs["age_num"].astype(float).to_numpy()
    del train
    gc.collect()
    print(f"参考 latent: {ref_lat.shape}")

    # 年龄段（月）：embryonic / postnatal<=1m / 1-3m / >3m
    def band_of(age_months: np.ndarray) -> np.ndarray:
        b = np.full(len(age_months), ">3m", dtype=object)
        b[(age_months > 1.0) & (age_months <= 3.0)] = "1-3m"
        b[(age_months > 0) & (age_months <= 1.0)] = "postnatal<=1m"
        b[age_months <= 0] = "embryonic"
        return b

    ref_band = band_of(ref_age)

    # ---------- 1) liver ----------
    lv = load_liver()
    lv_lat = encode(MODEL_DIR, lv)
    lv_ct = lv.obs["ct"].astype(str).to_numpy()
    lv_orig = lv.obs["ct_rough"].astype(str).to_numpy()
    lv_stage_w = lv.obs["stage_w"].astype(float).to_numpy()
    lv_M = lv_lat[:, M_DIMS].mean(axis=1)
    lv_band = band_of(lv_stage_w / 4.345)

    df_lv_knn = knn_metrics(ref_lat, ref_ct, lv_lat, lv_ct, lv_orig)
    df_lv_knn.insert(0, "organ", "liver")
    mix_lv = batch_mixing(ref_lat, ref_ct, ref_band, lv_lat, lv_ct,
                          lv_band, "liver")

    # M-stage 相关（发育梯度强度）
    rows_lv = [{"organ": "liver", "scope": "pooled",
                "ct": "_all", "n": len(lv_M),
                "spearman_M_vs_stage": round(float(
                    spearmanr(lv_M, lv_stage_w).statistic), 4),
                "p": float(spearmanr(lv_M, lv_stage_w).pvalue)}]
    for ct in sorted(set(lv_ct)):
        m = lv_ct == ct
        if lv_stage_w[m].ndim and pd.Series(lv_stage_w[m]).nunique() < 3:
            continue
        r = spearmanr(lv_M[m], lv_stage_w[m])
        rows_lv.append({"organ": "liver", "scope": "per_ct", "ct": ct,
                        "n": int(m.sum()),
                        "spearman_M_vs_stage": round(float(r.statistic), 4),
                        "p": float(r.pvalue)})
    del lv, lv_lat
    gc.collect()

    # ---------- 2) heart ----------
    h10 = load_heart_10x()
    h10_lat = encode(MODEL_DIR, h10)
    h10_ct = h10.obs["ct"].astype(str).to_numpy()
    h10_orig = h10.obs["orig_label"].astype(str).to_numpy()
    h10_age = h10.obs["age_num"].astype(float).to_numpy()
    h10_M = h10_lat[:, M_DIMS].mean(axis=1)
    h10_band = band_of(h10_age)
    df_h10_knn = knn_metrics(ref_lat, ref_ct, h10_lat, h10_ct, h10_orig)
    df_h10_knn.insert(0, "organ", "heart_10x")
    mix_h10 = batch_mixing(ref_lat, ref_ct, ref_band, h10_lat, h10_ct,
                           h10_band, "heart_10x")
    del h10_lat
    gc.collect()

    ss2 = load_heart_ss2()
    ss2_lat = encode(MODEL_DIR, ss2)
    ss2_ct = ss2.obs["ct"].astype(str).to_numpy()
    ss2_orig = ss2.obs["orig_label"].astype(str).to_numpy()
    ss2_age = ss2.obs["age_num"].astype(float).to_numpy()
    ss2_M = ss2_lat[:, M_DIMS].mean(axis=1)
    ss2_band = band_of(ss2_age)
    df_ss2_knn = knn_metrics(ref_lat, ref_ct, ss2_lat, ss2_ct, ss2_orig)
    df_ss2_knn.insert(0, "organ", "heart_SS2")
    mix_ss2 = batch_mixing(ref_lat, ref_ct, ref_band, ss2_lat, ss2_ct,
                           ss2_band, "heart_SS2")
    del ss2_lat
    gc.collect()

    # heart 发育段伪 bulk（51 口径）
    dev = load_dev_bulk()
    devA = ad.AnnData(
        X=sp.csr_matrix(dev.drop(columns=["stage"]).to_numpy(dtype=np.float32)),
        obs=pd.DataFrame(index=dev.index.astype(str)),
        var=pd.DataFrame(index=dev.drop(columns=["stage"]).columns.astype(str)))
    devA.var_names_make_unique()
    devA.obs["ct"] = "rare_others"
    devA.obs["dataset"] = "TMS"
    devA.layers["counts"] = devA.X.copy()
    dev_lat = encode(MODEL_DIR, devA)
    dev_M = dev_lat[:, M_DIMS].mean(axis=1)
    dev_day = dev["stage"].astype(int).to_numpy().astype(float)
    del devA
    gc.collect()

    # ---------- 3) 汇总 ----------
    knn_all = pd.concat([df_lv_knn, df_h10_knn, df_ss2_knn], ignore_index=True)
    knn_sum = (knn_all.groupby(["organ", "ct"], observed=True)
               .agg(n_cells=("knn30_refonly_same_ct", "size"),
                    knn30_refonly_same_ct_mean=("knn30_refonly_same_ct", "mean"),
                    knn30_refonly_same_ct_median=("knn30_refonly_same_ct", "median"),
                    knn30_joint_ref_same_ct_mean=("knn30_joint_ref_same_ct", "mean"),
                    knn30_query_same_orig_label_mean=("knn30_query_same_orig_label", "mean"))
               .reset_index())
    for c in ["knn30_refonly_same_ct_mean", "knn30_joint_ref_same_ct_mean",
              "knn30_query_same_orig_label_mean"]:
        knn_sum[c] = knn_sum[c].round(4)
    organ_mean = (knn_all.groupby("organ", observed=True)
                  .agg(n_cells=("knn30_refonly_same_ct", "size"),
                       knn30_refonly_same_ct_mean=("knn30_refonly_same_ct", "mean"),
                       knn30_joint_ref_same_ct_mean=("knn30_joint_ref_same_ct", "mean"),
                       knn30_query_same_orig_label_mean=("knn30_query_same_orig_label", "mean"))
                  .reset_index())
    organ_mean.insert(1, "ct", "_organ_mean")
    organ_mean["n_cells"] = organ_mean["n_cells"].astype(int)
    knn_out = pd.concat([knn_sum, organ_mean], ignore_index=True)
    knn_out.to_csv(rf"{RES}\m8_projection_quality_knn_fidelity.csv", index=False)
    print("\n=== kNN 标签保真率（k=30）===")
    print(knn_out.to_string(index=False))

    mix_all = pd.DataFrame(mix_lv + mix_h10 + mix_ss2)
    mix_all.to_csv(rf"{RES}\m8_projection_quality_batch_mixing.csv", index=False)
    print("\n=== kBET 风格批次混合（同 ct 同年龄段，k=30）===")
    print(mix_all.to_string(index=False))

    # M-stage 相关：heart 成年段（漂移核对）+ 发育段
    rows_h = []
    r10 = spearmanr(h10_M, h10_age)
    rows_h.append({"organ": "heart_10x", "scope": "pooled", "ct": "_all",
                   "n": len(h10_M), "spearman_M_vs_age_adult":
                       round(float(r10.statistic), 4), "p": float(r10.pvalue)})
    for ct in sorted(set(h10_ct)):
        m = h10_ct == ct
        if pd.Series(h10_age[m]).nunique() < 3:
            continue
        r = spearmanr(h10_M[m], h10_age[m])
        rows_h.append({"organ": "heart_10x", "scope": "per_ct", "ct": ct,
                       "n": int(m.sum()),
                       "spearman_M_vs_age_adult": round(float(r.statistic), 4),
                       "p": float(r.pvalue)})
    rss2 = spearmanr(ss2_M, ss2_age)
    rows_h.append({"organ": "heart_SS2", "scope": "pooled", "ct": "_all",
                   "n": len(ss2_M), "spearman_M_vs_age_adult":
                       round(float(rss2.statistic), 4), "p": float(rss2.pvalue)})
    rdev = spearmanr(dev_M, dev_day)
    rows_h.append({"organ": "heart_dev(GSE122706 pseudo-bulk)", "scope": "dev",
                   "ct": "_all", "n": len(dev_M),
                   "spearman_M_vs_age_adult": round(float(rdev.statistic), 4),
                   "p": float(rdev.pvalue)})
    df_m = pd.DataFrame(rows_lv + rows_h)
    df_m.to_csv(rf"{RES}\m8_projection_m_stage_corr.csv", index=False)
    print("\n=== 投影 M 坐标 vs 发育阶段/年龄 Spearman ===")
    print(df_m.to_string(index=False))

    # ---------- 4) 逐 (ct, 阶段) 中位 Mmean（供 73b 的 scArches 侧 inflection 对照） ----------
    med_rows = []
    for ct in sorted(set(lv_ct)):  # liver 逐类型 × 5 stage
        m = lv_ct == ct
        for w in sorted(set(lv_stage_w[m])):
            mm = m & (lv_stage_w == w)
            med_rows.append({"organ": "liver", "dataset": "GSE171993",
                             "ct": ct, "stage": float(w), "stage_unit": "week",
                             "median_M": float(np.median(lv_M[mm])),
                             "n": int(mm.sum())})
    for ct in sorted(set(h10_ct)):
        m = h10_ct == ct
        for g in sorted(set(h10_age[m])):
            mm = m & (h10_age == g)
            med_rows.append({"organ": "heart", "dataset": "TMS_Heart_10x",
                             "ct": ct, "stage": float(g), "stage_unit": "month",
                             "median_M": float(np.median(h10_M[mm])),
                             "n": int(mm.sum())})
    for ct in sorted(set(ss2_ct)):
        m = ss2_ct == ct
        for g in sorted(set(ss2_age[m])):
            mm = m & (ss2_age == g)
            med_rows.append({"organ": "heart", "dataset": "TMS_Heart_SS2",
                             "ct": ct, "stage": float(g), "stage_unit": "month",
                             "median_M": float(np.median(ss2_M[mm])),
                             "n": int(mm.sum())})
    for m_val, s, day in zip(dev_M, dev["stage"], dev_day):
        med_rows.append({"organ": "heart", "dataset": "GSE122706_dev",
                         "ct": "_all", "stage": float(day),
                         "stage_unit": "day",
                         "median_M": float(m_val), "n": 1})
    pd.DataFrame(med_rows).to_csv(rf"{RES}\m8_projection_stage_medians.csv",
                                  index=False)

    # ---------- 5) 敏感性：liver 伪 counts 投影（修正 22 的 counts 层口径）----------
    # 22 原口径的 counts 层实为 log1p 后表达（见 load_liver 注释）；此处以
    # expm1+round 伪 counts（51 脚本 heart 口径）重投影 liver，量化该实现
    # 差异对 kNN 保真率/混合度的影响，解释不合格指标的来源。
    lv2 = load_liver()
    Xl = lv2.X
    if not sp.issparse(Xl):
        Xl = sp.csr_matrix(Xl)
    cpm = Xl.astype(np.float32).copy()
    cpm.data = np.expm1(cpm.data)
    counts = cpm.copy()
    counts.data = np.round(counts.data)
    lv2.layers["counts"] = counts.astype(np.float32)
    lv2_lat = encode(MODEL_DIR, lv2)
    lv2_ct = lv2.obs["ct"].astype(str).to_numpy()
    lv2_orig = lv2.obs["ct_rough"].astype(str).to_numpy()
    df_lv2_knn = knn_metrics(ref_lat, ref_ct, lv2_lat, lv2_ct, lv2_orig)
    df_lv2_knn.insert(0, "organ", "liver_pseudocounts")
    lv2_M = lv2_lat[:, M_DIMS].mean(axis=1)
    r_lv2 = spearmanr(lv2_M, lv2.obs["stage_w"].astype(float).to_numpy())
    knn2_sum = (df_lv2_knn.groupby(["organ", "ct"], observed=True)
                .agg(n_cells=("knn30_refonly_same_ct", "size"),
                     knn30_refonly_same_ct_mean=("knn30_refonly_same_ct", "mean"),
                     knn30_refonly_same_ct_median=("knn30_refonly_same_ct", "median"),
                     knn30_joint_ref_same_ct_mean=("knn30_joint_ref_same_ct", "mean"),
                     knn30_query_same_orig_label_mean=("knn30_query_same_orig_label", "mean"))
                .reset_index())
    for c in ["knn30_refonly_same_ct_mean", "knn30_joint_ref_same_ct_mean",
              "knn30_query_same_orig_label_mean"]:
        knn2_sum[c] = knn2_sum[c].round(4)
    om2 = (df_lv2_knn.groupby("organ", observed=True)
           .agg(n_cells=("knn30_refonly_same_ct", "size"),
                knn30_refonly_same_ct_mean=("knn30_refonly_same_ct", "mean"),
                knn30_joint_ref_same_ct_mean=("knn30_joint_ref_same_ct", "mean"),
                knn30_query_same_orig_label_mean=("knn30_query_same_orig_label", "mean"))
           .reset_index())
    om2.insert(1, "ct", "_organ_mean")
    om2["n_cells"] = om2["n_cells"].astype(int)
    knn2_out = pd.concat([knn2_sum, om2], ignore_index=True)
    knn2_out.to_csv(rf"{RES}\m8_projection_quality_knn_fidelity_liver_pseudocounts.csv",
                    index=False)
    print("\n=== 敏感性：liver 伪 counts 重投影 kNN 保真率 ===")
    print(knn2_out.to_string(index=False))
    print(f"liver 伪 counts M-stage Spearman(合并) = {r_lv2.statistic:.4f}")
    del lv2, lv2_lat
    gc.collect()
    print("\n完成。")


if __name__ == "__main__":
    main()
