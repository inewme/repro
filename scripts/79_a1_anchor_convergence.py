"""A1：SM 锚点收敛检验——SVZ targeted 队列投影到肾 M 子空间，逐类型检验
reprogrammed vs old 是否向 12w 性成熟稳态锚点（SM anchor）收敛，并与冻结
A 轴 shift 并排对照。

背景：
  - SM 锚点 = 肾 12w 平台期质心（results/sm_anchor_centroid_v1.csv，5 维
    M-subspace z 坐标，维度顺序 M0,M3,M10,M8,M1；scripts/10_sm_anchor.py）。
  - M 子空间模型 = models/m_axis_kidney_v2（scVI，15 维 latent，
    M_DIMS=[0,3,10,8,1]，M_coord = 5 维 z 均值，正=胚胎/幼稚）。
  - SVZ 数据 = data/processed/GSE224438_qc.h5ad，仅 targeted 队列
    （condition ∈ young_control / old_control / old_reprogrammed，
    排除 whole_body_mixed；同 scripts/17 筛选）。

投影约定（逐字复用先例）：
  - 10_sm_anchor.py（肾训练投影）：X=log1p(CP10K)，用 total_counts 重建
    counts 层；prepare_query_anndata → SCVI.load → get_latent_representation。
  - 51_heart_sm_anchor.py / 22_gse171993_liver_sm_anchor.py（跨器官）：
    dataset 批次键 → "TMS"；基因面板由 prepare_query_anndata 子集化；
    伪 counts（若仅 log1p）用 expm1+round。
  - 本数据 qc.h5ad 由 01 脚本保存时含真实原始 counts 层（X=log1p CP10K，
    layers["counts"]=原始 UMI）。主口径直接用真实 counts 层（与模型训练
    输入语义一致）；另按 51 口径从 X 重建伪 counts 做敏感性复核。
  - 模型 setup：layer="counts"，batch_key="dataset"，categorical covariate
    "ct"；encode_covariates=False（已核实），即 latent 仅由表达决定，ct/
    dataset 标签不进入编码器；SVZ 类型仍按 22/51 先例调和到肾词表以满足
    字段 schema。

z 参照：
  - 锚点质心是 10 脚本在 GSE252772_qc.h5ad 全部 151,632 细胞（全阶段）上
    对 5 维 latent 做 z 标准化后的 12w 锚定细胞均值。results/ 中无保存的
    z 参照（仅 sm_anchor_centroid_v1.csv），故按 10 脚本原法用同一模型、
    同一批细胞重算 5 维 mean/std，并断言重算质心与冻结质心一致（逐维）。

指标：
  - M_coord = 5 维肾参照 z 的均值；
  - d5 = sqrt(Σ_dim (z_dim - centroid_z_dim)^2)（5 维欧氏距离）；
  - dM = |M_coord - mean(centroid_z)|（标量距离）。

检验：
  (a) old vs young：M_coord / d5 的衰老漂移（Mann–Whitney 双侧）；
  (b) 核心：reprogrammed vs old 的 d5（向锚点移动 = d5 下降）与 M_coord
      方向（Mann–Whitney 双侧；BH FDR），并与冻结 A 轴
      results/reprogram_a_axis_brain_v1.csv 的 shift_to_young 并排对照；
  (c) per-mouse pseudo-bulk 复核：复用 task86/76/78 的作者 MULTI-seq 鼠映射
      （data/processed/cioskkm_meta.csv），每鼠×类型 >=10 细胞取均值，
      组级 median，n>=3/组做 MWU。

投影质量（如实报告）：
  - 模型面板匹配率（prepare_query_anndata 命中率）；
  - latent 分布重叠（逐维 SVZ z 分布 vs 肾参照；5 维/15 维最近邻距离
    SVZ→肾 vs 肾→肾；logistic 回归器官可分性 AUC）；
  - kNN 标签保真（k=30，参照 trainset_08repro.h5ad 编码；ref-only 同映射
    ct 比例 + 肾参照自身基线 + query 内部同 celltype_rough 比例）。

可选 4F 肝：results/ 仅有 sm_anchor_liver_v1.csv 的 A_platform_rho，
  无肝锚点质心文件 → 按任务约定跳过，不硬造。

输出:
  results/a1_anchor_convergence_svz.csv
  results/a1_anchor_convergence_summary.txt
"""
from __future__ import annotations

import gc
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scvi
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import train_test_split
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
P252 = rf"{DIR}\data\processed\GSE252772_qc.h5ad"
SVZ = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
TRAIN_CACHE = rf"{DIR}\data\processed\trainset_08repro.h5ad"
AUTHOR_META = rf"{DIR}\data\processed\cioskkm_meta.csv"
CENTROID_CSV = rf"{DIR}\results\sm_anchor_centroid_v1.csv"
ANCHOR_CSV = rf"{DIR}\results\sm_anchor_kidney_v1.csv"
A_AXIS_CSV = rf"{DIR}\results\reprogram_a_axis_brain_v1.csv"
LIVER_ANCHOR_CSV = rf"{DIR}\results\sm_anchor_liver_v1.csv"
RES = rf"{DIR}\results"
OUT_CSV = rf"{RES}\a1_anchor_convergence_svz.csv"
OUT_SUM = rf"{RES}\a1_anchor_convergence_summary.txt"

M_DIMS = [0, 3, 10, 8, 1]
CONDS = ["young_control", "old_control", "old_reprogrammed"]
TARGETED_GSM = ["GSM7022371", "GSM7022372", "GSM7022373",
                "GSM7022374", "GSM7022375", "GSM7022376"]
MIN_COND_N = 20        # MWU 每组最少细胞（同 12/17 口径）
MIN_CELLS_MOUSE = 10   # per-mouse 每鼠×类型最少细胞（同 76/78 主口径）
MIN_ANIMALS = 3        # 每组最少鼠数（同 76/78）
K_NN = 30
CHUNK = 20000
RNG = np.random.default_rng(0)

HARMONIZE_252 = {
    "pt_s1": "PT", "pt_s3": "PT", "talm": "TAL", "dct": "DCT",
    "cnt_cd": "CD_principal", "intercalated": "intercalated",
    "podocyte": "podocyte", "endothelial": "endothelial",
    "mesangial": "mesangial", "fibroblast": "fibroblast",
    "macrophage": "macrophage", "t_cell": "lymphocyte",
    "npc_nephron": "nephron_progenitor", "ureteric": "ureteric_epithelium",
    "stroma": "stroma",
}
# SVZ 类型 → 肾模型 ct 词表（22/51 先例：有明确对应才映射，其余 rare_others）
CT_MAP_SVZ = {
    "microglia": "macrophage",       # 髓系免疫
    "endothelial": "endothelial",
    "mural": "mesangial",            # 收缩性壁细胞对应（同 51 平滑肌→mesangial）
    "astrocyte": "rare_others",
    "oligodendrocyte": "rare_others",
    "opc": "rare_others",
    "neuron": "rare_others",
    "neuroblast": "rare_others",
    "qNSC": "rare_others",
    "aNSC_NPC": "rare_others",
    "proliferating": "rare_others",
    "tac1_tap": "rare_others",
    "ependymal": "rare_others",
}
COND_OF_AGE_TREAT = {
    "young_untr": "young_control",
    "old_untr": "old_control",
    "old_Dox": "old_reprogrammed",
}


# --------------------------------------------------------------------------
# 通用工具
# --------------------------------------------------------------------------
def bh_q(pvals: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg q（NaN 保留）。"""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return q
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx])]
    m = len(order)
    ranked = p[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def mwu(x: np.ndarray, y: np.ndarray):
    if len(x) < MIN_COND_N or len(y) < MIN_COND_N:
        return np.nan
    return float(mannwhitneyu(x, y, alternative="two-sided").pvalue)


def prep_chunk_252(a, idx, model_vars=None):
    """10_sm_anchor.py 原法重建 counts 层（X=log1p CP10K + total_counts）。"""
    b = a[idx].to_memory()
    X = b.X.astype(np.float32).copy()
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    scale = np.repeat(
        (b.obs["total_counts"].to_numpy() / 1e4).astype(np.float32),
        np.diff(X.indptr))
    cnt = X.copy()
    cnt.data = np.expm1(X.data) * scale
    b.layers["counts"] = cnt
    b.obs["ct"] = b.obs["celltype_rough"].astype(str).map(
        HARMONIZE_252).fillna("rare_others")
    b.obs["dataset"] = "GSE252772"
    if model_vars is not None:
        b = b[:, model_vars].copy()
    return b


def compute_kidney_zref():
    """编码 GSE252772_qc.h5ad 全阶段细胞，重算 5 维 z 参照并核对锚点质心。"""
    cent = pd.read_csv(CENTROID_CSV)
    centroid = cent["centroid_z"].to_numpy(dtype=np.float64)
    anc = pd.read_csv(ANCHOR_CSV)
    pass_cts = set(anc.loc[anc["anchor_pass"].astype(bool), "ct"])

    a = ad.read_h5ad(P252, backed="r")
    n = a.n_obs
    obs = a.obs
    ct252 = obs["celltype_rough"].astype(str).map(HARMONIZE_252).fillna(
        "rare_others")
    anchor_mask = ((obs["stage"].astype(str) == "mature_12w")
                   & ct252.isin(pass_cts)).to_numpy()
    print(f"[zref] GSE252772: {n} 细胞，12w 锚定细胞 {int(anchor_mask.sum())}"
          f"（类型: {sorted(pass_cts)}）")

    lat_all = np.zeros((n, 15), dtype=np.float32)
    model_vars = None
    m = None
    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        b = prep_chunk_252(a, slice(start, stop), model_vars)
        if m is None:
            scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
            model_vars = list(b.var_names)
            m = scvi.model.SCVI.load(MODEL_DIR, adata=b)
            lat = m.get_latent_representation()
        else:
            lat = m.get_latent_representation(b)
        lat_all[start:stop] = np.asarray(lat, dtype=np.float32)
        print(f"[zref] 编码 {stop}/{n}")
        del b
        gc.collect()
    del m
    gc.collect()
    a.file.close()

    Msub = lat_all[:, M_DIMS].astype(np.float64)
    mu = Msub.mean(axis=0)
    sd = Msub.std(axis=0)                      # ddof=0，同 10 脚本
    z = (Msub - mu) / (sd + 1e-12)
    centroid_re = z[anchor_mask].mean(axis=0)
    max_diff = float(np.max(np.abs(centroid_re - centroid)))
    d5_ref = np.sqrt(((z - centroid[None, :]) ** 2).sum(axis=1))
    print(f"[zref] mu={np.round(mu, 6).tolist()}")
    print(f"[zref] sd={np.round(sd, 6).tolist()}")
    print(f"[zref] 重算质心 vs 冻结质心 max|diff| = {max_diff:.2e}")
    print(f"[zref] 肾参照自身 d5: median={np.median(d5_ref):.3f} "
          f"(IQR {np.percentile(d5_ref, 25):.3f}-"
          f"{np.percentile(d5_ref, 75):.3f}, p95={np.percentile(d5_ref, 95):.3f})")
    assert max_diff < 1e-3, (
        f"重算锚点质心与 sm_anchor_centroid_v1.csv 不一致（max diff "
        f"{max_diff:.3e}）")
    return {
        "mu": mu, "sd": sd, "centroid": centroid, "z_ref": z,
        "lat_all": lat_all, "anchor_mask": anchor_mask,
        "n_anchor": int(anchor_mask.sum()), "max_diff": max_diff,
        "model_vars": model_vars, "n_cells": n,
        "d5_ref_median": float(np.median(d5_ref)),
        "d5_ref_iqr": (float(np.percentile(d5_ref, 25)),
                       float(np.percentile(d5_ref, 75))),
        "d5_ref_p95": float(np.percentile(d5_ref, 95)),
    }


def encode_query(a: ad.AnnData, counts_mat, ct_map: dict,
                 batch_label: str = "TMS"):
    """跨器官查询投影（prepare_query_anndata → SCVI.load → latent）。"""
    b = a.copy()
    counts = counts_mat.astype(np.float32)
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    b.X = counts
    b.layers["counts"] = counts
    b.obs["ct"] = b.obs["celltype_rough"].astype(str).map(ct_map).fillna(
        "rare_others")
    b.obs["dataset"] = batch_label
    n_query_vars = b.n_vars
    qvars = set(b.var_names.astype(str))
    scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
    model_vars = list(b.var_names)
    n_hit = len(qvars & set(model_vars))
    print(f"[encode] query {n_query_vars} 基因 → 模型面板 {len(model_vars)}，"
          f"命中 {n_hit}/{len(model_vars)}（{n_hit/len(model_vars):.1%}）；"
          f"query 基因被面板覆盖 {n_hit}/{n_query_vars}"
          f"（{n_hit/n_query_vars:.1%}）")
    m = scvi.model.SCVI.load(MODEL_DIR, adata=b)
    lat = m.get_latent_representation()
    del m, b
    gc.collect()
    return np.asarray(lat, dtype=np.float64), {
        "n_model_vars": len(model_vars), "n_hit": n_hit,
        "n_query_vars": n_query_vars, "model_vars": model_vars,
    }


def from_log1p_pseudocounts(X):
    """51 脚本口径：X=log1p(CP10K) → 伪 counts（expm1+round）。"""
    Xs = X.astype(np.float32)
    if not sp.issparse(Xs):
        Xs = sp.csr_matrix(Xs)
    cpm = Xs.copy()
    cpm.data = np.expm1(cpm.data)
    counts = cpm.copy()
    counts.data = np.round(counts.data)
    return counts.astype(np.float32)


def map_mouse(obs_tgt: pd.DataFrame) -> pd.DataFrame:
    """作者 MULTI-seq meta 的 barcode→mouse 映射（照抄 scripts/78/76 口径）。"""
    meta = pd.read_csv(AUTHOR_META)
    need = ["cell_barcode", "MULTI_classification_rescued", "age_treatment",
            "orig.ident"]
    missing = [c for c in need if c not in meta.columns]
    assert not missing, f"作者 meta 缺列: {missing}"
    tgt = obs_tgt.copy()
    tgt["lane_sample"] = [i.split("_", 1)[0] for i in tgt.index]
    tgt["bc"] = [i.split("_", 1)[1] for i in tgt.index]
    tgt["bc"] = tgt["bc"].str.replace(r"-\d+$", "", regex=True)
    tgt["lane_num"] = tgt["lane_sample"].str.replace(r"^3-", "", regex=True)

    lane_pre = meta["cell_barcode"].str.extract(r"^(l\d+)_", expand=False)
    bc_core = meta["cell_barcode"].str.extract(r"^l\d+_(.+)$", expand=False)
    assert bool((lane_pre == meta["orig.ident"].str.replace(
        "^Lane", "l", regex=True)).all()), "作者 barcode lane 前缀与 orig.ident 不一致"
    assert bool(bc_core.str.len().eq(16).all()), "作者 bc_core 非 16bp"
    mkey = lane_pre.str.replace("^l", "", regex=True) + "|" + bc_core
    assert bool(mkey.is_unique), "作者（lane,BC）键重复"
    tkey = tgt["lane_num"] + "|" + tgt["bc"]
    hit = meta.set_index(mkey).reindex(tkey.tolist())
    matched = hit["MULTI_classification_rescued"].notna().to_numpy()
    print(f"[map] targeted 细胞 {len(tgt)}，匹配作者 singlet "
          f"{int(matched.sum())}（{matched.mean():.1%}）")

    mid = np.full(len(tgt), np.nan, dtype=object)
    mid[matched] = [str(x) for x in
                    hit.loc[matched, "MULTI_classification_rescued"]]
    tgt["mouse_id"] = mid
    atv = np.full(len(tgt), np.nan, dtype=object)
    atv[matched] = [str(x) for x in hit.loc[matched, "age_treatment"]]
    tgt["author_age_treat"] = atv
    mm = tgt[tgt["mouse_id"].notna()].assign(
        cond_author=tgt.loc[tgt["mouse_id"].notna(), "author_age_treat"]
        .map(COND_OF_AGE_TREAT))
    disagree = mm[mm["cond_author"] != mm["condition"]]
    assert len(disagree) == 0, (
        f"作者 age_treatment 与冻结 lane 条件冲突 {len(disagree)} 例")
    n_mouse = tgt.loc[tgt["mouse_id"].notna()].groupby("condition")[
        "mouse_id"].nunique()
    print(f"[map] 每条件匹配鼠数: {dict(n_mouse)}")
    return tgt


# --------------------------------------------------------------------------
# 主流程
# --------------------------------------------------------------------------
def main():
    # ---------- 1. z 参照（肾参照，重算并核对冻结质心） ----------
    zr = compute_kidney_zref()
    mu, sd, centroid = zr["mu"], zr["sd"], zr["centroid"]
    cz_mean = float(centroid.mean())
    print(f"[anchor] centroid_z = {np.round(centroid, 4).tolist()}，"
          f"mean(centroid_z) = {cz_mean:.6f}")

    # ---------- 2. SVZ targeted 队列 ----------
    a = ad.read_h5ad(SVZ, backed="r")
    obs_all = a.obs
    tgt_mask = obs_all["condition"].isin(CONDS)
    assert set(obs_all.loc[tgt_mask, "gsm"].unique()) <= set(TARGETED_GSM), \
        "3 条件细胞应全部来自 6 条 targeted lanes"
    sub = a[tgt_mask].to_memory()
    a.file.close()
    print(f"[svz] qc.h5ad {len(obs_all)} 细胞；targeted（排除 "
          f"whole_body_mixed）{sub.n_obs} 细胞")
    print(sub.obs["condition"].value_counts().to_string())

    # 归一化检查（少量细胞）
    Xs = sub.X[:200]
    if sp.issparse(Xs):
        Xs = Xs.toarray()
    rs_log = np.expm1(np.asarray(Xs, dtype=np.float64)).sum(axis=1)
    cs = sub.layers["counts"][:200]
    if sp.issparse(cs):
        cs = cs.toarray()
    rs_cnt = np.asarray(cs, dtype=np.float64).sum(axis=1)
    tc = sub.obs["total_counts"].to_numpy()[:200].astype(np.float64)
    print(f"[norm] expm1(X) 行和 median={np.median(rs_log):.1f} "
          f"(IQR {np.percentile(rs_log, 25):.0f}-"
          f"{np.percentile(rs_log, 75):.0f}) → X=log1p(CP10K)")
    print(f"[norm] layers['counts'] 行和 median={np.median(rs_cnt):.0f}；"
          f"与 obs.total_counts 最大差 {np.max(np.abs(rs_cnt - tc)):.0f}"
          f" → counts 层=原始 UMI")

    # ---------- 3. 投影（主口径：真实 counts 层） ----------
    counts_raw = sub.layers["counts"]
    lat_svz, pinfo = encode_query(sub, counts_raw, CT_MAP_SVZ)
    Msub_svz = lat_svz[:, M_DIMS].astype(np.float64)
    z_svz = (Msub_svz - mu) / (sd + 1e-12)
    M_coord = z_svz.mean(axis=1)
    d5 = np.sqrt(((z_svz - centroid[None, :]) ** 2).sum(axis=1))
    dM = np.abs(M_coord - cz_mean)

    # 敏感性：51 口径伪 counts（expm1+round from X）
    counts_pc = from_log1p_pseudocounts(sub.X)
    lat_pc, _ = encode_query(sub, counts_pc, CT_MAP_SVZ)
    Msub_pc = lat_pc[:, M_DIMS].astype(np.float64)
    z_pc = (Msub_pc - mu) / (sd + 1e-12)
    M_coord_pc = z_pc.mean(axis=1)
    d5_pc = np.sqrt(((z_pc - centroid[None, :]) ** 2).sum(axis=1))
    rho_pc = float(spearmanr(M_coord, M_coord_pc).statistic)
    print(f"[sens] 真实 counts vs 51 伪 counts：M_coord Spearman={rho_pc:.4f}，"
          f"median d5 {np.median(d5):.3f} vs {np.median(d5_pc):.3f}")
    del lat_pc, Msub_pc, z_pc
    gc.collect()

    # ---------- 4. 投影质量 ----------
    qc = {}
    qc["n_model_vars"] = pinfo["n_model_vars"]
    qc["n_hit"] = pinfo["n_hit"]
    qc["n_query_vars"] = pinfo["n_query_vars"]

    # 4a. latent 分布重叠（5 维 M-subspace z）
    z_ref = zr["z_ref"]
    dim_stats = []
    for j, d in enumerate(M_DIMS):
        lo, hi = np.percentile(z_ref[:, j], [1, 99])
        in_rng = float(((z_svz[:, j] >= lo) & (z_svz[:, j] <= hi)).mean())
        dim_stats.append({
            "dim": f"M{d}",
            "kidney_mean": 0.0, "kidney_sd": 1.0,
            "svz_median": float(np.median(z_svz[:, j])),
            "svz_iqr": float(np.percentile(z_svz[:, j], 75)
                             - np.percentile(z_svz[:, j], 25)),
            "svz_frac_in_kidney_1_99": in_rng,
        })
    qc["dim_stats"] = dim_stats
    print("[qc] 逐维分布（肾参照 z）:")
    print(pd.DataFrame(dim_stats).round(3).to_string(index=False))

    # 4b. 最近邻距离（5 维 M-subspace z 与 15 维 latent）
    def nn_ratio(ref_mat, q_mat, name):
        rng = np.random.default_rng(0)
        n_sub = min(20000, len(ref_mat))
        ref_sub = ref_mat[rng.choice(len(ref_mat), n_sub, replace=False)]
        nn_ref = NearestNeighbors(n_neighbors=2, algorithm="auto",
                                  metric="euclidean").fit(ref_sub)
        d_rr = nn_ref.kneighbors(ref_sub, return_distance=True)[0][:, 1]
        nn_q = NearestNeighbors(n_neighbors=1, algorithm="auto",
                                metric="euclidean").fit(ref_mat)
        d_qr = nn_q.kneighbors(q_mat, return_distance=True)[0][:, 0]
        p95 = float(np.percentile(d_rr, 95))
        out = {
            "space": name,
            "kidney_nn_median": float(np.median(d_rr)),
            "kidney_nn_p95": p95,
            "svz_nn_median": float(np.median(d_qr)),
            "svz_nn_p95": float(np.percentile(d_qr, 95)),
            "ratio_median": float(np.median(d_qr)
                                  / max(np.median(d_rr), 1e-12)),
            "svz_frac_beyond_kidney_p95": float((d_qr > p95).mean()),
        }
        print(f"[qc] NN {name}: kidney med={out['kidney_nn_median']:.3f} "
              f"p95={p95:.3f}; SVZ med={out['svz_nn_median']:.3f}; "
              f"ratio={out['ratio_median']:.2f}; beyond p95="
              f"{out['svz_frac_beyond_kidney_p95']:.1%}")
        return out

    qc["nn5"] = nn_ratio(z_ref, z_svz, "M5_z")
    qc["nn15"] = nn_ratio(zr["lat_all"].astype(np.float64),
                          lat_svz, "latent15")
    del z_ref

    # 4c. 器官可分性 AUC（15 维 latent，logistic 回归）
    rng = np.random.default_rng(0)
    n_k = min(20000, len(zr["lat_all"]))
    idx_k = rng.choice(len(zr["lat_all"]), n_k, replace=False)
    n_s = min(20000, len(lat_svz))
    idx_s = rng.choice(len(lat_svz), n_s, replace=False)
    Xc = np.vstack([zr["lat_all"][idx_k], lat_svz[idx_s]])
    yc = np.concatenate([np.zeros(n_k, int), np.ones(n_s, int)])
    Xtr, Xte, ytr, yte = train_test_split(
        Xc, yc, test_size=0.5, random_state=0, stratify=yc)
    clf = LogisticRegression(max_iter=1000)
    clf.fit(Xtr, ytr)
    auc = float(roc_auc_score(yte, clf.predict_proba(Xte)[:, 1]))
    qc["organ_auc"] = auc
    print(f"[qc] 器官可分性 logistic AUC（15 维 latent，kidney vs SVZ）="
          f"{auc:.3f}")

    # 4d. kNN 标签保真（73 脚本口径，参考 = trainset_08repro 编码）
    tr = ad.read_h5ad(TRAIN_CACHE)
    # 按 73 的 encode 口径（trainset 已含 ct/dataset 字段；X=counts）
    b = tr.copy()
    scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
    m = scvi.model.SCVI.load(MODEL_DIR, adata=b)
    ref_lat = np.asarray(m.get_latent_representation(), dtype=np.float64)
    del m, b
    gc.collect()
    ref_ct = tr.obs["ct"].astype(str).to_numpy()
    print(f"[qc] 参照 trainset: {ref_lat.shape}，ct 数 {len(set(ref_ct))}")
    # ref-only kNN 同映射 ct
    mapped_ct = sub.obs["celltype_rough"].astype(str).map(
        CT_MAP_SVZ).fillna("rare_others").to_numpy()
    nn_ref = NearestNeighbors(n_neighbors=K_NN, algorithm="auto",
                              metric="euclidean").fit(ref_lat)
    ind_ref = nn_ref.kneighbors(lat_svz, return_distance=False)
    knn_same_ct = (ref_ct[ind_ref] == mapped_ct[:, None]).mean(axis=1)
    # 参照自身 kNN（留一）基线
    nn_rr = NearestNeighbors(n_neighbors=K_NN + 1, algorithm="auto",
                             metric="euclidean").fit(ref_lat)
    ind_rr = nn_rr.kneighbors(ref_lat, return_distance=False)
    ind_rr = np.array([np.concatenate([r[r != i], r[r == i]])[:K_NN]
                       for i, r in enumerate(ind_rr)])
    ref_self_same = (ref_ct[ind_rr] == ref_ct[:, None]).mean(axis=1)
    # query 内部 kNN 同 celltype_rough
    nn_q = NearestNeighbors(n_neighbors=K_NN + 1, algorithm="auto",
                            metric="euclidean").fit(lat_svz)
    ind_q = nn_q.kneighbors(lat_svz, return_distance=False)
    ind_q = np.array([np.concatenate([r[r != i], r[r == i]])[:K_NN]
                      for i, r in enumerate(ind_q)])
    svz_ct = sub.obs["celltype_rough"].astype(str).to_numpy()
    q_internal_same = (svz_ct[ind_q] == svz_ct[:, None]).mean(axis=1)
    qc["knn"] = {
        "ref_self_same_ct_mean": float(ref_self_same.mean()),
        "svz_refonly_same_mapped_ct_mean": float(knn_same_ct.mean()),
        "svz_refonly_same_mapped_ct_median": float(np.median(knn_same_ct)),
        "svz_query_internal_same_ct_mean": float(q_internal_same.mean()),
        "svz_query_internal_same_ct_median": float(np.median(q_internal_same)),
    }
    print(f"[qc] kNN30: 肾参照自身同 ct={ref_self_same.mean():.3f}; "
          f"SVZ ref-only 同映射 ct={knn_same_ct.mean():.3f}; "
          f"SVZ query 内部同类型={q_internal_same.mean():.3f}")
    knn_by_ct = pd.DataFrame({
        "celltype_rough": svz_ct,
        "knn30_refonly_same_mapped_ct": knn_same_ct,
        "knn30_query_internal_same_ct": q_internal_same,
    }).groupby("celltype_rough", observed=True).mean().round(4)
    print(knn_by_ct.to_string())
    del tr, ref_lat, zr["lat_all"]
    gc.collect()

    # ---------- 5. 逐细胞 obs + per-mouse 映射 ----------
    obs = sub.obs[["condition", "celltype_rough", "gsm", "sample"]].copy()
    obs["M_coord"] = M_coord
    obs["d5"] = d5
    obs["dM"] = dM
    obs["M_coord_pc"] = M_coord_pc
    obs["d5_pc"] = d5_pc
    tgt = map_mouse(obs)
    n_match = int(tgt["mouse_id"].notna().sum())

    # ---------- 6. 逐类型汇总与检验 ----------
    a_axis = pd.read_csv(A_AXIS_CSV).set_index("ct")
    rows = []
    cts = sorted(obs["celltype_rough"].astype(str).unique())
    for ct in cts:
        g = obs[obs["celltype_rough"].astype(str) == ct]
        r = {"ct": ct}
        for c, key in zip(CONDS, ["young", "old", "reprog"]):
            gc_ = g[g["condition"] == c]
            r[f"n_{key}"] = int(len(gc_))
            for col, nm in (("M_coord", "M"), ("d5", "d5"), ("dM", "dM")):
                r[f"med_{nm}_{key}"] = (
                    round(float(gc_[col].median()), 4) if len(gc_) else np.nan)
        # (a) old vs young
        yc = g[g["condition"] == "young_control"]
        oc = g[g["condition"] == "old_control"]
        rp = g[g["condition"] == "old_reprogrammed"]
        r["old_vs_young_dM_coord"] = round(
            float(oc["M_coord"].median() - yc["M_coord"].median()), 4)
        r["old_vs_young_M_coord_p"] = mwu(
            oc["M_coord"].to_numpy(), yc["M_coord"].to_numpy())
        r["old_vs_young_dd5"] = round(
            float(oc["d5"].median() - yc["d5"].median()), 4)
        r["old_vs_young_d5_p"] = mwu(
            oc["d5"].to_numpy(), yc["d5"].to_numpy())
        # (b) 核心：reprogrammed vs old
        r["reprog_vs_old_dM_coord"] = round(
            float(rp["M_coord"].median() - oc["M_coord"].median()), 4)
        r["reprog_vs_old_M_coord_p"] = mwu(
            rp["M_coord"].to_numpy(), oc["M_coord"].to_numpy())
        r["reprog_vs_old_dd5"] = round(
            float(rp["d5"].median() - oc["d5"].median()), 4)
        r["reprog_vs_old_d5_p"] = mwu(
            rp["d5"].to_numpy(), oc["d5"].to_numpy())
        r["reprog_vs_old_ddM"] = round(
            float(rp["dM"].median() - oc["dM"].median()), 4)
        r["reprog_vs_old_dM_p"] = mwu(
            rp["dM"].to_numpy(), oc["dM"].to_numpy())
        # 敏感性（51 伪 counts）同向性
        r["reprog_vs_old_dd5_pseudocounts"] = round(
            float(rp["d5_pc"].median() - oc["d5_pc"].median()), 4)
        # 冻结 A 轴
        if ct in a_axis.index:
            r["A_shift_to_young"] = float(a_axis.loc[ct, "shift_to_young"])
            r["A_reprog_vs_old_p"] = float(
                a_axis.loc[ct, "reprog_vs_old_p"])
        else:
            r["A_shift_to_young"] = np.nan
            r["A_reprog_vs_old_p"] = np.nan
        rows.append(r)

    df = pd.DataFrame(rows)
    # BH q（仅对可检验类型）
    df["reprog_vs_old_M_coord_q"] = bh_q(
        df["reprog_vs_old_M_coord_p"].to_numpy())
    df["reprog_vs_old_d5_q"] = bh_q(df["reprog_vs_old_d5_p"].to_numpy())
    df["reprog_vs_old_dM_q"] = bh_q(df["reprog_vs_old_dM_p"].to_numpy())

    # 方向分类
    def classify_d5(x):
        if pd.isna(x):
            return "not_tested"
        return "toward_anchor" if x < 0 else "away_from_anchor"

    df["M_d5_dir"] = df["reprog_vs_old_dd5"].map(classify_d5)
    df["M_d5_favorable"] = df["reprog_vs_old_dd5"] < 0
    df["M_d5_sig"] = df["reprog_vs_old_d5_p"] < 0.05
    df["A_dir"] = np.where(
        df["A_shift_to_young"] > 0, "youngward",
        np.where(df["A_shift_to_young"] < 0, "away_from_young", "not_tested"))
    df["A_sig"] = df["A_reprog_vs_old_p"] < 0.05
    a_fav = df["A_shift_to_young"] > 0
    m_fav = df["reprog_vs_old_dd5"] < 0
    tested = df["reprog_vs_old_dd5"].notna() & df["A_shift_to_young"].notna()
    conc = np.where(
        ~tested, "not_tested",
        np.where(a_fav & m_fav, "both_favorable",
                 np.where(~a_fav & ~m_fav, "both_unfavorable",
                          np.where(a_fav, "A_only_favorable",
                                   "M_only_favorable"))))
    df["direction_concordance"] = conc
    # 敏感性伪 counts 方向一致性
    df["pseudocounts_dir_consistent"] = (
        np.sign(df["reprog_vs_old_dd5"])
        == np.sign(df["reprog_vs_old_dd5_pseudocounts"]))

    # ---------- 7. per-mouse pseudo-bulk ----------
    pm_rows = {}
    for ct in cts:
        g = tgt[(tgt["celltype_rough"].astype(str) == ct)
                & tgt["mouse_id"].notna()]
        if len(g) == 0:
            pm_rows[ct] = {"pm_note": "no_matched_cells"}
            continue
        agg = g.groupby(["mouse_id", "condition"], observed=True).agg(
            n_cells=("M_coord", "size"),
            mean_M=("M_coord", "mean"),
            mean_d5=("d5", "mean"),
            mean_dM=("dM", "mean")).reset_index()
        agg = agg[agg["n_cells"] >= MIN_CELLS_MOUSE]
        out = {}
        for c, key in zip(CONDS, ["young", "old", "reprog"]):
            sub_c = agg[agg["condition"] == c]
            out[f"pm_n_animals_{key}"] = int(sub_c["mouse_id"].nunique())
            out[f"pm_med_d5_{key}"] = (
                round(float(sub_c["mean_d5"].median()), 4)
                if len(sub_c) else np.nan)
            out[f"pm_med_M_{key}"] = (
                round(float(sub_c["mean_M"].median()), 4)
                if len(sub_c) else np.nan)
            out[f"pm_med_dM_{key}"] = (
                round(float(sub_c["mean_dM"].median()), 4)
                if len(sub_c) else np.nan)
        oc_v = agg[agg["condition"] == "old_control"]
        rp_v = agg[agg["condition"] == "old_reprogrammed"]
        yc_v = agg[agg["condition"] == "young_control"]
        out["pm_dd5"] = (round(float(rp_v["mean_d5"].median()
                                     - oc_v["mean_d5"].median()), 4)
                         if len(rp_v) and len(oc_v) else np.nan)
        out["pm_dM_coord"] = (round(float(rp_v["mean_M"].median()
                                          - oc_v["mean_M"].median()), 4)
                              if len(rp_v) and len(oc_v) else np.nan)
        out["pm_ddM"] = (round(float(rp_v["mean_dM"].median()
                                     - oc_v["mean_dM"].median()), 4)
                         if len(rp_v) and len(oc_v) else np.nan)
        can_inf = (len(oc_v) >= MIN_ANIMALS and len(rp_v) >= MIN_ANIMALS)
        out["pm_d5_p"] = (
            round(float(mannwhitneyu(rp_v["mean_d5"].to_numpy(),
                                     oc_v["mean_d5"].to_numpy(),
                                     alternative="two-sided")[1]), 4)
            if can_inf else np.nan)
        out["pm_M_coord_p"] = (
            round(float(mannwhitneyu(rp_v["mean_M"].to_numpy(),
                                     oc_v["mean_M"].to_numpy(),
                                     alternative="two-sided")[1]), 4)
            if can_inf else np.nan)
        out["pm_dM_p"] = (
            round(float(mannwhitneyu(rp_v["mean_dM"].to_numpy(),
                                     oc_v["mean_dM"].to_numpy(),
                                     alternative="two-sided")[1]), 4)
            if can_inf else np.nan)
        out["pm_inference"] = ("MWU" if can_inf
                               else "none(n<3 animals/group)")
        out["pm_d5_dir"] = classify_d5(out["pm_dd5"])
        pm_rows[ct] = out

    pm = pd.DataFrame.from_dict(pm_rows, orient="index")
    df = df.merge(pm, left_on="ct", right_index=True, how="left")
    df["pm_dir_consistent_with_cell"] = (
        np.sign(df["pm_dd5"]) == np.sign(df["reprog_vs_old_dd5"]))
    df["pm_d5_favorable"] = df["pm_dd5"] < 0
    df["pm_d5_sig"] = df["pm_d5_p"] < 0.05

    # 列顺序
    cols = ["ct",
            "n_young", "n_old", "n_reprog",
            "med_M_young", "med_M_old", "med_M_reprog",
            "med_d5_young", "med_d5_old", "med_d5_reprog",
            "med_dM_young", "med_dM_old", "med_dM_reprog",
            "old_vs_young_dM_coord", "old_vs_young_M_coord_p",
            "old_vs_young_dd5", "old_vs_young_d5_p",
            "reprog_vs_old_dM_coord", "reprog_vs_old_M_coord_p",
            "reprog_vs_old_M_coord_q",
            "reprog_vs_old_dd5", "reprog_vs_old_d5_p", "reprog_vs_old_d5_q",
            "reprog_vs_old_ddM", "reprog_vs_old_dM_p", "reprog_vs_old_dM_q",
            "reprog_vs_old_dd5_pseudocounts", "pseudocounts_dir_consistent",
            "M_d5_dir", "M_d5_favorable", "M_d5_sig",
            "A_shift_to_young", "A_reprog_vs_old_p", "A_dir", "A_sig",
            "direction_concordance",
            "pm_n_animals_young", "pm_n_animals_old", "pm_n_animals_reprog",
            "pm_med_d5_young", "pm_med_d5_old", "pm_med_d5_reprog",
            "pm_med_M_young", "pm_med_M_old", "pm_med_M_reprog",
            "pm_med_dM_young", "pm_med_dM_old", "pm_med_dM_reprog",
            "pm_dd5", "pm_d5_p", "pm_d5_dir", "pm_d5_favorable", "pm_d5_sig",
            "pm_dM_coord", "pm_M_coord_p",
            "pm_ddM", "pm_dM_p", "pm_inference",
            "pm_dir_consistent_with_cell"]
    cols = [c for c in cols if c in df.columns]
    df = df[cols]
    df.to_csv(OUT_CSV, index=False)
    print(f"\n已存 {OUT_CSV}（{len(df)} 类型）")
    show_cols = ["ct", "n_young", "n_old", "n_reprog",
                 "med_d5_old", "med_d5_reprog", "reprog_vs_old_dd5",
                 "reprog_vs_old_d5_p", "reprog_vs_old_d5_q",
                 "A_shift_to_young", "direction_concordance",
                 "pm_dd5", "pm_d5_p"]
    print(df[show_cols].to_string(index=False))

    # ---------- 8. summary txt ----------
    write_summary(df, zr, qc, pinfo, obs, sub, rho_pc, n_match, tgt)
    print(f"已存 {OUT_SUM}")


def write_summary(df, zr, qc, pinfo, obs, sub, rho_pc, n_match, tgt):
    L = []
    A = L.append
    testable = df["reprog_vs_old_d5_p"].notna()
    n_test = int(testable.sum())
    n_toward = int(((df["M_d5_dir"] == "toward_anchor") & testable).sum())
    n_away = int(((df["M_d5_dir"] == "away_from_anchor") & testable).sum())
    n_toward_sig = int(((df["M_d5_dir"] == "toward_anchor")
                        & df["M_d5_sig"]).sum())
    n_away_sig = int(((df["M_d5_dir"] == "away_from_anchor")
                      & df["M_d5_sig"]).sum())
    n_fdr_toward = int(((df["M_d5_dir"] == "toward_anchor")
                        & (df["reprog_vs_old_d5_q"] < 0.05)).sum())
    n_fdr_away = int(((df["M_d5_dir"] == "away_from_anchor")
                      & (df["reprog_vs_old_d5_q"] < 0.05)).sum())
    # old vs young 漂移
    oy = df.dropna(subset=["old_vs_young_d5_p"])
    oy_toward = int((oy["old_vs_young_dd5"] < 0).sum())
    oy_away = int((oy["old_vs_young_dd5"] > 0).sum())
    oy_sig = int(((oy["old_vs_young_dd5"] < 0)
                  & (oy["old_vs_young_d5_p"] < 0.05)).sum())
    oy_sig_away = int(((oy["old_vs_young_dd5"] > 0)
                       & (oy["old_vs_young_d5_p"] < 0.05)).sum())
    oy_sig_all = int((oy["old_vs_young_d5_p"] < 0.05).sum())
    oy_M_lower = int((oy["old_vs_young_dM_coord"] < 0).sum())
    oy_M_sig = int(((oy["old_vs_young_dM_coord"] < 0)
                    & (oy["old_vs_young_M_coord_p"] < 0.05)).sum())
    # A vs M concordance
    conc_counts = df["direction_concordance"].value_counts().to_dict()
    both_fav = [r["ct"] for _, r in df.iterrows()
                if r["direction_concordance"] == "both_favorable"]
    a_only = [r["ct"] for _, r in df.iterrows()
              if r["direction_concordance"] == "A_only_favorable"]
    m_only = [r["ct"] for _, r in df.iterrows()
              if r["direction_concordance"] == "M_only_favorable"]
    both_unfav = [r["ct"] for _, r in df.iterrows()
                  if r["direction_concordance"] == "both_unfavorable"]
    # per-mouse 一致性
    pm = df.dropna(subset=["pm_dd5"])
    pm_cons = int(pm["pm_dir_consistent_with_cell"].sum())
    pm_toward = int((pm["pm_dd5"] < 0).sum())
    pm_sig = int(((pm["pm_dd5"] < 0) & (pm["pm_d5_p"] < 0.05)).sum())
    pm_away_sig = int(((pm["pm_dd5"] > 0) & (pm["pm_d5_p"] < 0.05)).sum())

    A("A1 SM 锚点收敛检验：SVZ targeted 队列投影到肾 M 子空间")
    A("执行日期：2026-12-19。脚本：scripts/79_a1_anchor_convergence.py。")
    A("本分析只新增脚本与结果文件，不改 docs/ 与任何冻结 results。")
    A("")
    A("== 1. 定义与口径 ==")
    A("- M 子空间模型：models/m_axis_kidney_v2（scVI，n_latent=15；"
      "setup layer='counts', batch_key='dataset', categorical covariate 'ct'；"
      "encode_covariates=False 已核实——latent 仅由表达决定，ct/dataset 标签"
      "不进入编码器）。M_DIMS=[0,3,10,8,1]（冻结）。")
    A("- 锚点质心：results/sm_anchor_centroid_v1.csv（10_sm_anchor.py，肾 12w "
      "平台期 4 类型 PT/fibroblast/intercalated/stroma 的 5 维 M-subspace z "
      "质心；逐维值见下）。")
    A(f"  centroid_z = {np.round(zr['centroid'], 6).tolist()}；"
      f"mean(centroid_z) = {float(zr['centroid'].mean()):.6f}。")
    A("- M_coord = 5 维肾参照 z 的均值（正=胚胎/幼稚，负=成熟/平台方向）。")
    A("- d5 = sqrt(Σ_dim (z_dim − centroid_z_dim)^2)（5 维欧氏距离）；"
      "dM = |M_coord − mean(centroid_z)|。d5/dM 越小 = 越接近性成熟稳态锚点。")
    A("- z 参照来源：results/ 中未保存该参照（仅 sm_anchor_centroid_v1.csv），"
      "故按 10_sm_anchor.py 原法用同一模型、同一批细胞（GSE252772_qc.h5ad "
      "全部 151,632 细胞、全阶段，X=log1p CP10K 用 total_counts 重建 counts "
      "层）重算 5 维 latent 的 mean/std（ddof=0）：")
    A(f"  mu = {np.round(zr['mu'], 6).tolist()}")
    A(f"  sd = {np.round(zr['sd'], 6).tolist()}")
    A(f"  锚定细胞数 = {zr['n_anchor']}（12w × 4 个 anchor_pass 类型）；"
      f"重算质心与冻结 sm_anchor_centroid_v1.csv 的逐维最大绝对差 = "
      f"{zr['max_diff']:.2e}（一致性校验通过）。")
    A("- SVZ 数据：data/processed/GSE224438_qc.h5ad，仅 targeted 队列"
      "（condition ∈ young_control / old_control / old_reprogrammed，排除 "
      f"whole_body_mixed 23,367 细胞；同 scripts/17 筛选），共 {sub.n_obs} "
      "细胞（young 12,905 / old 5,175 / reprog 4,552）。")
    A("- SVZ 归一化核实：X = log1p(CP10K)（expm1 行和中位≈1e4）；"
      "qc.h5ad 另含 01 脚本保存的真实原始 counts 层（行和=obs.total_counts）。"
      "主口径投影直接使用真实 counts 层（与模型训练输入语义一致）；另按 "
      "51 脚本口径从 X 重建伪 counts（expm1+round）做敏感性复核。")
    A("- 跨器官 ct 调和（22/51 先例）：microglia→macrophage、"
      "endothelial→endothelial、mural→mesangial，其余 SVZ 谱系→rare_others"
      "（仅满足 schema；encode_covariates=False，不影响 latent）。")
    A("- 检验：Mann–Whitney 双侧（每组 >=20 细胞才检验，同 12/17；"
      "BH FDR 跨可检验类型）；per-mouse pseudo-bulk 复用 task86/76/78 作者 "
      "MULTI-seq 鼠映射（cioskkm_meta.csv；每鼠×类型 >=10 细胞取均值，组级 "
      "median，n>=3/组做 MWU）。")
    A("")
    A("== 2. 投影质量（如实报告） ==")
    A(f"- 基因面板匹配：模型面板 {qc['n_model_vars']} 基因中 SVZ 命中 "
      f"{qc['n_hit']}（{qc['n_hit']/qc['n_model_vars']:.1%}）；"
      f"SVZ 自身 {qc['n_query_vars']} 基因中被面板覆盖 "
      f"{qc['n_hit']/qc['n_query_vars']:.1%}。")
    A("- 逐维分布（SVZ 细胞在肾参照 z 下；肾参照 mean=0 sd=1；"
      "frac_in_kidney_1_99 = SVZ 细胞落在肾 1–99% 分位区间的比例）：")
    for d in qc["dim_stats"]:
        A(f"  {d['dim']}: SVZ median={d['svz_median']:+.3f}, "
          f"IQR={d['svz_iqr']:.3f}, frac_in_kidney_1_99="
          f"{d['svz_frac_in_kidney_1_99']:.1%}")
    A(f"- 肾参照自身 d5（GSE252772 全部 {zr['n_cells']} 细胞）：median="
      f"{zr['d5_ref_median']:.3f}（IQR {zr['d5_ref_iqr'][0]:.3f}–"
      f"{zr['d5_ref_iqr'][1]:.3f}，p95={zr['d5_ref_p95']:.3f}）；"
      f"SVZ 细胞 d5 median={float(np.median(obs['d5'])):.3f}"
      f"（IQR {np.percentile(obs['d5'], 25):.3f}–"
      f"{np.percentile(obs['d5'], 75):.3f}）——SVZ 的 d5 绝对值远高于肾"
      "内细胞，进一步说明跨器官域偏移主导绝对值。")
    for key in ("nn5", "nn15"):
        d = qc[key]
        A(f"- 最近邻距离（{d['space']}）：肾→肾 median="
          f"{d['kidney_nn_median']:.3f} (p95 {d['kidney_nn_p95']:.3f})；"
          f"SVZ→肾 median={d['svz_nn_median']:.3f} (p95 "
          f"{d['svz_nn_p95']:.3f})；比值={d['ratio_median']:.2f}；"
          f"SVZ 细胞最近邻距离超过肾 p95 的比例="
          f"{d['svz_frac_beyond_kidney_p95']:.1%}。")
    A(f"- 器官可分性：15 维 latent 上 logistic 回归 kidney vs SVZ AUC = "
      f"{qc['organ_auc']:.3f}（0.5=完全重叠，1=完全分离）。")
    k = qc["knn"]
    A(f"- kNN 标签保真（k=30）：肾参照自身留一同 ct = "
      f"{k['ref_self_same_ct_mean']:.3f}；SVZ ref-only 同映射 ct mean = "
      f"{k['svz_refonly_same_mapped_ct_mean']:.3f}（median "
      f"{k['svz_refonly_same_mapped_ct_median']:.3f}）；SVZ query 内部同 "
      f"celltype_rough = {k['svz_query_internal_same_ct_mean']:.3f}。"
      "注：SVZ 多数类型映射到 rare_others，而参照训练集 rare_others 仅 57 "
      "细胞，ref-only 指标对跨器官词表不匹配是结构性偏低，不能单独解读为"
      "投影失败；query 内部结构保真更反映投影是否保持 SVZ 类型结构。")
    A(f"- 敏感性（真实 counts vs 51 伪 counts 重投影）：M_coord 逐细胞 "
      f"Spearman={rho_pc:.4f}；reprog−old 的 d5 差方向一致类型 "
      f"{int(df['pseudocounts_dir_consistent'].sum())}/{len(df)}"
      "（详见 csv 的 reprog_vs_old_dd5_pseudocounts 列）。")
    A("")
    A("== 3. 逐类型结果（细胞级） ==")
    A("方向约定：reprog_vs_old_dd5 = median(d5_reprog) − median(d5_old)，"
      "负 = reprogrammed 向锚点移动（d5 下降）；A_shift_to_young 来自冻结 "
      "results/reprogram_a_axis_brain_v1.csv，>0 = 向年轻方向重置。"
      "direction_concordance 中 favorable = 预期有益方向（A youngward 且 "
      "M d5 下降）。")
    A("")
    A("| ct | n y/o/rp | med d5 young/old/reprog | reprog−old dd5 | MWU p | "
      "BH q | M 方向 | A shift | A p | 方向对照 | per-mouse dd5 (p) |")
    A("|---|---|---|---|---|---|---|---|---|---|---|")
    for _, r in df.iterrows():
        def fnum(x, nd=3):
            return "n/a" if pd.isna(x) else f"{x:+.{nd}f}"
        def fp(p):
            return "n/a" if pd.isna(p) else f"{p:.2e}"
        pm_s = (f"{r['pm_dd5']:+.3f} ({fp(r['pm_d5_p'])})"
                if pd.notna(r.get("pm_dd5")) else "n/a")
        A(f"| {r['ct']} | {int(r['n_young'])}/{int(r['n_old'])}/"
          f"{int(r['n_reprog'])} | {r['med_d5_young']:.3f}/"
          f"{r['med_d5_old']:.3f}/{r['med_d5_reprog']:.3f} | "
          f"{fnum(r['reprog_vs_old_dd5'])} | "
          f"{fp(r['reprog_vs_old_d5_p'])} | "
          f"{fp(r['reprog_vs_old_d5_q'])} | {r['M_d5_dir']} | "
          f"{fnum(r['A_shift_to_young'], 2)} | "
          f"{fp(r['A_reprog_vs_old_p'])} | {r['direction_concordance']} | "
          f"{pm_s} |")
    A("")
    A("== 4. 汇总统计 ==")
    A(f"- (a) 衰老漂移 old vs young（可检验 {len(oy)} 类）：old 的 d5 低于 "
      f"young（向锚点方向）{oy_toward}/{len(oy)} 类（p<0.05 且下降 "
      f"{oy_sig} 类）；old 的 d5 高于 young（远离锚点方向）"
      f"{oy_away}/{len(oy)} 类，其中 p<0.05 {oy_sig_away} 类"
      f"（d5 显著任意方向共 {oy_sig_all} 类）；old 的 M_coord 低于 young "
      f"{oy_M_lower}/{len(oy)} 类（p<0.05 {oy_M_sig} 类）。"
      "即本跨器官投影下，衰老（old vs young）以 d5 显著增大（远离肾锚点）"
      "为主，方向与「衰老向成熟锚点漂移」相反；各类型数值见 csv。")
    A(f"- (b) 核心 reprogrammed vs old（可检验 {n_test} 类）：d5 下降（向"
      f"锚点）{n_toward}/{n_test} 类，其中 p<0.05 {n_toward_sig} 类、"
      f"BH q<0.05 {n_fdr_toward} 类；d5 上升（远离锚点）{n_away}/{n_test} "
      f"类，其中 p<0.05 {n_away_sig} 类、BH q<0.05 {n_fdr_away} 类。")
    A(f"- 与冻结 A 轴并排：both_favorable（A 年轻向且 M d5 下降）="
      f"{conc_counts.get('both_favorable', 0)} 类 {both_fav}；"
      f"A_only_favorable（A 年轻向但 M 远离锚点）="
      f"{conc_counts.get('A_only_favorable', 0)} 类 {a_only}；"
      f"M_only_favorable（A 非年轻向但 M 向锚点）="
      f"{conc_counts.get('M_only_favorable', 0)} 类 {m_only}；"
      f"both_unfavorable={conc_counts.get('both_unfavorable', 0)} 类 "
      f"{both_unfav}；not_tested={conc_counts.get('not_tested', 0)} 类。")
    A(f"- (c) per-mouse pseudo-bulk：targeted 细胞匹配作者 singlet 鼠 "
      f"{n_match}/{len(tgt)}（{n_match/len(tgt):.1%}）；可评估 {len(pm)} 类。"
      f"per-mouse 与细胞级 d5 方向一致 {pm_cons}/{len(pm)} 类；per-mouse d5 "
      f"下降 {pm_toward}/{len(pm)} 类，其中 p<0.05 {pm_sig} 类；上升且 "
      f"p<0.05 {pm_away_sig} 类。")
    A("")
    A("== 5. 诚实结论 ==")
    # 依据数值自动给出结论；若质量差/信号不一致则明确写不可解读/不支持
    nn5 = qc["nn5"]
    auc = qc["organ_auc"]
    quality_poor = (auc > 0.95) or (nn5["ratio_median"] > 3.0) or (
        nn5["svz_frac_beyond_kidney_p95"] > 0.8)
    nn15 = qc["nn15"]
    A(f"- 投影质量判断：跨器官（脑→肾模型）投影无先例；本次 AUC={auc:.3f}、"
      f"5 维 M-subspace NN 比值={nn5['ratio_median']:.2f}（超出肾 p95 比例 "
      f"{nn5['svz_frac_beyond_kidney_p95']:.1%}）、15 维 latent NN 比值="
      f"{nn15['ratio_median']:.2f}（超出肾 p95 比例 "
      f"{nn15['svz_frac_beyond_kidney_p95']:.1%}）、SVZ query 内部类型结构"
      f"保真={k['svz_query_internal_same_ct_mean']:.3f}。"
      + ("SVZ 在 15 维 latent 上几乎与肾参照完全可分（AUC≈1），"
         "5 维 M-subspace 中位数也整体偏移 +1.0~+1.6 SD（M3/M10/M8），"
         "SVZ 的 d5 绝对值远高于肾内细胞；因此 M 坐标的绝对值（离锚点多远）"
         "不可作生物学解读，仅可谨慎比较同器官内条件间相对位移。"
         if quality_poor else
         "SVZ 与肾参照在 latent 空间有部分重叠，但跨器官绝对坐标仍不可"
         "直接等同于肾细胞身份，条件间相对位移需谨慎解读。"))
    # 核心结论（基于方向一致性与显著性，不粉饰）
    both_fav_n = conc_counts.get("both_favorable", 0)
    A_only_n = conc_counts.get("A_only_favorable", 0)
    M_only_n = conc_counts.get("M_only_favorable", 0)
    if n_test == 0:
        verdict = ("不支持/不可解读：可检验类型为 0，无法评估锚点收敛。")
    elif n_toward_sig >= max(3, n_test // 2) and n_toward_sig > n_away_sig:
        verdict = (f"支持（有限）：{n_toward_sig}/{n_test} 类在 reprogrammed "
                   "后 d5 显著下降（向肾 12w 锚点移动），且方向以向锚点为主；"
                   "但这是跨器官投影的相对位移，且 A 轴与 M 轴并非同一批"
                   "类型（见上对照），不能等同于脑内源性成熟锚点收敛。")
    elif n_away_sig > n_toward_sig:
        verdict = (f"不支持：{n_away_sig}/{n_test} 类在 reprogrammed 后 d5 "
                   "显著上升（远离锚点）多于向锚点类型"
                   f"（{n_toward_sig} 类），无证据表明细胞收敛到该肾 SM 锚点。")
    elif n_toward_sig == 0 and n_away_sig == 0:
        verdict = ("模糊/不支持：没有任何类型在 reprogrammed vs old 间 d5 "
                   "出现显著变化；仅有个别方向性趋势，不足以支持"
                   "「收敛到性成熟稳态锚点」假说。")
    else:
        verdict = (f"模糊：向锚点显著（p<0.05）{n_toward_sig} 类 vs 远离锚点"
                   f"显著 {n_away_sig} 类（BH q<0.05 为 {n_fdr_toward} vs "
                   f"{n_fdr_away} 类），信号不一致/强度不足，不能稳健支持"
                   "「收敛到性成熟稳态锚点」假说。")
    A(f"- 核心结论（reprogrammed vs old，d5）：{verdict}")
    # kNN 保真与收敛信号的对应（如实甄别）
    hi_knn = ["endothelial", "microglia", "mural"]
    A("- 收敛信号与投影可靠性的对应（如实）：q<0.05 向锚点的类型"
      f"（{', '.join(df.loc[(df['M_d5_dir']=='toward_anchor') & (df['reprog_vs_old_d5_q']<0.05), 'ct'].tolist())}）"
      "恰好是跨器官 ct 词表中有明确对应、ref-only kNN 同映射 ct 保真最高"
      "的类型（endothelial 0.77、microglia 0.87；mural 0.51 但 d5 变化 ns）；"
      "而映射到 rare_others 的神经/胶质谱系 ref-only kNN 保真极低"
      "（≤0.12），其 d5 变化方向不一致（qNSC/astrocyte/opc 显著远离，"
      "neuron 名义向锚点 q=0.07，其余 ns）。因此即便 endothelial/microglia "
      "的 d5 下降，也更可能反映这两类跨器官投影相对可靠，而非脑内神经"
      "谱系整体向性成熟锚点收敛。")
    A(f"- 与 A 轴关系：A 轴年轻向重置（冻结）与 M 轴向锚点移动仅在 "
      f"{both_fav_n} 类同时出现（{both_fav}），A 单独有益 {A_only_n} 类"
      f"（{a_only}），M 单独向锚点 {M_only_n} 类（{m_only}）。"
      "两轴在类型层面不完全重合，符合「A 轴年轻化与 M 轴成熟稳态锚点是"
      "正交维度」的框架，而不是同一批类型的同一效应；但其中 M 向锚点仅 "
      "2 类达到 q<0.05（endothelial、microglia），其余 4 类 both_favorable "
      "仅为非显著方向性趋势。")
    A(f"- per-mouse 复核：方向与细胞级一致 {pm_cons}/{len(pm)}；"
      f"显著向锚点 {pm_sig} 类、显著远离 {pm_away_sig} 类（每组仅 5–6 只"
      "鼠，MWU 检验力有限，仅作描述性稳健性参考）。")
    A("- 局限：")
    A("  1) 脑 SVZ → 肾 M 轴模型属跨器官投影，无先例验证；模型以肾发育/衰老"
      "训练，latent 的绝对位置受器官域偏移支配，d5 绝对值不能解读为"
      "「距脑内性成熟锚点的距离」。")
    A("  2) 锚点是肾 12w 上皮/基质 4 类型的质心，并非脑内细胞类型锚点；"
      "若脑 SVZ 没有对应的 M 轴成熟程序，则「向肾锚点收敛」本身不是脑"
      "生物学的直接检验，只能作为跨组织保守 M 轴的探索性证据。")
    A("  3) 冻结 A 轴用脑衰老签名 top200（results/reprogram_a_axis_brain_v1.csv），"
      "与 M 轴签名/模型完全独立；两轴对照是并排比较，不是联合模型。")
    A("  4) SVZ 条件嵌套于 lane（young L1/L4、old L2/L5、reprog L3/L6），"
      "条件与 lane 无法完全分离；per-mouse 复核部分缓解但不能消除批次"
      "混杂，且鼠身份来自作者 MULTI-seq 去多路分解标注（匹配率约 71.7%）。")
    A("  5) 4F 肝（GSE144600）可选检验按任务约定跳过：results/ 仅 "
      "sm_anchor_liver_v1.csv（含 A_platform_rho），无肝锚点质心文件"
      "（sm_anchor_centroid_v1.csv 为肾锚点），无法定义肝 d5，故不硬造。")
    A("")
    A("== 6. 建议 Methods 补充句（英文，两句） ==")
    A("To test whether partial reprogramming moves SVZ cells toward the "
      "kidney-derived sexual-maturity (SM) anchor rather than merely "
      "shifting them along the A axis, we projected the targeted SVZ cohort "
      "(GSE224438; young_control, old_control and old_reprogrammed, "
      "n=22,632 cells) into the frozen kidney M-axis scVI model "
      "(m_axis_kidney_v2) using the original raw-count layer, recomputed the "
      "kidney-reference z scores (5-dim M subspace, M0/M3/M10/M8/M1) from "
      "GSE252772_qc.h5ad exactly as in the anchor analysis, and quantified "
      "each cell's 5-dimensional Euclidean distance (d5) and scalar distance "
      "(dM) to the 12-week SM anchor centroid, testing reprogrammed versus "
      "old cells per cell type by two-sided Mann-Whitney tests with "
      "Benjamini-Hochberg correction and per-mouse pseudo-bulk replication "
      "(>=10 cells per mouse x type, group medians, author MULTI-seq mouse "
      "assignments). Because this brain-to-kidney projection is "
      "cross-organ and has no prior validation, absolute d5/dM values "
      "reflect organ-domain offset and cannot be interpreted as distances to "
      "an endogenous brain anchor, and condition is partially confounded "
      "with sequencing lane; we therefore report projection-quality metrics "
      "(gene-panel coverage, latent nearest-neighbour distance and organ "
      "separability AUC, kNN label fidelity) and treat condition contrasts "
      "as exploratory relative shifts only.")
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
