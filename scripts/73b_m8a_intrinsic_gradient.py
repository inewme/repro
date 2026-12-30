"""73b（M8-1）：平台期验证不依赖 scArches——用各器官自身发育梯度重算
liver/heart 的平台期判据（slope ratio 与 normalized inflection），与 scArches
投影版逐类型对照。

审稿意见 M8(1)：心脏与肝脏的 M 坐标平台期是用肾脏协变量词表 + scArches 投影
测的；要求以各组织自身的发育信号（不经肾脏 M-subspace）独立估计发育速率，
验证平台期结论不依赖肾脏投影。

设计（口径对齐原方法，只换梯度来源）：
  - liver（22 脚本口径）：同一 QC / marker argmax 粗类型 / metadata timepoint
    join / (stage, ct_rough) CAP=8000 rng(0) 下采样细胞集；平台期判据公式逐位
    同 22（sl_dev = D1→D21(3w) 斜率，sl_plat = 3w→D56 斜率，ratio = |plat|/|dev|，
    plateau = ratio < 0.5）。仅把坐标从"scArches 投影 M-subspace 均值"换成
    "器官自身梯度得分"：
      per-organ 线性回归——发育样本内逐基因 z-score 后对
      [stage_w + 粗类型哑变量 + 截距] 回归，取 stage 系数 |beta| top200 基因
      （组合主要随发育时间变化、且非组成驱动的基因），梯度得分 =
      beta 加权 z-score 均值（全稀疏实现，不 densify）。
  - heart（51 脚本口径）：发育段 = GSE122706 P1/P4/P7/P14 伪 bulk（逐位同 51，
    另计逐基因检出率）；梯度基因 = 伪 bulk log1p CPM 对胚龄 Spearman |rho|=1.0
    （4 点完全单调）且检出率≥20%（≥1 stage）的基因，按 |log2FC(P14/P1)| 取
    top200，权重 = rho 符号；得分 = 按数据集内逐基因 z-score 的符号加权均值
    （dev 伪 bulk 与 TMS 心 10x/SS2 各自 z-score，吸收平台差异）。成年段斜率
    判据逐位同 51（每 ct×年龄 ≥100 细胞、≥3 年龄组、linregress 月斜率；
    dev 月率 = 日斜率×30/13；ratio = |成年月斜率|/|dev 月率|）。
  - normalized inflection（两版梯度都算，liver 5 点轨迹）：最早的时刻 t* 使
    t*→D56 的前向斜率首次低于 0.5×|sl_dev|；归一化 = t*/8w。heart 发育段仅
    4 个快速点，平台起点在 P14 之外，inflection 在窗内不可估（如实报告），
    平台判定沿用 ratio 判据。
  - scArches 对照列：liver 用 22 冻结表（results/gse171993_liver_mcoord.csv）
    + 73 脚本输出的逐 (ct, stage) 中位 Mmean（results/m8_projection_stage_medians.csv，
    用于 scArches 侧 inflection）；heart 用 51 冻结表（results/heart_sm_anchor_v1.csv）。

输出:
  results/m8_intrinsic_gradient_liver.csv
  results/m8_intrinsic_gradient_heart.csv
  results/m8_intrinsic_vs_scarches_comparison.csv（逐类型两版对照 + plateau 一致性）
"""
from __future__ import annotations

import gc
import gzip
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import linregress, spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"

# ---------- liver：22 口径复刻 ----------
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
TOP_G = 200          # 梯度基因数（肝回归 / 心单调集各 top200）
MIN_DET = 0.10       # 肝梯度基因最低检出率
SD_STABLE = 0.25
SLOPE_RATIO_MAX = 0.5

# ---------- heart：51 口径复刻 ----------
HEART_10X = rf"{DIR}\data\raw\TMS\TMS_Heart_10x.h5ad"
HEART_SS2 = rf"{DIR}\data\raw\TMS\TMS_Heart_SS2.h5ad"
DEV_RAW = rf"{DIR}\data\raw\GSE122706"
ADULT_AGES = [3.0, 18.0, 21.0, 24.0, 30.0]
SS2_AGES = [3.0, 18.0, 24.0]
AGE_NUM = {"1m": 1.0, "3m": 3.0, "18m": 18.0, "21m": 21.0, "24m": 24.0,
           "30m": 30.0}
MIN_CELLS_CT_AGE = 100
MIN_AGE_GROUPS = 3
DEV_DET = 0.20       # 心梯度基因最低检出率（≥1 stage 的 barcode 占比）


def load_liver() -> ad.AnnData:
    """与 73/22 逐位一致：QC→log1p→marker argmax→stage join→下采样。"""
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
    rng = np.random.default_rng(0)
    keep_idx = []
    for (st, ct), grp in a.obs.groupby(["stage", "ct_rough"], observed=True):
        take = grp.index.to_numpy() if len(grp) <= CAP_LIVER else rng.choice(
            grp.index.to_numpy(), CAP_LIVER, replace=False)
        keep_idx.append(take)
    a = a[pd.Index(np.concatenate(keep_idx))].copy()
    a.obs["ct_rough_s"] = a.obs["ct_rough"].astype(str)
    a.obs["stage_w"] = a.obs["stage"].astype(str).map(STAGE_W).astype(float)
    print(f"liver 下采样集（22 口径复刻）: {a.shape}")
    return a


def liver_intrinsic_gradient(a: ad.AnnData):
    """per-organ 线性回归梯度：逐基因 z-score ~ [stage_w + ct 哑变量 + 截距]。

    全稀疏实现：beta_stage = [(C'C)^-1 C'Yz] 的 stage 行；Yz = (Y-μ)/σ 按列
    标准化（稀疏列统计，不 densify）。
    返回 (score 数组, 梯度基因 DataFrame)。
    """
    Y = a.X
    if not sp.issparse(Y):
        Y = sp.csr_matrix(Y)
    Y = Y.tocsr().astype(np.float64)
    n = Y.shape[0]
    det = np.asarray((Y > 0).mean(axis=0)).ravel()
    mu = np.asarray(Y.mean(axis=0)).ravel()
    e2 = np.asarray(Y.multiply(Y).mean(axis=0)).ravel()
    sd = np.sqrt(np.maximum(e2 - mu ** 2, 1e-12))
    ok = det >= MIN_DET
    print(f"肝梯度候选基因（检出率≥{MIN_DET:.0%}）: {int(ok.sum())}")

    ct = a.obs["ct_rough_s"].to_numpy()
    D = pd.get_dummies(ct, drop_first=True, dtype=float).to_numpy()
    C = np.hstack([a.obs["stage_w"].to_numpy(dtype=float)[:, None], D,
                   np.ones((n, 1))])
    # C'Yz = (C'Y − (C'1)·μᵀ) / σᵀ （stage 列位于第 0 列）
    CtYz = ((C.T @ Y) - C.sum(axis=0)[:, None] * mu[None, :]) / sd[None, :]
    A = np.linalg.pinv(C.T @ C)
    beta_stage = (A @ CtYz)[0]            # (G,) stage 系数
    idx_ok = np.where(ok)[0]
    order = idx_ok[np.argsort(-np.abs(beta_stage[idx_ok]), kind="stable")[:TOP_G]]
    w = beta_stage[order]
    w = w / np.linalg.norm(w)
    # score = Σ_g w_g (y_ig − μ_g)/σ_g = Y @ (w/σ) − Σ w·μ/σ
    score = np.asarray(Y[:, order] @ (w / sd[order])).ravel() \
        - float(np.sum(w * mu[order] / sd[order]))
    genes = pd.DataFrame({
        "gene": a.var_names[order].astype(str),
        "beta_stage": beta_stage[order],
        "detection_frac": det[order],
    })
    print(f"肝梯度 top{TOP_G} 基因 beta 范围: "
          f"[{beta_stage[order].min():.3f}, {beta_stage[order].max():.3f}]")
    return score, genes


def slope_liver(y_med: np.ndarray, x: np.ndarray) -> tuple[float, float, float]:
    """22 脚本斜率公式逐位复刻（x 按 stage_w 升序）。"""
    i3 = np.searchsorted(x, 3.0)
    sl_dev = (y_med[i3] - y_med[0]) / (3.0 - x[0])
    sl_plat = (y_med[-1] - y_med[i3]) / (x[-1] - 3.0)
    return float(sl_dev), float(sl_plat), abs(sl_plat) / (abs(sl_dev) + 1e-9)


def inflection_liver(y_med: np.ndarray, x: np.ndarray,
                     sl_dev: float) -> tuple[float, float]:
    """最早 t*：t*→末点前向斜率首次 <0.5×|sl_dev|；归一化 t*/末点。"""
    if abs(sl_dev) < 1e-12:
        return float("nan"), float("nan")
    for k in range(1, len(x) - 1):
        f = (y_med[-1] - y_med[k]) / (x[-1] - x[k])
        if abs(f) < 0.5 * abs(sl_dev):
            return float(x[k]), float(x[k] / x[-1])
    return float("nan"), float("nan")


def liver_table(score: np.ndarray, a: ad.AnnData) -> pd.DataFrame:
    obs = a.obs
    rows = []
    df_tmp = pd.DataFrame({"ct_rough": obs["ct_rough_s"].to_numpy(),
                           "sw": obs["stage_w"].to_numpy(),
                           "s": score})
    for ct_rough, grp in df_tmp.groupby("ct_rough", observed=True):
        ct_mapped = CT_MAP_LIVER[ct_rough]
        g = grp.dropna(subset=["sw"]).sort_values("sw")
        med = g.groupby("sw")["s"].median()
        n = g.groupby("sw")["s"].size()
        if len(med) < 3:
            continue
        x = med.index.to_numpy(dtype=float)
        y = med.to_numpy()
        sl_dev, sl_plat, ratio = slope_liver(y, x)
        t_inf, t_norm = inflection_liver(y, x, sl_dev)
        # D56 窗内 SD（判据第三条，同 22，仅记录）
        w8 = g[np.isclose(g["sw"], 8.0)]["s"].to_numpy()
        sd8 = float(np.std(w8, ddof=1)) if len(w8) > 20 else np.nan
        rows.append({"ct": ct_mapped, "ct_rough": ct_rough,
                     "n_cells": len(g),
                     "S_P1": round(y[0], 3),
                     "S_3w": round(y[int(np.searchsorted(x, 3.0))], 3),
                     "S_P56": round(y[-1], 3),
                     "slope_dev": round(sl_dev, 4),
                     "slope_plat": round(sl_plat, 4),
                     "slope_ratio": round(ratio, 3),
                     "inflection_week": t_inf,
                     "inflection_norm": t_norm,
                     "S_P56_sd": round(sd8, 3), "n_P56": int(n.get(8.0, 0)),
                     "plateau_ok": bool(ratio < SLOPE_RATIO_MAX),
                     "stable_ok": bool(sd8 < SD_STABLE)})
    df = pd.DataFrame(rows)
    df["sm_anchor_ok"] = df["plateau_ok"] & df["stable_ok"]
    return df


# ---------- heart ----------
def load_dev_bulk_detail() -> tuple[pd.DataFrame, pd.DataFrame]:
    """51 口径伪 bulk + 逐基因检出率（barcode 计数>0 占比，按 stage）。"""
    th = ad.read_h5ad(HEART_10X, backed="r")
    ens2sym = pd.Series(th.var["feature_name"].astype(str).values,
                        index=th.var_names.astype(str))
    th.file.close()
    files = sorted(f for f in os.listdir(DEV_RAW)
                   if f.endswith("genematrix.csv.gz"))
    sums, dets, ns = {}, {}, {}
    for fp in files:
        day = re.search(r"_P(\d+)_", fp).group(1)
        with gzip.open(os.path.join(DEV_RAW, fp), "rt") as f:
            df = pd.read_csv(f, index_col=0)   # 行=barcodes, 列=ENSEMBL
        tot = df.sum(axis=0)
        det = (df > 0).mean(axis=0)
        tot.index = [ens2sym.get(e.split(".")[0]) for e in tot.index]
        det.index = tot.index
        keep = tot.index.notna()
        tot = tot[keep]
        det = det[keep]
        sums[f"P{day}"] = tot.groupby(level=0).sum()
        dets[f"P{day}"] = det.groupby(level=0).mean()
        ns[f"P{day}"] = df.shape[0]
        print(f"{fp}: {df.shape[0]} barcodes → {len(sums[f'P{day}'])} 基因")
        del df
        gc.collect()
    mat = pd.DataFrame(sums).T.fillna(0)
    mat.index.name = "sample"
    mat["stage"] = [s[1:] for s in mat.index]
    det_df = pd.DataFrame(dets)
    return mat, det_df


def heart_intrinsic_gradient(mat: pd.DataFrame,
                             det_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """心自身单调发育梯度：|Spearman(4 点)|=1 且检出率≥20%，|log2FC| top200。

    仅做基因选择与权重（符号），不做内部 z-score——dev 与成年段得分统一用
    TMS 10x 成年细胞的逐基因 SD 作为公共尺度（见 module_score_common_scale），
    保证 dev 月率与成年月率同尺度、ratio 尺度无关。
    """
    stages = [c for c in mat.columns if c != "stage"]
    day = mat["stage"].astype(int).to_numpy().astype(float)
    cpm = mat[stages].div(mat[stages].sum(axis=1), axis=0) * 1e6
    logY = np.log1p(cpm.to_numpy(dtype=float))       # 4 × G
    common = [g for g in stages if g in set(det_df.index)]
    pos = [stages.index(g) for g in common]
    det = det_df.loc[common].max(axis=1).to_numpy()
    rho = np.array([spearmanr(logY[:, j], day).statistic for j in pos])
    lfc = logY[:, pos][3] - logY[:, pos][0]          # P14 vs P1（log1p CPM 差）
    cand = (det >= DEV_DET) & (np.abs(rho) >= 1.0 - 1e-9)
    idx = np.where(cand)[0]
    order = idx[np.argsort(-np.abs(lfc[idx]), kind="stable")[:TOP_G]]
    genes = pd.DataFrame({
        "gene": [common[j] for j in order],
        "spearman_day": rho[order],
        "log2fc_P14_vs_P1": lfc[order],
        "max_detection_frac": det[order],
    })
    w = np.sign(rho[order])
    print(f"心单调候选基因（|rho|=1 且检出≥{DEV_DET:.0%}）: {int(cand.sum())}"
          f" → top{TOP_G}（{int((w > 0).sum())} up / {int((w < 0).sum())} down）")
    info = {"common_genes": common, "pos": pos, "order": order, "w": w,
            "day": day, "stages": stages,
            "logY_sel": logY[:, pos][:, order]}   # 4 × 200 伪 bulk 值
    return genes, info


def load_heart_10x():
    a = ad.read_h5ad(HEART_10X)
    a.var_names = a.var["feature_name"].astype(str).values
    a.var_names_make_unique()
    a.obs["age_num"] = a.obs["age"].astype(str).map(AGE_NUM).astype(float)
    a = a[a.obs["age_num"].isin(ADULT_AGES)].copy()
    a.obs["ct"] = (a.obs["cell_type"].astype(str).map(CT_MAP_HEART)
                   .fillna("rare_others"))
    print(f"heart 10x 成年段: {a.shape}")
    return a


def load_heart_ss2():
    b = ad.read_h5ad(HEART_SS2)
    b.var_names = b.var["feature_name"].astype(str).values
    b.var_names_make_unique()
    b.obs["age_num"] = b.obs["age"].astype(str).map(AGE_NUM).astype(float)
    b = b[b.obs["age_num"].isin(SS2_AGES)].copy()
    b.obs["ct"] = (b.obs["free_annotation"].astype(str).map(CT_MAP_HEART)
                   .fillna("rare_others"))
    print(f"heart SS2: {b.shape}")
    return b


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


def sparse_score_given_scale(a: ad.AnnData, genes: list[str],
                             w: np.ndarray, invar: np.ndarray,
                             mu: np.ndarray, sd: np.ndarray) -> np.ndarray:
    """公共尺度模块分（稀疏）：score = Y @ (w/σ) − Σ w·μ/σ。"""
    Y = a.X
    if not sp.issparse(Y):
        Y = sp.csr_matrix(Y)
    Y = Y.tocsr().astype(np.float64)
    var_idx = pd.Index(a.var_names.astype(str))
    cols = var_idx.get_indexer([g for g, k in zip(genes, invar) if k])
    ww = w[invar]
    sub = Y[:, cols]
    score = np.asarray(sub @ (ww / sd)).ravel() \
        - float(np.sum(ww * mu / sd))
    return score


def common_scale_from_cells(a: ad.AnnData, genes: list[str]):
    """TMS 10x 成年细胞的逐基因 μ/SD（公共尺度，dev/10x/SS2 全部用它，
    保证 dev 月率与成年月率同尺度、ratio 尺度无关；μ 偏移不影响斜率）。"""
    Y = a.X
    if not sp.issparse(Y):
        Y = sp.csr_matrix(Y)
    Y = Y.tocsr().astype(np.float64)
    var_idx = pd.Index(a.var_names.astype(str))
    invar = np.array([g in var_idx for g in genes])
    cols = var_idx.get_indexer([g for g, k in zip(genes, invar) if k])
    sub = Y[:, cols]
    mu = np.asarray(sub.mean(axis=0)).ravel()
    e2 = np.asarray(sub.multiply(sub).mean(axis=0)).ravel()
    sd = np.sqrt(np.maximum(e2 - mu ** 2, 1e-12))
    return invar, mu, sd


def dev_score_cells(genes: list[str], w: np.ndarray, invar: np.ndarray,
                    mu: np.ndarray, sd: np.ndarray) -> pd.DataFrame:
    """GSE122706 发育段按 barcode 级计分（51 修订注记：genematrix 实为
    单细胞计数矩阵），逐 stage 取中位——与成年段同一公共尺度（TMS 10x
    成年细胞 SD），organ 级 4 点轨迹（发育段无细胞类型注释，镜像 51 口径）。
    ENSEMBL→symbol 映射同 load_dev_bulk_detail（TMS 心 10x var 对应表），
    同 symbol 多列（同基因不同 version）按列求和（同 51 伪 bulk 聚合）。"""
    th = ad.read_h5ad(HEART_10X, backed="r")
    ens2sym = pd.Series(th.var["feature_name"].astype(str).values,
                        index=th.var_names.astype(str))
    th.file.close()
    sym2ens = {}
    for ens, sym in ens2sym.items():
        if sym is not None and not pd.isna(sym):
            sym2ens.setdefault(sym, []).append(ens.split(".")[0])
    ww = w[invar]
    const = float(np.sum(ww * mu / sd))
    cols_sel = [g for g, k in zip(genes, invar) if k]
    files = sorted(f for f in os.listdir(DEV_RAW)
                   if f.endswith("genematrix.csv.gz"))
    rows = []
    for fp in files:
        day = int(re.search(r"_P(\d+)_", fp).group(1))
        with gzip.open(os.path.join(DEV_RAW, fp), "rt") as f:
            df = pd.read_csv(f, index_col=0)
        df.columns = [c.split(".")[0] for c in df.columns]
        col_sets, w_use, sd_use = [], [], []
        for g, ww_g, sd_g in zip(cols_sel, ww, sd):
            ens = [e for e in sym2ens.get(g, []) if e in df.columns]
            if not ens:
                continue
            col_sets.append(df[ens].sum(axis=1).to_numpy(dtype=float))
            w_use.append(ww_g)
            sd_use.append(sd_g)
        rowsum = df.sum(axis=1).to_numpy(dtype=float)
        sub = np.stack(col_sets, axis=1) if col_sets else np.zeros((len(df), 0))
        lcpm = np.log1p(sub / np.maximum(rowsum, 1.0)[:, None] * 1e6)
        score = lcpm @ (np.array(w_use) / np.array(sd_use)) - const
        rows.append({"stage": f"P{day}", "day": float(day),
                     "median_score": float(np.median(score)),
                     "n_barcodes": len(df),
                     "n_genes_used": len(col_sets)})
        print(f"{fp}: {len(df)} barcodes → median score "
              f"{np.median(score):.3f}（{len(col_sets)}/{len(cols_sel)} 基因）")
        del df, sub, lcpm
        gc.collect()
    return pd.DataFrame(rows)


def adult_slope_scores(obs: pd.DataFrame, ages: list[float]) -> pd.DataFrame:
    """51 脚本 adult_slope 逐位复刻（score 已在 obs['score']）。"""
    rows = []
    for ct, grp0 in obs.groupby("ct", observed=True):
        pts = []
        for g in ages:
            grp = grp0[grp0["age_num"] == g]
            if len(grp) >= MIN_CELLS_CT_AGE:
                pts.append((g, grp["score"].median()))
        if len(pts) < MIN_AGE_GROUPS:
            rows.append({"ct": ct, "slope_month": np.nan, "n_groups": len(pts),
                         "n_cells": len(grp0)})
            continue
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        lr = linregress(xs, ys)
        rows.append({"ct": ct, "slope_month": lr.slope, "n_groups": len(pts),
                     "n_cells": len(grp0)})
    return pd.DataFrame(rows)


def main():
    # ================= liver =================
    lv = load_liver()
    score_lv, genes_lv = liver_intrinsic_gradient(lv)
    # z-score（器官内发育细胞分布，SD 判据列可读化；斜率/比值不变）
    score_lv = (score_lv - score_lv.mean()) / score_lv.std()
    lv.obs["score"] = score_lv
    tbl_lv = liver_table(score_lv, lv)
    tbl_lv.to_csv(rf"{RES}\m8_intrinsic_gradient_liver.csv", index=False)
    genes_lv.to_csv(rf"{RES}\m8_intrinsic_gradient_liver_genes.csv", index=False)
    print("\n=== liver 器官自身梯度（22 口径判据）===")
    print(tbl_lv.to_string(index=False))

    # scArches 对照：22 冻结表 + 73 输出的逐 stage 中位 Mmean
    pub = pd.read_csv(rf"{RES}\gse171993_liver_mcoord.csv")
    med = pd.read_csv(rf"{RES}\m8_projection_stage_medians.csv")
    med_lv = med[(med["organ"] == "liver") & (med["dataset"] == "GSE171993")]

    comp_rows = []
    for ct in sorted(set(tbl_lv["ct"]) & set(pub["ct"])):
        r_int = tbl_lv[tbl_lv["ct"] == ct].iloc[0]
        r_sca = pub[pub["ct"] == ct].iloc[0]
        # scArches 侧 5 点轨迹（73 输出）→ 同一 inflection 定义
        gm = med_lv[med_lv["ct"] == ct].sort_values("stage")
        x = gm["stage"].to_numpy(dtype=float)
        y = gm["median_M"].to_numpy()
        if len(x) >= 4:
            sl_dev_s = (y[np.searchsorted(x, 3.0)] - y[0]) / (3.0 - x[0])
            t_inf_s, t_norm_s = inflection_liver(y, x, sl_dev_s)
        else:
            t_inf_s, t_norm_s = float("nan"), float("nan")
        comp_rows.append({
            "organ": "liver", "ct": ct,
            "slope_ratio_scarches": r_sca["slope_ratio"],
            "slope_ratio_intrinsic": r_int["slope_ratio"],
            "abs_diff_ratio": round(abs(r_sca["slope_ratio"]
                                        - r_int["slope_ratio"]), 3),
            "plateau_scarches": bool(r_sca["plateau_ok"]),
            "plateau_intrinsic": bool(r_int["plateau_ok"]),
            "plateau_agree": bool(r_sca["plateau_ok"]) == bool(r_int["plateau_ok"]),
            "inflection_norm_scarches": round(t_norm_s, 3)
            if np.isfinite(t_norm_s) else None,
            "inflection_norm_intrinsic": round(r_int["inflection_norm"], 3)
            if np.isfinite(r_int["inflection_norm"]) else None,
        })
    comp_liver = pd.DataFrame(comp_rows)

    # organ-level（合并全部细胞的中位轨迹）
    obs = lv.obs
    organ_med = (pd.DataFrame({"sw": obs["stage_w"].to_numpy(),
                               "s": score_lv})
                 .groupby("sw")["s"].median().sort_index())
    xo = organ_med.index.to_numpy(dtype=float)
    yo = organ_med.to_numpy()
    sl_d, sl_p, ratio_o = slope_liver(yo, xo)
    t_i, t_n = inflection_liver(yo, xo, sl_d)
    comp_liver.loc[len(comp_liver)] = {
        "organ": "liver", "ct": "_organ_pooled",
        "slope_ratio_scarches": np.nan,
        "slope_ratio_intrinsic": round(ratio_o, 3),
        "abs_diff_ratio": np.nan,
        "plateau_scarches": None, "plateau_intrinsic": bool(ratio_o < 0.5),
        "plateau_agree": None,
        "inflection_norm_scarches": None,
        "inflection_norm_intrinsic": round(t_n, 3) if np.isfinite(t_n) else None,
    }
    print("\n=== liver 两版梯度对照 ===")
    print(comp_liver.to_string(index=False))

    del lv
    gc.collect()

    # ================= heart =================
    mat, det_df = load_dev_bulk_detail()
    genes_h, gh = heart_intrinsic_gradient(mat, det_df)
    genes_h.to_csv(rf"{RES}\m8_intrinsic_gradient_heart_genes.csv", index=False)
    gene_list = genes_h["gene"].tolist()
    w = gh["w"]
    day = gh["day"]

    # 公共尺度：TMS 10x 成年细胞的逐基因 SD（dev 与成年段同尺度）
    h10 = load_heart_10x()
    invar, mu_ref, sd_ref = common_scale_from_cells(h10, gene_list)
    # dev 伪 bulk 得分：同一 σ 尺度；barcode 级计分后逐 stage 取中位
    dev_tab = dev_score_cells(gene_list, w, invar, mu_ref, sd_ref)
    dev_tab.to_csv(rf"{RES}\m8_intrinsic_gradient_heart_dev_scores.csv",
                   index=False)
    lr_dev = linregress(dev_tab["day"], dev_tab["median_score"])
    dev_month_rate = lr_dev.slope * 30 / 13     # 51 脚本换算逐位一致
    print(f"心自身梯度 dev(器官级): slope/day={lr_dev.slope:.4f}, "
          f"月率(51换算)={dev_month_rate:.4f}")

    h10.obs["score"] = sparse_score_given_scale(h10, gene_list, w,
                                                invar, mu_ref, sd_ref)
    obs10 = h10.obs[["ct", "age_num", "score"]].copy()
    del h10
    gc.collect()
    ss2 = load_heart_ss2()
    ss2.obs["score"] = sparse_score_given_scale(ss2, gene_list, w,
                                                invar, mu_ref, sd_ref)
    obsSS2 = ss2.obs[["ct", "age_num", "score"]].copy()
    del ss2
    gc.collect()

    slope10 = adult_slope_scores(obs10, ADULT_AGES)
    slopeSS2 = adult_slope_scores(obsSS2, SS2_AGES)
    slope10["dataset"] = "heart_10x"
    slopeSS2["dataset"] = "heart_SS2"
    res_h = pd.concat([slope10, slopeSS2], ignore_index=True)
    res_h["dev_month_rate"] = dev_month_rate
    res_h["ratio"] = (res_h["slope_month"].abs()
                      / max(abs(dev_month_rate), 1e-12))
    res_h["plateau"] = res_h["ratio"] < 0.5
    res_h.to_csv(rf"{RES}\m8_intrinsic_gradient_heart.csv", index=False)
    print("\n=== heart 器官自身梯度（51 口径判据）===")
    print(res_h.to_string(index=False))

    # scArches 对照（51 冻结表）
    pub_h = pd.read_csv(rf"{RES}\heart_sm_anchor_v1.csv")
    comp_rows = []
    for _, r_i in res_h.iterrows():
        r_s = pub_h[(pub_h["ct"] == r_i["ct"])
                    & (pub_h["dataset"] == r_i["dataset"])]
        if len(r_s) == 0:
            continue
        r_s = r_s.iloc[0]
        both_est = pd.notna(r_i["slope_month"]) and pd.notna(r_s["slope_month"])
        comp_rows.append({
            "organ": "heart", "dataset": r_i["dataset"], "ct": r_i["ct"],
            "slope_ratio_scarches": r_s["ratio"] if both_est else None,
            "slope_ratio_intrinsic": r_i["ratio"] if both_est else None,
            "abs_diff_ratio": round(abs(r_s["ratio"] - r_i["ratio"]), 4)
            if both_est else None,
            "plateau_scarches": bool(r_s["plateau"]) if both_est else None,
            "plateau_intrinsic": bool(r_i["plateau"]) if both_est else None,
            "plateau_agree": (bool(r_s["plateau"]) == bool(r_i["plateau"]))
            if both_est else None,
        })
    comp_heart = pd.DataFrame(comp_rows)
    print("\n=== heart 两版梯度对照 ===")
    print(comp_heart.to_string(index=False))

    comp_all = pd.concat([comp_liver, comp_heart], ignore_index=True)
    comp_all.to_csv(rf"{RES}\m8_intrinsic_vs_scarches_comparison.csv", index=False)
    print("\n完成。")


if __name__ == "__main__":
    main()
