"""任务②：第三器官 SM 锚——心脏 M 轴发育-衰老坐标检验（51 脚本）。

预注册：results/preregistered_heart_sm_anchor.md（2026-12-03 冻结，含修订记录）。

数据：
  - TMS_Heart_10x.h5ad   8613 cells, 官方 cell_type, 1m/3m/18m/21m/24m/30m（主分析）
  - TMS_Heart_SS2.h5ad   9669 cells, 3m/18m/24m（方法学复制）
  - GSE122706 作者 genematrix（P1/P4/P7/P14 心脏 bulk，发育段轨迹）

关键处理（预注册修订已冻结）：
  - cellxgene h5ad X=log1p CPM；scVI 投影前伪 counts = round(expm1(X))
  - M_coord 的 z 参照统一用 10x 心成年细胞（3-30m）的均值/方差
  - M-subspace 维度 [0,3,10,8,1]（冻结，同 11 脚本）
判据（同肝先例）：|成年段月率| < 0.5 × |发育段月率| → plateau
输出: results/heart_sm_anchor_v1.csv, figures/fig_heart_sm_anchor_v1.png
"""
from __future__ import annotations

import gzip
import os
import re

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scvi
from scipy.stats import linregress

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
HEART_10X = rf"{DIR}\data\raw\TMS\TMS_Heart_10x.h5ad"
HEART_SS2 = rf"{DIR}\data\raw\TMS\TMS_Heart_SS2.h5ad"
DEV_RAW = rf"{DIR}\data\raw\GSE122706"
OUT = rf"{DIR}\results\heart_sm_anchor_v1.csv"
FIG = rf"{DIR}\figures\fig_heart_sm_anchor_v1.png"

M_DIMS = [0, 3, 10, 8, 1]
ADULT_AGES = [3.0, 18.0, 21.0, 24.0, 30.0]     # 10x 成年段（月）
SS2_AGES = [3.0, 18.0, 24.0]
AGE_NUM = {"1m": 1.0, "3m": 3.0, "18m": 18.0, "21m": 21.0, "24m": 24.0,
           "30m": 30.0}
MIN_CELLS_CT_AGE = 100   # 类型×年龄组最少细胞
MIN_AGE_GROUPS = 3       # 成年段斜率至少覆盖的年龄组
PLATEAU_RATIO = 0.5
DEV_STAGE_PAT = r"P(\d+)"

# 心→模型肾 ct 词汇表调和（预注册 2026-12-04 修订；同 22 脚本肝先例
# hepatocyte→PT "代谢上皮成熟信号跨组织共享"）：
CT_MAP_HEART = {
    "cardiac muscle cell": "PT",                 # 心肌 = 代谢主力（肾无肌肉类）
    "cardiac neuron": "rare_others",
    "endocardial cell": "endothelial",
    "endothelial cell of coronary artery": "endothelial",   # 冠脉+心内膜合并
    "erythrocyte": "rare_others",
    "fibroblast of cardiac tissue": "fibroblast",
    "leukocyte": "lymphocyte",
    "mast cell": "macrophage",
    "smooth muscle cell": "mesangial",           # 收缩性基质对应
    # SS2 free_annotation 标签（2026-12-04 按其分布补充，同口径）
    "coronary vascular endothelial cell": "endothelial",
    "endothelial cell of endocardium": "endothelial",
    "atrial cardiomyocyte": "PT",
    "ventricular cardiomyocyte": "PT",
    "monocyte": "macrophage",
    "B cell": "lymphocyte",
    "T cell": "lymphocyte",
    "valve cell": "rare_others",
}


def from_log1p_cpm(a: ad.AnnData) -> ad.AnnData:
    """X=log1p CPM → 伪 counts（round，库 1e4）+ 保留 log1p。"""
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    cpm = X.copy()
    cpm.data = np.expm1(cpm.data)
    counts = cpm.copy()
    counts.data = np.round(counts.data)
    a.layers["counts"] = counts.astype(np.float32)
    a.layers["log1p"] = X
    return a


def project_mcoord(a: ad.AnnData, z_ref: tuple[float, float]) -> np.ndarray:
    """scArches 投影 → M-subspace 原始 latent 均值 → 统一参照 z 变换。"""
    b = a.copy()
    b.X = b.layers["counts"]
    b.obs["dataset"] = "TMS"          # 模型批次键（22 脚本口径）
    scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=b)
    lat = qm.get_latent_representation()
    del qm
    msub = lat[:, M_DIMS].astype(np.float64)
    raw = msub.mean(axis=1)
    mu, sd = z_ref
    return (raw - mu) / sd, raw


def adult_slope(obs: pd.DataFrame, ages: list[float]) -> pd.DataFrame:
    """各类型成年段 M_coord 线性斜率（/月）。"""
    rows = []
    for ct, grp0 in obs.groupby("ct", observed=True):
        pts = []
        for g in ages:
            grp = grp0[grp0["age_num"] == g]
            if len(grp) >= MIN_CELLS_CT_AGE:
                pts.append((g, grp["M_coord"].median()))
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


def load_dev_bulk() -> pd.DataFrame:
    """GSE122706 4 个 P 段 genematrix → 伪 bulk（样本 × 基因 symbol）。

    修订（预注册 2026-12-04，结局数据计算前）：genematrix 实为
    barcodes × ENSMUSG 的单细胞计数矩阵（此前误判为 bulk 样本矩阵）；
    每段按基因求和伪 bulk 化，保持预注册的"bulk 轨迹"口径（4 段各 1 行）。
    ENSEMBL→symbol 映射取 TMS 心 10x 的 var 对应表（模型输入空间）。
    """
    th = ad.read_h5ad(HEART_10X, backed="r")
    ens2sym = pd.Series(th.var["feature_name"].astype(str).values,
                        index=th.var_names.astype(str))
    th.file.close()
    files = sorted(f for f in os.listdir(DEV_RAW)
                   if f.endswith("genematrix.csv.gz"))
    if len(files) != 4:
        raise FileNotFoundError(f"预期 4 个 genematrix，实际 {len(files)}")
    cols = {}
    for fp in files:
        day = re.search(r"_P(\d+)_", fp).group(1)
        with gzip.open(os.path.join(DEV_RAW, fp), "rt") as f:
            df = pd.read_csv(f, index_col=0)   # 行=barcodes, 列=ENSEMBL
        tot = df.sum(axis=0)
        tot.index = [ens2sym.get(e.split(".")[0]) for e in tot.index]
        tot = tot[tot.index.notna()]
        cols[f"P{day}"] = tot.groupby(level=0).sum()
        print(f"{fp}: {df.shape[0]} barcodes → {len(cols[f'P{day}'])} 基因")
    mat = pd.DataFrame(cols).T                # 样本(P段) × 基因(symbol)
    mat = mat.fillna(0)                       # 各段基因集并集缺省 → 0（counts 语义）
    mat.index.name = "sample"
    mat["stage"] = [s[1:] for s in mat.index]
    print(f"dev 伪 bulk: {mat.shape}")
    return mat


def main():
    # ---------- 成年段：10x 心 ----------
    a = ad.read_h5ad(HEART_10X)
    a.var_names = a.var["feature_name"].astype(str).values
    a.var_names_make_unique()
    a.obs["age_num"] = a.obs["age"].astype(str).map(AGE_NUM).astype(float)
    a = a[a.obs["age_num"].isin(ADULT_AGES)].copy()
    print(f"10x 心成年段: {a.shape}")
    a = from_log1p_cpm(a)
    unm = (~a.obs["cell_type"].astype(str).isin(CT_MAP_HEART)).sum()
    a.obs["ct"] = a.obs["cell_type"].astype(str).map(CT_MAP_HEART).fillna("rare_others")
    print(f"10x ct 调和: 映射外标签细胞 {unm} 个 → rare_others")

    # z 参照：10x 成年全部细胞
    a.obs["dataset"] = "TMS"          # 模型批次键（22 脚本口径）
    scvi.model.SCVI.prepare_query_anndata(a, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=a)
    lat = qm.get_latent_representation()
    del qm
    msub = lat[:, M_DIMS].astype(np.float64)
    raw_all = msub.mean(axis=1)
    z_mu, z_sd = float(raw_all.mean()), float(raw_all.std())
    a.obs["M_coord"] = ((raw_all - z_mu) / z_sd).astype(np.float32)
    del a
    print(f"z 参照: mu={z_mu:.4f}, sd={z_sd:.4f}")
    # 重新载入（del 后重读，控制内存）
    a = ad.read_h5ad(HEART_10X)
    a.var_names = a.var["feature_name"].astype(str).values
    a.var_names_make_unique()
    a.obs["age_num"] = a.obs["age"].astype(str).map(AGE_NUM).astype(float)
    a = a[a.obs["age_num"].isin(ADULT_AGES)].copy()
    a = from_log1p_cpm(a)
    unm = (~a.obs["cell_type"].astype(str).isin(CT_MAP_HEART)).sum()
    a.obs["ct"] = a.obs["cell_type"].astype(str).map(CT_MAP_HEART).fillna("rare_others")
    print(f"10x ct 调和(重载): 映射外 {unm}")
    mc, raw = project_mcoord(a, (z_mu, z_sd))
    a.obs["M_coord"] = mc.astype(np.float32)
    obs10x = a.obs[["ct", "age_num", "M_coord", "sex", "donor_id"]].copy()
    obs10x["dataset"] = "heart_10x"
    del a, mc, raw

    slope10x = adult_slope(obs10x, ADULT_AGES)
    print("10x 成年段斜率:\n", slope10x.to_string())

    # ---------- 复制段：SS2 ----------
    b = ad.read_h5ad(HEART_SS2)
    b.var_names = b.var["feature_name"].astype(str).values
    b.var_names_make_unique()
    b.obs["age_num"] = b.obs["age"].astype(str).map(AGE_NUM).astype(float)
    b = b[b.obs["age_num"].isin(SS2_AGES)].copy()
    print(f"SS2: {b.shape}")
    b = from_log1p_cpm(b)
    unm2 = (~b.obs["free_annotation"].astype(str).isin(CT_MAP_HEART)).sum()
    b.obs["ct"] = (b.obs["free_annotation"].astype(str)
                   .map(CT_MAP_HEART).fillna("rare_others"))
    print(f"SS2 ct 调和: 映射外标签细胞 {unm2} 个 → rare_others")
    mc2, _ = project_mcoord(b, (z_mu, z_sd))
    b.obs["M_coord"] = mc2.astype(np.float32)
    obsSS2 = b.obs[["ct", "age_num", "M_coord", "sex", "donor_id"]].copy()
    obsSS2["dataset"] = "heart_SS2"
    del b, mc2
    slopeSS2 = adult_slope(obsSS2, SS2_AGES)
    slopeSS2["dataset"] = "heart_SS2"
    slope10x["dataset"] = "heart_10x"

    # ---------- 发育段：GSE122706 bulk ----------
    dev = load_dev_bulk()
    devA = ad.AnnData(
        X=sp.csr_matrix(dev.drop(columns=["stage"]).to_numpy(dtype=np.float32)),
        obs=pd.DataFrame(index=dev.index.astype(str)),
        var=pd.DataFrame(index=dev.drop(columns=["stage"]).columns.astype(str)))
    devA.var_names_make_unique()
    devA.obs["stage"] = dev["stage"].values
    # dev 伪 bulk 为混合细胞、无真实 ct；固定 rare_others 仅作协变量
    # （4 段同值 → 只平移截距，P1→P14 斜率与 |比值| 比较不受影响）；
    # 预注册 2026-12-04 修订披露
    devA.obs["ct"] = "rare_others"
    # CPM → 伪 counts（bulk genematrix 假定为 CPM/TPM 尺度，log1p 一致处理）
    devA.layers["counts"] = devA.X.copy()
    mc3, _ = project_mcoord(devA, (z_mu, z_sd))
    devA.obs["M_coord"] = mc3.astype(np.float32)
    devA.obs["age_num"] = devA.obs["stage"].astype(int).astype(float)
    obsDev = devA.obs[["stage", "age_num", "M_coord"]].copy()
    obsDev["dataset"] = "GSE122706_dev"
    del devA, mc3
    lr_dev = linregress(obsDev["age_num"], obsDev["M_coord"])
    dev_month_rate = lr_dev.slope * 30 / 13          # P1→P14 = 13 天 → 月率
    print(f"发育段: slope/day={lr_dev.slope:.4f}, 月率={dev_month_rate:.4f}")

    # ---------- plateau 判定 ----------
    for df_ in (slope10x, slopeSS2):
        df_["dev_month_rate"] = dev_month_rate
        df_["ratio"] = df_["slope_month"].abs() / max(abs(dev_month_rate), 1e-12)
        df_["plateau"] = df_["ratio"] < PLATEAU_RATIO

    res = pd.concat([slope10x, slopeSS2], ignore_index=True)
    res.to_csv(OUT, index=False)
    print(res.to_string())

    # ---------- 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    cts = [c for c in obs10x["ct"].unique()
           if obs10x[(obs10x["ct"] == c)]["M_coord"].notna().sum() > 0]
    for ct in sorted(cts):
        pts = obs10x[obs10x["ct"] == ct].groupby("age_num",
                                                 observed=True)["M_coord"].median()
        pts = pts.loc[[g for g in ADULT_AGES if g in pts.index]]
        if len(pts) < MIN_AGE_GROUPS:
            continue
        axes[0].plot(pts.index, pts.values, marker="o", ms=3, lw=1, label=ct)
    axes[0].set_xlabel("age (months)")
    axes[0].set_ylabel("M_coord (z)")
    axes[0].legend(fontsize=6)
    axes[0].set_title("TMS heart 10x adult segment")
    axes[1].scatter(obsDev["age_num"], obsDev["M_coord"])
    for _, r in obsDev.iterrows():
        axes[1].annotate(r["stage"], (r["age_num"], r["M_coord"]), fontsize=7)
    axes[1].set_xlabel("postnatal day")
    axes[1].set_ylabel("M_coord (z)")
    axes[1].set_title(f"GSE122706 development (slope={dev_month_rate:.3f}/mo)")
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    print(f"已存 {OUT} / {FIG}")


if __name__ == "__main__":
    main()
