"""模块5-②：SM 锚点扩展（肝，GSE171993 发育梯度 + MACA 肝平台期）。

验证逻辑：SM 稳态锚点三重判据在第二组织复现。
  - M 坐标：GSE171993 肝发育 D1/D3/D7/D21/D56（出生后）→ QC → scArches 投影肾 M 轴模型
    （dataset→"TMS"；肝类型调和：hepatocyte→PT（代谢上皮对应，M 成熟信号
    =呼吸/线粒体/代谢成熟跨组织共享，参照 16 脚本 fibroblast 先例）、
    cholangiocyte→DCT、stellate→fibroblast、kupffer→macrophage、
    LSEC→endothelial、immune→lymphocyte）
  - 判据（肝版）：D56（8w，小鼠性成熟窗）平台期斜率比<0.5（D21→D56 斜率
    / D1→D21 斜率）+ 窗内 M 得分 SD<0.25
  - 平台期 A 轴：MACA bulk 肝 12-27m 衰老签名漂移（20 脚本肝签名）
预期：M 轨迹形态（新生高 → 成熟低 → 平台）与肾一致；D56 落入平台期。
输出: results/gse171993_liver_mcoord.csv,
      results/sm_anchor_liver_v1.csv,
      figures/fig_sm_anchor_liver.png
"""
from __future__ import annotations

import gc
import re

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

import scvi

DIR = r"D:\code\bioinformatics\repro"
RAW = rf"{DIR}\data\raw\GSE171993"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
SIG = rf"{DIR}\results\maca_tissue_aging_signatures.csv"
MACA_META = rf"{DIR}\data\raw\TMS\MACA_Bulk_metadata.csv"
MACA_CNT = rf"{DIR}\data\raw\TMS\MACA_bulk_counts.csv"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

M_DIMS = [0, 3, 10, 8, 1]
STAGES = ["D1", "D3", "D7", "D21", "D56"]
STAGE_W = {"D1": 0.14, "D3": 0.43, "D7": 1.0, "D21": 3.0, "D56": 8.0}
CT_MAP = {"hepatocyte": "PT", "cholangiocyte": "DCT", "stellate": "fibroblast",
          "kupffer": "macrophage", "lsec": "endothelial", "immune": "lymphocyte"}
MARKERS = {
    "hepatocyte": ["Alb", "Ttr", "Apob", "Cyp2e1", "Asgr1", "Hnf4a"],
    "cholangiocyte": ["Krt19", "Krt7", "Sox9", "Epcam"],
    "stellate": ["Col1a1", "Dcn", "Acta2", "Rgs5"],
    "kupffer": ["C1qa", "C1qb", "Adgre1", "Cd68", "Lyz2"],
    "lsec": ["Pecam1", "Clec4g", "Stab1", "Cldn5"],
    "immune": ["Cd3e", "Coro1a", "Ms4a1", "Nkg7"],
}
CAP = 8000  # 每 (stage, ct) 投影上限
SD_STABLE = 0.25
SLOPE_RATIO_MAX = 0.5


def main():
    a = sc.read_10x_h5(rf"{RAW}\filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()
    print(f"GSE171993 raw: {a.shape}")
    a.var["mt"] = a.var_names.str.startswith(("mt-", "Mt-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = a.n_obs
    ng = a.obs["n_genes_by_counts"]
    a = a[(ng >= 200) & (ng <= 6000)
          & (a.obs["pct_counts_mt"] <= 15)].copy()
    print(f"QC: {n0} -> {a.n_obs}")

    # stage 从 metadata barcode join（实测 timepoint=D1/D3/D7/D21/D56）
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for ct, genes in MARKERS.items():
        gg = [g for g in genes if g in a.var_names]
        sc.tl.score_genes(a, gg, score_name=f"score_{ct}")
    score_cols = [f"score_{ct}" for ct in MARKERS]
    idx = a.obs[score_cols].values.argmax(axis=1)
    a.obs["ct_rough"] = pd.Categorical([list(MARKERS)[i] for i in idx])
    print(a.obs["ct_rough"].value_counts().to_string())

    # barcode → stage：metadata.csv.gz 按barcode join timepoint（实测列名
    # Unnamed: 0=barcode、timepoint=D1/D3/D7/D21/D56，52834 唯一无重复）
    bc = pd.Series(a.obs_names.astype(str))
    stage = pd.Series(np.nan, index=a.obs_names, dtype=object)
    try:
        md = pd.read_csv(rf"{RAW}\GSE171993_metadata.csv.gz")
        key = [c for c in md.columns if c.lower() in
               ("unnamed: 0", "barcode", "cell", "cell_id")][0]
        md = md.set_index(key)
        print("metadata cols:", list(md.columns))
        matched = md["timepoint"].reindex(bc)
        stage = pd.Series(matched.values, index=a.obs_names, dtype=object)
        print(f"metadata 命中 {stage.notna().sum()}/{a.n_obs}")
    except Exception as e:
        print(f"metadata 读取失败（{e}）")
    a.obs["stage"] = pd.Categorical(stage)
    print(a.obs["stage"].value_counts().to_string())

    # M 轴模型以 counts layer 训练，投影前保留原始 counts
    a.layers["counts"] = a.X.copy()
    # 每 (stage, ct) 下采样后 scArches 投影
    rng = np.random.default_rng(0)
    keep_idx = []
    for (st, ct), grp in a.obs.groupby(["stage", "ct_rough"], observed=True):
        take = grp.index.to_numpy() if len(grp) <= CAP else rng.choice(
            grp.index.to_numpy(), CAP, replace=False)
        keep_idx.append(take)
    a = a[pd.Index(np.concatenate(keep_idx))].copy()
    print(f"投影子集: {a.shape}")

    a.obs["dataset"] = "TMS"
    a.obs["ct"] = a.obs["ct_rough"].astype(str).map(CT_MAP)
    scvi.model.SCVI.prepare_query_anndata(a, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=a)
    lat = qm.get_latent_representation()
    del qm
    gc.collect()

    Msub = lat[:, M_DIMS].astype(np.float64)
    obs = a.obs.copy()
    obs["M0"] = Msub[:, 0]
    obs["Mmean"] = Msub.mean(axis=1)
    obs["stage_w"] = obs["stage"].astype(str).map(STAGE_W).astype(float)

    rows = []
    for ct, grp in obs.groupby("ct", observed=True):
        g = grp.dropna(subset=["stage_w"]).sort_values("stage_w")
        if g["stage_w"].nunique() < 3:
            continue
        med = g.groupby("stage_w")["Mmean"].median()
        n = g.groupby("stage_w")["Mmean"].size()
        # 斜率（按周）
        x = med.index.to_numpy()
        y = med.to_numpy()
        sl_dev = (y[np.searchsorted(x, 3.0)] - y[0]) / (3.0 - x[0])
        sl_plat = (y[-1] - y[np.searchsorted(x, 3.0)]) / (x[-1] - 3.0)
        ratio = abs(sl_plat) / (abs(sl_dev) + 1e-9)
        w8 = g[np.isclose(g["stage_w"], 8.0)]["Mmean"]
        sd8 = float(w8.std()) if len(w8) > 20 else np.nan
        rows.append({
            "ct": ct, "n_cells": len(g),
            "M_P1": round(y[0], 3), "M_3w": round(
                y[np.searchsorted(x, 3.0)], 3), "M_P56": round(y[-1], 3),
            "slope_dev": round(float(sl_dev), 4),
            "slope_plat": round(float(sl_plat), 4),
            "slope_ratio": round(float(ratio), 3),
            "M_P56_sd": round(sd8, 3),
            "n_P56": int(n.get(8.0, 0)),
            "plateau_ok": bool(ratio < SLOPE_RATIO_MAX),
            "stable_ok": bool(sd8 < SD_STABLE),
        })
    df = pd.DataFrame(rows)
    df["sm_anchor_ok"] = df["plateau_ok"] & df["stable_ok"]
    df.to_csv(rf"{RES}\gse171993_liver_mcoord.csv", index=False)
    print("\n=== GSE171993 肝 M 坐标 + SM 判据 ===")
    print(df.to_string(index=False))
    print(f"通过判据: {int(df['sm_anchor_ok'].sum())}/{len(df)}")

    # MACA 肝平台期 A 漂移（12-27m bulk）
    meta = pd.read_csv(MACA_META)
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    cnt = pd.read_csv(MACA_CNT, index_col=0)
    cnt.columns = [re.sub(r"_S\d+\.gencode.*$", "", c) for c in cnt.columns]
    cnt = cnt.loc[:, ~cnt.columns.duplicated()].groupby(level=0).sum()
    common = [c for c in cnt.columns if c in set(meta["Sample_Name"])]
    cnt = cnt[common]
    meta = meta.set_index("Sample_Name").loc[common]
    m = meta.index[(meta["Organ"] == "Liver") & (meta["Age"] >= 12)]
    cpm = np.log2(cnt[m].div(cnt[m].sum(axis=0), axis=1) * 1e6 + 1)
    ls = pd.read_csv(SIG)
    ls = ls[ls["organ"] == "liver"]
    up = [g for g in ls.loc[ls["direction"] == "up", "gene"]
          if g in cpm.index]
    dn = [g for g in ls.loc[ls["direction"] == "down", "gene"]
          if g in cpm.index]
    s = cpm.loc[up].mean() - cpm.loc[dn].mean()
    rho_plat = spearmanr(meta.loc[m, "Age"], s.loc[m]).statistic
    row = {"ct": "liver_bulk(MACA 12-27m)", "A_platform_rho": rho_plat}
    pd.DataFrame([row]).to_csv(rf"{RES}\sm_anchor_liver_v1.csv", index=False)
    print(f"MACA 肝 12-27m 平台期 A 签名漂移 rho = {rho_plat:.3f}")

    # 图：M 轨迹
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for ct, grp in obs.groupby("ct", observed=True):
        g = grp.dropna(subset=["stage_w"])
        med = g.groupby("stage_w")["Mmean"].median()
        if len(med) < 3:
            continue
        ax.plot(med.index, med.values, marker="o", label=ct, alpha=0.8)
    ax.axvspan(6, 12, color="#b5e0b5", alpha=0.2)
    ax.text(9, ax.get_ylim()[0] + 0.05, "SM window (sexual maturity)",
            ha="center", fontsize=8)
    ax.set_xlabel("postnatal weeks")
    ax.set_ylabel("M coordinate (z, mean of dims)")
    ax.set_title("Liver development M trajectory (GSE171993, scArches)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_sm_anchor_liver.png")
    plt.close(fig)
    print(f"已存 {RES}\\gse171993_liver_mcoord.csv + {FIG}\\fig_sm_anchor_liver.png")


if __name__ == "__main__":
    main()
