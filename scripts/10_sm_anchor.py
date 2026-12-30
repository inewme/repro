"""SM 锚点 v1：三重判据（时间窗 + M轴平台期 + 性成熟功能得分）。

数据：GSE252772 肾全阶段（E16.5→P0→3w→12w→52w→92w，age_months 现成）。
方法：
  1) scArches 投影全阶段细胞到 m_axis_kidney_v2 latent；
  2) M-subspace 均值坐标（dim 0/3/10/8/1，z 标准化后平均）；
  3) 按 (细胞类型, 阶段) 汇总，计算相邻阶段斜率：
     陡峭段 3w→12w（青春期成熟），平台段 12w→52w；
     平台判据 |slope(12w→52w)| < 0.5 * |slope(3w→12w)|；
  4) 功能判据：sm_anchor_score（steroid/gonadal/tissue 三集平均）在
     12w 达到其青春后平台（12w 与 52w 中位数差 < 0.25 SD）；
  5) 时间窗：mature_12w。
锚点 = 同时满足三判据的细胞类型在 12w 的 M 坐标质心。
输出: results/sm_anchor_kidney_v1.csv, results/sm_anchor_centroid_v1.csv,
      figures/fig_m_plateau_v1.png, figures/fig_sm_score_stage_v1.png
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

P252 = r"D:\code\bioinformatics\repro\data\processed\GSE252772_qc.h5ad"
MODEL_DIR = r"D:\code\bioinformatics\repro\models\m_axis_kidney_v2"
RES_DIR = r"D:\code\bioinformatics\repro\results"
FIG_DIR = r"D:\code\bioinformatics\repro\figures"

M_DIMS = [0, 3, 10, 8, 1]
HARMONIZE = {
    "pt_s1": "PT", "pt_s3": "PT",
    "talm": "TAL", "dct": "DCT", "cnt_cd": "CD_principal",
    "intercalated": "intercalated", "podocyte": "podocyte",
    "endothelial": "endothelial", "mesangial": "mesangial",
    "fibroblast": "fibroblast", "macrophage": "macrophage",
    "t_cell": "lymphocyte", "npc_nephron": "nephron_progenitor",
    "ureteric": "ureteric_epithelium", "stroma": "stroma",
}
STAGE_ORDER = ["embryo_E16.5", "newborn_P0", "juvenile_3w",
               "mature_12w", "middle_52w", "aged_92w"]
MIN_CT_N = 200          # 每阶段细胞类型最少细胞数
SLOPE_RATIO = 0.5       # 平台判据：平台段/陡峭段 斜率比上限
SM_STABLE_SD = 0.25     # 功能判据：12w 与 52w sm 中位数差上限(SD)


def main():
    a = ad.read_h5ad(P252)
    a.obs["ct"] = a.obs["celltype_rough"].astype(str).map(HARMONIZE).fillna(
        "rare_others")
    a.obs["age_num"] = pd.to_numeric(a.obs["age_months"], errors="coerce")
    print(a.obs.groupby(["stage"], observed=True)["age_num"].first())
    print(f"GSE252772: {a.shape}")

    a.obs["dataset"] = "GSE252772"   # 训练 batch_key

    # counts 层重建：X = log1p(counts/total*1e4)，行和 expm1(X)=1e4（已验证）
    X = a.X.astype(np.float32).copy()
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    scale = np.repeat((a.obs["total_counts"].to_numpy() / 1e4).astype(np.float32),
                      np.diff(X.indptr))
    cnt = X.copy()
    cnt.data = np.expm1(X.data) * scale
    a.layers["counts"] = cnt   # X 保持 log1p，直接用于基因打分

    # SM 功能得分（必须在 scArches 投影前做：prepare 会把基因子集化到训练面板）
    sm = marepro.sm_anchor_score(a)
    a.obs["sm_score"] = sm.to_numpy().astype(np.float32)

    # scArches 投影
    print("scArches 投影...")
    scvi.model.SCVI.prepare_query_anndata(a, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=a)
    lat = qm.get_latent_representation()
    del qm
    gc.collect()
    obs = a.obs
    for i in range(lat.shape[1]):
        obs[f"M{i}"] = lat[:, i].astype(np.float32)

    # M-subspace 均值坐标（先按全数据 z 标准化各维）
    Msub = lat[:, M_DIMS].astype(np.float64)
    Msub_z = (Msub - Msub.mean(axis=0)) / (Msub.std(axis=0) + 1e-12)
    obs["M_coord"] = Msub_z.mean(axis=1).astype(np.float32)

    # ---------- 按 (ct, stage) 汇总 ----------
    grp = obs.groupby(["ct", "stage"], observed=True).agg(
        n=("M_coord", "size"),
        M_mean=("M_coord", "mean"),
        M_median=("M_coord", "median"),
        sm_median=("sm_score", "median"),
        age_num=("age_num", "first"),
    ).reset_index()
    print(f"调试: obs={obs.shape}, cols含ct/stage="
          f"{('ct' in obs.columns, 'stage' in obs.columns)}, grp={grp.shape}")
    print(grp.head(12).to_string())
    grp = grp[grp["n"] >= MIN_CT_N]
    stages = [s for s in STAGE_ORDER if s in set(grp["stage"])]
    stage_pos = {s: i for i, s in enumerate(stages)}

    rows = []
    for ct, g in grp.groupby("ct", observed=True):
        g = g.set_index("stage")
        g = g.loc[[s for s in stages if s in g.index]]
        if "juvenile_3w" not in g.index or "mature_12w" not in g.index \
                or "middle_52w" not in g.index:
            continue
        slope_dev = (g.loc["mature_12w", "M_mean"]
                     - g.loc["juvenile_3w", "M_mean"]) / (
            g.loc["mature_12w", "age_num"]
            - g.loc["juvenile_3w", "age_num"] + 1e-9)
        slope_plat = (g.loc["middle_52w", "M_mean"]
                      - g.loc["mature_12w", "M_mean"]) / (
            g.loc["middle_52w", "age_num"]
            - g.loc["mature_12w", "age_num"] + 1e-9)
        plateau_ok = abs(slope_plat) < SLOPE_RATIO * abs(slope_dev) \
            if abs(slope_dev) > 1e-9 else abs(slope_plat) < 0.05
        sm12 = g.loc["mature_12w", "sm_median"]
        sm52 = g.loc["middle_52w", "sm_median"]
        sm_sd = float(obs.loc[obs["ct"] == ct, "sm_score"].std())
        sm_ok = abs(sm12 - sm52) < SM_STABLE_SD * max(sm_sd, 1e-6)
        rows.append({
            "ct": ct,
            "M_3w": round(float(g.loc["juvenile_3w", "M_mean"]), 3),
            "M_12w": round(float(g.loc["mature_12w", "M_mean"]), 3),
            "M_52w": round(float(g.loc["middle_52w", "M_mean"]), 3),
            "M_92w": (round(float(g.loc["aged_92w", "M_mean"]), 3)
                      if "aged_92w" in g.index else np.nan),
            "slope_dev": round(float(slope_dev), 4),
            "slope_plat": round(float(slope_plat), 4),
            "plateau_ok": bool(plateau_ok),
            "sm_12w": round(float(sm12), 3),
            "sm_52w": round(float(sm52), 3),
            "sm_stable": bool(sm_ok),
            "time_window": True,   # 12w 本身即在成熟窗口
            "anchor_pass": bool(plateau_ok and sm_ok),
        })
    df = pd.DataFrame(rows)
    df.to_csv(f"{RES_DIR}\\sm_anchor_kidney_v1.csv", index=False)
    print(df.to_string())
    n_pass = int(df["anchor_pass"].sum())
    print(f"通过三重判据的类型: {n_pass}/{len(df)}")

    # ---------- 锚点质心 ----------
    pass_cts = set(df.loc[df["anchor_pass"], "ct"])
    mask = (obs["stage"] == "mature_12w") & (obs["ct"].isin(pass_cts))
    anchor_lat = lat[mask.to_numpy()].mean(axis=0)
    anchor_msub = Msub_z[mask.to_numpy()].mean(axis=0)
    pd.DataFrame({"dim": [f"M{d}" for d in M_DIMS],
                  "centroid_z": anchor_msub}).to_csv(
        f"{RES_DIR}\\sm_anchor_centroid_v1.csv", index=False)
    print(f"锚点质心（M-subspace z 坐标）:\n{anchor_msub}")
    print(f"锚点细胞数: {int(mask.sum())}")

    # ---------- 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for ct in df["ct"]:
        g = grp[grp["ct"] == ct].set_index("stage")
        xs = [stage_pos[s] for s in g.index]
        ax.plot(xs, g["M_mean"], marker="o", ms=3, lw=1, alpha=0.6)
    ax.axvline(stage_pos.get("mature_12w", 3), ls="--", c="gray", lw=0.8)
    ax.set_xticks(range(len(stages)), stages, rotation=30, ha="right",
                  fontsize=8)
    ax.set_ylabel("M-subspace coord (z)")
    ax.set_title("M-axis trajectory across lifespan (kidney, per cell type)")
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}\\fig_m_plateau_v1.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    for ct in df["ct"]:
        g = grp[grp["ct"] == ct].set_index("stage")
        xs = [stage_pos[s] for s in g.index]
        ax.plot(xs, g["sm_median"], marker="o", ms=3, lw=1, alpha=0.6)
    ax.axvline(stage_pos.get("mature_12w", 3), ls="--", c="gray", lw=0.8)
    ax.set_xticks(range(len(stages)), stages, rotation=30, ha="right",
                  fontsize=8)
    ax.set_ylabel("SM functional score (median)")
    ax.set_title("Sexual-maturity gene set score across lifespan")
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}\\fig_sm_score_stage_v1.png")
    plt.close(fig)

    del a.layers["counts"]
    a.write_h5ad(r"D:\code\bioinformatics\repro\data\processed"
                 r"\GSE252772_dualaxis.h5ad")
    print("已存 GSE252772_dualaxis.h5ad")


if __name__ == "__main__":
    main()
