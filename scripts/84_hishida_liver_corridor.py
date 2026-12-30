# -*- coding: utf-8 -*-
"""P23 走廊分析 (iii)：Hishida 持续 4F 肝的 M 坐标/逃逸（task108）。

问题：持续 4F 肝（GSE144600，±Dox）是已知 identity-breaking + A 反老；
它在 M 轴上是否越界（向幼稚/去分化方向移动、远离肝性成熟锚点）？

数据：data/raw/GSE144600/{minusDox,plusDox}.h5（10x；同 21 脚本预处理）。
流程：QC（200–6000 基因，mt<=15%）→ marker 粗分类型（同 21）→ 原始 counts
投影 m_axis_kidney_v2（ct 按 22 脚本肝→肾词表映射；dataset='TMS'）→
肾参照 z（A1 冻结 mu/sd）→ M_coord / d5（到肾锚点质心）/ escape（到 minusDox
质心）；并对照冻结肝 D56 平台值 results/gse171993_liver_mcoord.csv（标量 M）。
合并冻结 A 轴/identity cost：results/gse144600_liver_validation.csv。
输出：results/hishida_4f_liver_mcoord.csv,
      results/hishida_4f_liver_corridor_summary.txt
"""
from __future__ import annotations

import gc
import os
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scvi
from scipy.stats import mannwhitneyu

warnings.filterwarnings("ignore")
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RAW = rf"{DIR}\data\raw\GSE144600"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
LIVER_VAL = rf"{DIR}\results\gse144600_liver_validation.csv"
LIVER_ANCHOR = rf"{DIR}\results\gse171993_liver_mcoord.csv"
RES = rf"{DIR}\results"

M_DIMS = [0, 3, 10, 8, 1]
MU = np.array([-0.516121, -0.653224, -0.603531, -0.065008, 0.218255])
SD = np.array([1.398168, 1.074271, 1.280342, 0.97179, 1.09015])
CENTROID = np.array([-0.62166, -0.174291, -0.421798, 0.071191, 0.496037])
MIN_N = 30

MARKERS = {
    "hepatocyte": ["Alb", "Ttr", "Apob", "Cyp2e1", "Asgr1", "Hnf4a", "Tdo2",
                   "Serpina1c", "Arg1", "Cyp1a2"],
    "cholangiocyte": ["Krt19", "Krt7", "Sox9", "Epcam", "Cldn10"],
    "endothelial": ["Pecam1", "Cldn5", "Kdr", "Emcn"],
    "kupffer": ["Adgre1", "C1qa", "C1qb", "Lyz2", "Cd68"],
    "stellate": ["Col1a1", "Dcn", "Acta2", "Rgs5"],
    "immune": ["Cd3e", "Nkg7", "Cd8a", "Coro1a", "Ms4a1"],
    "lsec_like": ["Clec4g", "Fcgr2b", "Vwf"],
}
# 22 脚本肝→肾词表（encode_covariates=False，仅满足 schema）
LIVER_CT_MAP = {
    "hepatocyte": "PT", "cholangiocyte": "DCT", "endothelial": "endothelial",
    "kupffer": "macrophage", "stellate": "fibroblast",
    "immune": "lymphocyte", "lsec_like": "endothelial",
}
# 肝 D56 平台锚点（gse171993_liver_mcoord.csv；标量 M；同 22 脚本映射）
LIVER_ANCHOR_MAP = {
    "hepatocyte": "PT", "cholangiocyte": "DCT", "endothelial": "endothelial",
    "kupffer": "macrophage", "stellate": "fibroblast",
    "immune": "lymphocyte", "lsec_like": "endothelial",
}


def encode_query(b: ad.AnnData, counts_mat):
    counts = counts_mat.astype(np.float32)
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    b.X = counts
    b.layers["counts"] = counts
    b.obs["dataset"] = "TMS"
    scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
    m = scvi.model.SCVI.load(MODEL_DIR, adata=b)
    lat = m.get_latent_representation()
    del m, b
    gc.collect()
    return np.asarray(lat, dtype=np.float64)


def main():
    adatas = {}
    for cond, fn in [("minusDox", "minusDox.h5"), ("plusDox", "plusDox.h5")]:
        a = sc.read_10x_h5(rf"{RAW}\{fn}")
        a.var_names_make_unique()
        a.obs["condition"] = cond
        adatas[cond] = a
        print(f"{cond}: {a.shape}", flush=True)
    a = ad.concat([adatas["minusDox"], adatas["plusDox"]],
                  label="condition", keys=["minusDox", "plusDox"],
                  index_unique="-")
    a.var["mt"] = a.var_names.str.startswith(("mt-", "Mt-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = a.n_obs
    ng = a.obs["n_genes_by_counts"]
    keep = (ng >= 200) & (ng <= 6000) & (a.obs["pct_counts_mt"] <= 15)
    a = a[keep].copy()
    print(f"QC: {n0} -> {a.n_obs}", flush=True)

    counts_raw = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for ct, genes in MARKERS.items():
        gg = [g for g in genes if g in a.var_names]
        sc.tl.score_genes(a, gg, score_name=f"score_{ct}")
    score_cols = [f"score_{ct}" for ct in MARKERS]
    ct_idx = a.obs[score_cols].values.argmax(axis=1)
    a.obs["ct_rough"] = pd.Categorical([list(MARKERS)[i] for i in ct_idx])

    b = ad.AnnData(X=counts_raw.copy(), obs=a.obs.copy(), var=a.var.copy())
    b.obs["ct"] = b.obs["ct_rough"].astype(str).map(LIVER_CT_MAP).fillna(
        "rare_others")
    lat = encode_query(b, counts_raw)
    z = (lat[:, M_DIMS].astype(np.float64) - MU[None, :]) / SD[None, :]
    M_coord = z.mean(axis=1)
    d5 = np.sqrt(((z - CENTROID[None, :]) ** 2).sum(axis=1))
    obs = a.obs[["condition", "ct_rough"]].copy().reset_index(drop=True)
    obs["M_coord"] = M_coord
    obs["d5"] = d5
    obs["ct_rough"] = obs["ct_rough"].astype(str)
    obs["condition"] = obs["condition"].astype(str)
    np.savez_compressed(
        rf"{RES}\hishida_4f_liver_m.z.npz",
        z=z.astype(np.float32),
        condition=obs["condition"].to_numpy().astype(str),
        ct_rough=obs["ct_rough"].to_numpy().astype(str))

    val = pd.read_csv(LIVER_VAL)
    anchor = pd.read_csv(LIVER_ANCHOR).set_index("ct")["M_P56"].to_dict()

    rows = []
    for ct, g in obs.groupby("ct_rough"):
        m = g[g["condition"] == "minusDox"]
        p = g[g["condition"] == "plusDox"]
        if len(m) < MIN_N or len(p) < MIN_N:
            continue
        mcent = z[m.index.to_numpy()].mean(axis=0)
        e = np.sqrt(((z[g.index.to_numpy()] - mcent[None, :]) ** 2).sum(axis=1))
        g = g.assign(escape=e)
        rec = {"ct": ct, "n_minusDox": len(m), "n_plusDox": len(p)}
        for col in ["M_coord", "d5", "escape"]:
            rec[f"med_{col}_minus"] = round(float(g[g["condition"] == "minusDox"][col].median()), 4)
            rec[f"med_{col}_plus"] = round(float(g[g["condition"] == "plusDox"][col].median()), 4)
            rec[f"delta_{col}"] = round(
                rec[f"med_{col}_plus"] - rec[f"med_{col}_minus"], 4)
            u, pv = mannwhitneyu(g[g["condition"] == "plusDox"][col],
                                 g[g["condition"] == "minusDox"][col],
                                 alternative="two-sided")
            rec[f"p_{col}"] = float(pv)
        anc_key = LIVER_ANCHOR_MAP.get(ct)
        anc_val = anchor.get(anc_key)
        rec["liver_D56_anchor_M"] = round(float(anc_val), 4) if anc_val is not None else np.nan
        if anc_val is not None:
            rec["dist_to_anchor_minus"] = round(abs(rec["med_M_coord_minus"] - anc_val), 4)
            rec["dist_to_anchor_plus"] = round(abs(rec["med_M_coord_plus"] - anc_val), 4)
            rec["delta_dist_to_anchor"] = round(
                rec["dist_to_anchor_plus"] - rec["dist_to_anchor_minus"], 4)
        rows.append(rec)
    out = pd.DataFrame(rows)
    v = val[["ct", "A_axis_shift_SD", "identity_cost", "frame_judgement"]]
    out = out.merge(v, on="ct", how="left")
    out.to_csv(rf"{RES}\hishida_4f_liver_mcoord.csv", index=False)

    # 统一边界（若 task107 已产出）
    bpath = rf"{RES}\unified_m_escape_boundary.csv"
    boundary = np.nan
    if os.path.exists(bpath):
        b = pd.read_csv(bpath)
        ip = b[(b["tp"] == "iPSC") & (b["route"] == "serum")]
        if len(ip):
            boundary = 0.2 * float(ip["med_escape"].iloc[0])
            out["boundary_ratio_absdeltaM"] = (out["delta_M_coord"].abs() / boundary).round(3)
            out.to_csv(rf"{RES}\hishida_4f_liver_mcoord.csv", index=False)

    lines = []
    lines.append("P23 走廊分析 (iii)：Hishida 持续 4F 肝的 M 坐标/逃逸（task108）")
    lines.append("数据：GSE144600 ±Dox 10x；投影 m_axis_kidney_v2 → 肾参照 z（A1 冻结 mu/sd）")
    lines.append("M_coord = 5 维 z 均值（正=幼稚）；d5 = 到肾锚点质心距离；escape = 到 minusDox 质心距离")
    lines.append("A 轴/identity cost 逐字取冻结 results/gse144600_liver_validation.csv（MACA 肝签名）")
    if np.isfinite(boundary):
        lines.append(f"统一边界（task107，肾参照 z）：20% 全重编程边界 = {boundary:.3f} z")
    else:
        lines.append("统一边界：task107 结果尚未生成，暂不换算（原 0.67 z 为查询集内 z，不可直接比较）")
    lines.append("")
    lines.append(out.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 若 plusDox 的 M_coord/d5/escape 向幼稚方向增大（或远离肝 D56 锚点）且 A 反老/identity_break，")
    lines.append("  则支持「持续 4F 越过 M 边界」；反之则不支持或需考虑跨器官投影偏移。")
    lines.append("- 局限：肝→肾 M 模型跨器官投影（22/51 先例，投影质量未在本脚本重算）；")
    lines.append("  肝 D56 锚点仅有标量 M_P56（22 脚本），距离为标量差；ct 为 marker argmax 粗分。")
    with open(rf"{RES}\hishida_4f_liver_corridor_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("saved hishida_4f_liver_*", flush=True)


if __name__ == "__main__":
    main()
