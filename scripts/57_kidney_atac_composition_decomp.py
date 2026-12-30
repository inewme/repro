"""57: 肾 ATAC「组成 vs 固有」衰老分解（修正估计量终版）。

预注册: results/preregistered_kidney_atac_composition_decomp.md
（修订记录见该文件：初版 argsort 秩实现存在并列秩伪影，57b-57d 诊断后
改为平均并列秩 + 细胞复杂度协变量双口径；肝内核 kernel.py 本就使用
scipy rankdata 平均并列秩，故肝 v10 结论有效）

估计量（全部平均并列秩 Spearman，df 修复版）:
  raw        类型内 logCP10k vs 年龄秩（与肝 v10 完全同口径）
  corr       残差化细胞复杂度协变量 log1p(检出峰数) 后同上
             （每细胞开放峰数在肾成熟样本间由样本主导，此协变量同时
             吸收样本效应——52w/92w 各仅 1 样本，年龄-样本混淆的
             唯一可行部分校正，须在论文披露）
  bin_raw / bin_corr   二值化(开/闭)版本，同协变量口径

输入: data/processed/GSE252772_atac.h5ad
      results/atac_age_drift_peaks.csv（14 脚本 argsort 秩旧口径，复核用）
      data/raw/GSE328206/kaggle_atac/out_v10/type_rho.csv.gz（肝逐类型）
      data/raw/GSE328206/kaggle_atac/out_v10/type_drift_summary.csv
      data/raw/GSE328206/kaggle_extract/out/archR_metadata.csv
输出: results/kidney_atac_type_drift_summary.csv
      results/kidney_atac_type_rho.csv.gz
      results/kidney_atac_composition.csv
      results/kidney_atac_sample_qc.csv
      results/atac_module3_tie_robustness.csv
      results/crossorgan_composition_vs_intrinsic.csv
"""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
RESID = os.path.join(RES, "atac_age_drift_peaks.csv")
LIVER_META = r"D:\code\bioinformatics\repro\data\raw\GSE328206\kaggle_extract\out\archR_metadata.csv"
LIVER_SUM = r"D:\code\bioinformatics\repro\data\raw\GSE328206\kaggle_atac\out_v10\type_drift_summary.csv"
LIVER_RHO = r"D:\code\bioinformatics\repro\data\raw\GSE328206\kaggle_atac\out_v10\type_rho.csv.gz"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500
DET_MIN = 0.05
CHUNK = 500
RHO_TH = 0.11


def spearman_avg_tie(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    """列方向平均并列秩 Spearman（对并列正确处理，行序不变）。"""
    rnk = pd.DataFrame(Xc).rank(axis=0, method="average").to_numpy(
        dtype=np.float64)
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = age_rank - age_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def resid_on(Xc: np.ndarray, cov: np.ndarray) -> np.ndarray:
    """逐列对协变量矩阵 [1, cov...] 线性残差化。"""
    Z = np.hstack([np.ones((Xc.shape[0], 1), dtype=np.float64), cov])
    coef = np.linalg.pinv(Z.T @ Z) @ (Z.T @ Xc)
    return Xc - Z @ coef


def main():
    adata = ad.read_h5ad(ATA)
    obs = adata.obs
    print(f"ATAC 全集: {adata.shape}")
    X_all = adata.X
    if not sp.issparse(X_all):
        X_all = sp.csr_matrix(X_all)
    X_all = X_all.tocsr().astype(np.float32)

    ct_all = obs["celltype_rough"].astype(str).to_numpy()
    stage_all = obs["stage"].astype(str).to_numpy()
    mat_mask = np.isin(stage_all, MATURE)

    # ---------- 1) 组成 crosstab ----------
    comp_all = pd.crosstab(ct_all, stage_all)
    comp_all.to_csv(os.path.join(RES, "kidney_atac_composition.csv"))
    pct = comp_all[MATURE] / comp_all[MATURE].sum(axis=0) * 100
    d_pp = (pct["aged_92w"] - pct["mature_12w"]).abs()
    print(f"\n成熟期组成: 最大类型占比变化 12w→92w {d_pp.idxmax()} "
          f"Δ={d_pp.max():.1f} pp（肝对照 hepatocyte Δ=36.0 pp）")
    print(pct.round(1).to_string())

    # ---------- 2) 成熟期子集 logCP10k + 样本 QC ----------
    Xm = X_all[mat_mask]
    tot = np.asarray(Xm.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    Xm.data *= np.repeat(scale, np.diff(Xm.indptr))
    np.log1p(Xm.data, out=Xm.data)
    nz = np.asarray((Xm > 0).sum(axis=1)).ravel().astype(np.float64)
    zlog = np.log1p(nz)[:, None]          # 细胞复杂度协变量
    ct_m = ct_all[mat_mask]
    stage_m = stage_all[mat_mask]
    age_m = pd.Series(stage_m).map(AGE_MAP).astype(float).to_numpy()
    sample_m = obs["sample"].astype(str).to_numpy()[mat_mask]
    n_m = Xm.shape[0]
    print(f"\n成熟期细胞: {n_m}")
    qc = pd.DataFrame({"stage": stage_m, "sample": sample_m,
                       "n_frag_median": tot, "nz_median": nz})
    qc.groupby(["stage", "sample"]).median().to_csv(
        os.path.join(RES, "kidney_atac_sample_qc.csv"))
    print(qc.groupby(["stage", "sample"]).median().round(0).to_string())

    # ---------- 3) 逐类型 rho（4 口径）----------
    counts = pd.Series(ct_m).value_counts()
    big = [c for c, n in counts.items() if n >= MIN_CELLS_CT]
    peaks = adata.var_names.astype(str).to_numpy()
    cols = ["raw", "corr", "bin_raw", "bin_corr"]
    rho_store = {c: {} for c in cols}      # est -> type -> 向量(全峰长)

    print(f"\n参与类型({len(big)})")
    for c in big:
        m = ct_m == c
        Xc = Xm[m]
        nc = Xc.shape[0]
        arc = pd.Series(age_m[m]).rank(method="average").to_numpy(
            dtype=np.float64)
        det = np.bincount(Xc.indices, minlength=Xc.shape[1]) / nc
        idx = np.where(det >= DET_MIN)[0]
        sub = Xc[:, idx].tocsc()
        out = {e: np.full(Xc.shape[1], np.nan) for e in cols}
        for s in range(0, len(idx), CHUNK):
            e = min(s + CHUNK, len(idx))
            blk = sub[:, s:e].toarray().astype(np.float64)
            out["raw"][idx[s:e]] = spearman_avg_tie(blk, arc)
            out["corr"][idx[s:e]] = spearman_avg_tie(
                resid_on(blk, zlog[m]), arc)
            b = (blk > 0).astype(np.float64)
            out["bin_raw"][idx[s:e]] = spearman_avg_tie(b, arc)
            out["bin_corr"][idx[s:e]] = spearman_avg_tie(
                resid_on(b, zlog[m]), arc)
        for e in cols:
            rho_store[e][c] = out[e]
        rv = {e: out[e][~np.isnan(out[e])] for e in cols}
        print(f"  {c}: n={nc} 检出峰 {len(rv['raw'])} | "
              f"raw med {np.median(rv['raw']):+.3f} → "
              f"corr med {np.median(rv['corr']):+.3f} | "
              f"corr close {int((rv['corr'] <= -RHO_TH).sum())} / "
              f"open {int((rv['corr'] >= RHO_TH).sum())}")

    # 宽表 + 汇总
    wide = {}
    for e in cols:
        for c in big:
            wide[f"{c}|{e}"] = rho_store[e][c]
    pd.DataFrame(wide, index=peaks).to_csv(
        os.path.join(RES, "kidney_atac_type_rho.csv.gz"),
        compression="gzip")

    rows = []
    for c in big:
        rr = {e: rho_store[e][c] for e in cols}
        rv = {e: rr[e][~np.isnan(rr[e])] for e in cols}
        rows.append({
            "cell_type": c,
            "n_cells": int((ct_m == c).sum()),
            "n_peaks_type_det": len(rv["raw"]),
            "median_rho_raw": float(np.median(rv["raw"])),
            "median_rho_corr": float(np.median(rv["corr"])),
            "median_rho_bin_corr": float(np.median(rv["bin_corr"])),
            "q999_abs_rho_raw": float(np.quantile(np.abs(rv["raw"]), 0.999)),
            "q999_abs_rho_corr": float(np.quantile(np.abs(rv["corr"]), 0.999)),
            "n_close_corr": int((rv["corr"] <= -RHO_TH).sum()),
            "n_open_corr": int((rv["corr"] >= RHO_TH).sum()),
            "n_close_bin_corr": int((rv["bin_corr"] <= -RHO_TH).sum()),
        })
    df_sum = pd.DataFrame(rows).sort_values("n_close_corr", ascending=False)
    df_sum.to_csv(os.path.join(RES, "kidney_atac_type_drift_summary.csv"),
                  index=False)
    print("\n肾逐类型汇总（corr 口径）:")
    print(df_sum.to_string(index=False))

    # ---------- 4) 池化（全局检出峰）+ 模块 3 复核 ----------
    det_all = np.bincount(Xm.indices, minlength=Xm.shape[1]) / n_m
    gidx = np.where(det_all >= DET_MIN)[0]
    print(f"\n全局检出峰: {len(gidx)}（14 脚本同口径）")
    arc_p = pd.Series(age_m).rank(method="average").to_numpy(dtype=np.float64)
    subg = Xm[:, gidx].tocsc()
    pooled = {e: np.full(len(gidx), np.nan) for e in cols}
    for s in range(0, len(gidx), CHUNK):
        e = min(s + CHUNK, len(gidx))
        blk = subg[:, s:e].toarray().astype(np.float64)
        cov = np.hstack([pd.get_dummies(ct_m, dtype=np.float64).to_numpy(),
                         zlog])
        pooled["raw"][s:e] = spearman_avg_tie(blk, arc_p)
        pooled["corr"][s:e] = spearman_avg_tie(resid_on(blk, cov), arc_p)
        b = (blk > 0).astype(np.float64)
        pooled["bin_raw"][s:e] = spearman_avg_tie(b, arc_p)
        pooled["bin_corr"][s:e] = spearman_avg_tie(resid_on(b, cov), arc_p)
        if (s // CHUNK) % 4 == 0:
            print(f"  池化块 {s}/{len(gidx)}")
    for e in cols:
        v = pooled[e]
        print(f"池化 {e}: median {np.median(v):+.4f}, "
              f"|rho|>=0.11 {(np.abs(v) >= RHO_TH).mean():.1%}, "
              f"close {int((v <= -RHO_TH).sum())}, "
              f"open {int((v >= RHO_TH).sum())}")

    # 模块 3（argsort 旧口径）复核
    df_old = pd.read_csv(RESID)
    old_map = dict(zip(df_old["peak"].astype(str),
                       df_old["rho_resid_age"]))
    old_pk = df_old["peak"].astype(str).to_numpy()
    pos_of = {p: i for i, p in enumerate(peaks)}
    gpos = np.array([pos_of[p] for p in old_pk])
    new_df = pd.DataFrame({
        "peak": old_pk,
        "rho_argsort_old": df_old["rho_resid_age"].to_numpy(),
        "rho_raw": pooled["raw"][np.searchsorted(gidx, gpos)],
        "rho_corr": pooled["corr"][np.searchsorted(gidx, gpos)],
        "rho_bin_corr": pooled["bin_corr"][np.searchsorted(gidx, gpos)],
    })
    n_old_close = int((new_df["rho_argsort_old"] <= -RHO_TH).sum())
    n_keep_raw = int(((new_df["rho_argsort_old"] <= -RHO_TH)
                      & (new_df["rho_raw"] <= -RHO_TH)).sum())
    n_keep_corr = int(((new_df["rho_argsort_old"] <= -RHO_TH)
                       & (new_df["rho_corr"] <= -RHO_TH)).sum())
    n_keep_bin = int(((new_df["rho_argsort_old"] <= -RHO_TH)
                      & (new_df["rho_bin_corr"] <= -RHO_TH)).sum())
    print(f"\n模块 3 旧口径 closing {n_old_close} → 新口径存留: "
          f"raw {n_keep_raw}, corr {n_keep_corr}, bin_corr {n_keep_bin}")
    pd.DataFrame([{
        "n_close_old_argsort": n_old_close,
        "n_keep_raw": n_keep_raw,
        "n_keep_corr": n_keep_corr,
        "n_keep_bin_corr": n_keep_bin,
        "new_close_raw": int((new_df["rho_raw"] <= -RHO_TH).sum()),
        "new_close_corr": int((new_df["rho_corr"] <= -RHO_TH).sum()),
        "new_close_bin_corr": int((new_df["rho_bin_corr"] <= -RHO_TH).sum()),
    }]).to_csv(os.path.join(RES, "atac_module3_tie_robustness.csv"),
               index=False)
    new_df.to_csv(os.path.join(RES, "atac_age_drift_peaks_reestimated.csv"),
                  index=False)

    # 类型内支撑：corr 口径池化 |rho|>=0.11 的峰中，max 逐类型 corr |rho|>=0.11
    tm = np.stack([np.nan_to_num(rho_store["corr"][c], nan=0.0) for c in big])
    max_type_corr = tm.max(axis=0)
    sig_pool = (np.nan_to_num(pooled["corr"], nan=0.0) >= RHO_TH)
    intrinsic = int((max_type_corr[gidx][sig_pool] >= RHO_TH).sum())
    print(f"池化 corr 显著峰 {int(sig_pool.sum())} 中类型内支撑 "
          f"|rho|>=0.11: {intrinsic}")

    # ---------- 5) 肝对照 + 跨器官表 ----------
    lrho = pd.read_csv(LIVER_RHO)
    lvals = {}
    for c in lrho.columns[1:]:
        v = lrho[c].dropna().to_numpy()
        lvals[c] = v
    lq999 = {c: float(np.quantile(np.abs(v), 0.999)) for c, v in lvals.items()}
    lmed = {c: float(np.median(v)) for c, v in lvals.items()}
    print(f"\n肝逐类型 (rankdata 口径复核自 type_rho.csv.gz): "
          f"median 范围 [{min(lmed.values()):+.4f}, {max(lmed.values()):+.4f}], "
          f"q99.9|rho| 范围 [{min(lq999.values()):.4f}, {max(lq999.values()):.4f}]")

    lm = pd.read_csv(LIVER_META)
    lm = lm[lm["PassQC"] == 1]
    lage = lm["age"].astype(str).to_numpy()
    lct = lm["cell_type"].astype(str).to_numpy()
    ly = pd.Series(lct[lage == "young"]).value_counts(normalize=True) * 100
    lg = pd.Series(lct[lage == "geriatric"]).value_counts(normalize=True) * 100
    lpp = (lg.reindex(ly.index).fillna(0) - ly).abs()

    lsum = pd.read_csv(LIVER_SUM)
    kq999 = df_sum["q999_abs_rho_corr"].max()
    comp_rows = [
        ("organ", "GSE252772 kidney multiome", "GSE328206 liver archR"),
        ("mature_age_span", "12w/52w/92w (3 stages)", "11w-122w (5 stages)"),
        ("n_mature_samples", int(len(set(sample_m))), 40),
        ("age_sample_confound", "52w/92w 各 1 样本（完全混淆）",
         "每档 8 样本（4M/4F）"),
        ("largest_type_composition_change_pp",
         round(float(d_pp.max()), 1), round(float(lpp.max()), 1)),
        ("type_with_largest_change", d_pp.idxmax(), lpp.idxmax()),
        ("type_median_rho_range_raw",
         f"[{df_sum['median_rho_raw'].min():+.3f}, "
         f"{df_sum['median_rho_raw'].max():+.3f}]",
         f"[{min(lmed.values()):+.4f}, {max(lmed.values()):+.4f}]"),
        ("max_q999_abs_type_rho", round(float(kq999), 4),
         round(max(lq999.values()), 4)),
        ("total_closing_per_type_corr",
         int(df_sum["n_close_corr"].sum()),
         int(lsum["n_close_le_m011"].sum())),
        ("pool_close_raw_vs_corr",
         f"{int((pooled['raw'] <= -RHO_TH).sum())} vs "
         f"{int((pooled['corr'] <= -RHO_TH).sum())}", "n/a"),
        ("module3_old_closing_survival",
         f"{n_keep_raw}/raw, {n_keep_corr}/corr, {n_keep_bin}/bin",
         "n/a"),
        ("intrinsic_support_of_pool_sig", intrinsic, "n/a"),
    ]
    pd.DataFrame(comp_rows, columns=["metric", "kidney", "liver"]).to_csv(
        os.path.join(RES, "crossorgan_composition_vs_intrinsic.csv"),
        index=False)
    print("\n跨器官对比表已写入。")


if __name__ == "__main__":
    main()
