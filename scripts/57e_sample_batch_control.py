"""57e 阴性对照（修正版）：同龄样本间（12w F1 vs M1）batch/sex 效应 vs 年龄效应。

设计修正：年龄效应须在全成熟期（3 stage）上计算，与对照共用同一峰集
（12w 大类型池内检出≥5%）。逐类型年龄统计直接取自 57 终版存储表
（kidney_atac_type_rho.csv.gz corr 列，类型内检出峰集）。
另加：年龄 open/close 峰集与对照 open/close 峰集的 Fisher 重叠
（若年龄信号只是样本签名的再现，重叠应显著富集）。

输出: results/atac_sample_batch_control.csv
      results/atac_age_vs_batch_overlap.csv
"""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
TYPE_RHO = os.path.join(RES, "kidney_atac_type_rho.csv.gz")

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500
MIN_PER_CT_SAMPLE = 300
DET_MIN = 0.05
CHUNK = 500
RHO_TH = 0.11


def spearman_avg_tie(Xc, lab_rank):
    rnk = pd.DataFrame(Xc).rank(axis=0, method="average").to_numpy(
        dtype=np.float64)
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = lab_rank - lab_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def resid_on(Xc, cov):
    Z = np.hstack([np.ones((Xc.shape[0], 1), dtype=np.float64), cov])
    coef = np.linalg.pinv(Z.T @ Z) @ (Z.T @ Xc)
    return Xc - Z @ coef


def stats(v, tag):
    v = v[~np.isnan(v)]
    return {"set": tag, "n_peaks": len(v),
            "median_abs_rho": float(np.median(np.abs(v))),
            "q99_abs_rho": float(np.quantile(np.abs(v), 0.99)),
            "frac_ge_011": float((np.abs(v) >= RHO_TH).mean()),
            "n_close": int((v <= -RHO_TH).sum()),
            "n_open": int((v >= RHO_TH).sum())}


def main():
    adata = ad.read_h5ad(ATA)
    obs = adata.obs
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr().astype(np.float32)
    mm = obs["stage"].isin(MATURE).to_numpy()
    Xm = X[mm]
    tot = np.asarray(Xm.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    Xm.data *= np.repeat(scale, np.diff(Xm.indptr))
    np.log1p(Xm.data, out=Xm.data)
    nz = np.asarray((Xm > 0).sum(axis=1)).ravel().astype(np.float64)
    zlog = np.log1p(nz)[:, None]
    ct_m = obs["celltype_rough"].astype(str).to_numpy()[mm]
    stage_m = obs["stage"].astype(str).to_numpy()[mm]
    age_m = pd.Series(stage_m).map(AGE_MAP).astype(float).to_numpy()
    sample_m = obs["sample"].astype(str).to_numpy()[mm]

    big = [c for c, n in pd.Series(ct_m).value_counts().items()
           if n >= MIN_CELLS_CT]

    # ---------- 12w 对照子集 ----------
    m12 = stage_m == "mature_12w"
    ct12 = ct_m[m12]
    smp12 = sample_m[m12]
    ct_use12 = np.isin(ct12, big)
    t12 = pd.crosstab(ct12[ct_use12], smp12[ct_use12])
    cts_ok = t12[(t12 > MIN_PER_CT_SAMPLE).all(axis=1)].index.tolist()
    print(f"12w 细胞 {int(m12.sum())}, 对照类型({len(cts_ok)}): {cts_ok}")

    Xm12 = Xm[m12]
    # 峰集：全局检出≥5%（全成熟期，与 57 终版池化一致；避免 12w 峰集
    # 对 age-open 峰的 ascertainment 偏差）
    det_all = np.bincount(Xm.indices, minlength=Xm.shape[1]) / Xm.shape[0]
    gidx = np.where(det_all >= DET_MIN)[0]
    print(f"全局检出峰: {len(gidx)}")

    sub12 = Xm12[ct_use12][:, gidx].tocsc()
    lab_s = pd.Series(pd.Series(smp12[ct_use12]).astype("category")
                      .cat.codes).rank(method="average").to_numpy(
        dtype=np.float64)
    cov12 = np.hstack([pd.get_dummies(ct12[ct_use12],
                                      dtype=np.float64).to_numpy(),
                       zlog[m12][ct_use12]])
    rho_s = np.full(len(gidx), np.nan)
    for s in range(0, len(gidx), CHUNK):
        e = min(s + CHUNK, len(gidx))
        blk = sub12[:, s:e].toarray().astype(np.float64)
        rho_s[s:e] = spearman_avg_tie(resid_on(blk, cov12), lab_s)

    # ---------- 年龄效应：全成熟期，同峰集 ----------
    cu = np.isin(ct_m, big)
    arc_a = pd.Series(age_m[cu]).rank(method="average").to_numpy(
        dtype=np.float64)
    cov_a = np.hstack([pd.get_dummies(ct_m[cu], dtype=np.float64).to_numpy(),
                       zlog[cu]])
    suba = Xm[cu][:, gidx].tocsc()
    rho_a = np.full(len(gidx), np.nan)
    for s in range(0, len(gidx), CHUNK):
        e = min(s + CHUNK, len(gidx))
        blk = suba[:, s:e].toarray().astype(np.float64)
        rho_a[s:e] = spearman_avg_tie(resid_on(blk, cov_a), arc_a)
        if (s // CHUNK) % 8 == 0:
            print(f"  年龄块 {s}/{len(gidx)}")

    rows = [stats(rho_s, "control_sample_F1vsM1_12w_pooled"),
            stats(rho_a, "age_corr_fullmature_samepeaks_pooled")]
    print(f"\n对照(同龄样本) pooled: frac>=0.11="
          f"{rows[0]['frac_ge_011']:.1%}, close/open="
          f"{rows[0]['n_close']}/{rows[0]['n_open']}")
    print(f"年龄(全成熟期, 同峰集): frac>=0.11="
          f"{rows[1]['frac_ge_011']:.1%}, close/open="
          f"{rows[1]['n_close']}/{rows[1]['n_open']}")

    # ---------- 逐类型：对照(12w) + 年龄(取自 57 存储表) ----------
    trho = pd.read_csv(TYPE_RHO, index_col=0)
    for c in cts_ok:
        mt = ct12 == c
        Xt = Xm12[mt]
        dett = np.bincount(Xt.indices, minlength=Xt.shape[1]) / Xt.shape[0]
        idx = np.where(dett >= DET_MIN)[0]
        subt = Xt[:, idx].tocsc()
        lab_t = pd.Series(pd.Series(smp12[mt]).astype("category")
                          .cat.codes).rank(method="average").to_numpy(
            dtype=np.float64)
        zt = zlog[m12][mt]
        rs = np.full(len(idx), np.nan)
        for s in range(0, len(idx), CHUNK):
            e = min(s + CHUNK, len(idx))
            blk = subt[:, s:e].toarray().astype(np.float64)
            rs[s:e] = spearman_avg_tie(resid_on(blk, zt), lab_t)
        rows.append(stats(rs, f"control_sample_{c}_12w"))
        col = f"{c}|corr"
        va = trho[col].dropna().to_numpy()
        rows.append({"set": f"age_corr_{c}_fullmature_57table",
                     "n_peaks": len(va),
                     "median_abs_rho": float(np.median(np.abs(va))),
                     "q99_abs_rho": float(np.quantile(np.abs(va), 0.99)),
                     "frac_ge_011": float((np.abs(va) >= RHO_TH).mean()),
                     "n_close": int((va <= -RHO_TH).sum()),
                     "n_open": int((va >= RHO_TH).sum())})
        r1, r2 = rows[-2], rows[-1]
        print(f"  {c}: 对照 frac={r1['frac_ge_011']:.1%} "
              f"med|rho|={r1['median_abs_rho']:.4f} | 年龄(57 表) "
              f"frac={r2['frac_ge_011']:.1%} med|rho|="
              f"{r2['median_abs_rho']:.4f}")

    pd.DataFrame(rows).to_csv(
        os.path.join(RES, "atac_sample_batch_control.csv"), index=False)

    # ---------- 峰集重叠 Fisher：年龄信号是否为样本签名再现 ----------
    pk12 = adata.var_names.astype(str).to_numpy()[gidx]
    a_open = rho_a >= RHO_TH
    a_close = rho_a <= -RHO_TH
    s_open = rho_s >= RHO_TH
    s_close = rho_s <= -RHO_TH
    ov_rows = []
    for nm, amask, smask in [
            ("age_open_vs_ctrl_open", a_open, s_open),
            ("age_open_vs_ctrl_close", a_open, s_close),
            ("age_close_vs_ctrl_close", a_close, s_close),
            ("age_close_vs_ctrl_open", a_close, s_open)]:
        a = int((amask & smask).sum())
        b = int((amask & ~smask).sum())
        cc = int((~amask & smask).sum())
        d = int((~amask & ~smask).sum())
        orr, p = fisher_exact([[a, b], [cc, d]])
        ov_rows.append({"comparison": nm, "n_overlap": a,
                        "n_age_set": int(amask.sum()),
                        "n_ctrl_set": int(smask.sum()),
                        "odds_ratio": float(orr), "p": float(p)})
        print(f"  {nm}: overlap {a}, OR={orr:.2f}, p={p:.2e}")
    pd.DataFrame(ov_rows).to_csv(
        os.path.join(RES, "atac_age_vs_batch_overlap.csv"), index=False)
    print("\n已写 results/atac_sample_batch_control.csv + "
          "atac_age_vs_batch_overlap.csv")


if __name__ == "__main__":
    main()
