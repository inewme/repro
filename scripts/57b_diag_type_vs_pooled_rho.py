"""57b 诊断：肾逐类型 rho（57 脚本）vs 14 脚本池化残差化 rho 的矛盾定位。

三步：
  D1) CSV rho 分布与行数；与逐类型 rho 在共同峰上的逐峰对比（散点分箱）
  D2) 抽样 300 峰按 14 脚本原码重算池化残差化 rho，验证 CSV 可复现性
  D3) 细胞级混杂诊断：各类型内每细胞总片段数/检出峰数 vs 年龄
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
TYPE_RHO = RES + r"\kidney_atac_type_rho.csv.gz"
RESID = RES + r"\atac_age_drift_peaks.csv"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500


def main():
    tr = pd.read_csv(TYPE_RHO, index_col=0)
    rv = pd.read_csv(RESID)
    rv.index = rv["peak"].astype(str)
    print(f"CSV 行数 {len(rv)}, 逐类型表 {tr.shape}")

    # ---------- D1 ----------
    r = rv["rho_resid_age"].to_numpy()
    print("\n[D1] 残差化 rho 分布: 中位 {:+.4f} | q25 {:.4f} q75 {:.4f} | "
          "|rho|>=0.11: {:.1%}".format(
              np.median(r), np.quantile(r, 0.25), np.quantile(r, 0.75),
              (np.abs(r) >= 0.11).mean()))
    common = tr.index.intersection(rv.index)
    print(f"共同峰: {len(common)} (逐类型表检出峰并集中有 "
          f"{tr.notna().any(axis=1).sum()} 个)")
    sub = tr.loc[common, "pt_s1"]
    m = sub.notna() & rv.loc[common, "rho_resid_age"].notna()
    x = sub[m].to_numpy()
    y = rv.loc[common, "rho_resid_age"].to_numpy()[m.to_numpy()]
    print(f"pt_s1 检出且在 CSV 中: {m.sum()}")
    print("  |pt_s1 rho| 分箱 → CSV rho 中位:")
    for lo, hi in [(0.11, 0.2), (0.2, 0.3), (0.3, 0.5), (0.5, 1.0)]:
        sel = (np.abs(x) >= lo) & (np.abs(x) < hi)
        if sel.sum():
            print(f"    [{lo},{hi}): n={sel.sum()}, "
                  f"median csv rho={np.median(y[sel]):+.4f}, "
                  f"median type rho={np.median(x[sel]):+.4f}")

    # ---------- D2: 按 14 脚本原码重算 300 峰 ----------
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
    n_m = Xm.shape[0]
    det = np.bincount(Xm.indices, minlength=Xm.shape[1]) / n_m
    keep_pk = det >= 0.05
    ct_m = obs["celltype_rough"].astype(str).to_numpy()[mm]
    age_m = obs["stage"].map(AGE_MAP).astype(float).to_numpy()[mm]
    big = [c for c, n in pd.Series(ct_m).value_counts().items()
           if n >= MIN_CELLS_CT]
    ct_use = np.isin(ct_m, big)
    ar = np.argsort(np.argsort(age_m[ct_use])).astype(np.float32)
    print(f"\n[D2] 14 脚本口径: 全局检出峰 {keep_pk.sum()}, 残差化细胞 "
          f"{ct_use.sum()}")

    C = np.hstack([pd.get_dummies(ct_m[ct_use], dtype=np.float64).to_numpy(),
                   np.ones((ct_use.sum(), 1))])
    CTC_pinv = np.linalg.pinv(C.T @ C)
    sub_all = Xm[ct_use]

    sample_pk = np.where(keep_pk)[0]
    rng = np.random.default_rng(0)
    samp = rng.choice(sample_pk, size=min(300, len(sample_pk)), replace=False)
    samp.sort()
    blk = sub_all[:, samp].toarray()
    coef = CTC_pinv @ (C.T @ blk)
    blk = blk - C @ coef

    def spearman_chunk(Xc, age_rank):
        order = np.argsort(Xc, axis=0, kind="stable")
        rnk = np.empty_like(Xc, dtype=np.float32)
        rnk[order, np.arange(Xc.shape[1])[None, :]] = \
            np.arange(len(Xc), dtype=np.float32)[:, None]
        rnk -= rnk.mean(axis=0, keepdims=True)
        a = age_rank - age_rank.mean()
        den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
        return (rnk.T @ a) / den

    rho_re = spearman_chunk(blk, ar)
    peaks_all = adata.var_names.astype(str).to_numpy()
    csv_map = rv["rho_resid_age"]
    chk = []
    for j, pki in enumerate(samp):
        p = peaks_all[pki]
        if p in csv_map.index:
            chk.append((csv_map.loc[p], rho_re[j]))
    chk = np.array(chk)
    print(f"重算 {len(chk)} 峰: 与 CSV 一致性 r="
          f"{np.corrcoef(chk[:, 0], chk[:, 1])[0, 1]:.4f}, "
          f"max|diff|={np.abs(chk[:, 0] - chk[:, 1]).max():.4f} "
          f"(一致→CSV 可复现；矛盾在口径本身)")

    # 关键：全局检出峰的逐类型 rho 中位（57 口径）
    tr_g = tr.loc[tr.index.isin(peaks_all[keep_pk])]
    print(f"\n全局检出峰∩逐类型表: {len(tr_g)}")
    print("全局检出峰上的逐类型 rho 中位（57 口径）:")
    for c in tr_g.columns:
        v = tr_g[c].dropna()
        print(f"  {c}: median {np.median(v):+.4f} (n={len(v)})")

    # ---------- D3: 细胞级混杂 ----------
    print("\n[D3] 每细胞检出峰数 / 总片段 vs 年龄（类型内 Spearman）:")
    nzp = np.asarray((Xm > 0).sum(axis=1)).ravel()
    frag = tot
    arcs = np.argsort(np.argsort(age_m)).astype(np.float32)

    def sp1(v, a):
        rv_ = pd.Series(v).rank().to_numpy()
        av = pd.Series(a).rank().to_numpy()
        rv_ -= rv_.mean(); av -= av.mean()
        return float((rv_ * av).sum() /
                     np.sqrt((rv_ ** 2).sum() * (av ** 2).sum()) + 1e-12)

    for c in big:
        m = ct_m == c
        if m.sum() < MIN_CELLS_CT:
            continue
        print(f"  {c}: nz_peaks rho={sp1(nzp[m], arcs[m]):+.3f}, "
              f"total_frags rho={sp1(frag[m], arcs[m]):+.3f}")
    # 各类型 × stage 的 nz_peaks 中位
    df_nz = pd.DataFrame({"ct": ct_m, "stage": obs["stage"].to_numpy()[mm],
                          "nz": nzp})
    piv = df_nz[df_nz["ct"].isin(big)].pivot_table(
        index="ct", columns="stage", values="nz", aggfunc="median")
    piv = piv.reindex(columns=MATURE)
    print("\n每细胞检出峰数中位（类型 × stage）:")
    print(piv.to_string())


if __name__ == "__main__":
    main()
