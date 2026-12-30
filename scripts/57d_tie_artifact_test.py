"""57d 验证：argsort 秩（不处理并列）在零膨胀 ATAC 列上的伪影。

四个变体（同一批 pt_s1 检出峰）：
  a1 argsort 秩（57/14 现行）       a2 平均并列秩（正确 Spearman）
  b1 a1 + 行随机置换               b2 a2 + 行随机置换
若 a1 与 b1 差异大 → 原始细胞顺序与年龄相关 → 伪影确认。
另报：行号-年龄相关、池化残差化两变体。
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
RESID = RES + r"\atac_age_drift_peaks.csv"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500
CT = "pt_s1"
N_SAMP = 400


def rho_argsort(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    order = np.argsort(Xc, axis=0, kind="stable")
    rnk = np.empty_like(Xc, dtype=np.float32)
    rnk[order, np.arange(Xc.shape[1])[None, :]] = \
        np.arange(len(Xc), dtype=np.float32)[:, None]
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = age_rank - age_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def rho_avg_tie(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    rnk = pd.DataFrame(Xc).rank(axis=0, method="average").to_numpy(
        dtype=np.float32)
    rnk -= rnk.mean(axis=0, keepdims=True)
    ar = pd.Series(age_rank).rank(method="average").to_numpy(dtype=np.float32)
    a = ar - ar.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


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
    ct_m = obs["celltype_rough"].astype(str).to_numpy()[mm]
    stage_m = obs["stage"].astype(str).to_numpy()[mm]
    age_m = pd.Series(stage_m).map(AGE_MAP).astype(float).to_numpy()
    peaks_all = adata.var_names.astype(str).to_numpy()

    m_ct = ct_m == CT
    Xc = Xm[m_ct]
    n = Xc.shape[0]
    age_ct = age_m[m_ct]
    arc = np.argsort(np.argsort(age_ct)).astype(np.float32)
    det = np.bincount(Xc.indices, minlength=Xc.shape[1]) / n
    keep = np.where(det >= 0.05)[0]
    rng = np.random.default_rng(0)
    samp = rng.choice(keep, size=N_SAMP, replace=False)
    samp.sort()
    blk = Xc[:, samp].toarray()

    # 细胞原始顺序 vs 年龄
    rowidx = np.arange(n, dtype=np.float64)
    print(f"原始行号 vs 年龄 Spearman: "
          f"{pd.Series(rowidx).corr(pd.Series(age_ct)):+.3f}")
    print(f"阶段细胞顺序: {pd.Series(stage_m[m_ct]).value_counts().to_dict()}")

    perm = rng.permutation(n)
    r = {}
    r["a1 argsort"] = rho_argsort(blk, arc)
    r["a2 avg-tie"] = rho_avg_tie(blk, arc)
    r["b1 argsort+shuf"] = rho_argsort(blk[perm], arc[perm])
    r["b2 avg-tie+shuf"] = rho_avg_tie(blk[perm], arc[perm])
    for k, v in r.items():
        v = v[~np.isnan(v)]
        print(f"{k}: median {np.median(v):+.4f} q25 {np.quantile(v,0.25):+.4f} "
              f"q75 {np.quantile(v,0.75):+.4f} |rho|>=0.11 "
              f"{(np.abs(v)>=0.11).mean():.1%}")
    print(f"a1 vs b1 一致性 r={np.corrcoef(r['a1 argsort'], r['b1 argsort+shuf'])[0,1]:.4f}")
    print(f"a2 vs b2 一致性 r={np.corrcoef(r['a2 avg-tie'], r['b2 avg-tie+shuf'])[0,1]:.4f}")

    # 池化残差化两变体（同一批峰，14 脚本口径）
    big = [c for c, nn in pd.Series(ct_m).value_counts().items()
           if nn >= MIN_CELLS_CT]
    cu = np.isin(ct_m, big)
    Xu = Xm[cu]
    age_u = age_m[cu]
    ar_u = np.argsort(np.argsort(age_u)).astype(np.float32)
    C = np.hstack([pd.get_dummies(ct_m[cu], dtype=np.float64).to_numpy(),
                   np.ones((cu.sum(), 1))])
    Cp = np.linalg.pinv(C.T @ C)
    blk_all = Xu[:, samp].toarray()
    resid = blk_all - C @ (Cp @ (C.T @ blk_all))
    rp1 = rho_argsort(resid, ar_u)
    rp2 = rho_avg_tie(resid, ar_u)
    print(f"\n池化残差化 argsort: median {np.median(rp1):+.4f}")
    print(f"池化残差化 avg-tie: median {np.median(rp2):+.4f}")
    csv = pd.read_csv(RESID).set_index("peak")["rho_resid_age"]
    spk = peaks_all[samp]
    csv_v = csv.reindex(spk).to_numpy()
    ok = ~np.isnan(csv_v)
    print(f"CSV 对照: median {np.median(csv_v[ok]):+.4f}, "
          f"与池化残差化 argsort r={np.corrcoef(csv_v[ok], rp1[ok])[0,1]:.4f}")


if __name__ == "__main__":
    main()
