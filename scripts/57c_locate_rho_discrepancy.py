"""57c 定位：同一峰上 逐步分解 逐类型 rho / 池化 rho / 残差化 rho 的矛盾。

  E1) 3 个宽峰 × 全口径分解：逐类型 v-Spearman、逐类型 resid-Spearman
      （应相等）、池化 v-Spearman、池化 resid-Spearman（应≈CSV）、
      逐类型残差均值 × stage 表
  E2) 样本级 QC：每样本细胞数 / 总片段中位 / 检出峰中位 / 宽峰 median
      logCP10k，按 stage 分组 → 批次伪影检查
  E3) pt_s1 峰级 det-by-stage：宽峰检出率是否随年龄塌缩
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
RESID = RES + r"\atac_age_drift_peaks.csv"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500


def main():
    rv = pd.read_csv(RESID).set_index("peak")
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
    sample_m = obs["sample"].astype(str).to_numpy()[mm]
    big = [c for c, n in pd.Series(ct_m).value_counts().items()
           if n >= MIN_CELLS_CT]
    peaks_all = adata.var_names.astype(str).to_numpy()

    # 宽峰样本：CSV 中 det_rate 高、rho_resid≈-0.08
    cand = rv[(rv["det_rate"] > 0.3) & (rv["rho_resid_age"].between(-0.10, -0.06))]
    sel_pk = cand.index[:3].tolist()
    print(f"[E1] 选峰: {sel_pk}")
    pk_pos = {p: i for i, p in enumerate(peaks_all)}
    sub = Xm[:, [pk_pos[p] for p in sel_pk]].toarray()

    for j, p in enumerate(sel_pk):
        v = sub[:, j]
        print(f"\n峰 {p} (CSV rho={rv.loc[p, 'rho_resid_age']:+.4f}, "
              f"det={rv.loc[p, 'det_rate']:.2f})")
        dfp = pd.DataFrame({"v": v, "ct": ct_m, "age": age_m, "st": stage_m})
        dfp = dfp[dfp["ct"].isin(big)]
        pooled_v = spearmanr(dfp["v"], dfp["age"]).statistic
        mu = dfp.groupby("ct")["v"].transform("mean")
        dfp["resid"] = dfp["v"] - mu
        pooled_r = spearmanr(dfp["resid"], dfp["age"]).statistic
        print(f"  池化 v-Spearman={pooled_v:+.4f} | "
              f"池化 resid-Spearman={pooled_r:+.4f}")
        for c in ["pt_s1", "talm", "stroma", "dct", "endothelial"]:
            d = dfp[dfp["ct"] == c]
            if len(d) < 200:
                continue
            sv = spearmanr(d["v"], d["age"]).statistic
            sr = spearmanr(d["resid"], d["age"]).statistic
            pv = d.groupby("st")["v"].mean().reindex(MATURE)
            pd_ = d.groupby("st")["v"].apply(lambda x: (x > 0).mean()).reindex(MATURE)
            print(f"  {c}: v-rho={sv:+.3f} resid-rho={sr:+.3f} | "
                  f"mean by stage {pv.round(3).tolist()} | det {pd_.round(2).tolist()}")

    # ---------- E2: 样本级 QC ----------
    nzp = np.asarray((Xm > 0).sum(axis=1)).ravel()
    # 宽峰 median logCP10k（检出≥30% 的峰集合近似：det≥0.3）
    det_all = np.bincount(Xm.indices, minlength=Xm.shape[1]) / Xm.shape[0]
    broad = np.where(det_all >= 0.3)[0]
    Xb = Xm[:, broad]
    broad_med = np.asarray(Xb.sum(axis=1)).ravel() / max(len(broad), 1)
    qc = pd.DataFrame({"sample": sample_m, "stage": stage_m, "nz": nzp,
                       "frag": tot, "broad": broad_med})
    g = qc.groupby(["stage", "sample"]).agg(
        n=("nz", "size"), nz_med=("nz", "median"),
        frag_med=("frag", "median"), broad_med=("broad", "median"))
    print(f"\n[E2] 样本级 QC（宽峰数 {len(broad)}）:")
    print(g.round(1).to_string())

    # ---------- E3: pt_s1 宽峰 det by stage ----------
    m_pt = ct_m == "pt_s1"
    st_pt = stage_m[m_pt]
    det_by_stage = {}
    for st in MATURE:
        ms = st_pt == st
        det_by_stage[st] = np.bincount(Xm[m_pt][ms].indices,
                                       minlength=Xm.shape[1]) / max(ms.sum(), 1)
    dfd = pd.DataFrame(det_by_stage)
    dd = (dfd[MATURE[2]] - dfd[MATURE[0]])
    print(f"\n[E3] pt_s1 逐峰检出率 12w→92w 变化: 中位 {dd.median():+.3f}, "
          f"q10 {dd.quantile(0.1):+.3f}, q90 {dd.quantile(0.9):+.3f}")
    # 年龄组间每细胞 nz 分布（pt_s1）
    print("pt_s1 每细胞检出峰数分位（by stage）:")
    for st in MATURE:
        v = nzp[m_pt & (stage_m == st)]
        print(f"  {st}: n={len(v)} q25={np.quantile(v,0.25):.0f} "
              f"med={np.median(v):.0f} q75={np.quantile(v,0.75):.0f}")


if __name__ == "__main__":
    main()
