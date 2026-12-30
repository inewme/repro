"""task35④：M-正交年龄时钟（预注册 results/preregistered_m_orthogonal_clock.md）。

dualaxis h5ad（TMS_kidney 12037 + GSE153562 9031）：
  - 特征 = 检出率>=0.05 基因（normalize_total+log1p）
  - en_all / en_ctresid / en_morth 三模型同超参同折
  - TMS 细胞 (age, bc16)→raw Kidney mouse.id（重复键丢弃）；
    GSE153562 用 obs 名 batch 号分组
  - 参考行：sig_score（A 签名，非监督）
输出: results/m_orthogonal_clock_benchmark.csv
"""
from __future__ import annotations

import gc
import re
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.linear_model import ElasticNet
from sklearn.model_selection import GroupShuffleSplit

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
DUAL = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
RAW_K = rf"{DIR}\data\raw\TMS\Kidney.h5ad"
RES = rf"{DIR}\results"
M_COLS = ["m0", "m3", "m10", "m8", "m1"]


def eta2(pred: np.ndarray, groups: pd.Series) -> float:
    df = pd.DataFrame({"p": pred, "g": groups.values})
    gm = df.groupby("g")["p"].transform("mean")
    ss_b = float(((gm - df["p"].mean()) ** 2).sum())
    ss_t = float(((df["p"] - df["p"].mean()) ** 2).sum())
    return ss_b / ss_t if ss_t > 0 else np.nan


def eta2_lin(pred: np.ndarray, feats: np.ndarray) -> float:
    """预测值对连续特征的线性回归 R²。"""
    C = np.hstack([feats, np.ones((len(feats), 1))])
    coef, *_ = np.linalg.lstsq(C, pred - pred.mean(), rcond=None)
    r = C @ coef
    ss_res = float(((pred - pred.mean() - r) ** 2).sum())
    ss_tot = float(((pred - pred.mean()) ** 2).sum())
    return 1 - ss_res / ss_tot if ss_tot > 0 else np.nan


def main():
    a = ad.read_h5ad(DUAL)
    print(f"dualaxis: {a.shape}")
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X.astype(np.float32))
    # normalize + log1p
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    det = np.asarray((X > 0).mean(axis=0)).ravel()
    keep = det >= 0.05
    print(f"检出>=5% 基因: {keep.sum()}")

    obs = a.obs.copy()
    # 分组
    mouse_map = None
    b = ad.read_h5ad(RAW_K, backed="r")
    bo = b.obs[["age", "mouse.id"]].copy()
    b.file.close()
    bo["bc16"] = [n.split("-")[0] for n in bo.index]
    bo["key"] = bo["age"].astype(str) + "|" + bo["bc16"]
    bo = bo[~bo["key"].duplicated(keep=False)].set_index("key")
    keys_tms = obs["age"].astype(str) + "|" + [n.split("-")[0] for n in obs.index]
    groups = []
    for src, name, k in zip(obs["src"], obs.index, keys_tms):
        if src == "TMS_kidney":
            groups.append(bo["mouse.id"].get(k, np.nan))
        else:
            m = re.match(r"^(.+)_(\d+)_", str(name))
            groups.append(f"GSE_{m.group(1)}_{m.group(2)}" if m
                          else f"GSE_unk_{str(name)[:20]}")
    groups = pd.Series(groups, index=obs.index, dtype="object")
    print(f"分组缺失: {pd.isna(groups).sum()}")
    valid = ~pd.isna(groups)
    print(f"有效细胞: {valid.sum()}/{len(obs)}")

    a = a[valid].copy()
    X = X[np.asarray(valid), :][:, keep]
    ages = a.obs["age_num"].to_numpy(dtype=float)
    cts = a.obs["ct"].astype(str).to_numpy()
    M = a.obs[M_COLS].to_numpy(dtype=np.float32)
    sig = a.obs["sig_score"].to_numpy(dtype=float)
    grp = groups[valid].to_numpy()
    print(f"建模矩阵: {X.shape}, 组数: {len(set(grp))}")

    ct_dum = pd.get_dummies(a.obs["ct"]).to_numpy(dtype=np.float32)
    C_ct = np.hstack([ct_dum, np.ones((X.shape[0], 1))]).astype(np.float32)
    C_m = np.hstack([M, ct_dum, np.ones((X.shape[0], 1))]).astype(np.float32)

    print("残差化(ct)...")
    X_ct = X.astype(np.float32)
    coef, *_ = np.linalg.lstsq(C_ct, X_ct.toarray(), rcond=None)
    X_ctresid = sp.csr_matrix(X_ct.toarray() - C_ct @ coef)
    del X_ct
    gc.collect()
    print("残差化(M+ct)...")
    coef2, *_ = np.linalg.lstsq(C_m, X.toarray(), rcond=None)
    X_mresid = sp.csr_matrix(X.toarray() - C_m @ coef2)
    del coef, coef2
    gc.collect()

    gss = GroupShuffleSplit(n_splits=4, test_size=0.25, random_state=0)

    def run_en(Xm, label):
        oof = np.full(Xm.shape[0], np.nan)
        for tr, te in gss.split(Xm, ages, groups=grp):
            m = ElasticNet(alpha=0.1, l1_ratio=0.3, max_iter=5000,
                           random_state=0)
            m.fit(Xm[tr], ages[tr])
            oof[te] = m.predict(Xm[te])
        ok = ~np.isnan(oof)
        r2 = 1 - np.sum((ages[ok] - oof[ok]) ** 2) / np.sum(
            (ages[ok] - ages[ok].mean()) ** 2)
        rho = spearmanr(ages[ok], oof[ok]).statistic
        e_ct = eta2(oof[ok], pd.Series(cts[ok]))
        e_m = eta2_lin(oof[ok], M[ok])
        print(f"{label}: rho={rho:.3f} R2={r2:.3f} eta2_ct={e_ct:.3f} "
              f"eta2_M={e_m:.3f}")
        return {"model": label, "age_spearman_oof": round(float(rho), 3),
                "age_R2_oof": round(float(r2), 3),
                "identity_leakage_eta2_ct": round(float(e_ct), 3),
                "m_leakage_eta2_linR2": round(float(e_m), 3),
                "n_cells": int(ok.sum())}

    rows = [run_en(X, "en_all"),
            run_en(X_ctresid, "en_ctresid"),
            run_en(X_mresid, "en_morth")]
    rho_sig = spearmanr(ages, sig).statistic
    rows.append({"model": "A_sig_score(dualaxis)", "age_spearman_oof": "",
                 "age_R2_oof": "",
                 "identity_leakage_eta2_ct": round(
                     float(eta2(sig, pd.Series(cts))), 3),
                 "m_leakage_eta2_linR2": round(
                     float(eta2_lin(sig.astype(np.float32), M)), 3),
                 "n_cells": len(sig)})
    print(f"A_sig: rho={rho_sig:.3f}")
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\m_orthogonal_clock_benchmark.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
