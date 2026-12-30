"""task35④敏感性：M-正交时钟 TMS_kidney-only 版本（62 的事后修订）。

动机（修订记录见 preregistered_m_orthogonal_clock.md）：62 主口径 en_all
rho=0.114，远低于 23 脚本同协议基线 0.668——dualaxis 混入 GSE153562
跨平台批次主导了误差。本版限制 TMS_kidney 子集（12037 细胞，
(age,bc16)→mouse.id 分组，同 23 平台），其余口径不变。
顺带诊断 A_sig 行 eta2=0.000 的原因（sig_score 常数？对齐错误？）。
输出: results/m_orthogonal_clock_benchmark_tms_only.csv
"""
from __future__ import annotations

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
    C = np.hstack([feats, np.ones((len(feats), 1))])
    coef, *_ = np.linalg.lstsq(C, pred - pred.mean(), rcond=None)
    r = C @ coef
    ss_res = float(((pred - pred.mean() - r) ** 2).sum())
    ss_tot = float(((pred - pred.mean()) ** 2).sum())
    return 1 - ss_res / ss_tot if ss_tot > 0 else np.nan


def main():
    a = ad.read_h5ad(DUAL)
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X.astype(np.float32))
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    det = np.asarray((X > 0).mean(axis=0)).ravel()
    keep = det >= 0.05

    obs = a.obs.copy()
    is_tms = (obs["src"] == "TMS_kidney").to_numpy()
    # sig 诊断
    sig_full = obs["sig_score"].to_numpy(dtype=float)
    print(f"sig_score: n_unique={len(np.unique(sig_full))}, "
          f"min={np.nanmin(sig_full):.3f}, max={np.nanmax(sig_full):.3f}, "
          f"zeros={int((sig_full == 0).sum())}/{len(sig_full)}")

    b = ad.read_h5ad(RAW_K, backed="r")
    bo = b.obs[["age", "mouse.id"]].copy()
    b.file.close()
    bo["bc16"] = [n.split("-")[0] for n in bo.index]
    bo["key"] = bo["age"].astype(str) + "|" + bo["bc16"]
    bo = bo[~bo["key"].duplicated(keep=False)].set_index("key")

    groups_all = []
    for src, name, age in zip(obs["src"], obs.index, obs["age"]):
        if src == "TMS_kidney":
            k = f"{age}|{str(name).split('-')[0]}"
            groups_all.append(bo["mouse.id"].get(k, np.nan))
        else:
            groups_all.append(np.nan)
    groups_all = pd.Series(groups_all, index=obs.index, dtype="object")

    valid = is_tms & ~pd.isna(groups_all)
    print(f"TMS 有效: {valid.sum()} 细胞, 组数={groups_all[valid].nunique()}")
    a = a[valid].copy()
    X = X[np.asarray(valid), :][:, keep]
    ages = a.obs["age_num"].to_numpy(dtype=float)
    cts = a.obs["ct"].astype(str).to_numpy()
    M = a.obs[M_COLS].to_numpy(dtype=np.float32)
    sig = a.obs["sig_score"].to_numpy(dtype=float)
    grp = groups_all[valid].to_numpy()
    print(f"矩阵: {X.shape}, 组数: {len(set(grp))}, ages={sorted(set(ages))}")

    ct_dum = pd.get_dummies(a.obs["ct"]).to_numpy(dtype=np.float32)
    C_ct = np.hstack([ct_dum, np.ones((X.shape[0], 1))]).astype(np.float32)
    C_m = np.hstack([M, ct_dum, np.ones((X.shape[0], 1))]).astype(np.float32)

    print("残差化(ct)...")
    coef, *_ = np.linalg.lstsq(C_ct, X.toarray(), rcond=None)
    X_ctresid = sp.csr_matrix(X.toarray() - C_ct @ coef)
    print("残差化(M+ct)...")
    coef2, *_ = np.linalg.lstsq(C_m, X.toarray(), rcond=None)
    X_mresid = sp.csr_matrix(X.toarray() - C_m @ coef2)
    del coef, coef2
    import gc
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
              f"eta2_M={e_m:.3f} (n_oof={int(ok.sum())})")
        return {"model": label, "age_spearman_oof": round(float(rho), 3),
                "age_R2_oof": round(float(r2), 3),
                "identity_leakage_eta2_ct": round(float(e_ct), 3),
                "m_leakage_eta2_linR2": round(float(e_m), 3),
                "n_cells": int(ok.sum())}

    rows = [run_en(X, "en_all"),
            run_en(X_ctresid, "en_ctresid"),
            run_en(X_mresid, "en_morth")]
    rho_sig = spearmanr(ages, sig).statistic
    rows.append({"model": "A_sig_score(dualaxis)",
                 "age_spearman_oof": round(float(rho_sig), 3),
                 "age_R2_oof": "",
                 "identity_leakage_eta2_ct": round(
                     float(eta2(sig, pd.Series(cts))), 3),
                 "m_leakage_eta2_linR2": round(
                     float(eta2_lin(sig.astype(np.float32), M)), 3),
                 "n_cells": len(sig)})
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\m_orthogonal_clock_benchmark_tms_only.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
