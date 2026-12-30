"""68b: M2 审稿意见——A 轴签名基因排序（top500）的平均并列秩重审计。

背景：09_a_axis.py 的 A 轴签名（results/a_axis_signature_v3.csv，4023 个
panel 基因的 M 残差表达 vs 年龄 rho，|rho| top500）逐基因 Spearman 用
argsort 秩实现（并列值按原始细胞顺序赋秩）。TMS 下采样后细胞行序按
(src, age, ct) 字典序拼接——行序与年龄强相关，零膨胀基因列的大量并列
秩按行序打破会引入系统偏倚（与 57d 诊断的 ATAC 伪影同类）。审稿 M2
要求以 average-tie 秩重审计签名排序稳定性。

方法（复用 09 冻结产物，仅改秩实现，其余口径逐位一致）：
  - M 坐标取 09 冻结产物 data/processed/aging_kidney_dualaxis.h5ad 的
    obs m0/m3/m10/m8/m1（scVI latent，不再重训）；
  - panel 基因（= a_axis_signature_v3.csv 全部 4023 基因）logCP10k+log1p
    后对 [M 坐标 + ct 哑变量 + src 哑变量 + 截距] lstsq 残差化（同 09）；
  - 旧口径复刻：09 的 argsort 秩逐位复刻，与 CSV rho 对账；
  - 新口径：scipy.stats.rankdata 平均并列秩（表达列与年龄均处理并列）；
  - 集合层面：新 top500 vs 旧 top500 的 Jaccard（up/down/合并）；
  - 关键统计量：TMS 分层加权 rho（逐类型 scipy spearmanr 后按 n 加权，
    11_crosstissue_brain.py 口径），旧签名复刻值应对上
    a_axis_stratified_v3.csv 的 0.296(sig_score)/0.298(A1)；
    A1 以同法（签名子空间 PCA+符号对齐）重算。

输入: data/processed/aging_kidney_dualaxis.h5ad
      results/a_axis_signature_v3.csv（旧签名 rho，4023 基因）
      results/a_axis_stratified_v3.csv（旧分层加权 rho，复核用）
输出: results/m2_asig_average_tie_audit.csv（逐基因新旧 rho）
      results/m2_asig_set_metrics.csv（集合层面指标）
      results/m2_asig_stratified.csv（分层加权 rho 新旧对比）
"""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr
from sklearn.decomposition import PCA

DUAL = r"D:\code\bioinformatics\repro\data\processed\aging_kidney_dualaxis.h5ad"
RES = r"D:\code\bioinformatics\repro\results"
M_DIMS = [0, 3, 10, 8, 1]          # 09 脚本 M-subspace（列顺序同 09）
N_SIG = 500                        # 签名基因数（09 同口径）
STRAT_MIN_N = 150                  # 11 脚本分层过滤
STRAT_MIN_AGE = 3


def rho_argsort09(Xr_t: np.ndarray, age_rank_t: np.ndarray) -> np.ndarray:
    """09 脚本签名 rho 计算原样复刻（argsort 秩，并列按行序打破）。"""
    Xt = Xr_t - Xr_t.mean(axis=0, keepdims=True)
    at = age_rank_t - age_rank_t.mean()
    return (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum())
                          + 1e-12)


def rho_avg_tie(Xr_t: np.ndarray, age_t: np.ndarray) -> np.ndarray:
    """scipy.stats.rankdata 平均并列秩 Spearman（表达列与年龄均处理并列）。"""
    rnk = rankdata(Xr_t, axis=0, method="average")
    ar = rankdata(age_t, method="average")
    Xt = rnk - rnk.mean(axis=0, keepdims=True)
    at = ar - ar.mean()
    return (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum())
                          + 1e-12)


def lognorm_inplace(adata: ad.AnnData):
    """09 脚本 lognorm_inplace 原样复刻（logCP10k + log1p）。"""
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    X.data *= np.repeat(scale, np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    adata.X = X
    return adata


def stratified_table(variant: str, score: np.ndarray, age: np.ndarray,
                     ct: np.ndarray, src: np.ndarray) -> list[dict]:
    """11_crosstissue_brain.py 分层口径：逐类型 spearmanr + 按 n 加权。"""
    rows = []
    for s in pd.unique(src):
        m0 = src == s
        zs = []
        for c in pd.unique(ct[m0]):
            m = m0 & (ct == c)
            g_age, g_sc = age[m], score[m]
            if len(g_age) < STRAT_MIN_N or pd.Series(g_age).nunique() < STRAT_MIN_AGE:
                continue
            r, p = spearmanr(g_sc, g_age)
            zs.append((c, int(m.sum()), float(r), float(p)))
            rows.append({"variant": variant, "src": s, "ct": c,
                         "n": int(m.sum()), "rho": round(float(r), 3),
                         "p": float(p), "weighted_rho": None})
        if zs:
            w = np.array([z[1] for z in zs])
            r = np.array([z[2] for z in zs])
            rows.append({"variant": variant, "src": s, "ct": "_weighted",
                         "n": int(w.sum()), "rho": None, "p": None,
                         "weighted_rho": round(float(np.sum(r * w) / w.sum()), 4)})
    return rows


def main():
    # ---------- 0) 旧签名载入 ----------
    sig_old = pd.read_csv(os.path.join(RES, "a_axis_signature_v3.csv"),
                          index_col=0)
    panel = sig_old.index.astype(str).to_numpy()          # 4023 panel 基因
    rho_old_csv = sig_old["rho_resid_age"].to_numpy()
    old_top500 = panel[:N_SIG]                            # CSV 已按 |rho| 降序
    w_old = rho_old_csv[:N_SIG]
    old_up = set(old_top500[w_old > 0])
    old_dn = set(old_top500[w_old < 0])
    print(f"旧签名: panel {len(panel)} 基因, top500 "
          f"(up {len(old_up)} / down {len(old_dn)})")

    # ---------- 1) 冻结产物载入 ----------
    adata = ad.read_h5ad(DUAL)
    obs = adata.obs
    print(f"dualaxis 冻结对象: {adata.shape}")
    assert set(panel) <= set(adata.var_names.astype(str)), \
        "panel 基因不在冻结对象 var 中"
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)

    a_view = ad.AnnData(X=X[:, pd.Index(adata.var_names.astype(str)).get_indexer(panel)].copy(),
                        obs=pd.DataFrame(index=obs.index),
                        var=pd.DataFrame(index=panel))
    lognorm_inplace(a_view)
    Xd = a_view.X.toarray() if sp.issparse(a_view.X) else np.asarray(a_view.X)
    m_coord = obs[[f"m{d}" for d in M_DIMS]].to_numpy(dtype=np.float64)
    cov = np.hstack([pd.get_dummies(obs["ct"], dtype=float).to_numpy(),
                     pd.get_dummies(obs["src"], dtype=float).to_numpy(),
                     np.ones((len(obs), 1))])
    C = np.hstack([np.asarray(m_coord, dtype=float), cov])
    coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr = Xd - C @ coef
    age = obs["age_num"].to_numpy(dtype=np.float64)
    is_tms = (obs["src"] == "TMS_kidney").to_numpy()
    ct = obs["ct"].astype(str).to_numpy()
    src = obs["src"].astype(str).to_numpy()
    print(f"残差化完成: Xr {Xr.shape}, TMS 细胞 {int(is_tms.sum())}")

    # ---------- 2) 旧口径复刻（09 argsort 秩逐位复刻）----------
    arank = np.argsort(np.argsort(age))
    order = np.argsort(Xr, axis=0, kind="stable")
    rnk = np.empty_like(Xr)
    rnk[order, np.arange(Xr.shape[1])[None, :]] = np.arange(len(Xr))[:, None]
    ar = np.argsort(arank, kind="stable")
    age_rank = np.empty(len(age))
    age_rank[ar] = np.arange(len(age))
    Xr_t = Xr[is_tms]
    rho_old_rep = rho_argsort09(rnk[is_tms], age_rank[is_tms])
    r_val = float(np.corrcoef(rho_old_rep, rho_old_csv)[0, 1])
    d_val = np.abs(rho_old_rep - rho_old_csv)
    print(f"旧口径复刻 vs CSV rho: r={r_val:.6f}, max|diff|={d_val.max():.3e}, "
          f"median|diff|={np.median(d_val):.3e}")

    # ---------- 3) 新口径（rankdata 平均并列秩）----------
    rho_new = rho_avg_tie(Xr_t, age[is_tms])
    r_shift = float(np.corrcoef(rho_old_rep, rho_new)[0, 1])
    print(f"新 vs 旧 rho: r={r_shift:.4f}, median|Δ|={np.median(np.abs(rho_new - rho_old_rep)):.4f}")

    # ---------- 4) top500 集合对比 ----------
    new_order = np.argsort(-np.abs(rho_new), kind="stable")[:N_SIG]
    new_top500 = panel[new_order]
    w_new = rho_new[new_order]
    new_up = set(new_top500[w_new > 0])
    new_dn = set(new_top500[w_new < 0])

    def jac(a: set, b: set) -> float:
        return len(a & b) / len(a | b) if (a | b) else float("nan")

    gidx_old = pd.Index(panel).get_indexer(old_top500)
    metrics = [
        ("n_panel_genes", len(panel)),
        ("n_old_top500", N_SIG),
        ("n_new_top500", N_SIG),
        ("n_overlap_top500", len(set(old_top500) & set(new_top500))),
        ("jaccard_top500_combined",
         jac(set(old_top500), set(new_top500))),
        ("n_up_old", len(old_up)), ("n_up_new", len(new_up)),
        ("n_overlap_up", len(old_up & new_up)),
        ("jaccard_up", jac(old_up, new_up)),
        ("n_down_old", len(old_dn)), ("n_down_new", len(new_dn)),
        ("n_overlap_down", len(old_dn & new_dn)),
        ("jaccard_down", jac(old_dn, new_dn)),
        ("pearson_r_rho_replica_vs_oldcsv", r_val),
        ("max_absdiff_rho_replica_vs_oldcsv", float(d_val.max())),
        ("pearson_r_rho_new_vs_oldcsv",
         float(np.corrcoef(rho_new, rho_old_csv)[0, 1])),
        ("median_abs_rho_top500_old", float(np.median(np.abs(w_old)))),
        ("median_abs_rho_top500_new", float(np.median(np.abs(w_new)))),
        ("n_sign_flip_in_old_top500_under_new_rho",
         int((w_old * rho_new[gidx_old] < 0).sum())),
    ]
    pd.DataFrame(metrics, columns=["metric", "value"]).to_csv(
        os.path.join(RES, "m2_asig_set_metrics.csv"), index=False)
    print(pd.DataFrame(metrics, columns=["metric", "value"]).to_string(
        index=False))

    # ---------- 5) 签名得分 + 分层加权 rho ----------
    # 旧签名得分（复刻 09: Xs @ (w/||w||)），与冻结 obs sig_score 对账
    score_old = Xr[:, gidx_old] @ (w_old / np.linalg.norm(w_old))
    stored = obs["sig_score"].to_numpy(dtype=np.float64)
    d_sc = np.abs(score_old - stored)
    print(f"签名得分复刻 vs 冻结 sig_score: max|diff|={d_sc.max():.3e}, "
          f"r={np.corrcoef(score_old, stored)[0, 1]:.8f}")
    # 新签名得分
    score_new = Xr[:, new_order] @ (w_new / np.linalg.norm(w_new))

    # A1 复刻与重算（签名子空间 PCA + Pearson(age) 符号对齐，同 09）
    p_old = PCA(n_components=10, random_state=0).fit(Xr[:, gidx_old])
    a1_old = p_old.transform(Xr[:, gidx_old])[:, 0]
    if np.corrcoef(a1_old, age)[0, 1] < 0:
        a1_old *= -1
    stored_a1 = obs["A1"].to_numpy(dtype=np.float64)
    print(f"A1 复刻 vs 冻结 A1: r={np.corrcoef(a1_old, stored_a1)[0, 1]:.6f}, "
          f"max|diff|={np.abs(a1_old - stored_a1).max():.3e}")
    p_new = PCA(n_components=10, random_state=0).fit(Xr[:, new_order])
    a1_new = p_new.transform(Xr[:, new_order])[:, 0]
    if np.corrcoef(a1_new, age)[0, 1] < 0:
        a1_new *= -1

    rows = (stratified_table("sig_score_argsort_old_rep", score_old, age, ct, src)
            + stratified_table("sig_score_avg_tie_new", score_new, age, ct, src)
            + stratified_table("A1_argsort_old_rep", a1_old, age, ct, src)
            + stratified_table("A1_avg_tie_new", a1_new, age, ct, src))
    df_str = pd.DataFrame(rows)
    df_str.to_csv(os.path.join(RES, "m2_asig_stratified.csv"), index=False)
    w_old_rep = df_str[(df_str["variant"] == "sig_score_argsort_old_rep")
                       & (df_str["src"] == "TMS_kidney")
                       & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0]
    w_new_tms = df_str[(df_str["variant"] == "sig_score_avg_tie_new")
                       & (df_str["src"] == "TMS_kidney")
                       & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0]
    w_new_gse = df_str[(df_str["variant"] == "sig_score_avg_tie_new")
                       & (df_str["src"] == "GSE153562")
                       & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0]
    print(f"TMS sig_score 加权 rho: 旧复刻 {w_old_rep}（published 0.296）→ "
          f"新 {w_new_tms}；GSE 新 {w_new_gse}（published 0.056）")

    # ---------- 6) 逐基因明细落盘 ----------
    df_gene = pd.DataFrame({
        "gene": panel,
        "rho_resid_age_old_csv": rho_old_csv,
        "rho_argsort_old_replica": rho_old_rep,
        "rho_avg_tie_new": rho_new,
        "delta_new_minus_replica": rho_new - rho_old_rep,
        "in_old_top500": np.isin(panel, old_top500),
        "in_new_top500": np.isin(panel, new_top500),
    })
    df_gene.to_csv(os.path.join(RES, "m2_asig_average_tie_audit.csv"),
                   index=False)

    # 追加关键统计量（得分层面）
    extra = [
        ("weighted_rho_tms_sig_score_old_replica", float(w_old_rep)),
        ("weighted_rho_tms_sig_score_published_old", 0.296),
        ("weighted_rho_tms_sig_score_new_avg_tie", float(w_new_tms)),
        ("weighted_rho_gse_sig_score_old_replica",
         float(df_str[(df_str["variant"] == "sig_score_argsort_old_rep")
                      & (df_str["src"] == "GSE153562")
                      & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0])),
        ("weighted_rho_gse_sig_score_published_old", 0.056),
        ("weighted_rho_gse_sig_score_new_avg_tie", float(w_new_gse)),
        ("weighted_rho_tms_A1_old_replica",
         float(df_str[(df_str["variant"] == "A1_argsort_old_rep")
                      & (df_str["src"] == "TMS_kidney")
                      & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0])),
        ("weighted_rho_tms_A1_published_old", 0.298),
        ("weighted_rho_tms_A1_new_avg_tie",
         float(df_str[(df_str["variant"] == "A1_avg_tie_new")
                      & (df_str["src"] == "TMS_kidney")
                      & (df_str["ct"] == "_weighted")]["weighted_rho"].iloc[0])),
        ("sig_score_replica_vs_stored_max_absdiff", float(d_sc.max())),
        ("pooled_spearman_tms_sig_score_old_rep",
         float(spearmanr(score_old[is_tms], age[is_tms])[0])),
        ("pooled_spearman_tms_sig_score_new",
         float(spearmanr(score_new[is_tms], age[is_tms])[0])),
    ]
    pd.DataFrame(metrics + extra, columns=["metric", "value"]).to_csv(
        os.path.join(RES, "m2_asig_set_metrics.csv"), index=False)
    print("完成。")


if __name__ == "__main__":
    main()
