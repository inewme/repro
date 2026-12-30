"""68: M2 审稿意见——身份峰年龄稳定性判据的平均并列秩（average-tie）重审计。

背景：57 系列审计证实 14 脚本 argsort 秩（并列值按原始细胞顺序赋秩）在
零膨胀 ATAC 列上有伪影，并据此撤回了肾 drift peaks（preregistered_
kidney_atac_composition_decomp.md）。但审稿人（M2）指出同一审计未覆盖
身份峰的年龄稳定性判据：14 脚本身份峰 = DA 峰且 |rho_age|<0.3，其中
rho_age 来自池化 argsort 秩残差相关（仅细胞类型哑变量协变量）。

本脚本重算（审稿 M2 要求）：
  1) 旧口径复刻（14 脚本池化残差化：argsort 秩 + 仅 ct 哑变量，验证用，
     应与 results/atac_age_drift_peaks.csv 的 rho 逐峰对上）；
  2) 修正估计量（57 系列池化 corr 口径：scipy.stats.rankdata 平均并列秩
     + [ct 哑变量 + log1p(检出峰数)] 协变量）重算全部可测峰，重新判定
     DA 候选中 |rho|<0.3 的身份峰集合；
  3) 集合层面 Jaccard、峰级别一致率；cCRE 重叠 Fisher（universe/age 峰
     计数复用 results/atac_ccre_independence.csv，身份峰 overlap 逐峰重算）。

审计中的新发现（写入 summary）：
  14 脚本 rho_by_pos 存在错位 bug——df_rho 已按 |rho| 降序重排，但
  Series 索引仍用未重排的 pk_idx[ok]（位置升序），导致
  results/atac_identity_peaks.csv 的 rho_age 列并非该峰自身的 rho，
  而是「|rho| 排名 = 该峰在可测峰中的位置排名」的另一峰的 rho
  （本脚本以 max|diff|=0 逐位证实）。由于错位值全体 |rho|<0.3，
  旧判据实际退化为「检出率>=5%」过滤，集合成员未因此改变；
  本脚本同时报告按正确映射的 argsort 口径（S_old_rep）与修正估计量
  （S_new）的集合对比。

输入: data/processed/GSE252772_atac.h5ad
      results/atac_identity_peaks.csv（旧 DA 候选 3900 行 + 旧 rho_age）
      results/atac_age_drift_peaks.csv（旧池化 rho，复核用）
      results/atac_ccre_independence.csv（旧 cCRE 计数，复用）
      data/external/MM10-cCREs.bed
输出: results/m2_identity_peak_audit.csv（逐候选峰新旧 rho）
      results/m2_identity_peak_set_metrics.csv（集合层面指标）
      results/m2_identity_by_ct.csv（逐类型集合对比）
      results/m2_identity_ccre_fisher.csv（cCRE Fisher 新旧对比）
缓存: data/processed/m2_identity_rho_cache.npz
      （可测峰全集两条 rho 向量；重跑时若存在且峰集一致则直接载入）
"""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact, rankdata

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
CCRE = r"D:\code\bioinformatics\repro\data\external\MM10-cCREs.bed"
RES = r"D:\code\bioinformatics\repro\results"
CACHE = r"D:\code\bioinformatics\repro\data\processed\m2_identity_rho_cache.npz"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500       # 14 脚本身份峰分析细胞数下限
DET_MIN = 0.05           # 可测峰检出率下限（14/57 同口径）
CHUNK = 500
STABLE_TH = 0.3          # 身份峰年龄稳定性阈值（14 脚本 MAX_STABLE_RHO）


def rho_argsort14(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    """14 脚本 spearman_chunk 原样复刻（argsort 秩，并列按行序打破）。"""
    order = np.argsort(Xc, axis=0, kind="stable")
    rnk = np.empty_like(Xc, dtype=np.float32)
    rnk[order, np.arange(Xc.shape[1])[None, :]] = \
        np.arange(len(Xc), dtype=np.float32)[:, None]
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = age_rank - age_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def resid_on(Xc: np.ndarray, cov: np.ndarray) -> np.ndarray:
    """57 脚本 resid_on 原样复刻：逐列对 [1, cov...] 线性残差化。"""
    Z = np.hstack([np.ones((Xc.shape[0], 1), dtype=np.float64), cov])
    coef = np.linalg.pinv(Z.T @ Z) @ (Z.T @ Xc)
    return Xc - Z @ coef


def rho_avg_tie(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    """scipy.stats.rankdata 平均并列秩 Spearman（57 修正估计量口径）。"""
    rnk = rankdata(Xc, axis=0, method="average")
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = age_rank - age_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def overlap_ccre(sub_df: pd.DataFrame,
                 cc_by_chrom: dict) -> np.ndarray:
    """14 脚本 overlap_ccre 原样复刻：峰区间与 cCRE 任一重叠即 True。"""
    res = np.zeros(len(sub_df), dtype=bool)
    st_all = sub_df["start"].to_numpy()
    en_all = sub_df["end"].to_numpy()
    for c, idxs in (pd.Series(np.arange(len(sub_df)))
                    .groupby(sub_df["chrom"].to_numpy()).groups.items()):
        if c not in cc_by_chrom:
            continue
        st, en = cc_by_chrom[c]
        i0 = np.searchsorted(en, st_all[idxs], side="right")
        i1 = np.searchsorted(st, en_all[idxs], side="left")
        res[idxs] = i1 - i0 > 0
    return res


def jaccard(a: set, b: set) -> float:
    u = a | b
    return len(a & b) / len(u) if u else float("nan")


def main():
    # ---------- 0) 旧结果载入 ----------
    df_da = pd.read_csv(os.path.join(RES, "atac_identity_peaks.csv"))
    df_old = pd.read_csv(os.path.join(RES, "atac_age_drift_peaks.csv"))
    df_ind_old = pd.read_csv(os.path.join(RES, "atac_ccre_independence.csv"))
    old_cnt = dict(zip(df_ind_old["item"], df_ind_old["value"]))
    print(f"旧 DA 候选: {len(df_da)} 行, 旧身份峰(稳定行) "
          f"{int((df_da['rho_age'].abs() < STABLE_TH).sum())}")

    # ---------- 1) ATAC 载入 + 成熟期 logCP10k（14/57 同口径）----------
    adata = ad.read_h5ad(ATA)
    obs = adata.obs
    X_all = adata.X
    if not sp.issparse(X_all):
        X_all = sp.csr_matrix(X_all)
    X_all = X_all.tocsr().astype(np.float32)
    ct_all = obs["celltype_rough"].astype(str).to_numpy()
    stage_all = obs["stage"].astype(str).to_numpy()
    mat_mask = np.isin(stage_all, MATURE)
    Xm = X_all[mat_mask]
    tot = np.asarray(Xm.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    Xm.data *= np.repeat(scale, np.diff(Xm.indptr))
    np.log1p(Xm.data, out=Xm.data)
    n_m = Xm.shape[0]
    print(f"ATAC 全集 {adata.shape}, 成熟期细胞 {n_m}")

    ct_m = ct_all[mat_mask]
    age_m = pd.Series(stage_m := stage_all[mat_mask]).map(AGE_MAP).astype(
        float).to_numpy()
    nz = np.asarray((Xm > 0).sum(axis=1)).ravel().astype(np.float64)
    zlog = np.log1p(nz)[:, None]          # 细胞复杂度协变量（57 口径）
    var = adata.var
    peaks = var.index.astype(str).to_numpy()

    # ---------- 2) 可测峰全集（14/57 同口径）----------
    det_all = np.bincount(Xm.indices, minlength=Xm.shape[1]) / n_m
    gidx = np.where(det_all >= DET_MIN)[0]
    univ_names = peaks[gidx]
    print(f"可测峰(检出>=5%): {len(gidx)}")
    assert set(univ_names) == set(df_old["peak"].astype(str)), \
        "可测峰全集与旧 drift CSV 峰名不一致"

    # ---------- 3) 两条 rho 向量（优先缓存）----------
    if os.path.exists(CACHE):
        cz = np.load(CACHE)
        if (np.array_equal(cz["gidx"], gidx)
                and cz["rho_old"].shape == (len(gidx),)):
            rho_old, rho_new = cz["rho_old"], cz["rho_new"]
            print("载入 rho 缓存（跳过块计算）")
        else:
            cz = None
    else:
        cz = None
    if cz is None:
        # 3a) 旧口径复刻（14 池化残差化：argsort 秩 + ct 哑变量）
        big_ct = [c for c, n in pd.Series(ct_m).value_counts().items()
                  if n >= MIN_CELLS_CT]
        ct_use = np.isin(ct_m, big_ct)
        Xu = Xm[ct_use]
        C_old = np.hstack(
            [pd.get_dummies(ct_m[ct_use], dtype=np.float64).to_numpy(),
             np.ones((int(ct_use.sum()), 1))])
        ar_old = np.argsort(np.argsort(age_m[ct_use])).astype(np.float32)
        CTC_pinv = np.linalg.pinv(C_old.T @ C_old)
        rho_old = np.full(len(gidx), np.nan)
        for s in range(0, len(gidx), CHUNK):
            e = min(s + CHUNK, len(gidx))
            blk = Xu[:, gidx[s:e]].toarray()          # float32，同 14
            blk = blk - C_old @ (CTC_pinv @ (C_old.T @ blk))
            rho_old[s:e] = rho_argsort14(blk, ar_old)
            print(f"  旧口径复刻块 {s}/{len(gidx)}", flush=True)

        # 3b) 修正估计量（57 池化 corr：平均并列秩 + ct+zlog）
        cov_new = np.hstack([pd.get_dummies(ct_m, dtype=np.float64).to_numpy(),
                             zlog])
        arc_new = rankdata(age_m, method="average")
        rho_new = np.full(len(gidx), np.nan)
        for s in range(0, len(gidx), CHUNK):
            e = min(s + CHUNK, len(gidx))
            blk = Xm[:, gidx[s:e]].toarray().astype(np.float64)
            rho_new[s:e] = rho_avg_tie(resid_on(blk, cov_new), arc_new)
            print(f"  修正估计量块 {s}/{len(gidx)}", flush=True)
        np.savez_compressed(CACHE, gidx=gidx, rho_old=rho_old,
                            rho_new=rho_new)
        print("rho 缓存已写入", flush=True)
    del X_all, adata, Xm

    # 旧口径复刻 vs 旧 drift CSV 逐峰对账
    pos_of = {p: i for i, p in enumerate(univ_names)}
    old_pk = df_old["peak"].astype(str).to_numpy()
    o_pos = np.array([pos_of[p] for p in old_pk])
    d_rep = rho_old[o_pos] - df_old["rho_resid_age"].to_numpy()
    ok = ~np.isnan(rho_old[o_pos])
    r_rep = float(np.corrcoef(rho_old[o_pos][ok],
                              df_old["rho_resid_age"].to_numpy()[ok])[0, 1])
    print(f"旧口径复刻 vs drift CSV: r={r_rep:.6f}, "
          f"max|diff|={np.abs(d_rep[ok]).max():.3e}, "
          f"median|diff|={np.median(np.abs(d_rep[ok])):.3e}")

    # ---------- 4) DA 候选逐峰映射 + 身份峰集合重判定 ----------
    da_pos = df_da["pk_pos"].to_numpy(dtype=int)
    in_univ = np.isin(da_pos, gidx)
    gsearch = np.searchsorted(gidx, np.clip(da_pos, 0, gidx[-1]))
    gsearch[~in_univ] = -1
    rho_old_rep_da = np.where(in_univ, rho_old[np.maximum(gsearch, 0)], np.nan)
    rho_new_da = np.where(in_univ, rho_new[np.maximum(gsearch, 0)], np.nan)
    stable_old = (df_da["rho_age"].abs() < STABLE_TH).to_numpy()  # NaN→False
    stable_new = np.abs(rho_new_da) < STABLE_TH                   # NaN→False
    stable_old_rep = np.abs(rho_old_rep_da) < STABLE_TH  # 正确映射的旧口径

    # 14 脚本 rho_by_pos 错位 bug 验证：CSV 的 rho_age 应等于「按 |rho| 降序
    # 的 drift rho 值」按「pk_pos 在可测峰中的位置排名」错位赋值的结果
    vals_sorted = df_old["rho_resid_age"].to_numpy()      # 已按 |rho| 降序
    j_rank = np.searchsorted(gidx, np.clip(da_pos, 0, gidx[-1]))
    scrambled = np.where(in_univ, vals_sorted[np.maximum(j_rank, 0)], np.nan)
    mis_max = float(np.nanmax(np.abs(
        scrambled[in_univ] - df_da["rho_age"].to_numpy()[in_univ])))
    print(f"rho_by_pos 错位验证: 重构错位值 vs CSV rho_age "
          f"max|diff|={mis_max:.3e} "
          f"({'证实错位' if mis_max == 0.0 else '未证实'})")

    valid = in_univ
    agree = (stable_old == stable_new)[valid].mean()
    inter = int((stable_old & stable_new)[valid].sum())
    n_old, n_new = int(stable_old[valid].sum()), int(stable_new[valid].sum())
    union = n_old + n_new - inter
    old_names = set(peaks[da_pos[stable_old]])
    new_names = set(peaks[da_pos[stable_new]])
    old_uniq = {p for p in old_names if p in set(univ_names)}
    new_uniq = {p for p in new_names if p in set(univ_names)}
    r_dna = float(pd.Series(rho_old_rep_da[valid]).corr(
        pd.Series(rho_new_da[valid])))
    r_univ = float(pd.Series(rho_old[o_pos][ok]).corr(
        pd.Series(rho_new[o_pos][ok])))
    v_old = np.abs(rho_old_rep_da[valid])
    v_new = np.abs(rho_new_da[valid])
    abs_old_full = np.abs(rho_old_rep_da)   # 全行（含 NaN），供逐类型子集用
    abs_new_full = np.abs(rho_new_da)
    oldrep_names = {p for p in peaks[da_pos[stable_old_rep]]
                    if p in set(univ_names)}
    inter_rep = int((stable_old_rep & stable_new)[valid].sum())
    n_oldrep = int(stable_old_rep[valid].sum())
    metrics = [
        ("n_candidate_rows", len(df_da)),
        ("n_rows_in_universe", int(valid.sum())),
        ("n_stable_rows_old", n_old),
        ("n_stable_rows_new", n_new),
        ("n_stable_unique_peaks_old", len(old_uniq)),
        ("n_stable_unique_peaks_new", len(new_uniq)),
        ("n_intersection_rows", inter),
        ("n_old_only_rows", n_old - inter),
        ("n_new_only_rows", n_new - inter),
        ("jaccard_rows", inter / union if union else np.nan),
        ("jaccard_unique_peaks",
         len(old_uniq & new_uniq) / len(old_uniq | new_uniq)
         if (old_uniq | new_uniq) else np.nan),
        ("agreement_rate_valid_rows", float(agree)),
        ("pearson_r_rho_old_vs_new_valid_rows", r_dna),
        ("pearson_r_rho_old_vs_new_universe", r_univ),
        ("pearson_r_replica_vs_old_csv_universe", r_rep),
        ("replica_vs_old_csv_max_absdiff_universe",
         float(np.abs(d_rep[ok]).max())),
        ("median_abs_rho_old_valid_rows", float(np.median(v_old))),
        ("median_abs_rho_new_valid_rows", float(np.median(v_new))),
        ("max_abs_rho_old_valid_rows", float(v_old.max())),
        ("max_abs_rho_new_valid_rows", float(v_new.max())),
        ("n_abs_rho_ge_th_old_valid_rows", int((v_old >= STABLE_TH).sum())),
        ("n_abs_rho_ge_th_new_valid_rows", int((v_new >= STABLE_TH).sum())),
        ("stable_threshold", STABLE_TH),
        # 14 rho_by_pos 错位 bug 证据
        ("rho_by_pos_misalignment_max_absdiff", mis_max),
        ("rho_age_csv_misaligned_confirmed", bool(mis_max == 0.0)),
        # 正确映射的旧口径（argsort 秩）集合 vs 修正估计量集合
        ("n_stable_rows_old_rep_correctmap", n_oldrep),
        ("n_stable_unique_peaks_old_rep", len(oldrep_names)),
        ("n_intersection_rows_new_vs_old_rep", inter_rep),
        ("jaccard_rows_new_vs_old_rep",
         inter_rep / (n_oldrep + n_new - inter_rep)
         if (n_oldrep + n_new - inter_rep) else np.nan),
        ("jaccard_unique_peaks_new_vs_old_rep",
         len(new_uniq & oldrep_names) / len(new_uniq | oldrep_names)
         if (new_uniq | oldrep_names) else np.nan),
    ]
    pd.DataFrame(metrics, columns=["metric", "value"]).to_csv(
        os.path.join(RES, "m2_identity_peak_set_metrics.csv"), index=False)
    print(pd.DataFrame(metrics, columns=["metric", "value"]).to_string(
        index=False))

    # 逐类型对比
    rows_ct = []
    for c in sorted(df_da["ct"].unique()):
        m = (df_da["ct"] == c).to_numpy() & valid
        so, sn = stable_old & m, stable_new & m
        io_, in_ = int(so.sum()), int(sn.sum())
        it = int((so & sn).sum())
        uo = len(set(peaks[da_pos[so]]) & set(univ_names))
        un = len(set(peaks[da_pos[sn]]) & set(univ_names))
        iu = len((set(peaks[da_pos[so]]) & set(univ_names))
                 & (set(peaks[da_pos[sn]]) & set(univ_names)))
        ju = iu / (uo + un - iu) if (uo + un - iu) else np.nan
        rows_ct.append({"ct": c, "n_valid_rows": int(m.sum()),
                        "n_stable_rows_old": io_, "n_stable_rows_new": in_,
                        "n_unique_old": uo, "n_unique_new": un,
                        "jaccard_unique": ju,
                        "median_abs_rho_old": float(np.median(
                            abs_old_full[m])) if m.sum() else np.nan,
                        "median_abs_rho_new": float(np.median(
                            abs_new_full[m])) if m.sum() else np.nan})
    df_ct = pd.DataFrame(rows_ct)
    df_ct.to_csv(os.path.join(RES, "m2_identity_by_ct.csv"), index=False)
    print(df_ct.to_string(index=False))

    # ---------- 5) 逐峰明细落盘 ----------
    sub_df = pd.DataFrame({
        "chrom": var["chrom"].to_numpy()[gidx],
        "start": var["start"].to_numpy()[gidx],
        "end": var["end"].to_numpy()[gidx]})
    cc = pd.read_csv(CCRE, sep="\t", header=None,
                     usecols=[0, 1, 2, 5], names=["chrom", "start", "end", "cls"])
    cc_by_chrom = {c: (g["start"].to_numpy(), g["end"].to_numpy())
                   for c, g in cc.sort_values(["chrom", "start"]).groupby("chrom")}
    ccre_bool_u = overlap_ccre(sub_df, cc_by_chrom)
    ovl_univ = int(ccre_bool_u.sum())
    print(f"universe cCRE overlap 复算: {ovl_univ} "
          f"(旧表 {int(old_cnt['universe_ccre_overlap'])})")

    df_out = pd.DataFrame({
        "ct": df_da["ct"], "pk_pos": da_pos,
        "peak": peaks[da_pos],
        "log2fc": df_da["log2fc"],
        "nearest_gene": df_da["nearest_gene"],
        "spec_gene_hit": df_da["spec_gene_hit"],
        "in_universe": in_univ,
        "det_rate": np.where(in_univ, det_all[np.maximum(gsearch, 0)], np.nan),
        "rho_age_old_csv": df_da["rho_age"],
        "rho_argsort_old_replica": rho_old_rep_da,
        "rho_avg_tie_cov_new": rho_new_da,
        "stable_old_argsort_published": stable_old,
        "stable_old_argsort_correctmap": stable_old_rep,
        "stable_new_avg_tie": stable_new,
        "ccre_overlap": np.where(in_univ, ccre_bool_u[np.maximum(gsearch, 0)],
                                 np.nan),
    })
    df_out.to_csv(os.path.join(RES, "m2_identity_peak_audit.csv"), index=False)

    # ---------- 6) cCRE Fisher（universe/age 计数复用旧表）----------
    # 旧身份峰（唯一峰名口径，复刻 14 脚本 isin 逻辑）作验证
    id_old_u = {p for p in old_names if p in set(univ_names)}
    a_old = int(ccre_bool_u[[pos_of[p] for p in id_old_u]].sum())
    n_old_u = len(id_old_u)
    f_old = fisher_exact([[a_old, n_old_u - a_old],
                          [ovl_univ - a_old,
                           (len(gidx) - n_old_u) - (ovl_univ - a_old)]])
    # 新身份峰
    id_new_u = {p for p in new_names if p in set(univ_names)}
    a_new = int(ccre_bool_u[[pos_of[p] for p in id_new_u]].sum())
    n_new_u = len(id_new_u)
    f_new = fisher_exact([[a_new, n_new_u - a_new],
                          [ovl_univ - a_new,
                           (len(gidx) - n_new_u) - (ovl_univ - a_new)]])
    n_age_sig = int(old_cnt["age_drift_peaks_sig"])
    a_age = int(old_cnt["age_peaks_ccre_overlap"])
    ovl_univ_old = int(old_cnt["universe_ccre_overlap"])
    f_age = fisher_exact([[a_age, n_age_sig - a_age],
                          [ovl_univ_old - a_age,
                           (int(old_cnt["universe_peaks"]) - n_age_sig)
                           - (ovl_univ_old - a_age)]])
    df_f = pd.DataFrame([
        {"set": "identity_old_argsort(374 unique)", "n_in_universe": n_old_u,
         "n_ccre_overlap": a_old, "overlap_rate": a_old / n_old_u,
         "odds_ratio": f_old[0], "p_value": f_old[1]},
        {"set": "identity_new_avg_tie", "n_in_universe": n_new_u,
         "n_ccre_overlap": a_new, "overlap_rate": a_new / n_new_u,
         "odds_ratio": f_new[0], "p_value": f_new[1]},
        {"set": "age_drift_sig(旧表复用)", "n_in_universe": n_age_sig,
         "n_ccre_overlap": a_age, "overlap_rate": a_age / n_age_sig,
         "odds_ratio": f_age[0], "p_value": f_age[1]},
        {"set": "universe 背景", "n_in_universe": len(gidx),
         "n_ccre_overlap": ovl_univ, "overlap_rate": ovl_univ / len(gidx),
         "odds_ratio": np.nan, "p_value": np.nan},
    ])
    df_f.to_csv(os.path.join(RES, "m2_identity_ccre_fisher.csv"), index=False)
    print(df_f.to_string(index=False))
    print(f"旧表对照: identity p={old_cnt['fisher_identity_p']:.3e}, "
          f"age p={old_cnt['fisher_age_p']:.3e}")
    print("完成。")


if __name__ == "__main__":
    main()
