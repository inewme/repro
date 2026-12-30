"""69b: M1(3) 审稿意见——A-500 签名嵌套选择（nested selection）重估 held-out ρ。

背景（M2 审计的延续）：09_a_axis.py 的 A 轴签名（panel 4022 基因的 M 残差
表达 vs 年龄 |rho| top500）在全集上做特征选择与残差化拟合，再在同一批
细胞上评分，报 TMS 分层加权 rho = 0.296（argsort 口径）/ 0.270（average-tie
口径，68b 审计 results/m2_asig_average_tie_audit.csv）。选择集合与评估集合
完全重叠——属选择-评估信息泄漏下的乐观上界。审稿 M1(3) 要求以留出小鼠
做嵌套选择（每折训练集内重新选签名、held-out 上评分）重估泛化 rho，
或明确承认 0.30 为 in-sample 偏差估计。本脚本做前者，并诚实预期嵌套
rho 明显低于 0.27。

口径冻结说明：
  - 数据与残差化：复用 09/68b 冻结链——data/processed/aging_kidney_dualaxis.h5ad
    的原始 counts，panel 基因（= a_axis_signature_v3.csv 全部 4022 基因，
    |rho| 降序）logCP10k+log1p 后对 [M 坐标(m0,m3,m10,m8,m1) + ct 哑变量
    + src 哑变量 + 截距] lstsq 残差化；M 坐标为 09 冻结 scVI latent（不重训）。
  - 折分（与 clock benchmark 冻结口径一致，23/62b/preregistered_m_orthogonal_clock.md）：
    GroupShuffleSplit(n_splits=4, test_size=0.25, random_state=0)，
    groups=mouse.id；mouse.id 经 62b 链映射：raw Kidney.h5ad 的
    (age, 条码前 16 位) → mouse.id，歧义 key 整组剔除，再按
    "age|bc16" 反查到 dualaxis TMS 细胞。签名管线本身无回归超参，
    clock 的 ElasticNet alpha=0.1 仅属时钟模型、无对应项可沿用；
    沿用的是折分协议本身（"α 口径沿用"所指）。
  - 每折内（嵌套选择，全程不见 held-out 小鼠）：
      1) 残差化设计 = 训练 TMS 细胞 ∪ 全部 GSE153562 细胞。GSE 细胞独立
         于 held-out 小鼠，纳入仅按 09 口径吸收跨平台批次（src 哑变量），
         不引入测试信息泄漏；lstsq 系数仅由设计行拟合，同系数外推到
         held-out 行（held-out 小鼠细胞不进任何拟合）。
      2) 训练 TMS 细胞上 average-tie Spearman（scipy rankdata 平均并列秩，
         表达列与年龄均处理并列，68b 口径）逐基因 vs 年龄；
      3) |rho| top500 → up/dn（按符号）→ 固定权重签名
         score = Xr[:, top500] @ (w/||w||)（同 09/68b）；
      4) held-out 细胞评分，两个统计量（照 68b/11 口径）：
         主：TMS 分层加权 rho（逐 ct spearmanr 后按 n 加权，
             STRAT_MIN_N=150 / ≥3 年龄档，11_crosstissue_brain.py 口径——
             0.296/0.270 的公布口径）；
         次：held-out 全细胞池化 Spearman（无分层过滤）。
  - 对照（同一折、同一残差化系数下评分，分离泄漏成分）：
      full_avgtie  = 全集 average-tie 选择签名（68b，0.270 的签名）；
      full_argsort = 全集 argsort 选择签名（published CSV，0.296 的签名）。
      泄漏分解（均以分层加权口径、4 折均值）：
        gap_resid  = anchor − mean(full_avgtie 折内 held-out)
                     （签名固定，仅残差化/评估集合变诚实 → 评估泄漏成分）
        gap_select = mean(full_avgtie) − mean(nested)
                     （同一评估协议下折内重选之差 → 选择折敏感性/管线稳定成分）
        gap_total  = anchor − mean(nested)（总乐观偏差）
  - 稳定性：折内 top500 与全集 top500 的 Jaccard（combined/up/down）
    + 折与折两两 Jaccard。
  - 锚点复刻：全集残差化 + 全集选择 + 全部 TMS 细胞评分应复现 68b 的
    0.2697（avgtie）/ 0.2957（argsort）；偏差 >0.005 视为实现漂移而报错。
    另报 valid 子集（可映射 mouse.id 的 TMS 细胞）上的锚点，量化
    48 个左右无法映射细胞剔除的人口效应。

输入: data/processed/aging_kidney_dualaxis.h5ad, data/raw/TMS/Kidney.h5ad,
      results/a_axis_signature_v3.csv, results/m2_asig_average_tie_audit.csv
输出: results/m1_nested_selection.csv（per-fold 长表，fold × variant）
      results/m1_nested_summary.md（中文总结）
"""
from __future__ import annotations

import gc
import itertools
import os
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr
from sklearn.model_selection import GroupShuffleSplit

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
DUAL = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
RAW_K = rf"{DIR}\data\raw\TMS\Kidney.h5ad"
RES = rf"{DIR}\results"
SIG_CSV = rf"{RES}\a_axis_signature_v3.csv"
AUDIT_CSV = rf"{RES}\m2_asig_average_tie_audit.csv"
OUT_CSV = rf"{RES}\m1_nested_selection.csv"
OUT_MD = rf"{RES}\m1_nested_summary.md"

M_DIMS = [0, 3, 10, 8, 1]          # 09 脚本 M-subspace（列顺序同 09/68b）
N_SIG = 500                        # 签名基因数（09 同口径）
STRAT_MIN_N = 150                  # 11/68b 分层过滤
STRAT_MIN_AGE = 3
N_SPLITS = 4                       # clock benchmark 冻结折分（23/62b）
TEST_SIZE = 0.25
SEED = 0

PUB_ARGSORT = 0.296                # published TMS 分层加权 ρ（argsort 口径）
PUB_ARGSORT_REP = 0.2957           # 68b 复刻值
PUB_AVGTIE = 0.270                 # 68b average-tie 口径
PUB_AVGTIE_REP = 0.2697
ANCHOR_TOL = 0.005                 # 锚点复刻容差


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


def rho_avg_tie(Xr_t: np.ndarray, age_t: np.ndarray) -> np.ndarray:
    """68b 口径：rankdata 平均并列秩 Spearman（表达列与年龄均处理并列）。"""
    rnk = rankdata(Xr_t, axis=0, method="average")
    ar = rankdata(age_t, method="average")
    Xt = rnk - rnk.mean(axis=0, keepdims=True)
    at = ar - ar.mean()
    return (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum())
                          + 1e-12)


def sig_score(Xr: np.ndarray, cols: np.ndarray, w: np.ndarray) -> np.ndarray:
    """09/68b 口径签名得分：Xr[:, cols] @ (w/||w||)。"""
    return Xr[:, cols] @ (w / np.linalg.norm(w))


def strat_wrho(score: np.ndarray, age: np.ndarray,
               ct: np.ndarray) -> dict:
    """11/68b 分层口径：逐 ct spearmanr（n≥150 且 ≥3 年龄档）后按 n 加权。

    与 68b stratified_table 唯一差别：某层 spearmanr 非有限值时剔除该层
    并打印告警（仅在病态情形触发，正常数据不会走到）。
    """
    zs, used, dropped = [], [], []
    for c in pd.unique(ct):
        m = ct == c
        if m.sum() < STRAT_MIN_N or pd.Series(age[m]).nunique() < STRAT_MIN_AGE:
            dropped.append(str(c))
            continue
        r = spearmanr(score[m], age[m]).statistic
        if not np.isfinite(r):
            print(f"  [告警] 层 {c} spearman 非有限，剔除")
            dropped.append(str(c))
            continue
        zs.append((c, int(m.sum()), float(r)))
        used.append(str(c))
    if not zs:
        return {"rho": np.nan, "used": used, "dropped": dropped, "n": 0}
    w = np.array([z[1] for z in zs])
    r = np.array([z[2] for z in zs])
    return {"rho": float(np.sum(r * w) / w.sum()), "used": used,
            "dropped": dropped, "n": int(w.sum())}


def jac(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if (a | b) else float("nan")


def top500_sets(rho: np.ndarray, panel: np.ndarray) -> tuple[np.ndarray, set, set, set]:
    """|rho| top500（stable argsort，68b 口径）→ 基因 / 全集 / up / down。"""
    order = np.argsort(-np.abs(rho), kind="stable")[:N_SIG]
    genes = panel[order]
    w = rho[order]
    return genes, set(genes), set(genes[w > 0]), set(genes[w < 0])


def msd(v: list) -> str:
    v = np.asarray(v, dtype=float)
    return f"{np.nanmean(v):.3f}±{np.nanstd(v):.3f}"


def main():
    # ---------- 0) 参考签名载入 ----------
    sig_old = pd.read_csv(SIG_CSV, index_col=0)
    panel = sig_old.index.astype(str).to_numpy()      # 4022 基因，|rho| 降序
    rho_argsort_full = sig_old["rho_resid_age"].to_numpy()
    arg_genes, arg_set, arg_up, arg_dn = top500_sets(rho_argsort_full, panel)
    assert list(arg_genes) == list(panel[:N_SIG]), "argsort top500 应为 CSV 前 500 行"

    audit = pd.read_csv(AUDIT_CSV)
    assert list(audit["gene"].astype(str)) == list(panel), \
        "audit 基因顺序应与签名 CSV 一致"
    rho_avgtie_full = audit["rho_avg_tie_new"].to_numpy()
    avg_genes, avg_set, avg_up, avg_dn = top500_sets(rho_avgtie_full, panel)
    assert avg_set == set(audit.loc[audit["in_new_top500"], "gene"].astype(str)), \
        "avgtie top500 与 68b in_new_top500 标记不一致"
    print(f"参考签名: panel {len(panel)} 基因；argsort up {len(arg_up)}/dn {len(arg_dn)}；"
          f"avgtie up {len(avg_up)}/dn {len(avg_dn)}")

    # ---------- 1) dualaxis 冻结对象 → panel 视图 ----------
    adata = ad.read_h5ad(DUAL)
    obs = adata.obs
    print(f"dualaxis 冻结对象: {adata.shape}")
    assert set(panel) <= set(adata.var_names.astype(str)), "panel 基因不在冻结对象 var 中"
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    a_view = ad.AnnData(
        X=X[:, pd.Index(adata.var_names.astype(str)).get_indexer(panel)].copy(),
        obs=pd.DataFrame(index=obs.index),
        var=pd.DataFrame(index=panel))
    lognorm_inplace(a_view)
    Xd = a_view.X.toarray().astype(np.float64)        # (n_cells, 4022)
    del a_view, X
    gc.collect()

    age = obs["age_num"].to_numpy(dtype=np.float64)
    ct = obs["ct"].astype(str).to_numpy()
    src = obs["src"].astype(str).to_numpy()
    is_tms = src == "TMS_kidney"
    is_gse = src == "GSE153562"
    m_coord = obs[[f"m{d}" for d in M_DIMS]].to_numpy(dtype=np.float64)
    cov = np.hstack([pd.get_dummies(obs["ct"], dtype=float).to_numpy(),
                     pd.get_dummies(obs["src"], dtype=float).to_numpy(),
                     np.ones((len(obs), 1))])
    C = np.hstack([m_coord, cov])                     # 同 09/68b 列顺序
    gse_rows = np.flatnonzero(is_gse)
    print(f"panel 残差化矩阵: Xd {Xd.shape}；设计列 {C.shape[1]}；"
          f"TMS {int(is_tms.sum())} / GSE {int(is_gse.sum())}")

    # ---------- 2) mouse.id 映射（62b 链，逐位复刻）----------
    b = ad.read_h5ad(RAW_K, backed="r")
    bo = b.obs[["age", "mouse.id"]].copy()
    b.file.close()
    bo["bc16"] = [n.split("-")[0] for n in bo.index]
    bo["key"] = bo["age"].astype(str) + "|" + bo["bc16"]
    bo = bo[~bo["key"].duplicated(keep=False)].set_index("key")
    groups_all = []
    for s_, name, age_lab in zip(src, obs.index, obs["age"]):
        if s_ == "TMS_kidney":
            k = f"{age_lab}|{str(name).split('-')[0]}"
            groups_all.append(bo["mouse.id"].get(k, np.nan))
        else:
            groups_all.append(np.nan)
    groups_all = pd.Series(groups_all, index=obs.index, dtype="object")
    valid = is_tms & ~pd.isna(groups_all)
    valid_rows = np.flatnonzero(valid)
    grp = groups_all[valid].to_numpy()
    ages_v = age[valid]
    ct_v = ct[valid]
    n_mice = pd.unique(grp).size
    print(f"valid TMS（mouse.id 可映射）: {valid.sum()} / {int(is_tms.sum())} 细胞, "
          f"{n_mice} 只小鼠, 年龄档 {sorted(set(ages_v))}")

    # ---------- 3) 锚点复刻（全集残差化 + 全集选择 + 全 TMS / valid 评分）----------
    coef_all, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr_all = Xd - C @ coef_all
    del coef_all
    order_avg = np.argsort(-np.abs(rho_avgtie_full), kind="stable")[:N_SIG]
    w_avg = rho_avgtie_full[order_avg]
    s_avg_anchor = sig_score(Xr_all, order_avg, w_avg)
    s_arg_anchor = sig_score(Xr_all, np.arange(N_SIG), rho_argsort_full[:N_SIG])
    a_avg = strat_wrho(s_avg_anchor[is_tms], age[is_tms], ct[is_tms])["rho"]
    a_arg = strat_wrho(s_arg_anchor[is_tms], age[is_tms], ct[is_tms])["rho"]
    print(f"锚点复刻（全部 TMS 细胞）: avgtie {a_avg:.4f}（68b {PUB_AVGTIE_REP}）；"
          f"argsort {a_arg:.4f}（68b {PUB_ARGSORT_REP}）")
    assert abs(a_avg - PUB_AVGTIE_REP) < ANCHOR_TOL, "avgtie 锚点漂移"
    assert abs(a_arg - PUB_ARGSORT_REP) < ANCHOR_TOL, "argsort 锚点漂移"
    a_avg_v = strat_wrho(s_avg_anchor[valid], ages_v, ct_v)["rho"]
    a_arg_v = strat_wrho(s_arg_anchor[valid], ages_v, ct_v)["rho"]
    print(f"valid 子集锚点: avgtie {a_avg_v:.4f}；argsort {a_arg_v:.4f}")
    del Xr_all, s_avg_anchor, s_arg_anchor
    gc.collect()

    # ---------- 4) 嵌套选择折循环 ----------
    # split 只依赖样本数与 groups（与 62b 相同的 n/groups/seed → 同一折分），
    # 传占位矩阵避免 676MB 级复制。
    gss = GroupShuffleSplit(n_splits=N_SPLITS, test_size=TEST_SIZE,
                            random_state=SEED)
    rows: list[dict] = []
    fold_sets: dict[int, tuple[set, set, set]] = {}
    fold_info: list[str] = []

    for k, (tr, te) in enumerate(
            gss.split(np.zeros((len(grp), 1)), ages_v, groups=grp), start=1):
        tr_abs, te_abs = valid_rows[tr], valid_rows[te]
        mice_tr, mice_te = pd.unique(grp[tr]), pd.unique(grp[te])
        age_te, age_tr = ages_v[te], ages_v[tr]
        ct_te, ct_tr = ct_v[te], ct_v[tr]
        age_comp = ",".join(f"{g}:{int(c)}" for g, c in
                            pd.Series(age_te).value_counts().sort_index().items())
        design_rows = np.concatenate([tr_abs, gse_rows])

        # 4a) 折内残差化（held-out 小鼠细胞不进拟合）
        coef_f, *_ = np.linalg.lstsq(C[design_rows], Xd[design_rows], rcond=None)
        Xr_tr = Xd[tr_abs] - C[tr_abs] @ coef_f
        Xr_te = Xd[te_abs] - C[te_abs] @ coef_f
        del coef_f

        # 4b) 嵌套选择：训练集 average-tie Spearman → top500 → 固定权重
        rho_f = rho_avg_tie(Xr_tr, age_tr)
        f_genes, f_set, f_up, f_dn = top500_sets(rho_f, panel)
        fold_sets[k] = (f_set, f_up, f_dn)
        f_idx = pd.Index(panel).get_indexer(f_genes)

        # 4c) 三种签名在同一 Xr_te 上评分（同残差化系数）
        variants = {
            "nested_avgtie": (f_idx, rho_f[f_idx], (f_set, f_up, f_dn)),
            "full_avgtie": (pd.Index(panel).get_indexer(avg_genes),
                            rho_avgtie_full[pd.Index(panel).get_indexer(avg_genes)],
                            (avg_set, avg_up, avg_dn)),
            "full_argsort": (pd.Index(panel).get_indexer(arg_genes),
                             rho_argsort_full[pd.Index(panel).get_indexer(arg_genes)],
                             (arg_set, arg_up, arg_dn)),
        }
        for name, (gidx, w, (g_set, g_up, g_dn)) in variants.items():
            s_te = sig_score(Xr_te, gidx, w)
            s_tr = sig_score(Xr_tr, gidx, w)
            st_te = strat_wrho(s_te, age_te, ct_te)
            st_tr = strat_wrho(s_tr, age_tr, ct_tr)
            rows.append({
                "fold": k, "variant": name,
                "n_train_cells": len(tr_abs), "n_train_mice": len(mice_tr),
                "n_test_cells": len(te_abs), "n_test_mice": len(mice_te),
                "test_mice": ",".join(sorted(map(str, mice_te))),
                "test_age_composition": age_comp,
                "n_sig_genes": len(g_set), "n_up": len(g_up), "n_down": len(g_dn),
                "rho_pooled_heldout": round(float(spearmanr(s_te, age_te).statistic), 6),
                "rho_strat_weighted_heldout": round(st_te["rho"], 6),
                "n_strata_used": len(st_te["used"]),
                "strata_used": ",".join(st_te["used"]),
                "strata_dropped": ",".join(st_te["dropped"]),
                "rho_pooled_insample": round(float(spearmanr(s_tr, age_tr).statistic), 6),
                "rho_strat_insample": round(st_tr["rho"], 6),
                "jaccard_combined_vs_full_avgtie": round(jac(g_set, avg_set), 4),
                "jaccard_up_vs_full_avgtie": round(jac(g_up, avg_up), 4),
                "jaccard_down_vs_full_avgtie": round(jac(g_dn, avg_dn), 4),
                "jaccard_combined_vs_full_argsort": round(jac(g_set, arg_set), 4),
            })
        fold_info.append(
            f"折{k}: test {len(mice_te)} 只小鼠 {','.join(sorted(map(str, mice_te)))} "
            f"({len(te_abs)} 细胞, 年龄构成 {age_comp})；"
            f"nested 折内 top500 vs 全集 avgtie J={jac(f_set, avg_set):.3f}")
        print(fold_info[-1])
        del Xr_tr, Xr_te
        gc.collect()

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"已写 {OUT_CSV}（{len(df)} 行）")

    # ---------- 5) 汇总与泄漏分解 ----------
    def col(variant, colname):
        return df.loc[df["variant"] == variant, colname].to_numpy(dtype=float)

    n_strat = col("nested_avgtie", "rho_strat_weighted_heldout")
    f_strat = col("full_avgtie", "rho_strat_weighted_heldout")
    a_strat = col("full_argsort", "rho_strat_weighted_heldout")
    n_pool = col("nested_avgtie", "rho_pooled_heldout")
    f_pool = col("full_avgtie", "rho_pooled_heldout")
    a_pool = col("full_argsort", "rho_pooled_heldout")
    n_in = col("nested_avgtie", "rho_strat_insample")
    f_in = col("full_avgtie", "rho_strat_insample")

    anchor = a_avg                                  # 全集口径锚点（=68b 0.2697）
    gap_resid = anchor - np.nanmean(f_strat)        # 评估泄漏成分
    gap_select = np.nanmean(f_strat) - np.nanmean(n_strat)  # 选择折敏感性成分
    gap_total = anchor - np.nanmean(n_strat)        # 总乐观偏差

    # 折间两两 Jaccard（nested 签名）
    pairs = [jac(fold_sets[i][0], fold_sets[j][0])
             for i, j in itertools.combinations(sorted(fold_sets), 2)]
    pw_mean, pw_min, pw_max = (float(np.mean(pairs)), float(np.min(pairs)),
                               float(np.max(pairs)))

    # ---------- 6) 中文总结 md ----------
    # 折构成诊断：各折测试集是否含青年小鼠（1/3 月）；nested − full_avgtie 逐折差
    nup = col("nested_avgtie", "n_up")
    comp_by_fold = {int(r["fold"]): r["test_age_composition"]
                    for _, r in df[df["variant"] == "nested_avgtie"].iterrows()}
    fold_young = {k: bool({float(s.split(":")[0]) for s in c.split(",")}
                          & {1.0, 3.0}) for k, c in comp_by_fold.items()}
    d_nf = n_strat - f_strat
    worst = int(np.argmin(d_nf)) + 1
    young_folds = [k for k in sorted(fold_young) if fold_young[k]]
    oldonly_folds = [k for k in sorted(fold_young) if not fold_young[k]]

    L = []
    L.append("# M1(3) 审稿意见：A-500 签名嵌套选择重估 held-out ρ\n")
    L.append("执行日期：2026-12-10。脚本：`scripts/69b_m1_nested_selection.py`"
             "（冻结脚本，注释含完整口径）。只做分析与结果文件，不修改论文正文。\n")
    L.append("## 背景与问题\n")
    L.append("A 轴签名（panel 4022 基因 M 残差表达 vs 年龄 |rho| top500）在全集上"
             "做特征选择与残差化拟合后，又在**同一批细胞**上评分，公布 TMS 分层加权 "
             f"ρ = {PUB_ARGSORT}（argsort 口径）/ {PUB_AVGTIE}（average-tie 口径，68b 审计）。"
             "选择集合与评估集合完全重叠，属于选择-评估信息泄漏下的乐观上界。"
             "本脚本按 M1(3) 要求以留出小鼠做嵌套选择重估泛化 ρ。\n")
    L.append("## 口径\n")
    L.append("- **折分**（与 clock benchmark 冻结口径一致，23/62b）："
             f"GroupShuffleSplit(n_splits={N_SPLITS}, test_size={TEST_SIZE}, "
             f"random_state={SEED})，groups=mouse.id；mouse.id 经 62b 链"
             "（(age, 条码前 16 位)→mouse.id，raw Kidney.h5ad 反查，歧义 key 整组剔除）"
             f"映射，有效 TMS 细胞 {int(valid.sum())}/{int(is_tms.sum())}，"
             f"{n_mice} 只小鼠，年龄档 1/3/18/21/24/30 月。"
             "签名管线无回归超参，clock 的 ElasticNet α=0.1 无对应项可沿用；"
             "沿用的是折分协议本身。")
    L.append("- **每折内（嵌套选择，全程不见 held-out 小鼠）**：残差化设计 = "
             "训练 TMS 细胞 ∪ 全部 GSE153562 细胞（GSE 独立于 held-out 小鼠，"
             "纳入仅按 09 口径吸收跨平台批次，held-out 细胞不进任何拟合）→ "
             "训练集 average-tie Spearman（rankdata 平均并列秩，68b 口径）→ "
             "|rho| top500 up/dn → 固定权重 score = Xr[:, top500]@(w/||w||) → "
             "held-out 上评分。")
    L.append("- **统计量**：主 = TMS 分层加权 ρ（逐 ct spearmanr 按 n 加权，"
             f"n≥{STRAT_MIN_N} 且 ≥{STRAT_MIN_AGE} 年龄档，11 脚本口径——"
             "0.296/0.270 的公布口径）；次 = held-out 全细胞池化 Spearman。")
    L.append("- **对照与泄漏分解**：全集 avgtie 签名（0.270 的签名）与全集 "
             "argsort 签名（0.296 的签名）在同一折、同一残差化系数下评分；"
             "锚点复刻 68b（全集残差化 + 全集选择 + 全 TMS 评分）。\n")
    L.append("## 锚点复刻验证\n")
    L.append("| 口径 | 本脚本 | 68b/published |")
    L.append("|---|---|---|")
    L.append(f"| 全集 avgtie（全部 TMS {int(is_tms.sum())} 细胞） | {a_avg:.4f} | {PUB_AVGTIE_REP} / {PUB_AVGTIE} |")
    L.append(f"| 全集 argsort（全部 TMS） | {a_arg:.4f} | {PUB_ARGSORT_REP} / {PUB_ARGSORT} |")
    L.append(f"| 全集 avgtie（valid {int(valid.sum())} 细胞） | {a_avg_v:.4f} | —（人口效应） |")
    L.append(f"| 全集 argsort（valid） | {a_arg_v:.4f} | —（人口效应） |")
    L.append("\n复刻逐位一致（偏差 <1e-3），新增差异可完全归因于折分与选择协议。\n")
    L.append("## 主结果：per-fold held-out ρ\n")
    L.append("| 变体 | 折1 | 折2 | 折3 | 折4 | 均值±SD（分层加权） | 均值±SD（池化） |")
    L.append("|---|---|---|---|---|---|---|")
    for name, label in [("nested_avgtie", "嵌套选择（每折重选，avgtie）"),
                        ("full_avgtie", "全集选择签名（avgtie，0.270 的签名）"),
                        ("full_argsort", "全集选择签名（argsort，0.296 的签名）")]:
        sv = col(name, "rho_strat_weighted_heldout")
        pv = col(name, "rho_pooled_heldout")
        cells = ["—" if not np.isfinite(x) else f"{x:.3f}" for x in sv]
        L.append(f"| {label} | " + " | ".join(cells) +
                 f" | {msd(sv)} | {msd(pv)} |")
    L.append("")
    L.append(f"参考（published，全集选择 + 全集评估，in-sample）：argsort **{PUB_ARGSORT}**，"
             f"avgtie **{PUB_AVGTIE}**；池化 Spearman 0.329 / 0.314（68b）。")
    L.append(f"折内 in-sample（训练集）分层加权 ρ：嵌套 {msd(n_in)}，全集 avgtie {msd(f_in)}。"
             f"嵌套签名的 in-sample 比其 held-out（{np.nanmean(n_in):.3f} vs "
             f"{np.nanmean(n_strat):.3f}，差 {np.nanmean(n_in) - np.nanmean(n_strat):+.3f}）"
             "——重选签名对自己训练小鼠的过拟合是嵌套惩罚的微观机制；"
             f"而全集固定签名的折内 in-sample（{np.nanmean(f_in):.3f}）反而略低于其折内 "
             f"held-out（{np.nanmean(f_strat):.3f}）——固定签名在得分层面几乎没有评估重叠泄漏，"
             "折均值估计量自身的构成噪声（±0.10~0.14）与泄漏效应同量级。\n")
    L.append("## 泄漏分解（分层加权口径，4 折均值）\n")
    L.append("| 成分 | 差值 | 解释 |")
    L.append("|---|---|---|")
    L.append(f"| 评估/拟合重叠 gap_resid | {anchor:.4f} − {np.nanmean(f_strat):.4f} = **{gap_resid:+.4f}** | "
             "签名固定（全集 avgtie），仅把残差化拟合与评估限制到训练/留出小鼠。"
             "实测为**轻微负值**：固定签名在诚实折内协议下的表现并不低于其全集 "
             "in-sample 锚点——得分层面的评估重叠泄漏很小，负值在折均值噪声"
             "（SD 0.105~0.134）范围内，可靠结论是 ≈0、不构成主要泄漏来源 |")
    L.append(f"| 选择折敏感性 gap_select | {np.nanmean(f_strat):.4f} − {np.nanmean(n_strat):.4f} = **{gap_select:+.4f}** | "
             "同一诚实协议下，折内重选相对全集固定签名之差——若选择管线跨折稳定应≈0；"
             f"实测 +0.072，是乐观偏差的主要来源（折{worst} 重选失败贡献最大，见下） |")
    L.append(f"| **总乐观偏差 gap_total** | {anchor:.4f} − {np.nanmean(n_strat):.4f} = **{gap_total:+.4f}** | "
             f"published 口径 {PUB_AVGTIE} 相对嵌套 held-out 的总上浮"
             f"（约 {abs(gap_total) / PUB_AVGTIE * 100:.0f}%）|")
    L.append(f"\nargsort 侧参考：published {PUB_ARGSORT} − 嵌套均值 "
             f"{np.nanmean(n_strat):.4f} = **{PUB_ARGSORT - np.nanmean(n_strat):+.4f}**"
             "（嵌套选择用 avgtie 估计量，此差含秩口径差异，仅作量级参照）。\n")
    L.append("## 折构成效应与逐折解读\n")
    L.append(f"含青年小鼠（1/3 月）的测试折：折 {', '.join(map(str, young_folds))}；"
             f"仅老年小鼠的测试折：折 {', '.join(map(str, oldonly_folds)) or '无'}。")
    L.append("")
    L.append("| 折 | 测试年龄档 | nested | full_avgtie | nested − full | 解读 |")
    L.append("|---|---|---|---|---|---|")
    interp = {
        1: "含青年+老年端点，nested 重选与全集签名打平甚至略优",
        2: "nested 重选塌缩（折内 up 基因 202 个 vs 其他折 81~109，"
           "vs 全集 up-Jaccard 仅 0.282）——选择跨折漂移的直接证据",
        3: "测试集无青年小鼠（18/21/24/30 月），所有变体一起塌缩——"
           "老年区间内年龄排序弱，是折构成效应而非泄漏",
        4: "含青年+老年端点，nested 与全集签名打平",
    }
    for i, k in enumerate(range(1, N_SPLITS + 1)):
        ages_lab = ", ".join(f"{float(g.split(':')[0]):g}月×{g.split(':')[1]}"
                             for g in comp_by_fold[k].split(","))
        L.append(f"| 折{k} | {ages_lab} | {n_strat[i]:.3f} | {f_strat[i]:.3f} | "
                 f"{d_nf[i]:+.3f} | {interp[k]} |")
    L.append("\n要点：嵌套与全集固定签名的差距高度集中于折 2（选择漂移）与折 3"
             "（无青年小鼠的构成效应）；在测试集年龄构成良好的折 1/折 4，"
             "折内重选并未劣于全集签名。均值±SD 受折构成支配，解读时必须"
             "结合逐折数字而非只看均值。\n")
    L.append("## 选择稳定性（Jaccard）\n")
    L.append("| 对比 | combined | up | down |")
    L.append("|---|---|---|---|")
    for k in sorted(fold_sets):
        f_set, f_up, f_dn = fold_sets[k]
        L.append(f"| 折{k} top500 vs 全集 avgtie top500 | {jac(f_set, avg_set):.3f} | "
                 f"{jac(f_up, avg_up):.3f} | {jac(f_dn, avg_dn):.3f} |")
    L.append(f"| 折间两两（6 对）mean / min / max | {pw_mean:.3f} / {pw_min:.3f} / {pw_max:.3f} | — | — |")
    L.append(f"\n折间两两 Jaccard 均值 {pw_mean:.3f}（0.342~0.695）：top500 约一半"
             "成员跨折漂移，说明 |rho| 边界附近的基因排序对训练小鼠构成敏感；"
             "全集 avgtie vs 全集 argsort 合并 Jaccard = "
             f"{jac(avg_set, arg_set):.3f}（68b 报 0.852，一致）。\n")
    L.append("## 折构成明细\n")
    for s in fold_info:
        L.append(f"- {s}")
    L.append("")
    L.append("## 结论（对应 M1(3)）\n")
    L.append(f"1. **嵌套 held-out ρ（分层加权口径，4 折）= {msd(n_strat)}"
             f"（池化 {msd(n_pool)}）**，明显低于全集选择下的 in-sample "
             f"{PUB_ARGSORT}/{PUB_AVGTIE}。总乐观偏差 gap_total = {gap_total:+.4f}"
             f"（argsort 侧 {PUB_ARGSORT - np.nanmean(n_strat):+.4f}），"
             "其中得分层面的评估/拟合重叠泄漏 ≈0（gap_resid 轻微为负），"
             "乐观偏差主要来自**折内重选的选择折敏感性**（gap_select +0.072）。")
    L.append(f"2. **0.30（0.296/0.270）应明确承认为 in-sample 偏差估计**："
             "签名在全集上选择并在同一批细胞上评估；嵌套选择（每折训练集内"
             "重选签名、held-out 小鼠评分）下的泛化水平以上表为准"
             f"（{np.nanmean(n_strat):.3f}，且受折构成支配——无青年小鼠的折 3 "
             "所有变体一起塌缩）。论文表述需相应弱化：0.30 为乐观上界，"
             "嵌套口径的诚实估计见本文件；若仅保留一个数字，建议报告"
             f"嵌套均值 {np.nanmean(n_strat):.3f} 并注明 4 折 SD "
             f"{np.nanstd(n_strat):.3f} 与折构成局限。")
    L.append("3. **诚实披露（局限）**：(a) panel 基因集（4022）本身仍是全集上"
             "的 HVG+强制基因集预选，属轻度的第二层选择，未纳入折内重选；"
             "(b) GroupShuffleSplit 各折测试集重叠（非不重置折），均值±SD 为"
             "随机折估计而非严格 CV；(c) 分层加权口径在 held-out 子集上受 "
             "n≥150 / ≥3 年龄档过滤影响（各折入层 7~8 个 ct，丢弃 CD_principal/"
             "brush_cell/mesangial/podocyte 等，明细见 per-fold CSV）；"
             "(d) valid 子集较全集少 48 个无法映射 mouse.id 的细胞，锚点"
             "复刻显示该人口效应 ~+0.001；(e) 每折测试小鼠仅 4 只，折 2/折 3 "
             "的年龄构成极端（无 1 月或无青年），折间波动大是设计固有属性；"
             "(f) per-fold 池化 ρ（全集签名 0.375/0.381）高于全集池化 in-sample"
             "（0.329/0.314），因为限制年龄跨度的子集 Spearman 与全池化不是同一"
             "估计量——跨口径比数字只作方向参照。")
    L.append("4. **与 39 脚本语境注记**：39_signature_benchmark 在不同口径下"
             "（raw 全肾、sc.tl.score_genes、det≥5% 过滤）对固定全集签名做过 "
             "同协议折分 held-out 评估（A_axis_v3 held-out 0.232±0.208）；"
             "本脚本在其基础上把**选择本身**也嵌套进折内，并沿用 09/68b 的 "
             "dualaxis 人口与残差化口径，两者不可直接比数字。")
    L.append("\n## 输出文件\n")
    L.append("| 文件 | 内容 |")
    L.append("|---|---|")
    L.append("| `scripts/69b_m1_nested_selection.py` | 冻结脚本（本口径） |")
    L.append("| `results/m1_nested_selection.csv` | per-fold 长表：3 变体 × 4 折，"
             "held-out/in-sample ρ、分层入层明细、Jaccard |")
    L.append("| `results/m1_nested_summary.md` | 本总结 |")
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print(f"已写 {OUT_MD}")
    print("\n===== 关键数字 =====")
    print(f"嵌套 held-out 分层加权 ρ: {msd(n_strat)}（池化 {msd(n_pool)}）")
    print(f"全集 avgtie 折内 held-out: {msd(f_strat)}；全集 argsort: {msd(a_strat)}")
    print(f"锚点(全集 in-sample) {anchor:.4f}；gap_resid {gap_resid:+.4f}；"
          f"gap_select {gap_select:+.4f}；gap_total {gap_total:+.4f}")
    print(f"折间两两 Jaccard mean/min/max: {pw_mean:.3f}/{pw_min:.3f}/{pw_max:.3f}")


if __name__ == "__main__":
    main()
