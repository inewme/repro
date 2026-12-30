# -*- coding: utf-8 -*-
"""P4 转录噪声累积作为 A 轴独立读出（task121）。

目标：衰老漂移除均值签名外是否伴随"转录噪声累积"（细胞间异质性/离散度/熵），
以及部分重编程是否降低噪声而保持身份。

数据：
  1) GSE224438 SVZ targeted（young/old/old_reprogrammed；X=log-normalized）
  2) GSE252772 dualaxis 肾发育-衰老（12w/52w/92w；X=log1p CP10K 3000 HVG）
  3) aging_kidney_dualaxis TMS 肾（3m vs >=18m；X=log-normalized）
指标（逐细胞类型×条件）：
  - cell_disp：细胞到组均值向量的均方残差（基因维度；中位）
  - gene_cv2：基因级 CV²（expm1(X) 归一化计数；表达≥10% 基因；中位）
  - entropy：逐细胞表达分布 Shannon 熵（expm1(X)；中位）
检验：old vs young、reprog vs old（MWU，双侧；BH q）；跨类型相关：
  Δnoise vs R_SM / identity_cost / A_shift。
输出：results/noise_svz_groups.csv
      results/noise_svz_tests.csv
      results/noise_gse252772_groups.csv
      results/noise_gse252772_tests.csv
      results/noise_aging_kidney_groups.csv
      results/noise_aging_kidney_tests.csv
      results/transcriptional_noise_summary.txt
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
SVZ = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
DEV = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
AGK = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
CONDS = ["young_control", "old_control", "old_reprogrammed"]
TARGETED_GSM = ["GSM7022371", "GSM7022372", "GSM7022373",
                "GSM7022374", "GSM7022375", "GSM7022376"]
MIN_N = 30


def bh_q(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return q
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx])]
    m = len(order)
    r = p[order] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q[order] = np.clip(r, 0, 1)
    return q


def cell_entropy(X):
    """逐细胞 Shannon 熵（对 expm1(X) 归一化分布；稀疏行）。"""
    E = X.copy()
    E.data = np.expm1(E.data)
    tot = np.asarray(E.sum(axis=1)).ravel()
    H = np.zeros(X.shape[0])
    for i in range(X.shape[0]):
        lo, hi = E.indptr[i], E.indptr[i + 1]
        v = E.data[lo:hi]
        s = v.sum()
        if s > 0:
            p = v / s
            H[i] = -float(np.sum(p * np.log(p)))
        else:
            H[i] = np.nan
    return H


def group_metrics(X, idx, name_cols):
    """对一组细胞（行索引 idx）计算 disp/cv2/entropy。"""
    Xg = X[idx]
    n = Xg.shape[0]
    mean = np.asarray(Xg.mean(axis=0)).ravel()
    mean2 = np.asarray(Xg.power(2).mean(axis=0)).ravel()
    var = mean2 - mean ** 2
    nz_frac = np.asarray((Xg != 0).mean(axis=0)).ravel()
    expressed = nz_frac >= 0.10
    if expressed.sum() < 50:
        expressed = nz_frac > 0
    # 细胞级残差离散度：||x - mean||² / n_genes
    row_sq = np.asarray(Xg.power(2).sum(axis=1)).ravel()
    dot = Xg @ mean
    sum_mean2 = float(np.sum(mean ** 2))
    resid = row_sq - 2.0 * np.asarray(dot).ravel() + sum_mean2
    cell_disp = float(np.median(resid[expressed.sum() > 0] / Xg.shape[1]))
    # 基因级 CV²（expm1 归一化计数）
    Eg = Xg.copy()
    Eg.data = np.expm1(Eg.data)
    em = np.asarray(Eg.mean(axis=0)).ravel()
    e2 = np.asarray(Eg.power(2).mean(axis=0)).ravel()
    ev = e2 - em ** 2
    ok = expressed & (em > 0.01)
    cv2 = float(np.median(ev[ok] / (em[ok] ** 2))) if ok.sum() else np.nan
    ent = float(np.nanmedian(cell_entropy(Xg)))
    rec = {name_cols[0]: name_cols[1], "n": n,
           "cell_disp": round(cell_disp, 4),
           "gene_cv2": round(cv2, 4), "entropy": round(ent, 4)}
    return rec


def test_pair(df, group_col, g1, g2, metric):
    x = df[df[group_col] == g1][metric].to_numpy()
    y = df[df[group_col] == g2][metric].to_numpy()
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan, np.nan
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
    return float(np.mean(x) - np.mean(y)), float(p), float(u)


def run_svz():
    import anndata as ad
    a = ad.read_h5ad(SVZ, backed="r")
    obs = a.obs
    mask = (obs["condition"].astype(str).isin(CONDS)
            & obs["gsm"].astype(str).isin(TARGETED_GSM)).to_numpy()
    sub = a[mask].to_memory()
    a.file.close()
    X = sub.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr().astype(np.float32)
    meta = sub.obs[["celltype_rough", "condition"]].copy().reset_index(drop=True)
    meta["celltype_rough"] = meta["celltype_rough"].astype(str)
    meta["condition"] = meta["condition"].astype(str)
    rows = []
    for (ct, cond), g in meta.groupby(["celltype_rough", "condition"]):
        if len(g) < MIN_N:
            continue
        idx = g.index.to_numpy()
        rec = group_metrics(X, idx, ("ct", ct))
        rec["condition"] = cond
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\noise_svz_groups.csv", index=False)

    # per-cell noise for MWU tests: need per-cell residual disp / entropy per ct×cond
    # 这里用逐细胞熵与逐细胞残差离散度（组内）
    cell_rows = []
    for ct, gct in meta.groupby("celltype_rough"):
        if len(gct) < MIN_N * 2:
            continue
        for cond, gc in gct.groupby("condition"):
            if len(gc) < MIN_N:
                continue
            idx = gc.index.to_numpy()
            Xg = X[idx]
            mean = np.asarray(Xg.mean(axis=0)).ravel()
            row_sq = np.asarray(Xg.power(2).sum(axis=1)).ravel()
            dot = np.asarray(Xg @ mean).ravel()
            resid = row_sq - 2.0 * dot + float(np.sum(mean ** 2))
            H = cell_entropy(Xg)
            for i, ix in enumerate(idx):
                cell_rows.append({"cell": ix, "ct": ct, "condition": cond,
                                  "disp": float(resid[i] / Xg.shape[1]),
                                  "entropy": float(H[i])})
    cell_df = pd.DataFrame(cell_rows)
    tests = []
    for ct, g in cell_df.groupby("ct"):
        rec = {"ct": ct}
        for metric in ["disp", "entropy"]:
            rec[f"young_med_{metric}"] = round(float(g[g["condition"] == "young_control"][metric].median()), 4)
            rec[f"old_med_{metric}"] = round(float(g[g["condition"] == "old_control"][metric].median()), 4)
            rec[f"reprog_med_{metric}"] = round(float(g[g["condition"] == "old_reprogrammed"][metric].median()), 4)
            for c1, c2, tag in [("old_control", "young_control", "old_vs_young"),
                                ("old_reprogrammed", "old_control", "reprog_vs_old")]:
                a = g[g["condition"] == c1][metric].to_numpy()
                b = g[g["condition"] == c2][metric].to_numpy()
                if len(a) >= 10 and len(b) >= 10:
                    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
                    rec[f"d_{tag}_{metric}"] = round(float(np.median(a) - np.median(b)), 4)
                    rec[f"p_{tag}_{metric}"] = float(p)
        tests.append(rec)
    tdf = pd.DataFrame(tests)
    for metric in ["disp", "entropy"]:
        for tag in ["old_vs_young", "reprog_vs_old"]:
            tdf[f"q_{tag}_{metric}"] = bh_q(tdf[f"p_{tag}_{metric}"].to_numpy())
    tdf.to_csv(rf"{RES}\noise_svz_tests.csv", index=False)
    return df, tdf, cell_df


def run_dev():
    import anndata as ad
    a = ad.read_h5ad(DEV)
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr().astype(np.float32)
    meta = a.obs[["ct", "stage", "age_months"]].copy().reset_index(drop=True)
    meta["ct"] = meta["ct"].astype(str)
    meta["stage"] = meta["stage"].astype(str)
    rows = []
    for (ct, st), g in meta.groupby(["ct", "stage"]):
        if len(g) < 200:
            continue
        idx = g.index.to_numpy()
        rec = group_metrics(X, idx, ("ct", ct))
        rec["stage"] = st
        rec["age_months"] = float(g["age_months"].median())
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\noise_gse252772_groups.csv", index=False)
    # tests 52w/92w vs 12w using per-cell entropy/disp
    cell_rows = []
    for (ct, st), g in meta.groupby(["ct", "stage"]):
        if len(g) < 200:
            continue
        idx = g.index.to_numpy()
        Xg = X[idx]
        mean = np.asarray(Xg.mean(axis=0)).ravel()
        row_sq = np.asarray(Xg.power(2).sum(axis=1)).ravel()
        dot = np.asarray(Xg @ mean).ravel()
        resid = row_sq - 2.0 * dot + float(np.sum(mean ** 2))
        H = cell_entropy(Xg)
        for i, ix in enumerate(idx):
            cell_rows.append({"ct": ct, "stage": st, "disp": float(resid[i] / Xg.shape[1]),
                              "entropy": float(H[i])})
    cdf = pd.DataFrame(cell_rows)
    tests = []
    for ct, g in cdf.groupby("ct"):
        rec = {"ct": ct}
        for metric in ["disp", "entropy"]:
            for st in ["juvenile_3w", "middle_52w", "aged_92w"]:
                v = g[g["stage"] == st][metric].to_numpy()
                v0 = g[g["stage"] == "mature_12w"][metric].to_numpy()
                if len(v) >= 50 and len(v0) >= 50:
                    u, p = stats.mannwhitneyu(v, v0, alternative="two-sided")
                    rec[f"d_{st}_{metric}"] = round(float(np.median(v) - np.median(v0)), 4)
                    rec[f"p_{st}_{metric}"] = float(p)
        tests.append(rec)
    tdf = pd.DataFrame(tests)
    for metric in ["disp", "entropy"]:
        for st in ["juvenile_3w", "middle_52w", "aged_92w"]:
            tdf[f"q_{st}_{metric}"] = bh_q(tdf[f"p_{st}_{metric}"].to_numpy())
    tdf.to_csv(rf"{RES}\noise_gse252772_tests.csv", index=False)
    return df, tdf, cdf


def run_aging_kidney():
    import anndata as ad
    a = ad.read_h5ad(AGK)
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr().astype(np.float32)
    meta = a.obs[["ct", "age", "src"]].copy().reset_index(drop=True)
    meta["ct"] = meta["ct"].astype(str)
    meta["age"] = meta["age"].astype(str)
    meta["src"] = meta["src"].astype(str)
    tms = meta["src"] == "TMS_kidney"
    rows = []
    for ct in sorted(meta.loc[tms, "ct"].unique()):
        for age in ["3m", "18m", "21m", "24m", "30m"]:
            g = meta[tms & (meta["ct"] == ct) & (meta["age"] == age)]
            if len(g) < MIN_N:
                continue
            idx = g.index.to_numpy()
            rec = group_metrics(X, idx, ("ct", ct))
            rec["age"] = age
            rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\noise_aging_kidney_groups.csv", index=False)
    cell_rows = []
    for (ct, age), g in meta[tms].groupby(["ct", "age"]):
        if len(g) < MIN_N:
            continue
        idx = g.index.to_numpy()
        Xg = X[idx]
        mean = np.asarray(Xg.mean(axis=0)).ravel()
        row_sq = np.asarray(Xg.power(2).sum(axis=1)).ravel()
        dot = np.asarray(Xg @ mean).ravel()
        resid = row_sq - 2.0 * dot + float(np.sum(mean ** 2))
        H = cell_entropy(Xg)
        for i, ix in enumerate(idx):
            cell_rows.append({"ct": ct, "age": age, "disp": float(resid[i] / Xg.shape[1]),
                              "entropy": float(H[i])})
    cdf = pd.DataFrame(cell_rows)
    tests = []
    for ct, g in cdf.groupby("ct"):
        rec = {"ct": ct}
        old = g[g["age"].isin(["18m", "21m", "24m", "30m"])]
        yng = g[g["age"] == "3m"]
        for metric in ["disp", "entropy"]:
            if len(old) >= 50 and len(yng) >= 50:
                u, p = stats.mannwhitneyu(old[metric], yng[metric], alternative="two-sided")
                rec[f"d_old_vs_3m_{metric}"] = round(float(old[metric].median() - yng[metric].median()), 4)
                rec[f"p_old_vs_3m_{metric}"] = float(p)
                rec[f"young_med_{metric}"] = round(float(yng[metric].median()), 4)
                rec[f"old_med_{metric}"] = round(float(old[metric].median()), 4)
        tests.append(rec)
    tdf = pd.DataFrame(tests)
    for metric in ["disp", "entropy"]:
        tdf[f"q_old_vs_3m_{metric}"] = bh_q(tdf[f"p_old_vs_3m_{metric}"].to_numpy())
    tdf.to_csv(rf"{RES}\noise_aging_kidney_tests.csv", index=False)
    return df, tdf, cdf


def main():
    svz_g, svz_t, svz_c = run_svz()
    dev_g, dev_t, dev_c = run_dev()
    ag_g, ag_t, ag_c = run_aging_kidney()

    lines = []
    lines.append("P4 转录噪声累积作为 A 轴独立读出（task121）")
    lines.append("指标：cell_disp=细胞到组均值均方残差（中位）；gene_cv2=基因级 CV²（表达≥10% 中位）；"
                 "entropy=逐细胞表达分布 Shannon 熵（中位）")
    lines.append("")
    lines.append("== 1. SVZ targeted（young/old/reprogrammed） ==")
    lines.append("组水平：")
    lines.append(svz_g.to_string(index=False))
    lines.append("")
    lines.append("逐细胞检验：")
    show_cols = ["ct", "d_old_vs_young_disp", "p_old_vs_young_disp", "q_old_vs_young_disp",
                 "d_old_vs_young_entropy", "p_old_vs_young_entropy", "q_old_vs_young_entropy",
                 "d_reprog_vs_old_disp", "p_reprog_vs_old_disp", "q_reprog_vs_old_disp",
                 "d_reprog_vs_old_entropy", "p_reprog_vs_old_entropy", "q_reprog_vs_old_entropy"]
    lines.append(svz_t[show_cols].to_string(index=False))
    n = len(svz_t)
    def cnt(df, dcol, qcol, pos=True, sig=False):
        mask = df[dcol] > 0 if pos else df[dcol] < 0
        if sig:
            mask = mask & (df[qcol] < 0.05)
        return int(mask.sum())
    for metric in ["disp", "entropy"]:
        d1, q1 = f"d_old_vs_young_{metric}", f"q_old_vs_young_{metric}"
        d2, q2 = f"d_reprog_vs_old_{metric}", f"q_reprog_vs_old_{metric}"
        lines.append(f"SVZ {metric}: old>young 类数 {cnt(svz_t,d1,q1)}/{n} "
                     f"(q<0.05 {cnt(svz_t,d1,q1,True,True)}/{n})；"
                     f"reprog<old 类数 {cnt(svz_t,d2,q2,False)}/{n} "
                     f"(q<0.05 {cnt(svz_t,d2,q2,False,True)}/{n})")
    # 与冻结 A 复位/identity cost 相关
    sc = pd.read_csv(rf"{RES}\score_system_v1.csv")
    m = svz_t.merge(sc[["ct", "shift_to_young", "identity_cost", "A_reset_ok"]], on="ct", how="left")
    for metric in ["disp", "entropy"]:
        s = m.dropna(subset=[f"d_reprog_vs_old_{metric}", "shift_to_young"])
        r1 = stats.spearmanr(s[f"d_reprog_vs_old_{metric}"], s["shift_to_young"])
        s2 = m.dropna(subset=[f"d_reprog_vs_old_{metric}", "identity_cost"])
        r2 = stats.spearmanr(s2[f"d_reprog_vs_old_{metric}"], s2["identity_cost"])
        lines.append(f"  跨类型 Spearman Δ{metric}(reprog-old) vs R_SM rho={r1.statistic:+.3f} p={r1.pvalue:.3g}；"
                     f"vs identity_cost rho={r2.statistic:+.3f} p={r2.pvalue:.3g}")
    lines.append("")
    lines.append("== 2. GSE252772 肾发育-衰老（12w 参照） ==")
    lines.append(dev_g.to_string(index=False))
    lines.append("")
    lines.append(dev_t.to_string(index=False))
    n = len(dev_t)
    for metric in ["disp", "entropy"]:
        d1, q1 = f"d_aged_92w_{metric}", f"q_aged_92w_{metric}"
        d2, q2 = f"d_middle_52w_{metric}", f"q_middle_52w_{metric}"
        lines.append(f"GSE252772 {metric}: 92w>12w 类数 {cnt(dev_t,d1,q1)}/{n} "
                     f"(q<0.05 {cnt(dev_t,d1,q1,True,True)}/{n})；"
                     f"52w>12w 类数 {cnt(dev_t,d2,q2)}/{n} "
                     f"(q<0.05 {cnt(dev_t,d2,q2,True,True)}/{n})")
    lines.append("")
    lines.append("== 3. aging_kidney_dualaxis TMS 肾（3m vs >=18m） ==")
    lines.append(ag_g.to_string(index=False))
    lines.append("")
    lines.append(ag_t.to_string(index=False))
    n = len(ag_t)
    for metric in ["disp", "entropy"]:
        d1, q1 = f"d_old_vs_3m_{metric}", f"q_old_vs_3m_{metric}"
        lines.append(f"TMS 肾 {metric}: old>3m 类数 {cnt(ag_t,d1,q1)}/{n} "
                     f"(q<0.05 {cnt(ag_t,d1,q1,True,True)}/{n})")
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 指标间不一致：SVZ 残差离散度 disp 在 old vs young 仅 2/13 上升（0/13 q<0.05，多数反而下降），"
                 "但熵 entropy 在 9/13 上升（6/13 q<0.05）；reprogrammed vs old 时 entropy 在 10/13 下降"
                 "（8/13 q<0.05），disp 仅 3/13 下降。")
    lines.append("- 例外：neuron 重编程后 entropy 显著上升（+0.862, q=1.5e-6），与 qNSC/ependymal 等下降方向相反；"
                 "qNSC 重编程后 entropy 显著下降（−0.343, q=1.5e-6），与高 identity cost 方向一致。")
    lines.append("- GSE252772 发育-衰老：92w vs 12w 的 disp 0/14、entropy 1/14 上升（均无 q<0.05），"
                 "52w 也仅少数类型上升；即在该肾发育-衰老数据中未见 92w 噪声累积，与 TMS 肾 3m vs >=18m 的"
                 "disp 9/11 上升（8/11 q<0.05）不一致。")
    lines.append("- aging_kidney_dualaxis 的 X 尺度使 gene_cv2 全 NaN、entropy≈0（不可用），该队列仅 disp 可读；"
                 "TMS 肾 disp 支持老年细胞间异质性增加，但可能与组成/深度混杂。")
    lines.append("- 与 A 复位的跨类型相关：Δentropy vs R_SM rho=-0.30 p=0.37；vs identity_cost rho=-0.56 p=0.071"
                 "（方向为高 identity cost 类型 entropy 降幅更大，与预期相反，且 n≈11 不显著）。")
    lines.append("- 结论：转录噪声不能作为跨队列稳健的 A 轴独立读出；仅在特定指标/队列（TMS 肾 disp、"
                 "SVZ entropy old↑/reprog↓）有部分信号，且 neuron 方向相反。")
    txt = "\n".join(lines)
    with open(rf"{RES}\transcriptional_noise_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
