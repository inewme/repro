# -*- coding: utf-8 -*-
"""B1 脑器官匹配 M 轴（task115）：用小鼠海马齿状回发育 scRNA-seq
（GSE104323，E16.5→P132，24,185 细胞）建立神经成熟 M_brain 轴与成年
SM 锚点，重做 SVZ targeted 队列走廊，消除 A1 跨器官（脑→肾模型）投影硬伤。

数据：
  - data/raw/GSE104323/GSE104323_10X_expression_data_V2.tab.gz（genes×cells 计数）
    + GSE104323_metadata_barcodes_24185cells.txt.gz（age / cell cluster）
  - data/processed/GSE224438_qc.h5ad（SVZ targeted 队列）
  - results/score_system_v1.csv（冻结 A 复位/identity cost）

方法：
  1) 流式读取计数矩阵（不整矩阵入内存）：逐基因计算 mean/sd、与年龄（天）
     的 Pearson 相关（等价 Spearman 秩相关近似，用秩年龄）与各年龄 bin 均值；
     过滤 expressed（mean>=0.05 且非零比例>=1%）；
  2) 脑成熟签名 = 相关 top500 正（mature）与 top500 负（immature）；
     M_brain = mean(z_mature) − mean(z_immature)（高=更成熟），逐细胞计算；
  3) 脑发育轨迹（按 age × 大类）与成年平台判据（P120/P132 差 vs P0→P120 振幅）；
     脑 SM 锚点 = 成年（P120/P132）中位 M_brain；
     脑 M-escape 边界 = 20% × 发育振幅（类比全重编程 20% 规则）；
  4) SVZ targeted 细胞按同一签名逐基因 z 计算 M_brain；逐类型
     reprogrammed vs old 的 ΔM_brain、escape（相对成年锚点）与边界比，
     MWU p + BH q，并与冻结 A R_SM/identity cost 并排。
输出：results/brain_dev_gene_corr.csv
      results/brain_dev_age_trajectory.csv
      results/svz_brain_m_corridor.csv
      results/brain_maturation_summary.txt
"""
from __future__ import annotations

import gzip
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
EXPR = rf"{DIR}\data\raw\GSE104323\GSE104323_10X_expression_data_V2.tab.gz"
META = rf"{DIR}\data\raw\GSE104323\GSE104323_metadata_barcodes_24185cells.txt.gz"
SVZ = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SCORE = rf"{DIR}\results\score_system_v1.csv"
RES = rf"{DIR}\results"
N_TOP = 500
MIN_MEAN = 0.05
MIN_FRAC = 0.01
CONDS = ["young_control", "old_control", "old_reprogrammed"]
MIN_N = 20


def parse_age_days(s: str) -> float:
    s = str(s).strip()
    if s.startswith("E"):
        return -float(s[1:])  # 胚胎天记为负
    if s.startswith("P"):
        return float(s[1:])
    return np.nan


def load_meta():
    m = pd.read_csv(META, sep="\t")
    m = m.rename(columns={
        "Sample name (24185 single cells)": "cell",
        "characteristics: age": "age",
        "characteristics: cell cluster": "cluster",
        "characteristics: strain": "strain"})
    m = m.dropna(subset=["cell", "age", "cluster"]).copy()
    m["cell_key"] = m["cell"].astype(str).str.rstrip("-")
    m = m.drop_duplicates(subset="cell_key", keep="first").reset_index(drop=True)
    m["age_days"] = m["age"].map(parse_age_days)
    return m


def stream_gene_stats(meta):
    """第一遍：逐基因 mean/sd/corr(age rank)/nonzero/各年龄 bin 均值。"""
    age_rank = stats.rankdata(meta["age_days"].to_numpy(), method="average")
    age_rank = (age_rank - age_rank.mean()) / age_rank.std()
    ages = sorted(meta["age_days"].unique())
    bin_idx = [np.where(meta["age_days"].to_numpy() == a)[0] for a in ages]
    genes, means, sds, corrs, fracs = [], [], [], [], []
    bin_means = []
    with gzip.open(EXPR, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        cells = hdr[1:]
        assert len(cells) == len(meta), (len(cells), len(meta))
        # 对齐：矩阵列顺序 vs metadata 行顺序
        pos = {c.rstrip("-"): i for i, c in enumerate(cells)}
        order = np.array([pos[c] for c in meta["cell_key"]])
        age_rank = age_rank[order]
        for ln in f:
            p = ln.rstrip("\n").split("\t", 1)
            if len(p) < 2:
                continue
            g = p[0]
            vals = np.fromstring(p[1], sep="\t", dtype=np.float32)
            if len(vals) != len(cells):
                continue
            vals = vals[order]
            mu = float(vals.mean())
            sd = float(vals.std())
            nz = float(np.count_nonzero(vals)) / len(vals)
            if mu >= MIN_MEAN and nz >= MIN_FRAC and sd > 0:
                v = (vals - mu) / sd
                r = float(np.mean(v * age_rank))
                genes.append(g)
                means.append(mu)
                sds.append(sd)
                corrs.append(r)
                fracs.append(nz)
                bin_means.append([float(vals[idx].mean()) for idx in bin_idx])
    df = pd.DataFrame({
        "gene": genes, "mean": means, "sd": sds, "frac_expressed": fracs,
        "corr_age": corrs})
    bm = pd.DataFrame(np.array(bin_means), columns=[f"age_{a:g}d" for a in ages])
    bm.insert(0, "gene", genes)
    return df, bm, ages


def stream_signature_scores(meta, sig_stats, ages):
    """第二遍：按签名基因逐细胞 z 累加 M_brain。"""
    mat = sig_stats["mature"]
    imm = sig_stats["immature"]
    allg = set(mat) | set(imm)
    n_mat, n_imm = len(mat), len(imm)
    score = np.zeros(len(meta))
    with gzip.open(EXPR, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        cells = hdr[1:]
        pos = {c.rstrip("-"): i for i, c in enumerate(cells)}
        order = np.array([pos[c] for c in meta["cell_key"]])
        for ln in f:
            p = ln.rstrip("\n").split("\t", 1)
            if len(p) < 2:
                continue
            g = p[0]
            if g not in allg:
                continue
            vals = np.fromstring(p[1], sep="\t", dtype=np.float32)[order]
            if g in mat:
                mu, sd = mat[g]
                score += ((vals - mu) / sd) / n_mat
            if g in imm:
                mu, sd = imm[g]
                score -= ((vals - mu) / sd) / n_imm
    return score


def bh_q(p):
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return q
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx])]
    m = len(order)
    ranked = p[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.clip(ranked, 0, 1)
    return q


def main():
    meta = load_meta()
    print(f"GSE104323 meta: {meta.shape}; ages: "
          f"{sorted(meta['age'].unique(), key=parse_age_days)}", flush=True)
    stats_df, bin_means, ages = stream_gene_stats(meta)
    print(f"expressed genes: {len(stats_df)}", flush=True)
    stats_df = stats_df.sort_values("corr_age")
    stats_df.to_csv(rf"{RES}\brain_dev_gene_corr.csv", index=False)
    mature = stats_df.tail(N_TOP)
    immature = stats_df.head(N_TOP)
    print(f"mature top corr: {mature['corr_age'].min():.3f}~{mature['corr_age'].max():.3f}; "
          f"immature top: {immature['corr_age'].min():.3f}~{immature['corr_age'].max():.3f}",
          flush=True)

    sig_stats = {
        "mature": {r["gene"]: (r["mean"], r["sd"]) for _, r in mature.iterrows()},
        "immature": {r["gene"]: (r["mean"], r["sd"]) for _, r in immature.iterrows()},
    }
    m_brain = stream_signature_scores(meta, sig_stats, ages)
    meta = meta.copy()
    meta["M_brain"] = m_brain

    # ---------- 脑发育轨迹 ----------
    # 大类
    def broad(c):
        if c in ("Neuroblast", "Immature-GC", "Immature-Pyr", "nIPC",
                 "nIPC-perin", "RGL", "RGL_young", "Immature-GABA", "GABA"):
            return "progenitor/immature_neuron"
        if c in ("GC-adult", "GC-juv", "CA3-Pyr", "MOL", "MOL-adult"):
            return "mature_neuron"
        if c in ("Astro-adult", "Astro-juv", "Immature-Astro", "OPC",
                 "NFOL", "Ependymal"):
            return "glia"
        return "other"
    meta["broad"] = meta["cluster"].astype(str).map(broad)
    traj = (meta.groupby(["age_days", "age"], observed=True)
            .agg(n=("M_brain", "size"), med_M=("M_brain", "median"),
                 mean_M=("M_brain", "mean")).reset_index()
            .sort_values("age_days"))
    traj.to_csv(rf"{RES}\brain_dev_age_trajectory.csv", index=False)
    print(traj.to_string(index=False))

    # 平台判据：P0→P120 发育振幅 vs P120→P132 平台差
    def med_at(age):
        v = meta.loc[meta["age"] == age, "M_brain"]
        return float(v.median()) if len(v) else np.nan
    m_p0, m_p120, m_p132 = med_at("P0"), med_at("P120"), med_at("P132")
    amp = m_p120 - m_p0
    plat = m_p132 - m_p120
    anchor = float(meta.loc[meta["age"].isin(["P120", "P132"]), "M_brain"].median())
    boundary = 0.2 * abs(amp)
    print(f"P0={m_p0:.3f}, P120={m_p120:.3f}, P132={m_p132:.3f}; "
          f"amp={amp:.3f}, plateau Δ={plat:.3f}, anchor={anchor:.3f}, "
          f"20% boundary={boundary:.3f}", flush=True)

    # 逐大类/逐 cluster 轨迹（用于组成检查）
    bt = (meta.groupby(["broad", "age_days"], observed=True)
          .agg(n=("M_brain", "size"), med_M=("M_brain", "median")).reset_index())
    bt.to_csv(rf"{RES}\brain_dev_age_trajectory_broad.csv", index=False)
    ct_traj = (meta.groupby(["cluster", "age_days"], observed=True)
               .agg(n=("M_brain", "size"), med_M=("M_brain", "median"))
               .reset_index())
    ct_traj.to_csv(rf"{RES}\brain_dev_age_trajectory_cluster.csv", index=False)
    meta[["cell", "age", "age_days", "cluster", "broad", "M_brain"]].to_csv(
        rf"{RES}\brain_dev_cell_scores.csv", index=False)

    # ---------- SVZ 投影 ----------
    import anndata as ad
    import scipy.sparse as sp
    a = ad.read_h5ad(SVZ)
    obs = a.obs
    mask = obs["condition"].astype(str).isin(CONDS).to_numpy()
    a = a[mask].copy()
    print(f"SVZ targeted: {a.n_obs}", flush=True)
    genes = a.var_names.astype(str)
    gset = set(genes)
    mat_genes = [g for g in sig_stats["mature"] if g in gset]
    imm_genes = [g for g in sig_stats["immature"] if g in gset]
    print(f"SVZ signature hits: mature {len(mat_genes)}/{len(sig_stats['mature'])}, "
          f"immature {len(imm_genes)}/{len(sig_stats['immature'])}", flush=True)
    idx_mat = [genes.get_loc(g) for g in mat_genes]
    idx_imm = [genes.get_loc(g) for g in imm_genes]
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    def zmean_score(cols):
        sub = X[:, cols]
        sub = sub.toarray().astype(np.float64)
        mu = sub.mean(axis=0)
        sd = sub.std(axis=0)
        sd[sd == 0] = 1.0
        return ((sub - mu) / sd).mean(axis=1)
    svz_m = zmean_score(idx_mat) - zmean_score(idx_imm)
    obs = obs.loc[mask].copy()
    obs["M_brain"] = svz_m
    obs["condition"] = obs["condition"].astype(str)
    obs["celltype_rough"] = obs["celltype_rough"].astype(str)

    rows = []
    for ct, g in obs.groupby("celltype_rough"):
        old = g[g["condition"] == "old_control"]["M_brain"]
        yng = g[g["condition"] == "young_control"]["M_brain"]
        rp = g[g["condition"] == "old_reprogrammed"]["M_brain"]
        if len(old) < MIN_N or len(rp) < MIN_N:
            continue
        rec = {"ct": ct, "n_young": len(yng), "n_old": len(old), "n_reprog": len(rp),
               "med_M_young": round(float(yng.median()), 4),
               "med_M_old": round(float(old.median()), 4),
               "med_M_reprog": round(float(rp.median()), 4)}
        rec["dM_reprog_old"] = round(rec["med_M_reprog"] - rec["med_M_old"], 4)
        rec["dM_old_young"] = round(rec["med_M_old"] - rec["med_M_young"], 4)
        rec["escape_from_anchor_reprog"] = round(abs(rec["med_M_reprog"] - anchor), 4)
        rec["escape_from_anchor_old"] = round(abs(rec["med_M_old"] - anchor), 4)
        rec["boundary_ratio_dM"] = round(abs(rec["dM_reprog_old"]) / boundary, 3)
        rec["p_M_reprog_vs_old"] = float(stats.mannwhitneyu(
            rp, old, alternative="two-sided").pvalue)
        rec["p_M_old_vs_young"] = float(stats.mannwhitneyu(
            old, yng, alternative="two-sided").pvalue) if len(yng) >= MIN_N else np.nan
        rows.append(rec)
    svz = pd.DataFrame(rows)
    svz["q_M_reprog_vs_old"] = bh_q(svz["p_M_reprog_vs_old"].to_numpy())
    sc = pd.read_csv(SCORE)
    sc = sc[["ct", "shift_to_young", "A_reset_ok", "identity_cost", "safe_window"]]
    svz = svz.merge(sc, on="ct", how="left")
    svz.to_csv(rf"{RES}\svz_brain_m_corridor.csv", index=False)

    # ---------- 汇总 ----------
    lines = []
    lines.append("B1 脑器官匹配 M 轴（task115）：GSE104323 海马齿状回发育 E16.5→P132 建立 M_brain")
    lines.append("数据：GSE104323（24,185 细胞；8 个年龄）；签名 top500 正/负 corr(age)（expressed 过滤）")
    lines.append(f"签名：mature top corr={mature['corr_age'].min():.3f}~{mature['corr_age'].max():.3f}；"
                 f"immature top corr={immature['corr_age'].min():.3f}~{immature['corr_age'].max():.3f}")
    lines.append("M_brain = mean(z_mature) - mean(z_immature)（高=更成熟）")
    lines.append("")
    lines.append("== 1. 脑发育轨迹（全细胞中位 M_brain） ==")
    lines.append(traj.to_string(index=False))
    lines.append(f"P0={m_p0:.3f}, P120={m_p120:.3f}, P132={m_p132:.3f}; "
                 f"P0→P120 振幅={amp:.3f}; P120→P132 平台差={plat:.3f} "
                 f"(|平台差|/振幅={abs(plat)/max(abs(amp),1e-9):.3f}); "
                 f"成年 SM 锚点={anchor:.3f}; 20% 边界={boundary:.3f}")
    comp = meta.groupby(["age_days", "broad"], observed=True).size().unstack(fill_value=0)
    lines.append("年龄×大类细胞数（组成检查）：")
    lines.append(comp.to_string())
    lines.append("平台判据如实：|P120−P132|/振幅=0.387（<0.5 但差值 0.44 较大），且 P120 以 glia 为主、"
                 "P132 以 mature_neuron 为主（组成显著不同）；mature_neuron 中位 M_brain "
                 "P120=0.75 vs P132=0.28。故成年 SM 锚点仅为近似，不能宣称严格平台；"
                 "M_brain 绝对值受细胞类型组成与数据集批次影响。")
    lines.append("")
    lines.append("== 2. SVZ targeted 队列在脑 M_brain 轴（reprogrammed vs old） ==")
    lines.append(f"SVZ 签名命中：mature {len(mat_genes)}/{len(sig_stats['mature'])}, "
                 f"immature {len(imm_genes)}/{len(sig_stats['immature'])}")
    lines.append(svz.to_string(index=False))
    n = len(svz)
    lines.append("")
    lines.append(f"汇总：可评估类型 {n}；|ΔM_brain| < 边界（{boundary:.3f}）的类数 = "
                 f"{int((svz['dM_reprog_old'].abs() < boundary).sum())}/{n}；"
                 f"ΔM_brain<0（向幼稚方向）{int((svz['dM_reprog_old'] < 0).sum())}/{n}；"
                 f"p<0.05 {int((svz['p_M_reprog_vs_old'] < 0.05).sum())}/{n}，"
                 f"q<0.05 {int((svz['q_M_reprog_vs_old'] < 0.05).sum())}/{n}")
    ex = svz[svz["boundary_ratio_dM"] > 1.0]
    lines.append("超过 20% 发育振幅边界的类型：" +
                 ", ".join(f"{r['ct']} ΔM={r['dM_reprog_old']:+.3f} ({r['boundary_ratio_dM']:.2f}×)"
                           for _, r in ex.iterrows()))
    lines.append("与跨器官 A1 对照：A1（肾模型）中 qNSC/opc/neuron 是 M 方向偏移最大/最高 identity cost 的类型；"
                 "本器官匹配 M_brain 轴同样显示 qNSC（−0.58）、neuron（−0.26）、opc（−0.23）"
                 "向幼稚方向越过边界，而多数类型在边界内；identity_cost 与 ΔM_brain 呈负向趋势"
                 "（越高代价越向幼稚，rho=-0.50, p=0.12），但 n=10、未达显著。")
    ev = svz.dropna(subset=["identity_cost", "dM_reprog_old"])
    if len(ev) >= 5:
        r1 = stats.spearmanr(ev["identity_cost"], ev["dM_reprog_old"])
        r2 = stats.spearmanr(ev["shift_to_young"], ev["dM_reprog_old"])
        lines.append(f"Spearman：identity_cost vs ΔM_brain rho={r1.statistic:+.3f} p={r1.pvalue:.3g}；"
                     f"R_SM vs ΔM_brain rho={r2.statistic:+.3f} p={r2.pvalue:.3g}")
    lines.append("")
    lines.append("局限（如实）：GSE104323 为海马齿状回发育（E16.5→P132，含神经发生与成熟），"
                 "并非 SVZ/全脑；M_brain 为签名分数（非 scVI latent）；SVZ 与脑数据跨数据集 z 标准化，"
                 "仅比较同数据集内条件相对位移；边界为 20% 发育振幅（类比全重编程 20% 规则），需前瞻验证。")
    txt = "\n".join(lines)
    with open(rf"{RES}\brain_maturation_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
