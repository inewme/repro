"""补强⑬：A 轴的表观遗传基质——肝衰老转录-甲基化配对分析（脚本 44）。

【2026-12-09 bug 修正（task52 连锁发现）】原版两处 spearmanr 按位置
对齐（meth_score 行序=β文件乱序 vs a_axis 列序 M1..M18；耦合循环
expr 列序 vs pb 行序），产生 ρ=0.046"独立注册"与基因级耦合 null
两处伪影。本版改为索引对齐（reindex）；修正后主相关 ρ=0.831 p=2e-5
（与 task52 正式外部钟三角一致）。bug 链详见
results/preregistered_clock_bridge.md 执行记录 + 65b 脚本。
背景与定位：审稿人必然问"A 轴与表观时钟什么关系"。全基因组 WGBS / 大型
甲基化 array 在 8GB 机器上不可行（GSE286302 WGBS 6.3GB、GSE279437 betas
1.2GB），降级采用可得的配对设计：
  - GSE295416：肝 HorvathMammalMethylChip320 β 矩阵（36k 保守 CpG），
    同批 C57BL/6J 雄鼠 8 Young（6.18 月）vs 10 Old（19.76 月）
  - GSE295587：同一批 M1-M18 小鼠肝 RNA-seq（TPM 矩阵）——转录-甲基化
    直接配对
诚实口径：两组均为胰岛素钳夹后取材（设计内对照，但需注明）；哺乳动物芯片
只覆盖保守 CpG（非全基因组）；n=8v10 无法训练正式 clock，用描述性
methylation-age score（top age-hyper DMP 均值 β）并如实标注。

分析：
  1. CpG→基因注释：GPL32543 平台表（SYMBOL / mm10 坐标 / distanceToTSS），
     流式解析（143MB 文本）
  2. 年龄 DMP：每 CpG Welch t（Old vs Young）；高/低甲基化方向统计
  3. A 签名启动子层：MACA 肝签名（20 脚本口径 top200 up/dn）基因的
     启动子 CpG（|distToTSS|≤2000）Δβ vs 全基因启动子（MWU）
  4. 配对转录组：RNA 侧 A 轴（同 43 脚本口径）衰老效应验证；
     基因级耦合 = 表达 vs 启动子 β 跨 18 样本 Spearman（预期负相关），
     签名基因内分别报告
  5. methylation-age score（top 1000 hyper DMP 均值 β）× A 轴得分跨样本
     相关——"表观遗传漂移与转录 A 轴是否一致"

输出: results/methylation_pairing_gse295416.csv
      results/methylation_pairing_sample_scores.csv
      figures/fig_methylation_pairing.png
"""
from __future__ import annotations

import gzip
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
BETA = rf"{DIR}\data\raw\GSE295416_beta.txt.gz"
GPL = rf"{DIR}\data\raw\GPL32543_full.txt"
RNA = rf"{DIR}\data\raw\GSE295587_rna.csv.gz"
TSS_DIST = 2000
N_TOP_HYPER = 1000

YOUNG = ["M1", "M2", "M3", "M4", "M10", "M11", "M12", "M13"]
OLD = ["M5", "M6", "M7", "M8", "M9", "M14", "M15", "M16", "M17", "M18"]


def axis_score(Z: pd.DataFrame, genes: list[str]) -> pd.Series:
    cols = [g for g in genes if g in Z.index]
    return Z.loc[cols].mean(axis=0) if cols else pd.Series(np.nan, index=Z.columns)


def parse_gpl() -> pd.DataFrame:
    """流式解析 GPL32543 注释表 → DataFrame(ID, sym, dist_tss, chr, start)。"""
    rows = []
    in_table = False
    with open(GPL, encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not in_table:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            if p[0] == "ID":
                continue
            try:
                rows.append((p[0], p[2], int(p[18]), p[4],
                             int(p[5]) if p[5] not in ("", "NA") else -1))
            except (ValueError, IndexError):
                continue
    df = pd.DataFrame(rows, columns=["cpg", "sym", "dist_tss", "chr", "start"])
    print(f"GPL annotation: {df.shape[0]} CpGs, {df['sym'].nunique()} genes")
    return df


def main():
    # ---------------- 1. β 矩阵 + 注释 ----------------
    beta = pd.read_csv(BETA, index_col=0)
    print(f"beta matrix: {beta.shape[0]} samples x {beta.shape[1]} CpGs")
    ann = parse_gpl()
    ann = ann.drop_duplicates("cpg").set_index("cpg")
    common = [c for c in beta.columns if c in ann.index]
    beta = beta[common]
    ann = ann.loc[common]
    print(f"annotated CpGs: {len(common)}")

    grp = pd.Series(["Old" if m in OLD else "Young" for m in beta.index],
                    index=beta.index)
    print(f"groups: {grp.value_counts().to_dict()}")

    # ---------------- 2. 年龄 DMP ----------------
    yt = stats.ttest_ind(beta[grp == "Old"].values.T,
                         beta[grp == "Young"].values.T, axis=1,
                         equal_var=False)
    dmp = pd.DataFrame({"cpg": common, "delta_beta": beta[grp == "Old"].mean()
                        .values - beta[grp == "Young"].mean().values,
                        "t": yt.statistic, "p": yt.pvalue}, index=common)
    dmp["sym"] = ann["sym"].values
    dmp["dist_tss"] = ann["dist_tss"].values
    # BH FDR（p 升序下反向 cummin）
    n = len(dmp)
    p_sorted = dmp["p"].sort_values()
    q = (p_sorted * n / np.arange(1, n + 1)).clip(upper=1)
    dmp["bh_q"] = q.iloc[::-1].cummin().iloc[::-1].reindex(dmp.index)
    n_sig = (dmp["bh_q"] < 0.05).sum()
    n_hyper = ((dmp["bh_q"] < 0.05) & (dmp["delta_beta"] > 0)).sum()
    n_hypo = ((dmp["bh_q"] < 0.05) & (dmp["delta_beta"] < 0)).sum()
    print(f"age-DMPs (BH<0.05): {n_sig} (hyper {n_hyper} / hypo {n_hypo})")

    # ---------------- 3. A 签名启动子 Δβ ----------------
    sig = pd.read_csv(rf"{RES}\maca_tissue_aging_signatures.csv")
    sig_liv = sig[sig["organ"] == "liver"]
    up_genes = set(sig_liv[sig_liv["direction"] == "up"]["gene"])
    dn_genes = set(sig_liv[sig_liv["direction"] == "down"]["gene"])

    prom = ann[ann["dist_tss"].abs() <= TSS_DIST]
    print(f"promoter CpGs (|dToTSS|<={TSS_DIST}): {len(prom)} "
          f"({prom['sym'].nunique()} genes)")
    # 每基因启动子 Δβ（多 CpG 取均值）
    dmp_prom = dmp.loc[[c for c in prom.index if c in dmp.index]]
    g_delta = dmp_prom.groupby("sym")["delta_beta"].mean()
    g_delta.index.name = "gene"
    prom_syms = set(g_delta.index)

    rows = []
    all_prom_delta = g_delta.values
    for tag, gset in [("sig_up", up_genes), ("sig_dn", dn_genes)]:
        sub = g_delta[[g for g in g_delta.index if g in gset]]
        if len(sub) < 5:
            rows.append({"test": f"promoter_dBeta_{tag}", "n_genes": len(sub),
                         "mean": np.nan, "mwu_u": np.nan, "p": np.nan})
            continue
        u, p = stats.mannwhitneyu(sub.values, all_prom_delta,
                                  alternative="two-sided")
        rows.append({"test": f"promoter_dBeta_{tag}", "n_genes": len(sub),
                     "mean_delta_beta": float(sub.mean()),
                     "background_mean": float(np.mean(all_prom_delta)),
                     "mwu_u": float(u), "p": float(p)})
        print(f"  {tag}: n={len(sub)} mean dβ={sub.mean():.4f} vs bg "
              f"{np.mean(all_prom_delta):.4f} p={p:.3g}")

    # ---------------- 4. 配对 RNA：A 轴 + 耦合 ----------------
    rna = pd.read_csv(RNA, index_col=0)
    rna = rna.set_index("gene_short_name")
    expr = rna[[c for c in rna.columns if c in
                [f"M{i}" for i in range(1, 19)]]].astype(float)
    expr = expr.groupby(level=0).mean()
    print(f"RNA matrix: {expr.shape}")
    Zr = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1, ddof=1), axis=0)
    grp_r = pd.Series(["Old" if m in OLD else "Young" for m in expr.columns],
                      index=expr.columns)
    a_up = sig_liv[sig_liv["direction"] == "up"]["gene"].tolist()
    a_dn = sig_liv[sig_liv["direction"] == "down"]["gene"].tolist()
    a_axis = axis_score(Zr, a_up) - axis_score(Zr, a_dn)
    mhc2 = [g for g in ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-DMa",
                        "H2-DMb1", "H2-DMb2", "H2-Ea", "Tap1", "Tap2",
                        "Cd74", "Ciita", "B2m"] if g in Zr.index]
    cand = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")["gene"].tolist()
    sample_scores = pd.DataFrame({
        "A_axis": a_axis,
        "MHC2_axis": axis_score(Zr, mhc2),
        "candidate_axis": axis_score(Zr, cand),
        "group": grp_r})
    t_a, p_a = stats.ttest_ind(a_axis[grp_r == "Old"], a_axis[grp_r == "Young"],
                               equal_var=False)
    rows.append({"test": "RNA_A_axis_aging", "n_genes": len(a_up) + len(a_dn),
                 "mean_delta_beta": float(a_axis[grp_r == "Old"].mean()
                                          - a_axis[grp_r == "Young"].mean()),
                 "welch_t": float(t_a), "p": float(p_a)})
    print(f"  RNA A-axis aging Δ={rows[-1]['mean_delta_beta']:.3f} p={p_a:.3g}")

    # 基因级耦合：表达 vs 启动子 β（跨 18 样本 Spearman）
    common_genes = [g for g in prom_syms if g in expr.index]
    print(f"paired genes (promoter CpGs + expression): {len(common_genes)}")
    rhos = []
    rho_by_set = {"sig_up": [], "sig_dn": [], "other": []}
    beta_by_gene = dmp_prom.groupby("sym")
    for g in common_genes:
        cpgs = [c for c in prom.index[prom["sym"] == g] if c in beta.columns]
        pb = beta[cpgs].mean(axis=1).reindex(expr.columns)   # ★ 索引对齐
        r, p = stats.spearmanr(expr.loc[g], pb)
        if np.isnan(r):
            continue
        rhos.append(r)
        key = "sig_up" if g in up_genes else "sig_dn" if g in dn_genes else "other"
        rho_by_set[key].append(r)
    rhos = np.array(rhos)
    w, p_w = stats.wilcoxon(rhos)
    rows.append({"test": "expr_vs_promoterBeta_all", "n_genes": len(rhos),
                 "median_rho": float(np.median(rhos)),
                 "frac_negative": float((rhos < 0).mean()), "p": float(p_w)})
    print(f"  coupling all: median rho={np.median(rhos):.3f} "
          f"neg_frac={(rhos < 0).mean():.2f} wilcoxon p={p_w:.3g}")
    for tag, rs in rho_by_set.items():
        if len(rs) >= 5:
            rs = np.array(rs)
            w2, p2 = stats.wilcoxon(rs)
            rows.append({"test": f"expr_vs_promoterBeta_{tag}",
                         "n_genes": len(rs), "median_rho": float(np.median(rs)),
                         "frac_negative": float((rs < 0).mean()),
                         "p": float(p2)})
            print(f"  coupling {tag}: n={len(rs)} median rho={np.median(rs):.3f} p={p2:.3g}")

    # ---------------- 5. methylation-age score × A 轴 ----------------
    top_hyper = dmp.sort_values("t", ascending=False).head(N_TOP_HYPER).index
    meth_score = beta.loc[:, [c for c in top_hyper if c in beta.columns]].mean(axis=1)
    meth_score = meth_score.reindex(a_axis.index)          # ★ 索引对齐
    meth_score.name = "meth_age_score"
    rho_ma, p_ma = stats.spearmanr(meth_score, a_axis)
    auc = (meth_score[grp == "Old"].values[:, None]
           > meth_score[grp == "Young"].values[None, :]).mean()
    rows.append({"test": "methAgeScore_vs_Aaxis", "n_genes": N_TOP_HYPER,
                 "spearman_rho": float(rho_ma), "p": float(p_ma),
                 "auc_old_vs_young": float(auc)})
    print(f"  methAgeScore vs A axis: rho={rho_ma:.3f} p={p_ma:.3g}; "
          f"old>young prob={auc:.2f}")
    # meth score 自身分类精度
    t_m, p_m = stats.ttest_ind(meth_score[grp == "Old"], meth_score[grp == "Young"],
                               equal_var=False)
    rows.append({"test": "methAgeScore_aging", "n_genes": N_TOP_HYPER,
                 "welch_t": float(t_m), "p": float(p_m)})
    sample_scores["meth_age_score"] = meth_score
    sample_scores.to_csv(rf"{RES}\methylation_pairing_sample_scores.csv")

    pd.DataFrame(rows).to_csv(rf"{RES}\methylation_pairing_gse295416.csv",
                              index=False)

    # ---------------- 图 ----------------
    fig, axes_ = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ax = axes_[0]
    db = dmp["delta_beta"].values
    ax.hist(db, bins=80, color="#4c78a8")
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_xlabel("Δβ old−young (all CpGs)")
    ax.set_title(f"Age DMPs: BH<0.05 {n_sig} "
                 f"(hyper {n_hyper} / hypo {n_hypo})")
    ax = axes_[1]
    for i, g in enumerate(["Young", "Old"]):
        v = sample_scores[sample_scores["group"] == g]["A_axis"].values
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.07, 0.07, len(v)),
                   v, s=45, alpha=0.85, color="#3b7bb8" if g == "Young" else "#c0392b")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Young (6mo)", "Old (20mo)"])
    ax.set_title(f"RNA A axis (paired cohort, p={p_a:.2g})")
    ax = axes_[2]
    colors = {"Young": "#3b7bb8", "Old": "#c0392b"}
    for g in ["Young", "Old"]:
        m = sample_scores["group"] == g
        ax.scatter(sample_scores[m]["meth_age_score"], sample_scores[m]["A_axis"],
                   s=55, color=colors[g], label=g)
    ax.set_xlabel("methylation-age score (top hyper-DMP mean β)")
    ax.set_ylabel("A axis (RNA)")
    ax.set_title(f"coupling rho={rho_ma:.2f} (p={p_ma:.2g})")
    ax.legend(fontsize=8)
    fig.suptitle("Liver aging: transcriptome-methylome pairing (GSE295416+295587, same 18 mice)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_methylation_pairing.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
