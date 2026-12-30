# -*- coding: utf-8 -*-
"""P2 CpG 层独立验证：GSE156557 RRBS + GSE231658 皮肤 WGBS（bigWig MML）。

目的：检验部分重编程是否在启动子 CpG 层只回拨 A 轴启动子、保留 M/identity
启动子。两个队列均为独立于 GSE295416 的公共数据。
输入（已由 Kaggle kernel task129/task131 产出，随仓库保存）：
  results/cpg_rrbs_category_stats.csv
  results/cpg_rrbs_dmp_summary.csv
  results/cpg_rrbs_sample_scores.csv
  results/cpg_wgbs_bw_category_stats.csv
  results/cpg_wgbs_bw_dmp_summary.csv
  results/cpg_wgbs_bw_sample_scores.csv
输出：
  results/cpg_layer_category_stats.csv（合并）
  results/cpg_layer_partition_summary.txt
"""
from __future__ import annotations

import os
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"


def global_r(scores):
    out = {}
    for t, g in scores.groupby("tissue") if "tissue" in scores.columns else [("skin", scores)]:
        y = g[g["group"] == "young"]["global_age_score"].mean()
        o = g[g["group"] == "old"]["global_age_score"].mean()
        x = g[g["group"].isin(["oskm", "dox"])]["global_age_score"].mean()
        r = (o - x) / (o - y) if abs(o - y) > 1e-9 else np.nan
        out[t] = (y, o, x, r)
    return out


def main():
    rr_cat = pd.read_csv(rf"{RES}\cpg_rrbs_category_stats.csv")
    rr_cat.insert(0, "dataset", "GSE156557_RRBS")
    wg_cat = pd.read_csv(rf"{RES}\cpg_wgbs_bw_category_stats.csv")
    wg_cat.insert(0, "dataset", "GSE231658_WGBS")
    comb = pd.concat([rr_cat, wg_cat], ignore_index=True, sort=False)
    comb.to_csv(rf"{RES}\cpg_layer_category_stats.csv", index=False)

    rr_dmp = pd.read_csv(rf"{RES}\cpg_rrbs_dmp_summary.csv")
    wg_dmp = pd.read_csv(rf"{RES}\cpg_wgbs_bw_dmp_summary.csv")
    rr_s = pd.read_csv(rf"{RES}\cpg_rrbs_sample_scores.csv")
    wg_s = pd.read_csv(rf"{RES}\cpg_wgbs_bw_sample_scores.csv")

    lines = []
    lines.append("P2 CpG 层独立验证：GSE156557 RRBS + GSE231658 皮肤 WGBS（task132）")
    lines.append("=" * 78)
    lines.append("口径：启动子 = TSS ±2 kb（M1/mm10 GENCODE；A_up/A_dn=pan-organ core，")
    lines.append("M_imm/M_mat=m_axis_gene_corr top500，identity=各组织 canonical markers，")
    lines.append("background=随机 2500 个蛋白编码基因；CpG 与基因重叠的 120 个基因单独标 overlap。")
    lines.append("")
    lines.append("1) GSE156557（单周期 OSKM，胰腺/脾/肝；45 样本：每组每组织 5 只）")
    lines.append("- 启动子 CpG 覆盖过滤后：")
    lines.append(rr_dmp.to_string(index=False))
    lines.append("- 样本级全局启动子年龄轴（young≈0, old≈1）：")
    for t, (y, o, x, r) in global_r(rr_s).items():
        lines.append(f"  {t}: young={y:.3f} old={o:.3f} oskm={x:.3f} R={r:.3f}")
    lines.append("- 分类样本级结果（treat vs old，Welch 双侧）：")
    cols = ["tissue", "category", "n_cpg", "sample_old_minus_young",
            "sample_treat_minus_old", "sample_R", "p_sample_age", "p_sample_treat"]
    lines.append(rr_cat[cols].to_string(index=False))
    lines.append("- 判读：逐 CpG 年龄 DMP（q<0.05 且 |Δβ|≥0.1）在 3 个组织合计仅 1 个")
    lines.append("  （脾 A_up 1 个，胰腺 0、肝 0）；启动子区 RRBS 覆盖稀疏、效应量小。")
    lines.append("  样本级全局启动子年龄轴有部分回落（R≈0.4–0.5），但 A_up/A_dn 与")
    lines.append("  M_imm/M_mat/background 的 R 无一致 A 特异性；组织间方向也不一致")
    lines.append("  （胰腺 A_up 0.68 vs A_dn 0.11；脾 A_up 0.18 vs M_imm −0.14；肝多数 R>1 但")
    lines.append("  age gap 极小、p_treat 多不显著）。不支持 CpG 层 A 特异性分离。")
    lines.append("")
    lines.append("2) GSE231658（皮肤 WGBS bigWig MML；young 3m n=3 / old 22m n=4 /")
    lines.append("   old + 7 个月循环 4F 15→22m n=5；12 样本，3757 个启动子）")
    lines.append("- 启动子级年龄漂移（q<0.05 且 |Δ|≥0.03）：")
    lines.append(wg_dmp.to_string(index=False))
    lines.append("- 样本级全局启动子年龄轴：")
    for t, (y, o, x, r) in global_r(wg_s).items():
        lines.append(f"  {t}: young={y:.3f} old={o:.3f} dox={x:.3f} R={r:.3f}")
    lines.append("- 分类样本级结果（dox vs old，Welch 双侧）：")
    lines.append(wg_cat[["category", "n_promoter", "sample_old_minus_young",
                         "sample_treat_minus_old", "sample_R",
                         "p_sample_age", "p_sample_treat"]].to_string(index=False))
    lines.append("- 判读：全局启动子甲基化存在年龄差（old 相对 young 低甲基化，")
    lines.append("  mean_d_old −0.012 ~ −0.025），4F 处理使启动子甲基化整体回升")
    lines.append("  （R_global=0.581）；但回升并非 A 特异性：A_up R=0.64、A_dn R=0.49，")
    lines.append("  而 M_imm R=0.75、M_mat R=0.86、background R=0.72，M/identity 至少同样")
    lines.append("  甚至更强；p_treat 均未达到 0.05（A_up 0.114、M_imm 0.076、M_mat 0.065）。")
    lines.append("  启动子级无单点年龄漂移（0/3757），identity_skin 的 R=11.2 是 age gap≈0")
    lines.append("  的噪声放大，不能解读为强复位。")
    lines.append("")
    lines.append("总判读（如实）：两个独立 CpG 队列均只看到“全局启动子甲基化部分回升”，")
    lines.append("未看到 A 启动子优先于 M/identity 启动子的选择性回拨；因此仍不能宣称")
    lines.append("存在 CpG 层“A-可动 / M-冻结”安全子空间。GSE231658 为循环长期 4F、")
    lines.append("bigWig MML 启动子均值（非逐 CpG DMP），GSE156557 为 RRBS 稀疏覆盖；")
    lines.append("两者均为探索性，不能替代前瞻实验的 CpG 层验证。")
    with open(rf"{RES}\cpg_layer_partition_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
