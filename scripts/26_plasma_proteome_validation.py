"""模块5-⑤：血浆蛋白组学 IFN/MHC-II 轴跨模态验证（Oh et al. 2023 Nature）。

数据：Oh 2023 Nature 41586-023-06802-1 补充材料 MOESM5（data/raw/Oh2023_MOESM5.xlsx）
  - ST25：4980 SomaScan v4 蛋白 × 年龄线性模型（Age_beta / Age_pval / Age_qval，
    5 队列合并：Stanford-ADRC / SAMS / Knight-ADRC / Covance / LonGenity）
  - ST3：Somamer → EntrezGeneSymbol 映射
验证逻辑（与鼠 scRNA / 人 IMR90 转录组对比的跨模态、跨物种闭环）：
  - IFN 轴、MHC-II/抗原呈递轴、候选靶点同源轴的血浆蛋白水平是否随年龄上行
  - 模块级检验：逐蛋白单侧 Stouffer（上行方向）+ beta>0 比例 + 相对全蛋白背景的富集
  - 诚实报告：模块内蛋白检出数（SomaScan 覆盖有限）、每个蛋白的 q 值
输出: results/plasma_proteome_aging_axis.csv（模块内逐蛋白）
      results/plasma_proteome_axis_summary.csv（模块级汇总）
      figures/fig_plasma_proteome_axis.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import norm

XLSX = r"D:\code\bioinformatics\repro\data\raw\Oh2023_MOESM5.xlsx"
RES = r"D:\code\bioinformatics\repro\results"
FIG = r"D:\code\bioinformatics\repro\figures"

# 人源模块（蛋白层；鼠候选靶点取人同源）
IFN_AXIS = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2",
            "OAS3", "OASL", "CXCL10", "IFI27", "IFI44", "IFI44L", "IFITM1",
            "IFITM3", "RSAD2", "SIGLEC1", "IRF7", "IFI6", "XAF1", "USP18"]
MHC2_AXIS = ["HLA-DRA", "HLA-DRB1", "HLA-DRB3", "HLA-DRB4", "HLA-DRB5",
             "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1",
             "CD74", "B2M", "TAP1", "TAP2", "HLA-A", "HLA-B", "HLA-C",
             "HLA-E", "CTSB", "CTSL"]
TARGET_HOMOLOGS = ["LGALS3", "GCH1", "RGS1", "TSPAN33", "TAP1", "LTB"]
MODULES = {"IFN_axis": IFN_AXIS, "MHC2_axis": MHC2_AXIS,
           "target_homologs": TARGET_HOMOLOGS}


def load_stats():
    wb = openpyxl.load_workbook(XLSX, read_only=True)
    rows = []
    for r in wb["ST25"].iter_rows(values_only=True):
        rows.append(r)
    hdr = rows[0]
    st25 = pd.DataFrame(rows[1:], columns=hdr)
    rows3 = []
    for r in wb["ST3"].iter_rows(values_only=True):
        rows3.append(r)
    st3 = pd.DataFrame(rows3[1:], columns=rows3[0])
    wb.close()
    st25["Age_beta"] = pd.to_numeric(st25["Age_beta"], errors="coerce")
    st25["Age_pval"] = pd.to_numeric(st25["Age_pval"], errors="coerce")
    st25["Age_qval"] = pd.to_numeric(st25["Age_qval"], errors="coerce")
    m = st25.merge(st3[["Somamer", "EntrezGeneSymbol", "TargetFullName"]],
                   on="Somamer", how="left")
    return m


def module_summary(m, genes, name):
    g = m[m["EntrezGeneSymbol"].isin(genes)].copy()
    g = g.dropna(subset=["Age_pval"]).drop_duplicates(subset=["Somamer"])
    n_all = len(g)
    # 同基因多 Somamer：取 |beta| 最大者作为该基因代表
    g["absbeta"] = g["Age_beta"].abs()
    rep = g.sort_values("absbeta", ascending=False).drop_duplicates(
        subset=["EntrezGeneSymbol"])
    p = np.clip(rep["Age_pval"].astype(float).values, 1e-300, 1.0)
    s = np.where(rep["Age_beta"].values > 0, 1.0, -1.0)
    z = norm.isf(np.clip(p / 2.0, 1e-16, 1 - 1e-16)) * s
    zz = float(z.sum() / np.sqrt(len(z))) if len(z) else np.nan
    frac_up = float((rep["Age_beta"].values > 0).mean()) if len(z) else np.nan
    mean_beta = float(rep["Age_beta"].mean()) if len(z) else np.nan
    sig_q = int((rep["Age_qval"] < 0.05).sum())
    return {
        "module": name, "n_proteins_detected": int(n_all),
        "n_genes_represented": int(rep["EntrezGeneSymbol"].nunique()),
        "genes": ";".join(sorted(rep["EntrezGeneSymbol"].dropna().unique())),
        "frac_beta_up": round(frac_up, 3),
        "mean_age_beta": mean_beta,
        "stouffer_z_up": round(zz, 3),
        "p_stouffer_up": float(norm.sf(zz)) if len(z) else np.nan,
        "n_q_lt_0.05": sig_q,
    }, g


def main():
    m = load_stats()
    print(f"总蛋白: {m['Somamer'].nunique()}（有年龄统计 "
          f"{m['Age_pval'].notna().sum()}）")

    # 背景分布（富集参照）
    bg = m.dropna(subset=["Age_pval"]).drop_duplicates(subset=["Somamer"])
    bg_beta = bg.groupby("EntrezGeneSymbol")["Age_beta"].apply(
        lambda s: s.loc[s.abs().idxmax()])
    print(f"背景基因数（代表性 beta）: {len(bg_beta)}, "
          f"上行比例 {float((bg_beta > 0).mean()):.3f}")

    out_rows, per_protein_rows = [], []
    for name, genes in MODULES.items():
        summ, g = module_summary(m, genes, name)
        out_rows.append(summ)
        # 相对背景富集：mean beta 的背景 z
        others = bg_beta[~bg_beta.index.isin(genes)]
        mu, sd = float(others.mean()), float(others.std())
        enrich_z = (summ["mean_age_beta"] - mu) / sd
        summ["enrichment_z_vs_background"] = round(float(enrich_z), 3)
        out_rows[-1] = summ
        g["module"] = name
        per_protein_rows.append(g)
        print(f"\n=== {name} ===")
        print(f"检出 {summ['n_proteins_detected']} Somamer / "
              f"{summ['n_genes_represented']} 基因 | 上行比例 "
              f"{summ['frac_beta_up']} | Stouffer z={summ['stouffer_z_up']} "
              f"p={summ['p_stouffer_up']:.3g} | q<0.05: {summ['n_q_lt_0.05']} "
              f"| 富集 z={summ['enrichment_z_vs_background']}")

    ds = pd.DataFrame(out_rows)
    ds.to_csv(rf"{RES}\plasma_proteome_axis_summary.csv", index=False)
    dp = pd.concat(per_protein_rows, ignore_index=True)
    dp = dp.sort_values(["module", "Age_pval"])
    dp.to_csv(rf"{RES}\plasma_proteome_aging_axis.csv",
              columns=["module", "EntrezGeneSymbol", "TargetFullName",
                       "Age_beta", "Age_pval", "Age_qval"], index=False)
    print("\n=== 模块级汇总 ===")
    print(ds[["module", "n_genes_represented", "frac_beta_up", "mean_age_beta",
              "stouffer_z_up", "p_stouffer_up", "n_q_lt_0.05",
              "enrichment_z_vs_background"]].to_string(index=False))

    # 图：模块内逐蛋白 beta（条形，标 q 显著）+ 模块 Stouffer 标注
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, len(MODULES) + 1,
                             figsize=(2.1 * (len(MODULES) + 1), 5.5),
                             gridspec_kw={"width_ratios":
                                          [3] * len(MODULES) + [1]})
    for ax, name in zip(axes, MODULES):
        g = dp[dp["module"] == name].copy()
        g["absbeta"] = g["Age_beta"].abs()
        rep = g.sort_values("absbeta", ascending=False).drop_duplicates(
            subset=["EntrezGeneSymbol"]).sort_values("Age_beta")
        colors = ["#c44e52" if b > 0 else "#4c78a8" for b in rep["Age_beta"]]
        ax.barh(np.arange(len(rep)), rep["Age_beta"], color=colors)
        for i, (b, q) in enumerate(zip(rep["Age_beta"], rep["Age_qval"])):
            if q < 0.05:
                ax.text(b + (0.00002 if b > 0 else -0.00002), i, "*",
                        va="center", ha="left" if b > 0 else "right",
                        fontsize=8)
        ax.set_yticks(np.arange(len(rep)))
        ax.set_yticklabels(rep["EntrezGeneSymbol"], fontsize=7)
        ax.axvline(0, c="k", lw=0.8)
        ax.set_title(name, fontsize=9)
    # 背景分布
    ax = axes[-1]
    ax.hist(bg_beta.values, bins=60, color="#cccccc")
    for name, color in zip(MODULES, ["#c44e52", "#dd8452", "#55a868"]):
        mb = ds.loc[ds["module"] == name, "mean_age_beta"].iloc[0]
        ax.axvline(mb, c=color, lw=1.5)
    ax.set_yticks([])
    ax.set_xlabel("Age beta (RFU/year)")
    ax.set_title("background\n(vertical = modules)", fontsize=8)
    fig.suptitle(
        "Human plasma proteome (SomaScan v4, n=5,676, Oh 2023): "
        "axis modules vs age", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(rf"{FIG}\fig_plasma_proteome_axis.png")
    plt.close(fig)
    print("已存 results/plasma_proteome_*.csv + figures/fig_plasma_proteome_axis.png")


if __name__ == "__main__":
    main()
