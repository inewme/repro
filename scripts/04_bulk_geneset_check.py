"""模块2前置：bulk 水平验证 M/A 基因集低相关（计划·八·风险应对第2条）。

数据：TMS bulk RNA-seq（MACA，17器官 × 1-27月龄）。
方法：
  1. 每样本计算 marepro.SM_GENESETS（M轴功能集）与 AGING_GENESETS（A轴漂移集）
     的平均签名得分（log2 CPM 归一化后取集合均值）；
  2. 各组织内：a) 得分 vs 年龄的 Spearman 相关（方向验证）；
     b) M集得分 vs A集得分的配对相关（解耦验证：期望低/负相关）。
输出: results/bulk_geneset_check.csv + results/bulk_geneset_check_by_age.csv
"""
from __future__ import annotations

import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
from marepro import AGING_GENESETS, SM_GENESETS

COUNTS = r"D:\code\bioinformatics\repro\data\raw\TMS\MACA_bulk_counts.csv"
META = r"D:\code\bioinformatics\repro\data\raw\TMS\MACA_Bulk_metadata.csv"
OUT_MAIN = r"D:\code\bioinformatics\repro\results\bulk_geneset_check.csv"
OUT_AGE = r"D:\code\bioinformatics\repro\results\bulk_geneset_check_by_age.csv"

FOCUS_ORGANS = ["Brain", "Kidney"]


def load_bulk() -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(COUNTS, sep=None, engine="python", index_col=0)
    meta = pd.read_csv(META)
    # counts 列名形如 A1_384Bulk_Plate1_S1；元数据 Sample_Name = O14_384Bulk_Plate1
    # 用 plate + well 前缀做映射
    col2meta = {}
    meta_idx = {}
    for _, r in meta.iterrows():
        well = str(r["Well_384"]).strip()
        plate = str(int(float(r["Plate_number_384"]))) if pd.notna(r["Plate_number_384"]) else "?"
        meta_idx[(plate, well)] = r
    for c in df.columns:
        m = re.match(r"([A-P])(\d+)_384Bulk_Plate(\d+)", c)
        if not m:
            continue
        well = f"{m.group(1)}{int(m.group(2))}"
        plate = m.group(3)
        if (plate, well) in meta_idx:
            col2meta[c] = meta_idx[(plate, well)]
    return df, col2meta


def geneset_scores(expr: pd.DataFrame, genes: list[str]) -> pd.Series:
    valid = [g for g in genes if g in expr.columns]
    if not valid:
        return pd.Series(np.nan, index=expr.index)
    return expr[valid].mean(axis=1)


def main():
    df, col2meta = load_bulk()
    print(f"counts: {df.shape}, 匹配元数据样本 {len(col2meta)}")
    samples = sorted(col2meta)
    expr = df[samples].T  # samples × genes
    expr.index = [c for c in expr.index]

    # CPM + log2
    lib = expr.sum(axis=1)
    expr = np.log2(expr.div(lib, axis=0) * 1e6 + 1)

    obs = pd.DataFrame([col2meta[c] for c in samples], index=expr.index)
    obs["Age"] = obs["Age"].astype(float)
    print(f"组织×年龄:\n{obs.groupby(['Organ'])['Age'].count().head(20)}")

    sets = {**{f"M_{k}": v for k, v in SM_GENESETS.items()},
            **{f"A_{k}": v for k, v in AGING_GENESETS.items()}}
    scores = pd.DataFrame({k: geneset_scores(expr, v) for k, v in sets.items()})

    # ---- 按组织汇总 ----
    rows = []
    for organ, grp in scores.groupby(obs["Organ"]):
        ages = obs.loc[grp.index, "Age"]
        for s in scores.columns:
            rho, p = spearmanr(grp[s], ages)
            rows.append({"organ": organ, "geneset": s, "spearman_vs_age": rho,
                         "p": p, "n": len(grp)})
    by_organ = pd.DataFrame(rows)
    by_organ.to_csv(OUT_MAIN, index=False)

    # ---- M/A 集间相关（核心解耦验证）----
    m_cols = [c for c in scores.columns if c.startswith("M_")]
    a_cols = [c for c in scores.columns if c.startswith("A_")]
    decoupling = []
    for organ in (FOCUS_ORGANS + sorted(set(obs["Organ"]) - set(FOCUS_ORGANS))):
        mask = obs["Organ"] == organ
        if mask.sum() < 10:
            continue
        for mc in m_cols:
            for ac in a_cols:
                r, p = spearmanr(scores.loc[mask, mc], scores.loc[mask, ac])
                decoupling.append({"organ": organ, "m_set": mc, "a_set": ac,
                                   "spearman": r, "p": p})
    dec = pd.DataFrame(decoupling)
    dec.to_csv(OUT_AGE, index=False)

    # 摘要打印
    print("\n=== M/A 解耦（|rho| 按 M 集汇总，均值±范围）===")
    for organ in FOCUS_ORGANS:
        sub = dec[dec["organ"] == organ]
        if len(sub):
            print(f"{organ}: mean|r|={sub['spearman'].abs().mean():.3f} "
                  f"max|r|={sub['spearman'].abs().max():.3f} "
                  f"n_pairs={len(sub)}")

    print("\n=== 各基因集 vs 年龄（Brain/Kidney）===")
    sel = by_organ[by_organ["organ"].isin(FOCUS_ORGANS)]
    print(sel.pivot(index="geneset", columns="organ", values="spearman_vs_age")
          .round(3))


if __name__ == "__main__":
    main()
