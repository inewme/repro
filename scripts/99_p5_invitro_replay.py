# -*- coding: utf-8 -*-
"""P5 体外体系 A/M 回放（task134）：GSE246954 化学 2c/7c bulk +
GSE176206 SOKM scRNA（脂肪/MSC）。

读取 Kaggle task134 输出（随仓库保存）：
  results/gse246954_scores.csv, results/gse246954_summary.csv
  results/gse176206_cell_scores.csv.gz
输出：
  results/gse176206_group_summary_full.csv
  results/p5_invitro_am_summary.txt
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"


def main():
    lines = []
    lines.append("P5 体外体系 A/M 回放（GSE246954 化学 2c/7c；GSE176206 SOKM 脂肪/MSC）")
    lines.append("=" * 78)
    lines.append("口径：A_pan/A_kid 为 pan-organ core / kidney A500 签名；Mmat=mean(z_mature)-mean(z_immature)（高=更成熟），Mimm=mean(z_immature)（高=更幼稚）。")
    lines.append("均为体外/非体内同组织体系，只作探索性回放，不构成 P23 验证。")
    lines.append("")

    # GSE246954
    if os.path.exists(rf"{RES}\gse246954_summary.csv"):
        s = pd.read_csv(rf"{RES}\gse246954_summary.csv")
        lines.append("1) GSE246954（bulk RNA；4mo/20mo × untreated/2c/7c，n=4/组）")
        lines.append(s.to_string(index=False))
        lines.append("判读：见逐行；若 A_pan/A_kid 在 20mo 相对 4mo 老向且 2c/7c 处理后年轻向，")
        lines.append("同时 Mmat 不向幼稚方向移动，才与 A-only 走廊方向一致；否则仅记录。")
        lines.append("")
    else:
        lines.append("1) GSE246954：summary 未生成（见 task135 日志）。")
        lines.append("")

    # GSE176206
    cell_p = rf"{RES}\gse176206_cell_scores.csv.gz"
    if os.path.exists(cell_p):
        c = pd.read_csv(cell_p, low_memory=False)
        lines.append(f"2) GSE176206（scRNA；{len(c)} 细胞；数据集：{sorted(c['dataset'].unique())}）")
        # concise condition column: msc uses sample_treatment; adipo uses age_treatment (Tg+ vs Tg-)
        rows = []
        for ds, g in c.groupby("dataset"):
            if "msc" in ds:
                g = g.copy()
                g["condition"] = g["sample_treatment"].astype(str)
                # msc NegCtrl/Tg+/Dox+ is also encoded in treatment; keep sample_treatment
                g["age2"] = g["age"].astype(str)
            else:
                g = g.copy()
                g["condition"] = g["age_treatment"].astype(str).str.replace(" ", "_")
                g["age2"] = g["age"].astype(str)
            for (age, cond), gg in g.groupby(["age2", "condition"], observed=True, dropna=False):
                rec = {"dataset": ds, "age": age, "condition": cond, "n": len(gg)}
                for col in ["A_pan", "A_kid", "Mmat", "Mimm"]:
                    rec[f"{col}_mean"] = round(float(gg[col].mean()), 4)
                rows.append(rec)
        gs = pd.DataFrame(rows)
        gs.to_csv(rf"{RES}\gse176206_group_summary_full.csv", index=False)
        lines.append(gs.to_string(index=False))
        lines.append("")
        lines.append("判读：")
        lines.append("- 脂肪（adipo）：condition = Aged/Young × Tg+/Tg-（Tg+ 为 SOKM 转基因诱导）；")
        lines.append("- MSC：condition = Tg_Dox（SOKM 诱导）/ NegCtrl；另见 Tg+/Dox-、Tg-/Dox+ 对照。")
        # key contrasts
        for ds in sorted(c["dataset"].unique()):
            g = gs[gs["dataset"] == ds]
            lines.append(f"  [{ds}]")
            if "msc" in ds:
                a_ctrl = g[(g["age"] == "Aged") & (g["condition"] == "NegCtrl")]
                a_trt = g[(g["age"] == "Aged") & (g["condition"] == "Tg_Dox")]
                y_ctrl = g[(g["age"] == "Young") & (g["condition"] == "NegCtrl")]
                y_trt = g[(g["age"] == "Young") & (g["condition"] == "Tg_Dox")]
                pairs = [("Aged_ctrl", a_ctrl), ("Aged_SOKM", a_trt), ("Young_ctrl", y_ctrl), ("Young_SOKM", y_trt)]
            else:
                a_ctrl = g[(g["age"] == "Aged") & (g["condition"].str.contains("Tg-", na=False))]
                a_trt = g[(g["age"] == "Aged") & (g["condition"].str.contains("Tg\\+", na=False))]
                y_ctrl = g[(g["age"] == "Young") & (g["condition"].str.contains("Tg-", na=False))]
                y_trt = g[(g["age"] == "Young") & (g["condition"].str.contains("Tg\\+", na=False))]
                pairs = [("Aged_ctrl", a_ctrl), ("Aged_Tg+", a_trt), ("Young_ctrl", y_ctrl), ("Young_Tg+", y_trt)]
            for name, sub in pairs:
                if len(sub):
                    r = sub.iloc[0]
                    lines.append(f"    {name}: n={int(r['n'])}, A_pan={r['A_pan_mean']:.3f}, "
                                 f"A_kid={r['A_kid_mean']:.3f}, Mmat={r['Mmat_mean']:.3f}, Mimm={r['Mimm_mean']:.3f}")
            if len(a_ctrl) and len(a_trt):
                r0, r1 = a_ctrl.iloc[0], a_trt.iloc[0]
                lines.append("    Δ(Aged_SOKM − Aged_ctrl): "
                             f"A_pan={r1['A_pan_mean']-r0['A_pan_mean']:+.3f}, "
                             f"A_kid={r1['A_kid_mean']-r0['A_kid_mean']:+.3f}, "
                             f"Mmat={r1['Mmat_mean']-r0['Mmat_mean']:+.3f}, "
                             f"Mimm={r1['Mimm_mean']-r0['Mimm_mean']:+.3f}")
            if len(y_ctrl) and len(a_ctrl):
                r0, r1 = a_ctrl.iloc[0], y_ctrl.iloc[0]
                lines.append("    Δ(Aged_ctrl − Young_ctrl): "
                             f"A_pan={r0['A_pan_mean']-r1['A_pan_mean']:+.3f}, "
                             f"A_kid={r0['A_kid_mean']-r1['A_kid_mean']:+.3f}, "
                             f"Mmat={r0['Mmat_mean']-r1['Mmat_mean']:+.3f}, "
                             f"Mimm={r0['Mimm_mean']-r1['Mimm_mean']:+.3f}")
        lines.append("")
        lines.append("判读：仅作探索性体外回放；GSE176206 为 Tg+ 诱导的 SOKM 体系，")
        lines.append("不同 dataset 条件编码不同（adipo 为 Tg+ vs Tg-；MSC 为 Tg_Dox vs NegCtrl），")
        lines.append("且未做逐鼠/批次检验，不能当作 P23 体内验证。")
    else:
        lines.append("2) GSE176206：cell scores 未找到。")
    txt = "\n".join(lines)
    with open(rf"{RES}\p5_invitro_am_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
