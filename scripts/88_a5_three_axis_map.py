# -*- coding: utf-8 -*-
"""A5 三轴干预地图（task114）：把 ΔM / M-escape 并入跨干预定量图，
检验"安全走廊（A 复位大、ΔM 小、identity cost 低）"与"越界区
（ΔM/escape 大、identity break）"是否分离。

输入（全部冻结，不重跑投影）：
  - results/crossintervention_quant_map_singlecell.csv（SVZ/4F/Perturb-seq）
  - results/svz_corridor.csv（task107：肾参照 z ΔM/Δescape/边界比/R_SM）
  - results/hishida_4f_liver_mcoord.csv（task108：ΔM/Δescape/边界比）
  - results/dose_time_dualaxis_map.csv（task113：bulk 双签名，若已生成）
  - results/crossintervention_quant_map.csv（bulk/population A 阶梯）
边界：统一 M-escape 边界 = 0.432 肾参照 z（20% 全重编程，task107 冻结）。
输出：results/three_axis_intervention_map.csv
      results/three_axis_bulk_map.csv
      results/three_axis_summary.txt
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
BOUNDARY = 0.432


def single_cell_map():
    base = pd.read_csv(rf"{RES}\crossintervention_quant_map_singlecell.csv")
    svz = pd.read_csv(rf"{RES}\svz_corridor.csv")
    his = pd.read_csv(rf"{RES}\hishida_4f_liver_mcoord.csv")
    rows = []
    # --- SVZ ---
    for _, r in svz.iterrows():
        rows.append({
            "intervention": "OSKM_pulse_SVZ", "unit": r["ct"],
            "dataset": "GSE224438 targeted SVZ (Xu 2024)",
            "A_shift_SD": np.nan, "R_SM": r["shift_to_young"],
            "identity_cost": r["identity_cost"],
            "judgment": np.nan,
            "delta_M": r["dM_reprog_old"],
            "delta_escape": r["dE_reprog_old"],
            "M_boundary_ratio": r["boundary_ratio_absdM"],
            "E_boundary_ratio": r["boundary_ratio_absdE"],
            "M_source": "svz_corridor_v1",
        })
    # 回填 crossintervention 的 A_shift_SD / judgment（按 ct）
    svz_map = base[base["intervention"] == "OSKM_pulse_SVZ"].set_index("unit")
    for rec in rows:
        if rec["intervention"] == "OSKM_pulse_SVZ":
            if rec["unit"] in svz_map.index:
                rec["A_shift_SD"] = float(svz_map.loc[rec["unit"], "A_shift_SD"])
                rec["judgment"] = svz_map.loc[rec["unit"], "judgment"]
            else:
                rec["A_shift_SD"] = np.nan
                rec["judgment"] = "not_in_framework_map"
    # --- Hishida 4F ---
    for _, r in his.iterrows():
        rows.append({
            "intervention": "4F_sustained_liver", "unit": r["ct"],
            "dataset": "GSE144600 liver (4F +Dox)",
            "A_shift_SD": r["A_axis_shift_SD"], "R_SM": np.nan,
            "identity_cost": r["identity_cost"],
            "judgment": r["frame_judgement"],
            "delta_M": r["delta_M_coord"],
            "delta_escape": r["delta_escape"],
            "M_boundary_ratio": round(abs(r["delta_M_coord"]) / BOUNDARY, 3),
            "E_boundary_ratio": round(r["delta_escape"] / BOUNDARY, 3),
            "M_source": "hishida_liver_corridor",
        })
    # --- Perturb-seq（无 M 投影，保留占位）---
    tf = base[base["intervention"] == "TF_perturbseq_fibroblast"]
    for _, r in tf.iterrows():
        rows.append({
            "intervention": "TF_perturbseq_fibroblast", "unit": r["unit"],
            "dataset": r["dataset"], "A_shift_SD": r["A_shift_SD"],
            "R_SM": np.nan, "identity_cost": r["identity_cost"],
            "judgment": r["judgment"], "delta_M": np.nan,
            "delta_escape": np.nan, "M_boundary_ratio": np.nan,
            "E_boundary_ratio": np.nan, "M_source": "not_available",
        })
    out = pd.DataFrame(rows)
    # 方向分类
    def call(r):
        if not np.isfinite(r["delta_M"]):
            return "M_unavailable"
        a_reset = (np.isfinite(r["R_SM"]) and r["R_SM"] >= 0.5) or \
                  (np.isfinite(r["A_shift_SD"]) and r["A_shift_SD"] < 0)
        m_esc = r["E_boundary_ratio"] > 1.0
        if a_reset and not m_esc:
            return "corridor_A_reset_M_within"
        if a_reset and m_esc:
            return "A_reset_but_M_escape"
        if (not a_reset) and m_esc:
            return "escape_no_A_reset"
        return "no_reset_M_within"
    out["three_axis_call"] = out.apply(call, axis=1)
    out.to_csv(rf"{RES}\three_axis_intervention_map.csv", index=False)
    return out


def bulk_map():
    p = rf"{RES}\dose_time_dualaxis_map.csv"
    if not os.path.exists(p):
        print("dose_time_dualaxis_map.csv 不存在，跳过 bulk 三轴层")
        return None
    d = pd.read_csv(p)
    d = d[d["contrast"] != "old_non-young3m"]
    rows = []
    keys = ["study", "system", "modality", "dose_duration", "tier", "contrast"]
    for k, g in d.groupby(keys, dropna=False):
        a = g[g["endpoint"] == "A_pan"]
        m = g[g["endpoint"] == "Mmat"]
        if len(a) == 0 or len(m) == 0:
            continue
        a = a.iloc[0]
        m = m.iloc[0]
        rows.append({
            "study": k[0], "system": k[1], "modality": k[2],
            "dose_duration": k[3], "tier": k[4], "contrast": k[5],
            "n": int(a["n_treat"]),
            "delta_A": a["delta"], "p_A_one_sided": a["p_one_sided"],
            "R_SM_A": a["R_SM"],
            "delta_Mmat": m["delta"], "p_Mmat_two_sided": m["p_two_sided"],
            "A_youngward": bool(a["delta"] < 0),
            "M_escape_dir": bool(m["delta"] < 0),
            "identity_cost": a.get("identity_cost", np.nan),
        })
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\three_axis_bulk_map.csv", index=False)
    return out


def main():
    sc = single_cell_map()
    bk = bulk_map()
    lines = []
    lines.append("A5 三轴干预地图（task114）：(A 复位, ΔM/M-escape, identity cost)")
    lines.append(f"统一 M-escape 边界 = {BOUNDARY} 肾参照 z（20% 全重编程，task107 冻结）")
    lines.append("")
    lines.append("== 1. 单细胞层（有 M 投影：SVZ 12 类 + Hishida 4 类） ==")
    ev = sc[sc["M_source"] != "not_available"].copy()
    lines.append(ev[["intervention", "unit", "A_shift_SD", "R_SM", "identity_cost",
                     "delta_M", "delta_escape", "M_boundary_ratio",
                     "E_boundary_ratio", "three_axis_call"]].to_string(index=False))
    lines.append("")
    lines.append("三轴分类计数：")
    lines.append(sc[sc["M_source"] != "not_available"]["three_axis_call"]
                 .value_counts().to_string())
    lines.append("")
    lines.append("相关检验（Spearman，描述性）：")
    for name, sub in [("SVZ only", ev[ev["intervention"] == "OSKM_pulse_SVZ"]),
                      ("SVZ+4F combined", ev)]:
        for x, y in [("identity_cost", "delta_escape"),
                     ("identity_cost", "delta_M"),
                     ("A_shift_SD", "delta_escape"),
                     ("R_SM", "delta_escape")]:
            s = sub.dropna(subset=[x, y])
            if len(s) >= 5:
                r = stats.spearmanr(s[x], s[y])
                lines.append(f"  {name:16s} {x:14s} vs {y:14s} n={len(s):2d} "
                             f"rho={r.statistic:+.3f} p={r.pvalue:.3g}")
    lines.append("")
    if bk is not None:
        lines.append("== 2. Bulk 层（A_pan vs Mmat；ΔA<0 年轻向，ΔMmat<0 向幼稚逃逸） ==")
        lines.append(bk[["study", "system", "dose_duration", "contrast", "n",
                         "delta_A", "p_A_one_sided", "R_SM_A", "delta_Mmat",
                         "p_Mmat_two_sided", "A_youngward", "M_escape_dir"]]
                     .to_string(index=False))
        lines.append("")
        lines.append("Bulk 方向汇总（按研究）：")
        for (st,), g in bk.groupby(["study"]):
            lines.append(f"  {st:16s} n={len(g):2d} A 年轻向 {int(g['A_youngward'].sum())}/{len(g)}；"
                         f"M 逃逸方向(ΔMmat<0) {int(g['M_escape_dir'].sum())}/{len(g)}；"
                         f"M 更成熟(ΔMmat>0) {int((g['delta_Mmat'] > 0).sum())}/{len(g)}")
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 走廊 vs 越界：SVZ 12/12 类型 |ΔM| 与 |Δescape| 均在 0.432z 边界内；"
                 "Hishida 持续 4F 4/4 identity_break 且 escape 3/4 越界（1.41-2.13x 边界），"
                 "但 M_coord 方向混合（2 升 2 降）。")
    lines.append("- identity cost 与 escape 的相关在 SVZ 内较弱（见上表 rho/p）；"
                 "合并 4F 后由 4F 高代价+高 escape 拉动，不能替代独立样本检验。")
    lines.append("- 结论限定：三轴地图是描述性定位，不构成因果/统计显著倒 U 的证明；"
                 "支持'持续强诱导落在越界区、短暂/间歇多数落在走廊内'的方向性分离。")
    txt = "\n".join(lines)
    with open(rf"{RES}\three_axis_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
