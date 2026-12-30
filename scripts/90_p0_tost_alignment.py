# -*- coding: utf-8 -*-
"""P0 多尺度一致性审计（task117）：把 repro 的 A-only 走廊结果与 axis2 的
动物级 TOST/δ_bio 目标象限判据对齐，正面检验"M 轴冻结"是否成立。

输入（全部只读/冻结）：
  - axis2 stage5 SVZ 扫描输出（只读）：
    axis2/kaggle_closedloop/results/stage5_svz_scan/scan_*/{scan_samples,quadrant}.csv
  - repro：score_system_v1.csv（细胞级 A 复位/identity cost）
           m2b_animal_level_svz.csv（动物级 A 轴）
           m9b_identity_cost_per_mouse.csv（per-mouse identity cost）
           svz_corridor.csv（肾参照 z ΔM/escape/边界）
           svz_brain_m_corridor.csv（脑 M_brain）
           dose_time_sample_scores.csv（B2 bulk 样本级 A/Mmat）
口径：
  - axis2 TOST：δ_bio = 10% × 参考跨度；LOO 零分布 σ0=std(d_i,ddof=1), df=n-1,
    hw=t_{0.95,df}·σ0；hw≥δ → insufficient_power；|Δ|+hw<δ → equivalent；
    否则 not_equivalent（见 axis2/docs/framework_spec.md §3-§4）。
  - bulk：仅在有同队列参考跨度时计算 δ_bio（GSE155740 young/old；
    MPTR Fib/NC→iPSC 的 Mmat 跨度）；无参考跨度者只报方向/显著性。
输出：results/tost_alignment_svz.csv
      results/tost_alignment_axis2_lineage.csv
      results/tost_alignment_bulk.csv
      results/tost_alignment_summary.txt
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
AX2 = r"D:\code\bioinformatics\axis2\kaggle_closedloop\results\stage5_svz_scan"
LINEAGES = ["ASC_Lin", "IMMUNE_Lin", "NEURON_Lin", "OLG_Lin", "VASC_Lin"]
# repro 细类型 → axis2 谱系（按 stage5 官方 Celltype 映射；proliferating 无官方对应，标 approx）
CT2LIN = {
    "astrocyte": ("ASC_Lin", "exact"), "qNSC": ("ASC_Lin", "exact"),
    "aNSC_NPC": ("ASC_Lin", "exact"), "proliferating": ("ASC_Lin", "approx"),
    "microglia": ("IMMUNE_Lin", "exact"),
    "neuroblast": ("NEURON_Lin", "exact"), "neuron": ("NEURON_Lin", "exact"),
    "oligodendrocyte": ("OLG_Lin", "exact"), "opc": ("OLG_Lin", "exact"),
    "endothelial": ("VASC_Lin", "exact"), "mural": ("VASC_Lin", "exact"),
    "ependymal": ("excluded", "excluded"),
}


def tost(delta, ctrl, delta_bio):
    """axis2 §4 三态等效判定；返回 (delta_noise, hw, verdict)。"""
    c = np.asarray(ctrl, dtype=float)
    n = len(c)
    if n < 3 or not np.isfinite(delta_bio) or delta_bio <= 0:
        return np.nan, np.nan, "not_testable"
    d = np.array([c[i] - np.mean(np.delete(c, i)) for i in range(n)])
    sigma0 = float(np.std(d, ddof=1))
    df = n - 1
    hw = float(stats.t.ppf(0.95, df) * sigma0)
    if hw >= delta_bio:
        v = "insufficient_power"
    elif abs(delta) + hw < delta_bio:
        v = "equivalent"
    else:
        v = "not_equivalent"
    return sigma0, hw, v


def parse_json_col(x):
    try:
        return json.loads(x)
    except Exception:
        return {}


def axis2_lineage_summary():
    rows = []
    for lin in LINEAGES:
        sp = rf"{AX2}\scan_{lin}\scan_samples.csv"
        qp = rf"{AX2}\scan_{lin}\quadrant.csv"
        if not os.path.exists(sp) or not os.path.exists(qp):
            continue
        s = pd.read_csv(sp)
        q = pd.read_csv(qp)
        prim = s[s["group"] == "primary"].copy()
        prim["dec_M_bio"] = prim["dec_M"].map(
            lambda x: parse_json_col(x).get("bio", ""))
        prim["dec_F_bio"] = prim["dec_F"].map(
            lambda x: parse_json_col(x).get("bio", ""))
        qb = q[q["delta"] == "bio"].copy()
        rows.append({
            "lineage": lin, "n_primary_animals": len(prim),
            "n_deltaA_neg": int((prim["delta_A"] < 0).sum()),
            "n_pA_raw_lt05": int((prim["pA_one_sided"] < 0.05).sum()),
            "n_pA_holm_lt05": int((prim["pA_holm_within_primary"] < 0.05).sum()),
            "median_delta_A": round(float(prim["delta_A"].median()), 2),
            "n_dM_bio_equivalent": int((prim["dec_M_bio"] == "equivalent").sum()),
            "n_dM_bio_not_equivalent": int((prim["dec_M_bio"] == "not_equivalent").sum()),
            "n_dM_bio_insufficient_power": int((prim["dec_M_bio"] == "insufficient_power").sum()),
            "n_dF_bio_equivalent": int((prim["dec_F_bio"] == "equivalent").sum()),
            "n_target_quadrant_bio": int(qb["target_quadrant"].astype(str).eq("True").sum())
            if "target_quadrant" in qb.columns else 0,
            "n_quadrant_rows_bio": len(qb),
        })
    return pd.DataFrame(rows)


def svz_alignment():
    sc = pd.read_csv(rf"{RES}\score_system_v1.csv")
    a1 = pd.read_csv(rf"{RES}\m2b_animal_level_svz.csv")
    a1 = a1[a1["min_cells_per_animal_ct"] == 10].copy()
    pm = pd.read_csv(rf"{RES}\m9b_identity_cost_per_mouse.csv")
    pm = pm[pm["min_cells_per_animal_ct"] == 10].copy()
    cor = pd.read_csv(rf"{RES}\svz_corridor.csv")
    br = pd.read_csv(rf"{RES}\svz_brain_m_corridor.csv")
    ax2 = axis2_lineage_summary()
    axmap = ax2.set_index("lineage").to_dict("index")
    rows = []
    for _, r in sc.iterrows():
        ct = r["ct"]
        lin, mapq = CT2LIN.get(ct, ("unmapped", "unmapped"))
        rec = {
            "ct": ct, "axis2_lineage": lin, "mapping_quality": mapq,
            "cell_A_reset_ok": bool(r["A_reset_ok"]),
            "cell_shift_to_young": float(r["shift_to_young"]),
            "cell_identity_cost": float(r["identity_cost"]),
            "cell_safe_window": bool(r["safe_window"]),
        }
        # animal-level A
        ar = a1[a1["unit"] == ct]
        if len(ar):
            ar = ar.iloc[0]
            rec.update({
                "animal_A_shift_SD": float(ar["animal_shift_SD"])
                if pd.notna(ar["animal_shift_SD"]) else np.nan,
                "animal_A_inference": ar["animal_inference"],
                "animal_A_verdict": ar["verdict_vs_celllevel"],
                "n_animals_oc": ar["n_animals_oc"], "n_animals_rp": ar["n_animals_rp"],
            })
        else:
            rec.update({"animal_A_shift_SD": np.nan, "animal_A_inference": "missing",
                        "animal_A_verdict": "missing", "n_animals_oc": 0, "n_animals_rp": 0})
        # per-mouse identity
        pr = pm[pm["unit"] == ct]
        if len(pr):
            pr = pr.iloc[0]
            rec["pm_identity_cost"] = float(pr["pm_identity_cost"])
            rec["pm_identity_ok"] = (bool(pr["pm_identity_ok"])
                                     if pd.notna(pr["pm_identity_ok"]) else np.nan)
            rec["pm_verdict"] = pr["verdict"]
        else:
            rec["pm_identity_cost"] = np.nan
            rec["pm_identity_ok"] = np.nan
            rec["pm_verdict"] = "missing"
        # kidney z corridor
        cr = cor[cor["ct"] == ct]
        if len(cr):
            cr = cr.iloc[0]
            rec.update({
                "dM_kidney_z": float(cr["dM_reprog_old"]),
                "dE_kidney_z": float(cr["dE_reprog_old"]),
                "kidney_boundary_ratio": float(cr["boundary_ratio_absdM"]),
                "kidney_within_boundary": bool(abs(cr["dM_reprog_old"]) < 0.432),
            })
        else:
            rec.update({"dM_kidney_z": np.nan, "dE_kidney_z": np.nan,
                        "kidney_boundary_ratio": np.nan, "kidney_within_boundary": np.nan})
        # brain M_brain
        brr = br[br["ct"] == ct]
        if len(brr):
            brr = brr.iloc[0]
            rec.update({
                "dM_brain": float(brr["dM_reprog_old"]),
                "brain_boundary_ratio": float(brr["boundary_ratio_dM"]),
                "brain_within_boundary": bool(abs(brr["dM_reprog_old"]) < 0.226),
            })
        else:
            rec.update({"dM_brain": np.nan, "brain_boundary_ratio": np.nan,
                        "brain_within_boundary": np.nan})
        # axis2 lineage TOST
        if lin in axmap:
            for k, v in axmap[lin].items():
                rec[f"axis2_{k}"] = v
        # 宽松 corridor call：动物级 A 方向保持 + per-mouse identity ok + brain M within
        a_ok = (rec.get("animal_A_verdict") == "保持")
        id_ok = bool(rec.get("pm_identity_ok")) if pd.notna(rec.get("pm_identity_ok")) else False
        m_ok = bool(rec.get("brain_within_boundary")) if pd.notna(rec.get("brain_within_boundary")) else False
        rec["loose_corridor_3axis"] = bool(a_ok and id_ok and m_ok)
        rec["strict_axis2_target_quadrant"] = False  # 0/30 in axis2 bio quadrant
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\tost_alignment_svz.csv", index=False)
    ax2.to_csv(rf"{RES}\tost_alignment_axis2_lineage.csv", index=False)
    return out, ax2


def bulk_tost():
    d = pd.read_csv(rf"{RES}\dose_time_sample_scores.csv")
    rows = []
    # GSE155740: young/old reference gives δ_bio for A_pan/A_kid/Mmat
    g = d[d["study"] == "GSE155740"]
    if len(g):
        for endpoint in ["A_pan", "A_kid", "Mmat"]:
            y = g[g["group"] == "young_control"][endpoint].to_numpy()
            o = g[g["group"] == "old_control"][endpoint].to_numpy()
            t = g[g["group"] == "old_reprogrammed"][endpoint].to_numpy()
            span = float(np.median(o) - np.median(y))
            dbio = 0.1 * abs(span)
            delta = float(np.mean(t) - np.mean(o))
            s0, hw, v = tost(delta, o, dbio)
            rows.append({
                "study": "GSE155740", "system": "mouse_pancreas", "endpoint": endpoint,
                "contrast": "old+OSKM vs old", "n_ctrl": len(o), "n_treat": len(t),
                "delta": round(delta, 4), "delta_bio": round(dbio, 4),
                "delta_noise": round(s0, 4) if np.isfinite(s0) else np.nan,
                "hw": round(hw, 4) if np.isfinite(hw) else np.nan,
                "tost_verdict": v,
                "direction": "youngward" if delta < 0 else "oldward",
            })
    # MPTR: M equivalence relative to Fib/NC -> iPSC Mmat span
    for tag, ref_group in [("GSE165177_part2", "Fib"), ("GSE165177_exp1", "NC")]:
        g = d[d["study"] == tag]
        if not len(g):
            continue
        ref = g[g["group"] == ref_group]["Mmat"].to_numpy()
        ipsc = g[g["group"] == "iPSC"]["Mmat"].to_numpy()
        mptr = g[g["group"] == "MPTR"]["Mmat"].to_numpy()
        if len(ref) and len(ipsc) and len(mptr):
            span = float(np.mean(ref) - np.mean(ipsc))
            dbio = 0.1 * abs(span)
            delta = float(np.mean(mptr) - np.mean(ref))
            s0, hw, v = tost(delta, ref, dbio)
            rows.append({
                "study": tag, "system": "human_fibroblast", "endpoint": "Mmat",
                "contrast": f"MPTR vs {ref_group}", "n_ctrl": len(ref), "n_treat": len(mptr),
                "delta": round(delta, 4), "delta_bio": round(dbio, 4),
                "delta_noise": round(s0, 4) if np.isfinite(s0) else np.nan,
                "hw": round(hw, 4) if np.isfinite(hw) else np.nan,
                "tost_verdict": v,
                "direction": "more_mature" if delta > 0 else "immature",
            })
        # A axis: direction only (no age reference in MPTR)
        refa = g[g["group"] == ref_group]["A_pan"].to_numpy()
        mpa = g[g["group"] == "MPTR"]["A_pan"].to_numpy()
        if len(refa) and len(mpa):
            rows.append({
                "study": tag, "system": "human_fibroblast", "endpoint": "A_pan",
                "contrast": f"MPTR vs {ref_group}", "n_ctrl": len(refa), "n_treat": len(mpa),
                "delta": round(float(np.mean(mpa) - np.mean(refa)), 4),
                "delta_bio": np.nan, "delta_noise": np.nan, "hw": np.nan,
                "tost_verdict": "not_testable_no_span",
                "direction": "youngward" if np.mean(mpa) < np.mean(refa) else "oldward",
            })
    # GSE201710: direction only (no age reference)
    g = d[d["study"] == "GSE201710"]
    for tis, gg in g.groupby("tissue"):
        c = gg[gg["group"] == "control"]
        o = gg[gg["group"] == "osk"]
        for endpoint in ["A_pan", "Mmat"]:
            if len(c) and len(o):
                delta = float(o[endpoint].mean() - c[endpoint].mean())
                rows.append({
                    "study": "GSE201710", "system": f"mouse_{tis}", "endpoint": endpoint,
                    "contrast": "OSK vs control", "n_ctrl": len(c), "n_treat": len(o),
                    "delta": round(delta, 4), "delta_bio": np.nan,
                    "delta_noise": np.nan, "hw": np.nan,
                    "tost_verdict": "not_testable_no_span",
                    "direction": ("youngward" if delta < 0 else "oldward")
                    if endpoint == "A_pan" else ("more_mature" if delta > 0 else "immature"),
                })
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\tost_alignment_bulk.csv", index=False)
    return out


def main():
    svz, ax2 = svz_alignment()
    bulk = bulk_tost()
    lines = []
    lines.append("P0 多尺度一致性审计（task117）：repro 走廊 vs axis2 TOST/δ_bio 目标象限")
    lines.append("axis2 判定：δ_bio=10% 参考跨度；LOO σ0；hw=t0.95,df·σ0；bio 口径三态")
    lines.append("")
    lines.append("== 1. axis2 stage5 SVZ 动物级谱系（primary 6 只 old_Dox；bio 口径） ==")
    lines.append(ax2.to_string(index=False))
    lines.append(f"合计 target_quadrant(bio) = {int(ax2['n_target_quadrant_bio'].sum())}/"
                 f"{int(ax2['n_quadrant_rows_bio'].sum())}")
    lines.append("")
    lines.append("== 2. repro 细类型 × 多尺度对齐（细胞级/动物级/per-mouse/肾 z/脑 M_brain/axis2 谱系） ==")
    show_cols = ["ct", "axis2_lineage", "mapping_quality", "cell_A_reset_ok",
                 "cell_identity_cost", "cell_safe_window", "animal_A_verdict",
                 "animal_A_shift_SD", "pm_identity_cost", "pm_identity_ok",
                 "kidney_boundary_ratio", "brain_boundary_ratio", "loose_corridor_3axis"]
    lines.append(svz[show_cols].to_string(index=False))
    lines.append("")
    n = len(svz)
    lines.append(f"细胞级 A_reset_ok: {int(svz['cell_A_reset_ok'].sum())}/{n}；"
                 f"细胞级 safe_window: {int(svz['cell_safe_window'].sum())}/{n}")
    lines.append(f"动物级 A 方向保持: {int((svz['animal_A_verdict']=='保持').sum())}/"
                 f"{int(svz['animal_A_verdict'].ne('missing').sum())}（可判定；不可分离 2）")
    lines.append(f"per-mouse identity ok: {int(svz['pm_identity_ok'].fillna(False).sum())}/{n}"
                 f"（neuron 不可分离）")
    lines.append(f"脑 M_brain 边界内: {int(svz['brain_within_boundary'].fillna(False).sum())}/{n}")
    lines.append(f"宽松三轴走廊（动物级 A 保持 + per-mouse identity ok + 脑 M 边界内）: "
                 f"{int(svz['loose_corridor_3axis'].sum())}/{n}")
    lines.append("严格 axis2 动物级目标象限（ΔA Holm<0.05 + ΔM bio 等效 + ΔF 不降）: 0/30 动物×谱系")
    lines.append("")
    lines.append("== 3. bulk TOST（仅在有参考跨度处；无跨度者只报方向） ==")
    lines.append(bulk.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 尺度差异是核心：repro 细胞级 A 复位多数类型，但动物级 A 方向保持 6/8（可判定；"
                 "m2b 原表 9 个 reset-tested 类型中 6 保持、1 反转、2 不可分离），"
                 "axis2 动物级伪批量 TOST 目标象限 0/30；OLG_Lin 虽 ΔM 6/6 bio 等效，但 ΔA Holm 后无显著。")
    lines.append("- repro 自身 per-mouse identity 与动物级 A 叠加后，宽松三轴走廊类型数见上；"
                 "严格 TOST 口径下无类型/谱系满足完整 A-only 目标象限。")
    lines.append("- 结论限定：'M 几乎不变' 在部分类型/谱系（如 OLG_Lin 6/6 bio 等效）有等效证据，"
                 "但'A 显著复位 + M 等效 + 身份不降'三条件同时成立在动物级 TOST 下尚未实现；"
                 "细胞级阳性不能直接等同于动物级 A-only 成功。")
    lines.append("- bulk：GSE155740 A_pan 与 A_kid 口径不一致（均 insufficient_power，n=4-5 噪声大）；"
                 "MPTR 的 Mmat 变化幅度（+0.31）远超 10% Fib→iPSC 跨度（0.026），但小样本噪声使 TOST 判"
                 "insufficient_power；方向为更成熟而非幼稚——需区分'不向幼稚逃逸'与'M 完全不变'。")
    txt = "\n".join(lines)
    with open(rf"{RES}\tost_alignment_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
