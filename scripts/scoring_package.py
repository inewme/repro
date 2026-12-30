# -*- coding: utf-8 -*-
"""可移植打分函数包：SM-score / Age-drift / Identity-preservation / M-escape。

目标输出物对应：
  - Age-drift score：A 轴签名得分（pan-organ core / kidney A / IMR90）；
  - SM-score：距性成熟（SM）稳态锚点的归一化距离；
  - Identity-preservation score：1 − min(1, identity_cost)（0–1，1=完全保留）；
  - M-escape score：相对 M 发育/成熟参照的带符号位移（>0 向幼稚/iPSC 方向）。

设计：
  - `load_signatures(results_dir)`：读取冻结基因集（pan-organ core、肾 A top500、
    M 发育 top500、IMR90 top200）。
  - `score_expression(expr, sigs)`：输入 genes×samples 矩阵（线性或 log 均可，
    自动 log2(CPM+1) 当 max>100；块内逐基因 z, ddof=0），返回 A_pan/A_kid/Mmat/Mimm。
  - `sm_distance(r_sm)`：1 − R_SM（0=SM 锚点，1=老年，<0=越过 SM 更年轻，>1=差于老年）。
  - `identity_preservation(identity_cost)`：clip(1 − cost, 0, 1)。
  - `m_escape_from_delta(delta_m, span)`：−delta_m / span（span>0 为成熟→幼稚跨度；
    正=向幼稚，负=更成熟）。
  - `classify(...)`：三轴判定（corridor / identity_fail / M_escape / no_A_reset）。
  - `demo_frozen(results_dir)`：用冻结结果生成跨队列统一表。

注意：不同队列的签名/尺度不可直接比较绝对值；本包用于统一方向、归一化与判定，
所有阈值（0.5 SD identity、20% M 边界、R_SM 0.5）为操作性口径，非预注册等效检验。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

ID_COST_THRESH = 0.5
SM_DIST_THRESH = 0.5   # sm_distance <= 0.5  ⇔ R_SM >= 0.5
M_ESCAPE_THRESH = 1.0  # 20% 边界归一化后 >1 = 越界


def load_signatures(results_dir: str) -> dict:
    s = pd.read_csv(rf"{results_dir}\panorgan_core_shell.csv")
    s = s[s["status"] == "core"]
    sig = {
        "a_pan_up": set(s.loc[s["direction"] == "up", "gene"].astype(str)),
        "a_pan_dn": set(s.loc[s["direction"] == "dn", "gene"].astype(str)),
    }
    kd = pd.read_csv(rf"{results_dir}\a_axis_signature_v3.csv", index_col=0)["rho_resid_age"]
    sig["a_kid_up"] = set(kd.sort_values(ascending=False).head(500).index.astype(str))
    sig["a_kid_dn"] = set(kd.sort_values().head(500).index.astype(str))
    mc = pd.read_csv(rf"{results_dir}\m_axis_gene_corr.csv", index_col=0).iloc[:, 0]
    sig["m_imm"] = set(mc.sort_values(ascending=False).head(500).index.astype(str))
    sig["m_mat"] = set(mc.sort_values().head(500).index.astype(str))
    try:
        im = pd.read_csv(rf"{results_dir}\imr90_aging_signature.csv")
        sig["imr90_up"] = set(im.loc[im["direction"] == "up", "gene"].astype(str))
        sig["imr90_dn"] = set(im.loc[im["direction"] == "dn", "gene"].astype(str))
    except Exception:
        pass
    return sig


def score_expression(expr: pd.DataFrame, sigs: dict, upper: bool = False) -> tuple[pd.DataFrame, dict]:
    """genes×samples 表达矩阵 → 双轴签名得分。

    expr 可为线性 RPKM/CPM/counts（max>100 自动 log2(x+1)）或已 log。
    块内逐基因 z（ddof=0）；A=mean(z_up)−mean(z_dn)；Mmat=mean(z_mat)−mean(z_imm)。
    """
    E = expr.astype(float).copy()
    if E.to_numpy().max() > 100:
        E = np.log2(E + 1.0)
    mu = E.mean(axis=1)
    sd = E.std(axis=1, ddof=0).replace(0, np.nan)
    Z = E.sub(mu, axis=0).div(sd, axis=0)
    idx = list(Z.index)
    if upper:
        lookup = {g.upper(): g for g in idx}
        def pick(gs):
            return [lookup[g.upper()] for g in gs if g.upper() in lookup]
    else:
        iset = set(idx)
        def pick(gs):
            return [g for g in gs if g in iset]
    sets = {k: pick(v) for k, v in sigs.items()}
    out = pd.DataFrame(index=Z.columns)
    out["A_pan"] = Z.loc[sets["a_pan_up"]].mean() - Z.loc[sets["a_pan_dn"]].mean()
    out["A_kid"] = Z.loc[sets["a_kid_up"]].mean() - Z.loc[sets["a_kid_dn"]].mean()
    out["Mmat"] = Z.loc[sets["m_mat"]].mean() - Z.loc[sets["m_imm"]].mean()
    out["Mimm"] = Z.loc[sets["m_imm"]].mean()
    hits = {k: len(v) for k, v in sets.items()}
    return out, hits


def sm_distance(r_sm):
    """SM-score：0=性成熟锚点，1=老年，<0=越过 SM 更年轻，>1=差于老年。"""
    return 1.0 - np.asarray(r_sm, dtype=float)


def identity_preservation(identity_cost):
    """0–1，1=完全保留身份；cost>=1 记 0。"""
    return np.clip(1.0 - np.asarray(identity_cost, dtype=float), 0.0, 1.0)


def m_escape_from_delta(delta_m, span):
    """带符号 M-escape：−ΔM/span（span>0 为成熟→幼稚跨度；正=向幼稚，负=更成熟）。"""
    return -np.asarray(delta_m, dtype=float) / float(span)


def classify(sm_dist, id_pres, m_escape,
             sm_thr: float = SM_DIST_THRESH,
             id_thr: float = ID_COST_THRESH,
             m_thr: float = M_ESCAPE_THRESH) -> str:
    """三轴判定：sm_dist 可 NaN（无 SM 参照时仅判 identity/M）。"""
    if np.isfinite(m_escape) and m_escape > m_thr:
        return "M_escape"
    if np.isfinite(id_pres) and id_pres < (1.0 - id_thr):
        return "identity_fail"
    if np.isfinite(sm_dist):
        if sm_dist <= sm_thr:
            return "corridor_A_reset"
        return "no_A_reset"
    return "no_SM_reference"


def demo_frozen(results_dir: str):
    """用冻结结果生成跨队列统一打分表（不重跑原始数据）。"""
    rows = []
    # --- SVZ 细胞级（肾 z + 脑 M_brain）---
    sc = pd.read_csv(rf"{results_dir}\score_system_v1.csv")
    cor = pd.read_csv(rf"{results_dir}\svz_corridor.csv")
    br = pd.read_csv(rf"{results_dir}\svz_brain_m_corridor.csv")
    for _, r in sc.iterrows():
        ct = r["ct"]
        cr = cor[cor["ct"] == ct]
        brr = br[br["ct"] == ct]
        smd = sm_distance(r["shift_to_young"])
        idp = identity_preservation(r["identity_cost"])
        me_k = m_escape_from_delta(cr.iloc[0]["dM_reprog_old"], 0.432) if len(cr) else np.nan
        me_b = m_escape_from_delta(brr.iloc[0]["dM_reprog_old"], 0.226) if len(brr) else np.nan
        rows.append({
            "cohort": "GSE224438_SVZ_targeted", "unit": ct,
            "contrast": "old_reprogrammed vs old_control",
            "age_drift_delta": np.nan, "sm_distance": round(float(smd), 3),
            "identity_preservation": round(float(idp), 3),
            "m_escape_kidney": round(float(me_k), 3) if np.isfinite(me_k) else np.nan,
            "m_escape_brain": round(float(me_b), 3) if np.isfinite(me_b) else np.nan,
            "verdict_kidney": classify(smd, idp, me_k),
            "verdict_brain": classify(smd, idp, me_b),
            "note": "R_SM=shift_to_young; identity_cost frozen",
        })
    # --- Hishida 持续 4F ---
    his = pd.read_csv(rf"{results_dir}\hishida_4f_liver_mcoord.csv")
    for _, r in his.iterrows():
        idp = identity_preservation(r["identity_cost"])
        me = float(r["delta_escape"]) / 0.432
        rows.append({
            "cohort": "GSE144600_liver_4F_sustained", "unit": r["ct"],
            "contrast": "plusDox vs minusDox",
            "age_drift_delta": round(float(r["A_axis_shift_SD"]), 3),
            "sm_distance": np.nan, "identity_preservation": round(float(idp), 3),
            "m_escape_kidney": round(me, 3), "m_escape_brain": np.nan,
            "verdict_kidney": classify(np.nan, idp, me), "verdict_brain": "",
            "note": "A_shift>0=oldward; no SM age reference",
        })
    # --- 人 MPTR ---
    dt = pd.read_csv(rf"{results_dir}\dose_time_dualaxis_map.csv")
    det = pd.read_csv(rf"{results_dir}\dose_time_mptr_detail.csv")
    for _, r in det.iterrows():
        g = r["group"]
        if g not in ("Fib", "NC", "MPTR", "iPSC"):
            continue
        # 以 Fib/NC 为成熟基线，iPSC 为幼稚端；m_escape = (ref - group)/(ref - iPSC)
        ref_group = "Fib" if r["matrix"] == "part2" else "NC"
        ref = det[(det["matrix"] == r["matrix"]) & (det["group"] == ref_group)]
        ip = det[(det["matrix"] == r["matrix"]) & (det["group"] == "iPSC")]
        if not len(ref) or not len(ip):
            me = np.nan
        else:
            span = float(ref.iloc[0]["Mmat_mean"] - ip.iloc[0]["Mmat_mean"])
            me = (float(ref.iloc[0]["Mmat_mean"]) - float(r["Mmat_mean"])) / span if abs(span) > 1e-9 else np.nan
        rows.append({
            "cohort": f"GSE165177_{r['matrix']}", "unit": g,
            "contrast": f"{g} vs {ref_group}",
            "age_drift_delta": np.nan, "sm_distance": np.nan,
            "identity_preservation": np.nan,
            "m_escape_kidney": np.nan, "m_escape_brain": np.nan,
            "verdict_kidney": "no_SM_reference", "verdict_brain": "",
            "note": f"m_escape_fib_to_ipsc={me:.3f}; A_pan={r['A_pan_mean']:+.3f}" if np.isfinite(me)
            else f"A_pan={r['A_pan_mean']:+.3f}",
        })
    # --- Browder bulk ---
    bw = pd.read_csv(rf"{results_dir}\browder_bulk_corridor.csv")
    for _, r in bw.iterrows():
        if r["contrast"] == "old_non-young3m":
            continue
        smd = sm_distance(r["R_SM_A"]) if pd.notna(r.get("R_SM_A", np.nan)) else np.nan
        rows.append({
            "cohort": f"Browder_{r['arm']}", "unit": r["tissue"],
            "contrast": r["contrast"],
            "age_drift_delta": round(float(r["delta_A"]), 3),
            "sm_distance": round(float(smd), 3) if np.isfinite(smd) else np.nan,
            "identity_preservation": np.nan,
            "m_escape_kidney": np.nan, "m_escape_brain": np.nan,
            "verdict_kidney": classify(smd, np.nan, np.nan),
            "verdict_brain": "",
            "note": f"delta_Mmat={r['delta_Mmat']:+.3f} (no M span)",
        })
    # --- Perturb-seq ---
    pm = pd.read_csv(rf"{results_dir}\perturbseq_module_scores_per_pert.csv")
    for _, r in pm.iterrows():
        idp = identity_preservation(r["identity_cost"])
        me = -float(r["Mmod_delta_SD"])
        rows.append({
            "cohort": "Sengstack_Perturbseq_IMR90", "unit": r["pert"],
            "contrast": f"{r['pert']} vs {r['mode']}_NT",
            "age_drift_delta": round(float(r["A_IMR90_shift"]), 3),
            "sm_distance": np.nan,
            "identity_preservation": round(float(idp), 3),
            "m_escape_kidney": np.nan,
            "m_escape_brain": round(me, 3),
            "verdict_kidney": classify(np.nan, idp, me),
            "verdict_brain": "",
            "note": f"frozen_call={r['safety_call_frozen']}; tier={r['safe_tier']}",
        })
    out = pd.DataFrame(rows)
    return out


def score_csv(input_csv: str, output_csv: str, results_dir: str, upper: bool = False):
    """CLI helper: genes×samples CSV -> scores CSV (A_pan/A_kid/Mmat/Mimm)."""
    expr = pd.read_csv(input_csv, index_col=0)
    sigs = load_signatures(results_dir)
    scores, hits = score_expression(expr, sigs, upper=upper)
    scores.to_csv(output_csv, index_label="sample")
    return scores, hits


def run_cli(argv=None):
    import argparse
    import os
    parser = argparse.ArgumentParser(
        description="Portable scoring package: A-drift, M-escape, SM-distance, identity-preservation.")
    parser.add_argument("--results-dir", default=None,
                        help="Directory containing frozen signature CSVs (default: ../results).")
    parser.add_argument("--input", default=None,
                        help="Optional genes×samples CSV to score (index=gene, columns=samples).")
    parser.add_argument("--output", default=None,
                        help="Output CSV for --input scores.")
    parser.add_argument("--upper", action="store_true",
                        help="Match gene symbols case-insensitively (uppercase).")
    parser.add_argument("--demo", action="store_true",
                        help="Regenerate the frozen cross-cohort demo table and summary.")
    parser.add_argument("--selftest", action="store_true",
                        help="Run the built-in unit tests and exit.")
    args = parser.parse_args(argv)
    if args.selftest:
        import subprocess, sys
        test = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_scoring_package.py")
        raise SystemExit(subprocess.call([sys.executable, test]))
    res = args.results_dir or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    if args.input:
        if not args.output:
            parser.error("--output is required with --input")
        scores, hits = score_csv(args.input, args.output, res, upper=args.upper)
        print(f"wrote {len(scores)} samples to {args.output}; hits={hits}")
        return
    if args.demo or args.input is None:
        main()
        return
    parser.print_help()


def main():
    import os
    res = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    tab = demo_frozen(res)
    tab.to_csv(os.path.join(res, "scoring_package_unified_table.csv"), index=False)
    lines = []
    lines.append("P3 统一打分函数包（task119）：SM-distance / Age-drift / Identity-preservation / M-escape")
    lines.append("定义：sm_distance=1−R_SM（0=SM 锚点,1=老年,<0=更年轻）；"
                 "identity_preservation=clip(1−identity_cost,0,1)；"
                 "m_escape=−ΔM/span（肾 0.432z / 脑 0.226 / 扰动 Mmod SD；正=向幼稚）")
    lines.append("阈值：corridor sm_distance≤0.5 & identity_preservation≥0.5 & m_escape≤1；"
                 "M_escape>1 判 M_escape；id<0.5 判 identity_fail")
    lines.append("")
    lines.append(f"统一表 {len(tab)} 行；cohort 计数：")
    lines.append(tab["cohort"].value_counts().to_string())
    lines.append("")
    lines.append("== SVZ 细胞级三轴判定（肾 z 口径） ==")
    s = tab[tab["cohort"] == "GSE224438_SVZ_targeted"]
    lines.append(s[["unit", "sm_distance", "identity_preservation", "m_escape_kidney",
                    "m_escape_brain", "verdict_kidney", "verdict_brain"]].to_string(index=False))
    lines.append("")
    lines.append("== Hishida 持续 4F ==")
    lines.append(tab[tab["cohort"] == "GSE144600_liver_4F_sustained"][
        ["unit", "age_drift_delta", "identity_preservation", "m_escape_kidney",
         "verdict_kidney"]].to_string(index=False))
    lines.append("")
    lines.append("== 阈值敏感性（SVZ：identity_cost 阈值 0.4/0.5/0.6；M 边界 0.432z 固定） ==")
    sc = pd.read_csv(os.path.join(res, "score_system_v1.csv"))
    cor = pd.read_csv(os.path.join(res, "svz_corridor.csv"))
    for thr in [0.4, 0.5, 0.6]:
        n_pass = 0
        for _, r in sc.iterrows():
            cr = cor[cor["ct"] == r["ct"]]
            if not len(cr):
                continue
            me = m_escape_from_delta(cr.iloc[0]["dM_reprog_old"], 0.432)
            v = classify(sm_distance(r["shift_to_young"]),
                         identity_preservation(r["identity_cost"]), me,
                         id_thr=thr)
            n_pass += int(v == "corridor_A_reset")
        lines.append(f"  identity_cost<{thr}: corridor {n_pass}/{len(sc)}")
    lines.append("")
    lines.append("局限：跨队列签名/尺度不可直接比较绝对值；bulk 多无 SM 年龄参照或 identity 读数；"
                 "阈值均为操作性（0.5 SD、20% 边界、R_SM 0.5），非预注册等效检验。")
    txt = "\n".join(lines)
    with open(os.path.join(res, "scoring_package_summary.txt"), "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    run_cli()
