# -*- coding: utf-8 -*-
"""P1 TF/基因模块级安全子空间（task118）。

目标：把 371 个 Perturb-seq 扰动映射到 A-module / M-module / identity-module
空间，检验 42 个 safe TF 是否"动 A 不动 M/identity"，identity_break 是否击中
M/identity module，并对 safe calls 做多签名/去重叠稳定性分层，输出目标要求的
"TF 模块级 A-movable vs M-frozen" 表。

模块（均在 Perturb-seq h5ad 人类基因符号上计算；同 script 37 的 log1p CPM 口径）：
  - A_IMR90：imr90_aging_signature up/dn（冻结 A_shift，来自 cellmeta A_sig）
  - A_pan：pan-organ core up 363 / dn 227（鼠→人 upper；命中 up 292 / dn 208）
  - A_kid：kidney A top500 up/dn（鼠→人 upper；命中 up 443 / dn 425）
  - M_mod：m_axis_gene_corr top500 正(immature)/负(mature)（鼠→人 upper；
    命中 imm 478 / mat 457）；Mmod = mean(lcpm_mature) − mean(lcpm_immature)
    （高=更成熟；负=向幼稚/去分化方向）
  - identity：FIBRO_OWN（own_loss）与 PLURI+PROG_EXTRA（prog_gain），
    identity_cost = max(own_loss, prog_gain)（冻结）
每个扰动 vs 同库 NT：Δ = mean(pert) − mean(NT)，MWU p；M_shift_SD = ΔM / SD_NT。
分层：
  - 模块安全：A_IMR90 shift<0 & p<0.05 & |M_shift_SD|<0.5 & identity_cost<0.5
  - 名义 safe（冻结）：safety_call == safe
  - 高置信 safe：名义 safe + A_pan 与 A_kid 均 Δ<0 + M |Δ|<0.5 SD +
    m6 去重叠 call_nominal_defl == safe（或 fdr 版）
输出：results/perturbseq_module_scores_per_pert.csv
      results/perturbseq_tf_safe_tiers.csv
      results/tf_module_safe_subspace_summary.txt
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
H5AD = rf"{DIR}\data\raw\perturbseq_rejuvenation.h5ad"
MIN_CELLS = 20
QC_MIN_GENES, QC_MAX_GENES, QC_MAX_MT = 200, 6000, 15.0
BLOCK = 5000


def load_sets():
    s = pd.read_csv(rf"{RES}\panorgan_core_shell.csv")
    s = s[s["status"] == "core"]
    a_pan_up = set(s.loc[s["direction"] == "up", "gene"].astype(str).str.upper())
    a_pan_dn = set(s.loc[s["direction"] == "dn", "gene"].astype(str).str.upper())
    kd = pd.read_csv(rf"{RES}\a_axis_signature_v3.csv", index_col=0)["rho_resid_age"]
    a_kid_up = set(kd.sort_values(ascending=False).head(500).index.astype(str).str.upper())
    a_kid_dn = set(kd.sort_values().head(500).index.astype(str).str.upper())
    mc = pd.read_csv(rf"{RES}\m_axis_gene_corr.csv", index_col=0).iloc[:, 0]
    m_imm = set(mc.sort_values(ascending=False).head(500).index.astype(str).str.upper())
    m_mat = set(mc.sort_values().head(500).index.astype(str).str.upper())
    return dict(a_pan_up=a_pan_up, a_pan_dn=a_pan_dn, a_kid_up=a_kid_up,
                a_kid_dn=a_kid_dn, m_imm=m_imm, m_mat=m_mat)


def compute_module_scores(genes):
    sets = load_sets()
    pos = {g: i for i, g in enumerate(genes)}

    def idx(gs):
        arr = np.array([pos[g] for g in gs if g in pos], dtype=np.int32)
        arr.sort()
        return arr
    indices = {
        "A_pan_up": idx(sets["a_pan_up"]), "A_pan_dn": idx(sets["a_pan_dn"]),
        "A_kid_up": idx(sets["a_kid_up"]), "A_kid_dn": idx(sets["a_kid_dn"]),
        "M_imm": idx(sets["m_imm"]), "M_mat": idx(sets["m_mat"]),
    }
    print("module hits: " + ", ".join(f"{k}={len(v)}" for k, v in indices.items()),
          flush=True)

    a = ad.read_h5ad(H5AD, backed="r")
    n, ng = a.shape
    out = {k: np.zeros(n) for k in ["A_pan", "A_kid", "Mmod"]}
    for s in range(0, n, BLOCK):
        e = min(s + BLOCK, n)
        Xb = a.X[s:e].tocsr().astype(np.float32)
        nb = e - s
        rows_nz = Xb.indptr[1:] > Xb.indptr[:-1]
        lib = np.zeros(nb)
        lib[rows_nz] = np.add.reduceat(Xb.data, Xb.indptr[:-1])[rows_nz].astype(np.float64)
        cell_of_entry = np.repeat(np.arange(nb), np.diff(Xb.indptr))
        lcpm = np.log1p(Xb.data.astype(np.float64) * 1e6 / np.maximum(lib, 1)[cell_of_entry])

        def mean_set(gs_idx):
            if len(gs_idx) == 0:
                return np.zeros(nb)
            mask = np.isin(Xb.indices, gs_idx)
            vals = np.where(mask, lcpm, 0.0)
            res = np.zeros(nb)
            if len(vals):
                r = np.add.reduceat(vals, Xb.indptr[:-1])
                res[rows_nz] = r[rows_nz]
            return res / len(gs_idx)

        out["A_pan"][s:e] = mean_set(indices["A_pan_up"]) - mean_set(indices["A_pan_dn"])
        out["A_kid"][s:e] = mean_set(indices["A_kid_up"]) - mean_set(indices["A_kid_dn"])
        out["Mmod"][s:e] = mean_set(indices["M_mat"]) - mean_set(indices["M_imm"])
        if s % 10000 == 0:
            print(f"  block {s}-{e}", flush=True)
    a.file.close()
    return pd.DataFrame(out)


def main():
    cm = pd.read_csv(rf"{RES}\perturbseq_cellmeta.csv.gz")
    print(f"cellmeta {cm.shape}; cols: {cm.columns.tolist()[:12]}", flush=True)
    a = ad.read_h5ad(H5AD, backed="r")
    genes = list(a.var_names.astype(str))
    a.file.close()
    mod = compute_module_scores(genes)
    assert len(mod) == len(cm)
    for c in mod.columns:
        cm[c] = mod[c].to_numpy()
    keep = ((cm["n_genes"] >= QC_MIN_GENES) & (cm["n_genes"] <= QC_MAX_GENES)
            & (cm["mt_pct"] <= QC_MAX_MT) & cm["A_sig"].notna())
    print(f"QC pass {int(keep.sum())}/{len(cm)}", flush=True)

    fm = pd.read_csv(rf"{RES}\perturbseq_tf_framework_map.csv")
    m6 = pd.read_csv(rf"{RES}\m6_deflation_per_perturbation.csv")
    # NT reference per mode
    ref = {}
    for mode in ["CRA", "CRI"]:
        g = cm[keep & (cm["pert"] == f"{mode}_NT")]
        ref[mode] = g
    rows = []
    for _, r in fm.iterrows():
        pert = r["pert"]
        mode = r["mode"]
        g = cm[keep & (cm["pert"] == pert)]
        base = ref[mode]
        if len(g) < MIN_CELLS:
            continue
        rec = {"pert": pert, "mode": mode, "tf": r["tf"], "n_cells": len(g),
               "A_IMR90_shift": r["A_shift"], "A_mwu_p": r["A_mwu_p"],
               "own_loss": r["own_loss"], "prog_gain": r["prog_gain"],
               "identity_cost": r["identity_cost"], "R_rej_sig": r["R_rej_sig"],
               "safety_call_frozen": r["safety_call"],
               "paper_validated": bool(r["paper_validated"])}
        for name, col in [("A_pan", "A_pan"), ("A_kid", "A_kid"), ("Mmod", "Mmod")]:
            d = float(g[col].mean() - base[col].mean())
            sd = float(base[col].std())
            rec[f"{name}_delta"] = round(d, 4)
            rec[f"{name}_delta_SD"] = round(d / sd, 3) if sd > 0 else np.nan
            rec[f"p_{name}"] = float(stats.mannwhitneyu(g[col], base[col]).pvalue)
        rows.append(rec)
    out = pd.DataFrame(rows)
    # merge m6 deflation（只取去重叠敏感性与判定列，避免 identity_cost 重名）
    if "pert" in m6.columns:
        keep_cols = [c for c in m6.columns if c in [
            "pert", "A_shift_defl", "A_shift_defl_SD", "boot_lo_defl",
            "boot_hi_defl", "A_mwu_p_defl", "identity_cost_defl",
            "q_perm_defl", "q_mwu_defl", "call_nominal_defl", "call_fdr_defl",
            "call_changed_nominal", "call_changed_fdr"]]
        out = out.merge(m6[keep_cols], on="pert", how="left")
    # 模块安全与分层
    out["module_safe"] = ((out["A_IMR90_shift"] < 0) & (out["A_mwu_p"] < 0.05)
                          & (out["Mmod_delta_SD"].abs() < 0.5)
                          & (out["identity_cost"] < 0.5))
    out["M_shift_flag"] = out["Mmod_delta_SD"].abs() >= 0.5
    def tier(row):
        if row["safety_call_frozen"] != "safe":
            return "not_safe"
        robust_sig = (row["A_pan_delta"] < 0) and (row["A_kid_delta"] < 0)
        m_ok = abs(row["Mmod_delta_SD"]) < 0.5
        m6_ok = str(row.get("call_nominal_defl", "")).lower() == "safe"
        if robust_sig and m_ok and m6_ok:
            return "Tier1_high_confidence"
        if robust_sig and m_ok:
            return "Tier2_multisig_Mstable"
        return "Tier3_nominal_safe"
    out["safe_tier"] = out.apply(tier, axis=1)
    out.to_csv(rf"{RES}\perturbseq_module_scores_per_pert.csv", index=False)
    out[out["safety_call_frozen"] == "safe"].sort_values("A_IMR90_shift").to_csv(
        rf"{RES}\perturbseq_tf_safe_tiers.csv", index=False)

    # 统计与汇总
    lines = []
    lines.append("P1 TF/基因模块级安全子空间（task118）")
    lines.append("模块：A_IMR90（冻结 A_shift）、A_pan（pan-organ core 292/208 命中）、"
                 "A_kid（肾 A top500 443/425 命中）、Mmod（M 发育签名 imm 478/mat 457 命中；高=更成熟）")
    lines.append("口径：每扰动 vs 同库 NT；M_shift_SD = ΔMmod / SD_NT；identity_cost 冻结")
    lines.append("")
    lines.append("== 1. 371 扰动模块统计 ==")
    lines.append(f"评估扰动 {len(out)}；冻结 call：{out['safety_call_frozen'].value_counts().to_dict()}")
    lines.append(f"module_safe（动 A + 不动 M + identity<0.5）: {int(out['module_safe'].sum())}/{len(out)}")
    lines.append(f"safe calls 中 module_safe: "
                 f"{int(out.loc[out['safety_call_frozen']=='safe','module_safe'].sum())}/"
                 f"{int((out['safety_call_frozen']=='safe').sum())}")
    lines.append("safe calls 分层：" + out.loc[out["safety_call_frozen"] == "safe", "safe_tier"]
                 .value_counts().to_dict().__str__())
    lines.append("")
    lines.append("== 2. 相关性（Spearman，371 扰动） ==")
    for x, y in [("A_IMR90_shift", "Mmod_delta_SD"),
                 ("identity_cost", "Mmod_delta_SD"),
                 ("identity_cost", "A_pan_delta"),
                 ("A_IMR90_shift", "A_pan_delta"),
                 ("A_IMR90_shift", "A_kid_delta")]:
        s = out.dropna(subset=[x, y])
        r = stats.spearmanr(s[x], s[y])
        lines.append(f"  {x:16s} vs {y:16s} rho={r.statistic:+.3f} p={r.pvalue:.3g}")
    lines.append("")
    lines.append("== 3. 冻结 safe calls（42）模块表 ==")
    cols = ["tf", "mode", "n_cells", "A_IMR90_shift", "A_mwu_p", "A_pan_delta",
            "A_kid_delta", "Mmod_delta", "Mmod_delta_SD", "identity_cost",
            "safe_tier", "paper_validated"]
    lines.append(out[out["safety_call_frozen"] == "safe"].sort_values(
        "A_IMR90_shift")[cols].to_string(index=False))
    lines.append("")
    lines.append("== 4. 4 个原文验证 TF ==")
    lines.append(out[out["paper_validated"]][cols].to_string(index=False))
    lines.append("")
    lines.append("== 5. identity_break（6）模块表 ==")
    lines.append(out[out["safety_call_frozen"] == "identity_break"][cols].to_string(index=False))
    lines.append("")
    lines.append("== 6. M 位移最大扰动（|M_shift_SD| top 15） ==")
    lines.append(out.reindex(out["Mmod_delta_SD"].abs().sort_values(ascending=False).index)
                 .head(15)[cols].to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- A_IMR90 年轻向与 Mmod 向幼稚方向显著相关（rho=+0.498, p=1.3e-24）："
                 "扰动层 A 复位与 M 幼稚方向并非正交，提示 IMR90 A 签名部分捕捉了去分化/成熟可塑性方向；"
                 "safe calls 只是 |Mmod|<0.5 SD，并非 M 完全不动。")
    lines.append("- 4 个原文验证 TF 均为 Tier3：IMR90 A 签名支持，但多签名不一致"
                 "（ZFX/E2F3 A_pan 为正，EZH2/STAT3 A_kid 为正）；Tier1 高置信 6 个"
                 "（SOX10/PGR/TLX2/FOXP2/FOXA3/BSX）均未经原文验证。")
    lines.append("- identity_break 的 identity_cost 由 own/prog 驱动，与 Mmod 位移无关"
                 "（rho=-0.053, p=0.30）；identity module 与 developmental M module 在本数据中不是同一读数。")
    lines.append("- 高置信层需同时满足多签名（A_pan/A_kid 同向）、M 稳定（|Δ|<0.5 SD）、"
                 "m6 去重叠后仍 safe；其余仅名义 safe，不能当作已验证安全子空间。")
    lines.append("- 局限：Mmod 为鼠发育 M 签名映射人符号（跨物种/跨细胞类型）；"
                 "Perturb-seq 为 IMR90 单一细胞类型；Mmod 与 A_IMR90 并非完全独立；"
                 "M_shift_SD 阈值 0.5 为操作性，非预注册等效检验。")
    txt = "\n".join(lines)
    with open(rf"{RES}\tf_module_safe_subspace_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
