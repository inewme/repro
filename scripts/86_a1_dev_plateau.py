# -*- coding: utf-8 -*-
"""A1 收尾：GSE252772 发育-衰老全阶段（E16.5→92w）M 平台 vs A 持续漂移（task112）。

问题：在器官匹配的肾发育序列中，性成熟（12w）后 M 坐标是否进入平台
（ΔM≈0），而 A 轴是否继续随年龄上升（衰老 = M 不动、A 漂移）？从而把
"12w A 参照（SM-A）"与"成年后 A 老化 gap"直接定出来。

数据：data/processed/GSE252772_dualaxis.h5ad（151,632 细胞；6 阶段：
embryo_E16.5 / newborn_P0 / juvenile_3w / mature_12w / middle_52w /
aged_92w；X=log1p(CP10K) 3000 HVG；obs 含 M_coord（全数据 5 维 z 均值，
与肾参照 z 同尺度）与 sm_score）。

A 轴得分：因 X 仅 3000 HVG，签名基因按面板内命中计算并如实报告覆盖率：
  - 主口径 pan-organ core（results/panorgan_core_shell.csv status=core；
    up 363 / dn 227，面板命中 up 159 / dn 87）；
  - 敏感性 肾 A 签名 top500（results/a_axis_signature_v3.csv 按 rho_resid_age
    取正/负各 500；面板命中 up 167 / dn 222）。
  逐基因对全部细胞 z 标准化（ddof=0）→ A = mean(z_up) − mean(z_dn)。

主对比：每细胞类型 mature_12w（SM-A 参照）vs middle_52w / aged_92w
（每阶段 n>=200）；另给发育段 3w→12w 振幅作参照。
输出：results/kidney_dev_plateau_a_m.csv（ct×stage 汇总）
      results/kidney_dev_plateau_contrasts.csv（ct×对比）
      results/kidney_dev_plateau_summary.txt
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
H5 = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
SIG_A = rf"{DIR}\results\panorgan_core_shell.csv"
SIG_KID = rf"{DIR}\results\a_axis_signature_v3.csv"
RES = rf"{DIR}\results"
STAGES = ["embryo_E16.5", "newborn_P0", "juvenile_3w",
          "mature_12w", "middle_52w", "aged_92w"]
MIN_N = 200


def gene_z_score(X, gene_names, up, dn):
    """X csr（log1p CP10K），对面板内命中基因逐基因 z → 返回 A 得分。"""
    idx = pd.Index(gene_names)
    iu = idx.get_indexer([g for g in sorted(up) if g in idx])
    idn = idx.get_indexer([g for g in sorted(dn) if g in idx])
    iu = iu[iu >= 0]
    idn = idn[idn >= 0]
    cols = np.concatenate([iu, idn])
    sub = X[:, cols].toarray().astype(np.float64)
    mu = sub.mean(axis=0)
    sd = sub.std(axis=0, ddof=0)
    sd[sd == 0] = 1.0
    z = (sub - mu) / sd
    a = z[:, :len(iu)].mean(axis=1) - z[:, len(iu):].mean(axis=1)
    return a, (len(iu), len(idn))


def main():
    import anndata as ad

    a = ad.read_h5ad(H5)
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    genes = a.var["gene_name"].astype(str).to_numpy() if "gene_name" in a.var.columns \
        else a.var_names.astype(str).to_numpy()
    print(f"loaded {a.shape}; stages: {sorted(a.obs['stage'].astype(str).unique())}",
          flush=True)

    sig = pd.read_csv(SIG_A)
    sig = sig[sig["status"] == "core"]
    a_up = set(sig.loc[sig["direction"] == "up", "gene"].astype(str))
    a_dn = set(sig.loc[sig["direction"] == "dn", "gene"].astype(str))
    A_pan, hit_pan = gene_z_score(X, genes, a_up, a_dn)
    print(f"A_pan hit up/dn = {hit_pan}", flush=True)

    kd = pd.read_csv(SIG_KID, index_col=0)["rho_resid_age"]
    k_up = set(kd.sort_values(ascending=False).head(500).index.astype(str))
    k_dn = set(kd.sort_values().head(500).index.astype(str))
    A_kid, hit_kid = gene_z_score(X, genes, k_up, k_dn)
    print(f"A_kid hit up/dn = {hit_kid}", flush=True)

    obs = a.obs.copy()
    obs["stage"] = obs["stage"].astype(str)
    obs["ct"] = obs["ct"].astype(str)
    obs["A_pan"] = A_pan
    obs["A_kid"] = A_kid
    obs["M_coord"] = obs["M_coord"].astype(float)
    obs["sm_score"] = obs["sm_score"].astype(float)

    # ---------- ct × stage 汇总 ----------
    rows = []
    for (ct, st), g in obs.groupby(["ct", "stage"]):
        if len(g) < MIN_N:
            continue
        rows.append({
            "ct": ct, "stage": st, "n": len(g),
            "age_months": round(float(g["age_months"].median()), 2),
            "med_M": round(float(g["M_coord"].median()), 4),
            "mean_M": round(float(g["M_coord"].mean()), 4),
            "med_A_pan": round(float(g["A_pan"].median()), 4),
            "mean_A_pan": round(float(g["A_pan"].mean()), 4),
            "med_A_kid": round(float(g["A_kid"].median()), 4),
            "med_sm": round(float(g["sm_score"].median()), 4),
        })
    tab = pd.DataFrame(rows)
    tab.to_csv(rf"{RES}\kidney_dev_plateau_a_m.csv", index=False)
    print(tab.to_string(index=False))

    # ---------- 每类型对比 ----------
    cts = [ct for ct, g in tab.groupby("ct")
           if {"juvenile_3w", "mature_12w", "middle_52w", "aged_92w"} <= set(g["stage"])]
    crow = []
    for ct in cts:
        g = obs[obs["ct"] == ct]
        s = g[g["stage"] == "mature_12w"]
        if len(s) < MIN_N:
            continue
        rec = {"ct": ct, "n_12w": len(s)}
        for st, tag in [("juvenile_3w", "3w"), ("middle_52w", "52w"), ("aged_92w", "92w")]:
            t = g[g["stage"] == st]
            if len(t) < MIN_N:
                continue
            rec[f"n_{tag}"] = len(t)
            for col, key in [("M_coord", "M"), ("A_pan", "A_pan"), ("A_kid", "A_kid"),
                             ("sm_score", "sm")]:
                d = float(t[col].median() - s[col].median())
                sd_ref = float(s[col].std())
                rec[f"d{key}_{tag}"] = round(d, 4)
                rec[f"d{key}_{tag}_sd"] = round(d / sd_ref, 3) if sd_ref > 0 else np.nan
                p = stats.mannwhitneyu(t[col], s[col], alternative="two-sided").pvalue
                rec[f"p_{key}_{tag}"] = float(p)
        # 发育振幅 vs 老年位移（M）
        if "dM_3w" in rec and "dM_92w" in rec:
            rec["M_amp_3w_12w"] = round(-rec["dM_3w"], 4)
            rec["M_aging_ratio_92w"] = round(
                abs(rec["dM_92w"]) / max(abs(rec["dM_3w"]), 1e-9), 3)
        crow.append(rec)
    con = pd.DataFrame(crow)
    con.to_csv(rf"{RES}\kidney_dev_plateau_contrasts.csv", index=False)

    # ---------- 汇总 ----------
    lines = []
    lines.append("A1 收尾：GSE252772 肾发育-衰老全阶段 M 平台 vs A 持续漂移（task112）")
    lines.append("数据：data/processed/GSE252772_dualaxis.h5ad；X=log1p(CP10K) 3000 HVG")
    lines.append(f"A 签名覆盖率：pan-organ core 面板命中 up {hit_pan[0]}/363, dn {hit_pan[1]}/227；"
                 f"肾 A top500 面板命中 up {hit_kid[0]}/500, dn {hit_kid[1]}/500")
    lines.append("M_coord = 全数据 5 维 M-subspace z 均值（与肾参照 z 同尺度，0=全阶段均值）")
    lines.append("A 得分 = 面板内签名基因逐基因 z 后 mean(z_up)−mean(z_dn)；高=A 更老")
    lines.append(f"可评估类型（4 个关键阶段均 n>={MIN_N}）：{len(con)} 类")
    lines.append("")
    for tag in ["52w", "92w"]:
        if f"dM_{tag}" not in con.columns:
            continue
        sub = con.dropna(subset=[f"dM_{tag}", f"dA_pan_{tag}"])
        n = len(sub)
        lines.append(
            f"[12w → {tag}] 可评估 {n} 类："
            f"|ΔM|<0.1 z 的类数 {int((sub[f'dM_{tag}'].abs() < 0.1).sum())}/{n}；"
            f"ΔM 中位 {sub[f'dM_{tag}'].median():+.3f}（范围 {sub[f'dM_{tag}'].min():+.3f}~{sub[f'dM_{tag}'].max():+.3f}）；"
            f"ΔA_pan>0 类数 {int((sub[f'dA_pan_{tag}'] > 0).sum())}/{n}，"
            f"其中 p<0.05 {int(((sub[f'dA_pan_{tag}'] > 0) & (sub[f'p_A_pan_{tag}'] < 0.05)).sum())} 类；"
            f"ΔA_pan 中位 {sub[f'dA_pan_{tag}'].median():+.3f} z（12w 细胞级 SD 单位）")
        lines.append(
            f"  ΔA_kid>0 类数 {int((sub[f'dA_kid_{tag}'] > 0).sum())}/{n}，"
            f"其中 p<0.05 {int(((sub[f'dA_kid_{tag}'] > 0) & (sub[f'p_A_kid_{tag}'] < 0.05)).sum())} 类；"
            f"ΔA_kid 中位 {sub[f'dA_kid_{tag}'].median():+.3f} z")
    lines.append("")
    lines.append("逐类型（12w→92w）：")
    if "dM_92w" in con.columns:
        show = con[["ct", "n_12w", "n_92w", "dM_92w", "dM_92w_sd", "p_M_92w",
                    "dA_pan_92w", "dA_pan_92w_sd", "p_A_pan_92w",
                    "dA_kid_92w", "p_A_kid_92w", "dM_3w", "M_amp_3w_12w",
                    "M_aging_ratio_92w"]]
        lines.append(show.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 发育段 3w→12w 的 M 位移（M_amp_3w_12w）与成年段 12w→92w 的 |ΔM| 对比："
                 "M_aging_ratio_92w < 0.5 表示成年段 M 位移不到青春期成熟位移的一半（平台）。")
    lines.append("- A 轴：12w 为 SM-A 参照；92w 相对 12w 的 ΔA 即自然衰老 gap，"
                 "用于定义干预 R_SM = (A_old − A_treated)/(A_old − A_12w)。")
    txt = "\n".join(lines)
    with open(rf"{RES}\kidney_dev_plateau_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
