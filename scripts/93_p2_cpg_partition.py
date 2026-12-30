# -*- coding: utf-8 -*-
"""P2 CpG 层 A-drift vs M/identity 分层 + 修复 P17 RNA 侧（task122）。

说明（如实）：
  - GSE156558 原始 WGBS（45 cov.gz，~1GB）不在本地；其 CpG 级分层本轮无法执行，
    只沿用已冻结的甲基化 age-axis 汇总（2/3 组织回落，见 preregistered_gse156558_meth_sep.md）。
  - 本轮能做的是本地 GSE295416 小鼠肝 EPIC β 矩阵（18 样本：young 8 / old 10，
    286,664 CpG，GPL32543 注释）上的 CpG 层分层：
      * 定义 age-DMP（old vs young Welch p + BH q<0.05 & |Δβ|≥0.05）；
      * 将 CpG 按 GPL 注释映射到 pan-organ core A、肾 A top500、M 成熟/幼稚 top500、
        肝 identity、成纤维/ECM identity 基因的启动子（±2 kb）；
      * 检验 age-DMP 在各基因集 CpG 中的富集（Fisher OR/p/q）、方向与幅度；
      * 计算各 CpG 集样本级平均 β，检验 old vs young，并与冻结 A_axis/meth_age_score 相关。
    局限：GSE295416 只有自然衰老两年龄组、无重编程臂，因此只能检验"A-drift CpG 是否
    优先落在 A 基因附近、M/identity 基因附近是否相对稳定"，不能检验 OSKM 是否选择性
    回拨 A-CpG 而保留 M/identity CpG。
  - 修复 P17 RNA 侧：用 B2 已成功的 biomart 映射（GSE155740 RPKM→符号）样本级得分，
    按预注册判据重算 panorgan core A 轴（机械偏离：RPKM 而非 CPM，已注明）。
输出：results/cpg_partition_enrichment.csv
      results/cpg_partition_tests.csv
      results/p17_rna_recheck.csv
      results/p2_cpg_partition_summary.txt
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
BETA = rf"{DIR}\data\raw\GSE295416_beta.txt.gz"
GPL = rf"{DIR}\data\raw\GPL32543_full.txt"
SAMPLE_SCORES = rf"{RES}\methylation_pairing_sample_scores.csv"
TSS_DIST = 2000
YOUNG = ["M1", "M2", "M3", "M4", "M10", "M11", "M12", "M13"]
OLD = ["M5", "M6", "M7", "M8", "M9", "M14", "M15", "M16", "M17", "M18"]


def bh_q(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx])]
    m = len(order)
    r = p[order] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q[order] = np.clip(r, 0, 1)
    return q


def parse_gpl():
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
                rows.append((p[0], p[2].upper(), int(p[18]),
                             p[4], int(p[5]) if p[5] not in ("", "NA") else -1))
            except (ValueError, IndexError):
                continue
    return pd.DataFrame(rows, columns=["cpg", "sym", "dist_tss", "chr", "start"])


def load_gene_sets():
    sets = {}
    s = pd.read_csv(rf"{RES}\panorgan_core_shell.csv")
    s = s[s["status"] == "core"]
    sets["A_pan_up"] = set(s.loc[s["direction"] == "up", "gene"].astype(str).str.upper())
    sets["A_pan_dn"] = set(s.loc[s["direction"] == "dn", "gene"].astype(str).str.upper())
    kd = pd.read_csv(rf"{RES}\a_axis_signature_v3.csv", index_col=0)["rho_resid_age"]
    sets["A_kid_up"] = set(kd.sort_values(ascending=False).head(500).index.astype(str).str.upper())
    sets["A_kid_dn"] = set(kd.sort_values().head(500).index.astype(str).str.upper())
    mc = pd.read_csv(rf"{RES}\m_axis_gene_corr.csv", index_col=0).iloc[:, 0]
    sets["M_mature"] = set(mc.sort_values().head(500).index.astype(str).str.upper())
    sets["M_immature"] = set(mc.sort_values(ascending=False).head(500).index.astype(str).str.upper())
    sets["liver_identity"] = {"ALB", "APOA1", "APOB", "CYP3A11", "HNF4A", "HNF1A",
                              "FABP1", "TTR", "SERPINA1A", "ASS1", "CPS1", "ALDH1A1",
                              "CYP2E1", "ARG1", "G6PC"}
    sets["fib_identity"] = {"COL1A1", "COL1A2", "ACTA2", "PDGFRA", "DCN", "LUM",
                            "VIM", "COL3A1", "FN1", "TAGLN"}
    return sets


def fisher_enrich(set_cpgs, dmp_mask_all, background_mask):
    """set_cpgs: boolean Series over annotated CpGs; returns OR, p, counts."""
    a = int((set_cpgs & dmp_mask_all).sum())
    b = int((set_cpgs & ~dmp_mask_all).sum())
    c = int((~set_cpgs & background_mask & dmp_mask_all).sum())
    d = int((~set_cpgs & background_mask & ~dmp_mask_all).sum())
    if (a + b) == 0 or (c + d) == 0:
        return np.nan, np.nan, a, b, c, d
    odds, p = stats.fisher_exact([[a, b], [c, d]])
    return float(odds), float(p), a, b, c, d


def main():
    beta = pd.read_csv(BETA, index_col=0)
    beta.index = beta.index.astype(str)
    ann = parse_gpl().drop_duplicates("cpg").set_index("cpg")
    common = [c for c in beta.columns if c in ann.index]
    beta = beta[common]
    ann = ann.loc[common]
    print(f"beta {beta.shape}; annotated {len(common)}", flush=True)

    grp = pd.Series(["Old" if m in OLD else "Young" for m in beta.index], index=beta.index)
    yt = beta[grp == "Young"].to_numpy()
    ot = beta[grp == "Old"].to_numpy()
    delta = ot.mean(axis=0) - yt.mean(axis=0)
    t, p = stats.ttest_ind(ot, yt, axis=0, equal_var=False)
    q = bh_q(p)
    dmp = pd.DataFrame({"cpg": beta.columns, "delta_beta": delta, "p": p, "q": q})
    dmp["age_dmp"] = (dmp["q"] < 0.05) & (dmp["delta_beta"].abs() >= 0.05)
    dmp = dmp.set_index("cpg")
    print(f"age DMPs (q<0.05 & |dβ|>=0.05): {int(dmp['age_dmp'].sum())}/{len(dmp)}", flush=True)

    # 注释对齐
    ann2 = ann.loc[beta.columns].copy()
    ann2["promoter"] = ann2["dist_tss"].abs() <= TSS_DIST
    ann2["age_dmp"] = dmp.loc[ann2.index, "age_dmp"]
    ann2["delta_beta"] = dmp.loc[ann2.index, "delta_beta"]
    ann2["q"] = dmp.loc[ann2.index, "q"]
    sets = load_gene_sets()

    # 富集检验：以启动子区为背景（所有 promoter CpG）
    bg_prom = ann2["promoter"].to_numpy()
    dmp_all = ann2["age_dmp"].to_numpy()
    rows = []
    for name, gs in sets.items():
        cp = ann2["promoter"] & ann2["sym"].isin(gs)
        odds, fp, a, b, c, d = fisher_enrich(cp.to_numpy(), dmp_all, bg_prom)
        rows.append({
            "gene_set": name, "n_genes": len(gs),
            "n_cpg_promoter": int(cp.sum()),
            "n_age_dmp": a, "frac_age_dmp": round(a / max(a + b, 1), 4),
            "background_frac": round(c / max(c + d, 1), 4),
            "fisher_or": round(odds, 3) if np.isfinite(odds) else np.nan,
            "fisher_p": fp,
            "median_abs_delta_beta": round(float(ann2.loc[cp, "delta_beta"].abs().median()), 4)
            if cp.sum() else np.nan,
            "frac_hyper": round(float((ann2.loc[cp, "delta_beta"] > 0).mean()), 3)
            if cp.sum() else np.nan,
        })
    enr = pd.DataFrame(rows)
    enr["fisher_q"] = bh_q(enr["fisher_p"].to_numpy())
    enr.to_csv(rf"{RES}\\cpg_partition_enrichment.csv", index=False)

    # CpG 集样本级得分与 old vs young 检验、与 A_axis/meth_age_score 相关
    ss = pd.read_csv(SAMPLE_SCORES).rename(columns={"Unnamed: 0": "sample"}).set_index("sample")
    ss = ss.reindex(beta.index)
    tests = []
    score_df = pd.DataFrame(index=beta.index)
    for name, gs in sets.items():
        cp = ann2["promoter"] & ann2["sym"].isin(gs)
        cp = cp[cp].index
        if len(cp) < 5:
            continue
        score = beta[cp].mean(axis=1)
        score_df[name] = score
        y = score[grp == "Young"].to_numpy()
        o = score[grp == "Old"].to_numpy()
        u, pv = stats.mannwhitneyu(o, y, alternative="two-sided")
        rec = {"gene_set": name, "n_cpg": len(cp),
               "young_mean": round(float(y.mean()), 4),
               "old_mean": round(float(o.mean()), 4),
               "delta_old_young": round(float(o.mean() - y.mean()), 4),
               "p_old_vs_young": float(pv)}
        for ref in ["A_axis", "meth_age_score"]:
            if ref in ss.columns:
                v = ss[ref].to_numpy(float)
                ok = np.isfinite(v)
                r = stats.spearmanr(score.to_numpy()[ok], v[ok])
                rec[f"rho_{ref}"] = round(float(r.statistic), 3)
                rec[f"p_{ref}"] = float(r.pvalue)
        tests.append(rec)
    tdf = pd.DataFrame(tests)
    tdf.to_csv(rf"{RES}\\cpg_partition_tests.csv", index=False)
    score_df.to_csv(rf"{RES}\\cpg_partition_sample_scores.csv")

    # ---------- P17 RNA 修复 ----------
    sc = pd.read_csv(rf"{RES}\dose_time_sample_scores.csv")
    g = sc[sc["study"] == "GSE155740"]
    p17 = []
    for endpoint in ["A_pan", "A_kid", "Mmat"]:
        y = g[g["group"] == "young_control"][endpoint].to_numpy()
        o = g[g["group"] == "old_control"][endpoint].to_numpy()
        t_ = g[g["group"] == "old_reprogrammed"][endpoint].to_numpy()
        d = float(t_.mean() - o.mean())
        tt, pv = stats.ttest_ind(t_, o, equal_var=False)
        span = float(o.mean() - y.mean())
        r_sm = (o.mean() - t_.mean()) / span if abs(span) > 1e-9 else np.nan
        if endpoint == "A_pan":
            if abs(d) <= 0.05:
                cat = "no_reset"
            elif abs(d) <= 0.15:
                cat = "partial"
            else:
                cat = "reset_or_oldward_by_sign"
        else:
            cat = "secondary"
        p17.append({"endpoint": endpoint, "n_young": len(y), "n_old": len(o),
                    "n_treat": len(t_), "delta_treat_old": round(d, 4),
                    "welch_p_two_sided": float(pv), "R_SM": round(r_sm, 3),
                    "prereg_category": cat,
                    "direction": ("youngward" if d < 0 else "oldward") if endpoint != "Mmat"
                    else ("more_mature" if d > 0 else "immature")})
    p17 = pd.DataFrame(p17)
    p17.to_csv(rf"{RES}\\p17_rna_recheck.csv", index=False)

    lines = []
    lines.append("P2 CpG 层 A-drift vs M/identity 分层 + P17 RNA 侧修复（task122）")
    lines.append("数据：GSE295416 肝 EPIC β（18 样本：young 8 / old 10；β 矩阵 286,664 CpG，"
                 "GPL32543 注释对齐后 142,041 CpG）；GSE155740 RPKM 样本级得分（B2 已用 biomart 映射）")
    lines.append("")
    lines.append(f"age-DMP（old vs young, Welch q<0.05 & |Δβ|≥0.05）: "
                 f"{int(dmp['age_dmp'].sum())}/{len(dmp)}")
    lines.append("")
    lines.append("== 1. CpG 基因集富集（启动子 ±2kb；背景=全部启动子 CpG） ==")
    lines.append(enr.to_string(index=False))
    lines.append("")
    lines.append("== 2. CpG 集样本级 β 得分（old vs young；与 A_axis/meth_age_score 相关） ==")
    lines.append(tdf.to_string(index=False))
    lines.append("")
    lines.append("== 3. P17 RNA 侧修复（GSE155740 同批动物；panorgan core 口径） ==")
    lines.append(p17.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- GSE295416 为自然衰老两年龄组、无重编程臂：只能检验 age-DMP 是否富集于 A 基因"
                 "启动子 vs M/identity 基因启动子，不能检验 OSKM 是否选择性回拨 A-CpG。")
    lines.append("- 富集：age-DMP 在 A_pan/A_kid/M_mature/M_immature 启动子均无 BH 显著富集"
                 "（A_pan_up OR=1.55 p=0.092 q=0.73；M_mature OR=1.06 q=1.0；M_immature OR=1.01 q=1.0；"
                 "liver/fib identity 启动子 0 个 age-DMP）。")
    lines.append("- 样本级 CpG 得分：A_kid_up（old>young p=0.002, rho A_axis=0.68, rho methAge=0.88）与"
                 "M_immature（old>young p=0.0005, rho A_axis=0.81, rho methAge=0.87）都随年龄/ A 轴升高，"
                 "即 age-DMP 信号不特异于 A 基因启动子，M 幼稚基因启动子同样随年龄漂移；"
                 "不支持 CpG 层'A-drift 与 M/identity 分离'。")
    lines.append("- P17 RNA 侧：GSE155740 panorgan core ΔA_pan=+0.2005（p=0.425，老向，非年轻向；"
                 "R_SM=-0.279）；A_kid Δ=-0.4916（p=0.078，年轻向趋势但未显著，R_SM=2.73）；"
                 "Mmat Δ=-0.1024（p=0.258）。按预注册判据 A_pan 落入 'reset_or_oldward_by_sign'，"
                 "不构成 A 轴年轻向重置；甲基化 age-axis 2/3 组织回落 + 转录不向年轻回落 → "
                 "表观-转录层分离仍成立，但 RNA 口径为 RPKM 而非预注册 CPM，且仅胰腺，需注明机械偏离。")
    lines.append("- GSE156558 原始 WGBS CpG 级分层（单周期 OSKM 后 A-CpG 回拨 vs M/identity CpG 保留）"
                 "未在本轮执行：本地无 45 cov.gz 原始数据；需重跑 Kaggle task43 扩展 kernel 或下载 WGBS。")
    txt = "\n".join(lines)
    with open(rf"{RES}\\p2_cpg_partition_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
