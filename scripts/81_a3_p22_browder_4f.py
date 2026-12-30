# -*- coding: utf-8 -*-
"""P22 执行（task103）：Browder et al. 2022 循环 4F 部分重编程 GSE190983 主臂
+ GSE190984（1 月）/ GSE190985（10 月）时程探索臂。

预注册：results/preregistered_prediction_card_p22.md（冻结于读取任何表达值前）。
口径：逐组织合并该组织全部样本 -> raw counts -> log1p(CPM) -> 组织内逐基因 z
-> A_sig = mean(z_up) - mean(z_dn)（pan-organ bulk core，up 363 / dn 227，鼠
symbol 大写直配）；Δ_t = mean(4F) − mean(Control)；单侧 Welch t（备择 Δ<0）；
Stouffer 合并 6 组织（z_reset = Σ norm.ppf(1−p_t)/√6，正向=复位证据）。
"""
from __future__ import annotations

import gzip
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
SIG = rf"{DIR}\results\panorgan_core_shell.csv"
GTF = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
TMP = rf"{DIR}\python\tmp_a3"
RES = rf"{DIR}\results"

TISSUES = ["Kidney", "Liver", "Lung", "Skeletal_Muscle", "Skin", "Spleen"]
TISSUES_984 = ["Kidney", "Liver", "Lung", "Muscle", "Skin", "Spleen"]


def load_ens2sym():
    """ENSMUSG（去版本号）→ symbol（大写）映射，取 GTF gene 行。"""
    m = {}
    with gzip.open(GTF, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attr = parts[8]
            gid = re.search(r'gene_id "([^"]+)"', attr)
            gn = re.search(r'gene_name "([^"]+)"', attr)
            if gid and gn:
                m[gid.group(1).split(".")[0]] = gn.group(1).upper()
    return m


def load_counts(path):
    with gzip.open(path, "rt", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
    df = pd.read_csv(path, sep="\t", header=None, skiprows=1,
                     names=["gene"] + header, index_col=0)
    return df


def score_tissue(df_sym, sig_up, sig_dn):
    """df_sym: genes x samples（raw counts, symbol index）→ A_sig per sample."""
    cpm = df_sym.div(df_sym.sum(axis=0), axis=1) * 1e6
    L = np.log1p(cpm)
    Z = L.sub(L.mean(axis=1), axis=0).div(
        L.std(axis=1, ddof=0).replace(0, 1.0), axis=0)
    up = [g for g in Z.index if g in sig_up]
    dn = [g for g in Z.index if g in sig_dn]
    return Z.loc[up].mean(axis=0) - Z.loc[dn].mean(axis=0), len(up), len(dn)


def stouffer(pvals):
    z = stats.norm.ppf(1.0 - np.clip(pvals, 1e-300, 1 - 1e-16))
    return float(np.sum(z) / np.sqrt(len(z)))


def contrast(cnt_sym, sig_up, sig_dn, tissue, prefix, g_treat, g_ctrl):
    """单组织两组合对比：合并两组样本统一 z 基准，Δ=mean(treat)−mean(ctrl)，单侧 Welch（Δ<0）。"""
    ct = [c for c in cnt_sym.columns if c.startswith(prefix + g_treat)]
    cc = [c for c in cnt_sym.columns if c.startswith(prefix + g_ctrl)]
    if len(ct) < 2 or len(cc) < 2:
        return None
    a_sig, nu, nd = score_tissue(cnt_sym[ct + cc], sig_up, sig_dn)
    vt = a_sig[ct].to_numpy()
    vc = a_sig[cc].to_numpy()
    delta = float(vt.mean() - vc.mean())
    tt = stats.ttest_ind(vt, vc, equal_var=False, alternative="less")
    return {"tissue": tissue, "n_treat": len(ct), "n_ctrl": len(cc),
            "mean_treat": round(float(vt.mean()), 4),
            "mean_ctrl": round(float(vc.mean()), 4),
            "delta": round(delta, 4),
            "p_one_sided": float(tt.pvalue),
            "n_up_hit": nu, "n_dn_hit": nd}


def main():
    ens2sym = load_ens2sym()
    sig = pd.read_csv(SIG)
    sig = sig[sig["status"] == "core"]
    sig_up = set(sig.loc[sig["direction"] == "up", "gene"].astype(str).str.upper())
    sig_dn = set(sig.loc[sig["direction"] == "dn", "gene"].astype(str).str.upper())
    print(f"signature core: up {len(sig_up)} / dn {len(sig_dn)}")

    # ---------- 主臂 GSE190983（7 个月） ----------
    cnt = load_counts(rf"{TMP}\GSE190983_count.tsv.gz")
    sym = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in cnt.index],
                    index=cnt.index)
    print(f"GSE190983 counts: {cnt.shape}; mapped symbols: {sym.notna().mean():.3f}")
    cnt_sym = cnt.loc[sym.notna()].copy()
    cnt_sym.index = sym[sym.notna()].values
    cnt_sym = cnt_sym.groupby(level=0).sum()

    hit_up = len([g for g in cnt_sym.index if g in sig_up])
    hit_dn = len([g for g in cnt_sym.index if g in sig_dn])
    print(f"signature hit: up {hit_up}/{len(sig_up)} ({hit_up/len(sig_up):.2%}), "
          f"dn {hit_dn}/{len(sig_dn)} ({hit_dn/len(sig_dn):.2%})")
    match_ok = (hit_up / len(sig_up) >= 0.60) and (hit_dn / len(sig_dn) >= 0.60)

    rows = []
    for t in TISSUES:
        cols = [c for c in cnt_sym.columns if c.startswith(t + "_")]
        c4f = [c for c in cols if "_4F_" in c]
        cctl = [c for c in cols if "_Control_" in c]
        if len(c4f) == 0 or len(cctl) == 0:
            print(f"  {t}: missing groups ({len(c4f)} 4F / {len(cctl)} Control)")
            continue
        a_sig, nu, nd = score_tissue(cnt_sym[c4f + cctl], sig_up, sig_dn)
        v4 = a_sig[c4f].to_numpy()
        vc = a_sig[cctl].to_numpy()
        delta = float(v4.mean() - vc.mean())
        tt = stats.ttest_ind(v4, vc, equal_var=False, alternative="less")
        rows.append({"tissue": t, "n_4F": len(c4f), "n_control": len(cctl),
                     "mean_4F": round(float(v4.mean()), 4),
                     "mean_control": round(float(vc.mean()), 4),
                     "delta": round(delta, 4),
                     "p_one_sided": float(tt.pvalue),
                     "n_up_hit": nu, "n_dn_hit": nd})
        print(f"  {t:15s} Δ={delta:+.4f}  p={tt.pvalue:.4g}  "
              f"(4F {v4.mean():+.3f} vs ctl {vc.mean():+.3f})")

    df = pd.DataFrame(rows)
    z_comb = stouffer(df["p_one_sided"].to_numpy()) if len(df) == 6 else np.nan
    p_comb = 1 - stats.norm.cdf(z_comb)
    n_neg = int((df["delta"] < 0).sum())

    if not match_ok:
        verdict = "NOT-TESTABLE"
    elif n_neg >= 4 and p_comb < 0.05:
        verdict = "SUPPORTED"
    elif n_neg >= 4 and p_comb < 0.5:
        verdict = "PARTIAL"
    else:
        verdict = "NOT SUPPORTED"

    df.to_csv(rf"{RES}\a3_p22_browder_4f.csv", index=False)

    lines = []
    lines.append("P22 前瞻预测卡执行结果（task103）")
    lines.append("预注册：results/preregistered_prediction_card_p22.md")
    lines.append("数据：GSE190983（7 月循环 4F vs 对照；6 组织 × 5/5）")
    lines.append(f"签名命中：up {hit_up}/{len(sig_up)}, dn {hit_dn}/{len(sig_dn)}")
    lines.append(f"Δ<0 组织数：{n_neg}/6；合并单侧 Stouffer z={z_comb:.3f} "
                 f"(p={p_comb:.4g})")
    lines.append(f"判定（冻结判据）：{verdict}")
    lines.append("")
    lines.append(df.to_string(index=False))

    # 预测 2（探索）：spleen/liver/lung 复位深度 |Δ| vs muscle/skin
    m2 = {"Spleen": "Spleen", "Liver": "Liver", "Lung": "Lung",
          "Skeletal_Muscle": "Skeletal_Muscle", "Skin": "Skin"}
    d2 = df.set_index("tissue")["delta"].to_dict()
    grp_imm = [abs(d2[t]) for t in ["Spleen", "Liver", "Lung"] if t in d2]
    grp_str = [abs(d2[t]) for t in ["Skeletal_Muscle", "Skin"] if t in d2]
    lines.append("")
    lines.append("预测 2（探索性）：免疫-炎症组织 mean|Δ| = "
                 f"{np.mean(grp_imm):.3f} (spleen/liver/lung) vs 肌皮 "
                 f"{np.mean(grp_str):.3f} (muscle/skin) -> "
                 + ("一致" if np.mean(grp_imm) > np.mean(grp_str) else "不一致"))
    lines.append("预测 4（探索性）：间歇循环 4F 方向——Δ<0 于 "
                 f"{n_neg}/6 组织（方向与 Hishida 持续 4F 的 oldward 相反），"
                 f"但合并检验 p={p_comb:.3f}，仅方向性、未达显著")

    # ---------- 探索臂 GSE190984（1 个月臂） ----------
    p984 = rf"{TMP}\GSE190984_count.tsv.gz"
    rows984 = []
    df984 = df985 = None
    nneg984 = nneg985 = None
    p984c = p985c = None
    if os.path.exists(p984):
        c984 = load_counts(p984)
        s984 = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in c984.index],
                         index=c984.index)
        c984 = c984.loc[s984.notna()].copy()
        c984.index = s984[s984.notna()].values
        c984 = c984.groupby(level=0).sum()
        print(f"\nGSE190984 counts: {c984.shape}")
        for t in TISSUES_984:
            r = contrast(c984, sig_up, sig_dn, t, f"Old_{t}_",
                         "dox-treated_", "non-dox_")
            if r is not None:
                rows984.append(r)
                print(f"  984 {t:15s} Δ={r['delta']:+.4f} p={r['p_one_sided']:.4g} "
                      f"(dox {r['mean_treat']:+.3f} vs non {r['mean_ctrl']:+.3f})")
        if rows984:
            df984 = pd.DataFrame(rows984)
            df984.to_csv(rf"{RES}\a3_p22_browder_4f_explore_984.csv", index=False)
            z984 = stouffer(df984["p_one_sided"].to_numpy())
            p984c = 1 - stats.norm.cdf(z984)
            nneg984 = int((df984["delta"] < 0).sum())
            lines.append("")
            lines.append("探索臂 GSE190984（1 月臂，25→26 月龄；old dox-treated − "
                         "old non-dox；3/3 × 6 组织）")
            lines.append(f"Δ<0 组织数：{nneg984}/6；合并单侧 Stouffer z={z984:.3f} "
                         f"(p={p984c:.4g})")
            lines.append(df984.to_string(index=False))
    else:
        lines.append("")
        lines.append("探索臂 GSE190984：计数文件未下载，NOT-TESTABLE")

    # ---------- 探索臂 GSE190985（10 个月臂） ----------
    p985 = rf"{TMP}\GSE190985_counts.tsv.gz"
    rows985 = []
    rows985_b6 = []
    if os.path.exists(p985):
        try:
            c985 = load_counts(p985)
        except Exception as e:
            print("GSE190985 load failed:", repr(e))
            c985 = None
        if c985 is not None:
            s985 = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in c985.index],
                             index=c985.index)
            c985 = c985.loc[s985.notna()].copy()
            c985.index = s985[s985.notna()].values
            c985 = c985.groupby(level=0).sum()
            print(f"\nGSE190985 counts: {c985.shape}")
            for t in TISSUES:
                r = contrast(c985, sig_up, sig_dn, t, f"4F_{t}_",
                             "dox-treated_", "non-dox_")
                if r is not None:
                    rows985.append(r)
                    print(f"  985 4F {t:15s} Δ={r['delta']:+.4f} "
                          f"p={r['p_one_sided']:.4g} (dox {r['mean_treat']:+.3f} "
                          f"vs non {r['mean_ctrl']:+.3f})")
                rb = contrast(c985, sig_up, sig_dn, t, f"B6_{t}_",
                              "dox-treated_", "non-dox_")
                if rb is not None:
                    rows985_b6.append(rb)
        if rows985:
            df985 = pd.DataFrame(rows985)
            df985.to_csv(rf"{RES}\a3_p22_browder_4f_explore_985.csv", index=False)
            z985 = stouffer(df985["p_one_sided"].to_numpy())
            p985c = 1 - stats.norm.cdf(z985)
            nneg985 = int((df985["delta"] < 0).sum())
            lines.append("")
            lines.append("探索臂 GSE190985（10 月臂，12→22 月龄；4F dox-treated − "
                         "4F non-dox；3/3 × 6 组织）")
            lines.append(f"Δ<0 组织数：{nneg985}/6；合并单侧 Stouffer z={z985:.3f} "
                         f"(p={p985c:.4g})")
            lines.append(df985.to_string(index=False))
        if rows985_b6:
            dfb = pd.DataFrame(rows985_b6)
            dfb.to_csv(rf"{RES}\a3_p22_browder_4f_explore_985_b6.csv", index=False)
            zb = stouffer(dfb["p_one_sided"].to_numpy())
            pb = 1 - stats.norm.cdf(zb)
            nnegb = int((dfb["delta"] < 0).sum())
            lines.append("")
            lines.append("post-hoc 非预注册对照：GSE190985 B6 dox-treated − B6 "
                         "non-dox（dox 单独效应，2/2 × 6 组织）")
            lines.append(f"Δ<0 组织数：{nnegb}/6；合并单侧 Stouffer z={zb:.3f} "
                         f"(p={pb:.4g})")
            lines.append(dfb.to_string(index=False))
    else:
        lines.append("")
        lines.append("探索臂 GSE190985：计数文件未下载，NOT-TESTABLE")

    if df984 is not None and df985 is not None:
        def mabs(d):
            neg = d.loc[d["delta"] < 0, "delta"].abs()
            return float(neg.mean()) if len(neg) else 0.0
        m984, m983, m985 = mabs(df984), mabs(df), mabs(df985)
        c1 = "一致" if (nneg984 < n_neg or m984 < m983) else "不一致"
        c2 = "一致" if nneg985 >= 4 else "不一致"
        lines.append("")
        lines.append(f"预测 3（探索性时程）：1 月臂 Δ<0 {nneg984}/6 (p={p984c:.3g}) vs "
                     f"7 月臂 {n_neg}/6 (p={p_comb:.3g})；负向组织 mean|Δ| "
                     f"1 月 {m984:.3f} vs 7 月 {m983:.3f} -> 1 月更弱：{c1}"
                     f"（组织数 {'更少' if nneg984 < n_neg else '不更少'}，幅度 "
                     f"{'更小' if m984 < m983 else '不更小'}）")
        lines.append(f"　　　　　　　 10 月臂 Δ<0 {nneg985}/6 (p={p985c:.3g})，"
                     f"方向一致：{c2}")

    with open(rf"{RES}\a3_p22_browder_4f_summary.txt", "w",
              encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"\nΔ<0: {n_neg}/6; Stouffer z={z_comb:.3f} p={p_comb:.4g} -> {verdict}")


if __name__ == "__main__":
    main()
