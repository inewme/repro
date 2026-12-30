# -*- coding: utf-8 -*-
"""P23 走廊分析 (iv)：Browder 循环 4F bulk 双签名（A 轴 + M 发育签名）（task109）。

问题：在 1/7/10 月循环 4F 臂中，A 轴是否向 3 月龄（性成熟刚达成参照）方向
移动，而 M 发育签名保持不变（或越界向幼稚方向）？

数据：GSE190983（7 月臂，主）、GSE190984（1 月臂，含 3 月龄 young）、
GSE190985（10 月臂，4F/B6 × dox/non-dox）。临时计数文件在
python/tmp_p23/（不提交）。
签名：
  - A：pan-organ bulk core（results/panorgan_core_shell.csv, status=core；
    up 363 / dn 227）；
  - M：results/m_axis_gene_corr.csv 的 M_coord 相关 top 500 正/负；
    m_imm=正相关 top500（幼稚高），m_mat=负相关 top500（成熟高）；
    M_mat_score = mean(z_mat) - mean(z_imm)（高=更成熟）。
口径：逐组织（该臂该组织全部样本）raw counts → CPM → log1p → 逐基因 z
（ddof=0）→ 签名得分；对比用 Welch 单侧（A：备择 Δ<0，年轻向）。
R_SM_A（仅 984，有 3 月龄 young 参照）= (old_non − dox)/(old_non − young)。
输出：results/browder_bulk_corridor.csv,
      results/browder_bulk_corridor_summary.txt
"""
from __future__ import annotations

import gzip
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
SIG_A = rf"{DIR}\results\panorgan_core_shell.csv"
M_CORR = rf"{DIR}\results\m_axis_gene_corr.csv"
GTF = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
TMP = rf"{DIR}\python\tmp_p23"
RES = rf"{DIR}\results"
TISSUES = ["Kidney", "Liver", "Lung", "Skeletal_Muscle", "Skin", "Spleen"]
TISSUES_984 = ["Kidney", "Liver", "Lung", "Muscle", "Skin", "Spleen"]
N_TOP = 500


def load_ens2sym():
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


def load_signatures():
    sig = pd.read_csv(SIG_A)
    sig = sig[sig["status"] == "core"]
    a_up = set(sig.loc[sig["direction"] == "up", "gene"].astype(str).str.upper())
    a_dn = set(sig.loc[sig["direction"] == "dn", "gene"].astype(str).str.upper())
    mc = pd.read_csv(M_CORR, index_col=0).iloc[:, 0]
    m_imm = set(mc.sort_values(ascending=False).head(N_TOP).index.astype(str).str.upper())
    m_mat = set(mc.sort_values().head(N_TOP).index.astype(str).str.upper())
    return a_up, a_dn, m_imm, m_mat


def score_block(cnt_sym, cols, a_up, a_dn, m_imm, m_mat):
    """cols 的样本统一 z 基准 → 返回 A_sig, M_mat_score, M_imm 与命中数。"""
    sub = cnt_sym[cols]
    cpm = sub.div(sub.sum(axis=0), axis=1) * 1e6
    L = np.log1p(cpm)
    Z = L.sub(L.mean(axis=1), axis=0).div(
        L.std(axis=1, ddof=0).replace(0, 1.0), axis=0)
    idx = Z.index
    up = [g for g in idx if g in a_up]
    dn = [g for g in idx if g in a_dn]
    imm = [g for g in idx if g in m_imm]
    mat = [g for g in idx if g in m_mat]
    A = Z.loc[up].mean(axis=0) - Z.loc[dn].mean(axis=0)
    Mmat = Z.loc[mat].mean(axis=0) - Z.loc[imm].mean(axis=0)
    Mimm = Z.loc[imm].mean(axis=0)
    return A, Mmat, Mimm, (len(up), len(dn), len(imm), len(mat))


def prep_cnt(acc_file, ens2sym):
    cnt = load_counts(rf"{TMP}\{acc_file}")
    sym = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in cnt.index],
                    index=cnt.index)
    cnt_sym = cnt.loc[sym.notna()].copy()
    cnt_sym.index = sym[sym.notna()].values
    return cnt_sym.groupby(level=0).sum()


def welch_less(x, y):
    if len(x) < 2 or len(y) < 2:
        return np.nan
    return float(stats.ttest_ind(x, y, equal_var=False, alternative="less").pvalue)


def main():
    ens2sym = load_ens2sym()
    a_up, a_dn, m_imm, m_mat = load_signatures()
    print(f"A: up {len(a_up)} dn {len(a_dn)}; M: imm {len(m_imm)} mat {len(m_mat)}")
    rows = []
    hits_info = {}

    # ---------- 7 月臂 GSE190983 ----------
    c983 = prep_cnt("GSE190983_count.tsv.gz", ens2sym)
    for t in TISSUES:
        cols = [c for c in c983.columns if c.startswith(t + "_")]
        c4f = [c for c in cols if "_4F_" in c]
        cctl = [c for c in cols if "_Control_" in c]
        if not c4f or not cctl:
            continue
        A, Mm, Mi, hits = score_block(c983, c4f + cctl, a_up, a_dn, m_imm, m_mat)
        hits_info.setdefault("983", hits)
        v4, vc = A[c4f].to_numpy(), A[cctl].to_numpy()
        m4, mc = Mm[c4f].to_numpy(), Mm[cctl].to_numpy()
        rows.append({
            "arm": "7m_190983", "tissue": t, "contrast": "4F-Control",
            "n_treat": len(c4f), "n_ctrl": len(cctl),
            "A_treat": round(float(v4.mean()), 4), "A_ctrl": round(float(vc.mean()), 4),
            "delta_A": round(float(v4.mean() - vc.mean()), 4),
            "p_A_one_sided": welch_less(v4, vc),
            "Mmat_treat": round(float(m4.mean()), 4), "Mmat_ctrl": round(float(mc.mean()), 4),
            "delta_Mmat": round(float(m4.mean() - mc.mean()), 4),
            "p_Mmat_two_sided": float(stats.ttest_ind(m4, mc, equal_var=False).pvalue),
        })

    # ---------- 1 月臂 GSE190984（含 3 月龄 young） ----------
    c984 = prep_cnt("GSE190984_count.tsv.gz", ens2sym)
    for t in TISSUES_984:
        c_y = [c for c in c984.columns if c.startswith(f"Young_{t}_non-dox_")]
        c_on = [c for c in c984.columns if c.startswith(f"Old_{t}_non-dox_")]
        c_od = [c for c in c984.columns if c.startswith(f"Old_{t}_dox-treated_")]
        if not (c_y and c_on and c_od):
            continue
        A, Mm, Mi, hits = score_block(c984, c_y + c_on + c_od, a_up, a_dn, m_imm, m_mat)
        hits_info.setdefault("984", hits)
        ay, aon, aod = A[c_y].to_numpy(), A[c_on].to_numpy(), A[c_od].to_numpy()
        my, mon, mod = Mm[c_y].to_numpy(), Mm[c_on].to_numpy(), Mm[c_od].to_numpy()
        # 衰老 gap（old non-dox − young）
        rows.append({
            "arm": "1m_190984", "tissue": t, "contrast": "old_non-young3m",
            "n_treat": len(c_on), "n_ctrl": len(c_y),
            "A_treat": round(float(aon.mean()), 4), "A_ctrl": round(float(ay.mean()), 4),
            "delta_A": round(float(aon.mean() - ay.mean()), 4),
            "p_A_one_sided": np.nan,
            "Mmat_treat": round(float(mon.mean()), 4), "Mmat_ctrl": round(float(my.mean()), 4),
            "delta_Mmat": round(float(mon.mean() - my.mean()), 4),
            "p_Mmat_two_sided": float(stats.ttest_ind(mon, my, equal_var=False).pvalue),
        })
        # dox 处理对比 + R_SM
        denom = float(aon.mean() - ay.mean())
        rsm = (float(aon.mean() - aod.mean()) / denom) if abs(denom) > 1e-9 else np.nan
        rows.append({
            "arm": "1m_190984", "tissue": t, "contrast": "old_dox-old_non",
            "n_treat": len(c_od), "n_ctrl": len(c_on),
            "A_treat": round(float(aod.mean()), 4), "A_ctrl": round(float(aon.mean()), 4),
            "delta_A": round(float(aod.mean() - aon.mean()), 4),
            "p_A_one_sided": welch_less(aod, aon),
            "Mmat_treat": round(float(mod.mean()), 4), "Mmat_ctrl": round(float(mon.mean()), 4),
            "delta_Mmat": round(float(mod.mean() - mon.mean()), 4),
            "p_Mmat_two_sided": float(stats.ttest_ind(mod, mon, equal_var=False).pvalue),
            "R_SM_A": round(rsm, 3) if np.isfinite(rsm) else np.nan,
            "A_young3m": round(float(ay.mean()), 4),
            "Mmat_young3m": round(float(my.mean()), 4),
        })

    # ---------- 10 月臂 GSE190985 ----------
    c985 = prep_cnt("GSE190985_counts.tsv.gz", ens2sym)
    for t in TISSUES:
        cols = [c for c in c985.columns if f"_{t}_" in c]
        if not cols:
            continue
        A, Mm, Mi, hits = score_block(c985, cols, a_up, a_dn, m_imm, m_mat)
        hits_info.setdefault("985", hits)
        for strain in ["4F", "B6"]:
            cd = [c for c in cols if c.startswith(f"{strain}_{t}_dox-treated_")]
            cn = [c for c in cols if c.startswith(f"{strain}_{t}_non-dox_")]
            if not cd or not cn:
                continue
            ad, an = A[cd].to_numpy(), A[cn].to_numpy()
            md, mn = Mm[cd].to_numpy(), Mm[cn].to_numpy()
            rows.append({
                "arm": "10m_190985", "tissue": t, "contrast": f"{strain}_dox-{strain}_non",
                "n_treat": len(cd), "n_ctrl": len(cn),
                "A_treat": round(float(ad.mean()), 4), "A_ctrl": round(float(an.mean()), 4),
                "delta_A": round(float(ad.mean() - an.mean()), 4),
                "p_A_one_sided": welch_less(ad, an),
                "Mmat_treat": round(float(md.mean()), 4), "Mmat_ctrl": round(float(mn.mean()), 4),
                "delta_Mmat": round(float(md.mean() - mn.mean()), 4),
                "p_Mmat_two_sided": float(stats.ttest_ind(md, mn, equal_var=False).pvalue),
            })

    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\browder_bulk_corridor.csv", index=False)

    lines = []
    lines.append("P23 走廊分析 (iv)：Browder 循环 4F bulk 双签名（task109）")
    lines.append("A 签名 = pan-organ bulk core（up 363 / dn 227）；M 签名 = m_axis_gene_corr top500 正(imm)/负(mat)，Mmat=mean(z_mat)-mean(z_imm)（高=更成熟）")
    lines.append("口径：逐组织 raw counts→CPM→log1p→逐基因 z(ddof=0)→得分；A 单侧 Welch（备择 Δ<0）")
    for k, v in hits_info.items():
        lines.append(f"命中（{k}）：A up {v[0]}/363, dn {v[1]}/227; M imm {v[2]}/500, mat {v[3]}/500")
    lines.append("")
    lines.append(out.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 7 月臂：ΔA<0 组织数 = "
                 f"{int((out[(out['arm']=='7m_190983')]['delta_A'] < 0).sum())}/6；"
                 "ΔMmat 符号与显著性见逐行。")
    sub984 = out[(out["arm"] == "1m_190984") & (out["contrast"] == "old_dox-old_non")]
    lines.append("- 1 月臂（dox vs old non-dox）：ΔA<0 组织数 = "
                 f"{int((sub984['delta_A'] < 0).sum())}/6；"
                 f"R_SM_A 范围 {sub984['R_SM_A'].min():.3f}–{sub984['R_SM_A'].max():.3f}"
                 "（正=向 3 月龄 young 方向移动，1=完全回到 young 水平）")
    lines.append("- 10 月臂 4F：ΔA<0 组织数 = "
                 f"{int((out[(out['arm']=='10m_190985') & (out['contrast'].str.startswith('4F'))]['delta_A'] < 0).sum())}/6")
    lines.append("- 局限：bulk 组成可混杂；M 签名为肾发育 M_coord 相关基因的 bulk 近似，不等同 scVI M 坐标；")
    lines.append("  1 月臂每组 n=3，10 月 B6 组 n=2；10 月 B6 为 25 月龄而 4F 为 22 月龄（仅同品系内 dox vs non 可比）；")
    lines.append("  GSE190983/985 无 3 月龄 young 参照，无法算 R_SM。")
    with open(rf"{RES}\browder_bulk_corridor_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("saved browder_bulk_corridor_*")


if __name__ == "__main__":
    main()
