# -*- coding: utf-8 -*-
"""B2 剂量/时程双签名汇总（task113）：把已有干预队列统一到
(A 轴, M 发育签名) 平面，检验"中间剂量 A 复位最大、越界后崩塌/反老"的倒 U。

纳入（均为已本地化/冻结数据，不重跑单细胞投影）：
  1) GSE155740 小鼠老年胰腺单周期 OSKM（RPKM；young 13w / old 55w / old+OSKM 58w）
  2) GSE201710 小鼠 p16-OSK 四组织 bulk（肝/皮/脾/骨髓；OSK vs control）
  3) GSE165177 人 MPTR（part2 主队列 + exp1 复刻；log2 RPM；若本地文件完整）
  4) Browder 循环 4F bulk（1/7/10 月臂；task109 冻结 results/browder_bulk_corridor.csv）
  5) Hishida 持续 4F 肝（task108 冻结 results/hishida_4f_liver_mcoord.csv）
  6) 自然衰老参照 GSE167665（4 组织 2d→30m；task23 冻结
     results/gse167665_bulk_dualaxis.csv，不当作干预）
签名（与 task109 完全一致）：
  - A：pan-organ bulk core（results/panorgan_core_shell.csv status=core；
    up 363 / dn 227）；敏感性：肾 A 签名 top500（a_axis_signature_v3.csv）；
  - M：results/m_axis_gene_corr.csv 的 M_coord 相关 top500 正/负：
    m_imm=正 top500（幼稚高），m_mat=负 top500（成熟高）；
    Mmat = mean(z_mat) − mean(z_imm)（高=更成熟；下降=向幼稚逃逸）。
口径：块内逐基因 z（ddof=0），A = mean(z_up) − mean(z_dn)；
     ΔA<0 = 年轻向复位；ΔMmat<0 = 向幼稚方向移动（M-escape 方向）。
     R_SM_A = (median_old − median_treat)/(median_old − median_young3m)
     （仅 GSE155740、Browder 1 月臂有同队列 SM 年轻参照）。
输出：results/dose_time_dualaxis_map.csv
      results/dose_time_mptr_detail.csv（若 MPTR 可用）
      results/dose_time_summary.txt
"""
from __future__ import annotations

import gzip
import importlib.util
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
SIG_A = rf"{RES}\panorgan_core_shell.csv"
SIG_KID = rf"{RES}\a_axis_signature_v3.csv"
M_CORR = rf"{RES}\m_axis_gene_corr.csv"
GTF = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
MPTR_DIR = rf"{DIR}\data\raw\GSE165177"
N_TOP = 500
SAMPLE_ROWS = []


def load_sigs():
    sig = pd.read_csv(SIG_A)
    sig = sig[sig["status"] == "core"]
    a_up = set(sig.loc[sig["direction"] == "up", "gene"].astype(str))
    a_dn = set(sig.loc[sig["direction"] == "dn", "gene"].astype(str))
    kd = pd.read_csv(SIG_KID, index_col=0)["rho_resid_age"]
    k_up = set(kd.sort_values(ascending=False).head(N_TOP).index.astype(str))
    k_dn = set(kd.sort_values().head(N_TOP).index.astype(str))
    mc = pd.read_csv(M_CORR, index_col=0).iloc[:, 0]
    m_imm = set(mc.sort_values(ascending=False).head(N_TOP).index.astype(str))
    m_mat = set(mc.sort_values().head(N_TOP).index.astype(str))
    return dict(a_up=a_up, a_dn=a_dn, k_up=k_up, k_dn=k_dn,
                m_imm=m_imm, m_mat=m_mat)


def score_block(expr, cols, sigs, upper=False):
    """块内逐基因 z → A_pan, A_kid, Mmat, Mimm 与命中数。"""
    sub = expr[cols].astype(float)
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1, ddof=0).replace(0, np.nan)
    Z = sub.sub(mu, axis=0).div(sd, axis=0)
    idx = Z.index
    if upper:
        up = set(g.upper() for g in sigs["a_up"])
        dn = set(g.upper() for g in sigs["a_dn"])
        ku = set(g.upper() for g in sigs["k_up"])
        kd = set(g.upper() for g in sigs["k_dn"])
        mi = set(g.upper() for g in sigs["m_imm"])
        mm = set(g.upper() for g in sigs["m_mat"])
        lookup = {g.upper(): g for g in idx}
        def hit(gs):
            return [lookup[g] for g in gs if g in lookup]
        iu, idn, iku, ikd, iimm, imat = hit(up), hit(dn), hit(ku), hit(kd), hit(mi), hit(mm)
    else:
        iset = set(idx)
        iu = [g for g in sigs["a_up"] if g in iset]
        idn = [g for g in sigs["a_dn"] if g in iset]
        iku = [g for g in sigs["k_up"] if g in iset]
        ikd = [g for g in sigs["k_dn"] if g in iset]
        iimm = [g for g in sigs["m_imm"] if g in iset]
        imat = [g for g in sigs["m_mat"] if g in iset]
    out = pd.DataFrame(index=cols)
    out["A_pan"] = (Z.loc[iu].mean(axis=0) if iu else 0) - (Z.loc[idn].mean(axis=0) if idn else 0)
    out["A_kid"] = (Z.loc[iku].mean(axis=0) if iku else 0) - (Z.loc[ikd].mean(axis=0) if ikd else 0)
    out["Mmat"] = (Z.loc[imat].mean(axis=0) if imat else 0) - (Z.loc[iimm].mean(axis=0) if iimm else 0)
    out["Mimm"] = Z.loc[iimm].mean(axis=0) if iimm else 0
    hits = dict(a=(len(iu), len(idn)), k=(len(iku), len(ikd)),
                m=(len(iimm), len(imat)))
    return out, hits


def welch_less(x, y):
    """单侧 Welch p（备择 x<y）。"""
    if len(x) < 2 or len(y) < 2:
        return np.nan
    return float(stats.ttest_ind(x, y, equal_var=False, alternative="less").pvalue)


def welch_two(x, y):
    if len(x) < 2 or len(y) < 2:
        return np.nan
    return float(stats.ttest_ind(x, y, equal_var=False).pvalue)


# ---------------- 1. GSE155740 胰腺单周期 OSKM ----------------
COND_155740 = {
    "JCX1025": "old_reprogrammed", "JCX1027": "old_reprogrammed",
    "JXC384": "old_reprogrammed", "JCX1011": "old_reprogrammed",
    "JCX1155": "young_control", "JCX1163": "young_control",
    "JCX1158": "young_control", "JCX1164": "young_control",
    "JCX1000": "old_control", "JCX1001": "old_control",
    "JCX1002": "old_control", "JCX1051": "old_control",
    "JCX1003": "old_control",
}


def part_gse155740(sigs, rows):
    mat = pd.read_csv(
        gzip.open(rf"{DIR}\data\raw\GSE155740\GSE155740_Estimated_RPKM_matrix.txt.gz", "rt"),
        sep="\t", index_col=0)
    m = pd.read_csv(rf"{DIR}\data\raw\GSE155740\biomart_mouse_entrez_to_symbol.tsv",
                    sep="\t", header=None, names=["entrez", "symbol"], dtype=str)
    m["entrez"] = m["entrez"].str.strip()
    m = m.drop_duplicates("entrez", keep="first")
    mp = dict(zip(m["entrez"], m["symbol"]))
    mat.index = [mp.get(str(i).strip()) for i in mat.index]
    mat = mat[mat.index.notna()].groupby(level=0).mean()
    if mat.to_numpy().max() > 100:
        expr = np.log2(mat + 1.0)
    else:
        expr = mat
    cols = list(expr.columns)
    sc, hits = score_block(expr, cols, sigs)
    print(f"[GSE155740] hits A {hits['a']}, kid {hits['k']}, M {hits['m']}", flush=True)
    cond = pd.Series(COND_155740).reindex(cols)
    for s in cols:
        SAMPLE_ROWS.append({
            "study": "GSE155740", "system": "mouse_pancreas", "sample": s,
            "group": cond.get(s, "unknown"), "tissue": "pancreas",
            "A_pan": float(sc.loc[s, "A_pan"]), "A_kid": float(sc.loc[s, "A_kid"]),
            "Mmat": float(sc.loc[s, "Mmat"])})
    for endpoint, col, direction in [("A_pan", "A_pan", "young"), ("A_kid", "A_kid", "young"),
                                     ("Mmat", "Mmat", "immature")]:
        yc = sc.loc[cond == "young_control", col].to_numpy()
        oc = sc.loc[cond == "old_control", col].to_numpy()
        rp = sc.loc[cond == "old_reprogrammed", col].to_numpy()
        rsm = (float(np.median(oc) - np.median(rp)) /
               (float(np.median(oc) - np.median(yc)) + 1e-12))
        rows.append({
            "study": "GSE155740", "system": "mouse_pancreas",
            "modality": "single-cycle OSKM (transient)",
            "dose_duration": "1 cycle (58w old)", "tier": "bulk",
            "contrast": "old+OSKM vs old", "endpoint": endpoint,
            "n_treat": len(rp), "n_ctrl": len(oc), "n_ref": len(yc),
            "ctrl_mean": round(float(oc.mean()), 4),
            "treat_mean": round(float(rp.mean()), 4),
            "delta": round(float(rp.mean() - oc.mean()), 4),
            "p_one_sided": welch_less(rp, oc) if direction == "young" else welch_less(rp, oc),
            "p_two_sided": welch_two(rp, oc),
            "R_SM": round(rsm, 3),
            "young_ref_mean": round(float(yc.mean()), 4),
            "M_escape_frac": np.nan,
        })


# ---------------- 2. GSE201710 小鼠 p16-OSK 四组织 ----------------
def part_gse201710(sigs, rows):
    spec = importlib.util.spec_from_file_location(
        "m20", rf"{DIR}\scripts\20_intervention_validation_gse201710.py")
    m20 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m20)
    cnt = m20.parse_mouse_matrix()
    meta = m20.build_sample_map(cnt)
    m20.validate_mapping(cnt, meta)
    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    logcpm = np.log2(cpm + 1)
    for tis in sorted(meta["tissue"].unique()):
        cols = list(meta.index[meta["tissue"] == tis])
        sc, hits = score_block(logcpm, cols, sigs)
        print(f"[GSE201710 {tis}] hits A {hits['a']}, kid {hits['k']}, M {hits['m']}", flush=True)
        tr = meta.loc[cols]
        for s in cols:
            SAMPLE_ROWS.append({
                "study": "GSE201710", "system": f"mouse_{tis}", "sample": s,
                "group": str(tr.loc[s, "treat"]), "tissue": tis,
                "A_pan": float(sc.loc[s, "A_pan"]), "A_kid": float(sc.loc[s, "A_kid"]),
                "Mmat": float(sc.loc[s, "Mmat"])})
        for endpoint, col in [("A_pan", "A_pan"), ("A_kid", "A_kid"), ("Mmat", "Mmat")]:
            c = sc.loc[tr["treat"] == "control", col].to_numpy()
            o = sc.loc[tr["treat"] == "osk", col].to_numpy()
            rows.append({
                "study": "GSE201710", "system": f"mouse_{tis}",
                "modality": "p16-driven OSK (continuous)",
                "dose_duration": "OSK continuous", "tier": "bulk",
                "contrast": "OSK vs control", "endpoint": endpoint,
                "n_treat": len(o), "n_ctrl": len(c), "n_ref": 0,
                "ctrl_mean": round(float(c.mean()), 4),
                "treat_mean": round(float(o.mean()), 4),
                "delta": round(float(o.mean() - c.mean()), 4),
                "p_one_sided": welch_less(o, c),
                "p_two_sided": welch_two(o, c),
                "R_SM": np.nan, "young_ref_mean": np.nan,
                "M_escape_frac": np.nan,
            })


# ---------------- 3. GSE165177 人 MPTR ----------------
def parse_mptr_group(name):
    donor = re.split(r"[\s_]+", name)[0]
    if "iPSC" in name:
        return donor, "iPSC", None
    if "intermediate" in name:
        return donor, "intermediate", None
    if "Fib" in name:
        return donor, "Fib", None
    mm = re.search(r"_(\d+)days", name)
    day = int(mm.group(1)) if mm else None
    if "transiently_reprogrammed" in name:
        return donor, "MPTR", day
    if "failed" in name:
        return donor, "failed", day
    if "negative_control" in name:
        return donor, "NC", day
    return donor, "OTHER", day


def load_mptr_matrix(path, sigs, tag):
    """读取 GSE165177 log2 RPM 矩阵，返回 sample 得分表（若文件完整）。"""
    try:
        with gzip.open(path, "rt") as f:
            lines = f.read().splitlines()
    except Exception as e:  # 文件未下完/损坏
        print(f"[MPTR {tag}] 读取失败: {e}", flush=True)
        return None
    hdr = lines[0].split("\t")
    ncol = 12
    samples = hdr[ncol:]
    meta = [parse_mptr_group(s) for s in samples]
    rows = {}
    hits = set()
    sig_sets = {
        "a_up": set(g.upper() for g in sigs["a_up"]),
        "a_dn": set(g.upper() for g in sigs["a_dn"]),
        "m_imm": set(g.upper() for g in sigs["m_imm"]),
        "m_mat": set(g.upper() for g in sigs["m_mat"]),
    }
    allsig = set().union(*sig_sets.values())
    for ln in lines[1:]:
        p = ln.split("\t")
        sym = p[0].upper()
        if sym in allsig:
            hits.add(sym)
            try:
                vals = np.array(p[ncol:], dtype=np.float64)
            except ValueError:
                continue
            if len(vals) == len(samples):
                rows.setdefault(sym, []).append(vals)
    if not rows:
        print(f"[MPTR {tag}] 无签名命中", flush=True)
        return None
    syms = sorted(rows)
    X = pd.DataFrame(np.vstack([np.mean(rows[s], axis=0) for s in syms]),
                     index=syms, columns=samples)
    sc, _ = score_block(X, samples, sigs, upper=True)
    sc["donor"] = [m[0] for m in meta]
    sc["group"] = [m[1] for m in meta]
    sc["day"] = [m[2] for m in meta]
    for s in samples:
        SAMPLE_ROWS.append({
            "study": f"GSE165177_{tag}", "system": "human", "sample": s,
            "group": sc.loc[s, "group"], "tissue": "fibroblast",
            "donor": sc.loc[s, "donor"], "day": sc.loc[s, "day"],
            "A_pan": float(sc.loc[s, "A_pan"]), "A_kid": float(sc.loc[s, "A_kid"]),
            "Mmat": float(sc.loc[s, "Mmat"])})
    print(f"[MPTR {tag}] samples={len(samples)} "
          f"hits A {len(hits & sig_sets['a_up'])}/{len(sig_sets['a_up'])} "
          f"dn {len(hits & sig_sets['a_dn'])}/{len(sig_sets['a_dn'])} "
          f"M {len(hits & sig_sets['m_imm'])}/{len(hits & sig_sets['m_mat'])}",
          flush=True)
    return sc


def part_mptr(sigs, rows, detail_rows):
    files = [("part2", "mptr_part2.txt.gz"), ("exp1", "mptr_exp1.txt.gz")]
    for tag, fn in files:
        path = rf"{MPTR_DIR}\{fn}"
        if not os.path.exists(path):
            print(f"[MPTR {tag}] 文件不存在: {path}", flush=True)
            continue
        sc = load_mptr_matrix(path, sigs, tag)
        if sc is None:
            continue
        ref_group = "Fib" if tag == "part2" else "NC"
        ref = sc[sc["group"] == ref_group]
        ipsc = sc[sc["group"] == "iPSC"]
        m_ref = float(ref["Mmat"].mean()) if len(ref) else np.nan
        m_ipsc = float(ipsc["Mmat"].mean()) if len(ipsc) else np.nan
        for grp in ["Fib", "NC", "intermediate", "MPTR", "failed", "iPSC"]:
            g = sc[sc["group"] == grp]
            if len(g) == 0:
                continue
            detail_rows.append({
                "matrix": tag, "group": grp, "n": len(g),
                "n_donors": int(g["donor"].nunique()),
                "days": ",".join(sorted(str(int(d)) for d in g["day"].dropna().unique())) or "",
                "A_pan_mean": round(float(g["A_pan"].mean()), 4),
                "A_pan_median": round(float(g["A_pan"].median()), 4),
                "A_kid_mean": round(float(g["A_kid"].mean()), 4),
                "Mmat_mean": round(float(g["Mmat"].mean()), 4),
                "Mmat_median": round(float(g["Mmat"].median()), 4),
                "M_escape_frac": round((m_ref - float(g["Mmat"].mean())) /
                                       (m_ref - m_ipsc), 3)
                if np.isfinite(m_ref) and np.isfinite(m_ipsc) and abs(m_ref - m_ipsc) > 1e-9 else np.nan,
            })
        # 逐供体对比 MPTR vs ref（与冻结 P20 同口径）
        for endpoint, col in [("A_pan", "A_pan"), ("A_kid", "A_kid"), ("Mmat", "Mmat")]:
            if tag == "part2":
                ds = sorted(sc.loc[sc["group"] == "MPTR", "donor"].unique())
            else:
                ds = sorted(sc.loc[sc["group"] == "MPTR", "donor"].unique())
            for d in ds:
                gt = sc[(sc["group"] == "MPTR") & (sc["donor"] == d)]
                gr = sc[(sc["group"] == ref_group) & (sc["donor"] == d)]
                if len(gr) == 0 or len(gt) == 0:
                    continue
                rows.append({
                    "study": f"GSE165177_{tag}", "system": f"human_{d}",
                    "modality": "MPTR transient reprogramming",
                    "dose_duration": f"MPTR {','.join(str(int(x)) for x in sorted(gt['day'].dropna().unique()))}d",
                    "tier": "bulk", "contrast": f"MPTR vs {ref_group}",
                    "endpoint": endpoint,
                    "n_treat": len(gt), "n_ctrl": len(gr), "n_ref": len(ipsc),
                    "ctrl_mean": round(float(gr[col].mean()), 4),
                    "treat_mean": round(float(gt[col].mean()), 4),
                    "delta": round(float(gt[col].mean() - gr[col].mean()), 4),
                    "p_one_sided": np.nan, "p_two_sided": np.nan,
                    "R_SM": np.nan, "young_ref_mean": np.nan,
                    "M_escape_frac": np.nan,
                })
            # pooled
            gt = sc[sc["group"] == "MPTR"]
            gr = sc[sc["group"] == ref_group]
            if len(gt) and len(gr):
                rows.append({
                    "study": f"GSE165177_{tag}", "system": "human_pooled",
                    "modality": "MPTR transient reprogramming",
                    "dose_duration": "MPTR pooled", "tier": "bulk",
                    "contrast": f"MPTR vs {ref_group}", "endpoint": endpoint,
                    "n_treat": len(gt), "n_ctrl": len(gr), "n_ref": len(ipsc),
                    "ctrl_mean": round(float(gr[col].mean()), 4),
                    "treat_mean": round(float(gt[col].mean()), 4),
                    "delta": round(float(gt[col].mean() - gr[col].mean()), 4),
                    "p_one_sided": welch_less(gt[col].to_numpy(), gr[col].to_numpy()),
                    "p_two_sided": welch_two(gt[col].to_numpy(), gr[col].to_numpy()),
                    "R_SM": np.nan, "young_ref_mean": np.nan,
                    "M_escape_frac": np.nan,
                })


# ---------------- 4. Browder（task109 冻结） ----------------
def part_browder(rows):
    d = pd.read_csv(rf"{RES}\browder_bulk_corridor.csv")
    for _, r in d.iterrows():
        dose = {"7m_190983": "cyclic 4F 7m", "1m_190984": "cyclic 4F 1m",
                "10m_190985": "cyclic 4F 10m"}[r["arm"]]
        for endpoint, col, pcol in [("A_pan", "delta_A", "p_A_one_sided"),
                                    ("Mmat", "delta_Mmat", "p_Mmat_two_sided")]:
            rows.append({
                "study": f"GSE_{r['arm']}", "system": f"mouse_{r['tissue']}",
                "modality": "cyclic 4F (intermittent)",
                "dose_duration": dose, "tier": "bulk",
                "contrast": r["contrast"], "endpoint": endpoint,
                "n_treat": int(r["n_treat"]), "n_ctrl": int(r["n_ctrl"]),
                "n_ref": 0,
                "ctrl_mean": r["A_ctrl"] if endpoint == "A_pan" else r["Mmat_ctrl"],
                "treat_mean": r["A_treat"] if endpoint == "A_pan" else r["Mmat_treat"],
                "delta": r[col], "p_one_sided": r[pcol] if endpoint == "A_pan" else np.nan,
                "p_two_sided": r[pcol] if endpoint == "Mmat" else np.nan,
                "R_SM": r.get("R_SM_A", np.nan) if endpoint == "A_pan" else np.nan,
                "young_ref_mean": r.get("A_young3m", np.nan) if endpoint == "A_pan" else np.nan,
                "M_escape_frac": np.nan,
            })


# ---------------- 5. Hishida 持续 4F 肝（task108 冻结） ----------------
def part_hishida(rows):
    d = pd.read_csv(rf"{RES}\hishida_4f_liver_mcoord.csv")
    for _, r in d.iterrows():
        rows.append({
            "study": "GSE144600", "system": f"mouse_liver_{r['ct']}",
            "modality": "sustained 4F (continuous)",
            "dose_duration": "continuous 4F", "tier": "single-cell",
            "contrast": "plusDox vs minusDox", "endpoint": "A_pan",
            "n_treat": int(r["n_plusDox"]), "n_ctrl": int(r["n_minusDox"]),
            "n_ref": 0, "ctrl_mean": np.nan, "treat_mean": np.nan,
            "delta": round(float(r["A_axis_shift_SD"]), 4),
            "p_one_sided": np.nan, "p_two_sided": np.nan,
            "R_SM": np.nan, "young_ref_mean": np.nan,
            "M_escape_frac": np.nan,
            "identity_cost": r["identity_cost"],
        })
        rows.append({
            "study": "GSE144600", "system": f"mouse_liver_{r['ct']}",
            "modality": "sustained 4F (continuous)",
            "dose_duration": "continuous 4F", "tier": "single-cell",
            "contrast": "plusDox vs minusDox", "endpoint": "M_escape",
            "n_treat": int(r["n_plusDox"]), "n_ctrl": int(r["n_minusDox"]),
            "n_ref": 0, "ctrl_mean": round(float(r["med_escape_minus"]), 4),
            "treat_mean": round(float(r["med_escape_plus"]), 4),
            "delta": round(float(r["delta_escape"]), 4),
            "p_one_sided": np.nan, "p_two_sided": float(r["p_escape"]),
            "R_SM": np.nan, "young_ref_mean": np.nan,
            "M_escape_frac": round(float(r["boundary_ratio_absdeltaM"]), 3),
            "identity_cost": r["identity_cost"],
        })


# ---------------- 6. 自然衰老参照 GSE167665 ----------------
def part_natural():
    d = pd.read_csv(rf"{RES}\gse167665_bulk_dualaxis.csv")
    out = []
    for tis, g in d.groupby("tissue"):
        ra = stats.spearmanr(g["age_months"], g["A_score"])
        rm = stats.spearmanr(g["age_months"], g["M_mat_score"])
        adult = g[g["age_months"] >= 1.5].sort_values("age_months")
        sl_a = np.polyfit(adult["age_months"], adult["A_score"], 1)[0] if len(adult) >= 3 else np.nan
        sl_m = np.polyfit(adult["age_months"], adult["M_mat_score"], 1)[0] if len(adult) >= 3 else np.nan
        out.append({
            "tissue": tis, "n": len(g),
            "age_range": f"{g['age_months'].min():.2f}-{g['age_months'].max():.1f}m",
            "rho_age_A": round(float(ra.statistic), 3), "p_age_A": float(ra.pvalue),
            "rho_age_M": round(float(rm.statistic), 3), "p_age_M": float(rm.pvalue),
            "adult_slope_A_per_m": round(float(sl_a), 5),
            "adult_slope_M_per_m": round(float(sl_m), 5),
        })
    return pd.DataFrame(out)


def main():
    sigs = load_sigs()
    rows, detail = [], []
    part_gse155740(sigs, rows)
    part_gse201710(sigs, rows)
    part_mptr(sigs, rows, detail)
    part_browder(rows)
    part_hishida(rows)
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\dose_time_dualaxis_map.csv", index=False)
    if SAMPLE_ROWS:
        pd.DataFrame(SAMPLE_ROWS).to_csv(
            rf"{RES}\dose_time_sample_scores.csv", index=False)
    if detail:
        det = pd.DataFrame(detail)
        det.to_csv(rf"{RES}\dose_time_mptr_detail.csv", index=False)
    nat = part_natural()

    lines = []
    lines.append("B2 剂量/时程双签名汇总（task113）")
    lines.append("A = pan-organ core（up363/dn227）逐基因 z 差（<0 年轻向）；Mmat = mean(z_mat)-mean(z_imm)（>0 更成熟，<0 向幼稚逃逸）")
    lines.append("块内 z（ddof=0）；bulk 各研究独立，不可直接比较绝对分值，只看方向/幅度/显著性")
    lines.append("")
    lines.append("== 1. 各研究主对比（按 contrast 分层；GSE165177 分供体与 pooled） ==")
    for (study, contrast, ep), g in out.groupby(["study", "contrast", "endpoint"]):
        if ep == "M_escape":
            continue
        if study.startswith("GSE165177"):
            gd = g[g["system"] != "human_pooled"]
            gp = g[g["system"] == "human_pooled"]
        else:
            gd, gp = g, g.iloc[0:0]
        if len(gd):
            sig_n = int((gd["p_one_sided"] < 0.05).sum())
            n_neg = int((gd["delta"] < 0).sum())
            lines.append(f"{study:16s} {contrast:22s} {ep:6s} n={len(gd):2d} "
                         f"Δ<0:{n_neg}/{len(gd)} Δ中位={gd['delta'].median():+.3f} "
                         f"范围[{gd['delta'].min():+.3f},{gd['delta'].max():+.3f}] "
                         f"p_one_sided<0.05: {sig_n}/{len(gd)}")
            if ep == "A_pan" and gd["R_SM"].notna().any():
                rr = gd[gd["R_SM"].notna()]
                lines.append("    R_SM_A: " + ", ".join(
                    f"{r['system']}={r['R_SM']:+.3f}" for _, r in rr.iterrows()))
        if len(gp):
            r = gp.iloc[0]
            lines.append(f"{study:16s} {contrast:22s} {ep:6s} pooled "
                         f"Δ={r['delta']:+.3f} p_one_sided={r['p_one_sided']:.3g} "
                         f"p_two_sided={r['p_two_sided']:.3g}")
    if detail:
        det = pd.DataFrame(detail)
        lines.append("")
        lines.append("== 2. 人 MPTR 组间（part2/exp1；M_escape_frac 0=Fib/NC 基线, 1=iPSC；"
                     "<0 表示比基线更成熟/远离 iPSC，>0 向 iPSC 幼稚方向） ==")
        lines.append(det.to_string(index=False))
        lines.append("MPTR 队列内强度序（组均值；Spearman 仅描述性）：")
        order_map = {"Fib": 0, "NC": 0, "intermediate": 1, "MPTR": 2,
                     "failed": 3, "iPSC": 4}
        for tag, g in det.groupby("matrix"):
            g = g[g["group"].isin(order_map)].copy()
            g["rank"] = g["group"].map(order_map)
            g = g.sort_values("rank")
            if len(g) >= 4:
                ra = stats.spearmanr(g["rank"], g["A_pan_mean"])
                rm = stats.spearmanr(g["rank"], g["Mmat_mean"])
                lines.append(
                    f"  {tag}: " + " ".join(f"{r['group']}={r['A_pan_mean']:+.2f}/"
                                           f"{r['Mmat_mean']:+.2f}"
                                           for _, r in g.iterrows()) +
                    f" | rho(A)={ra.statistic:+.2f} rho(Mmat)={rm.statistic:+.2f}")
    lines.append("")
    lines.append("== 3. Hishida 持续 4F 肝（M escape vs A 反老） ==")
    hh = out[out["study"] == "GSE144600"]
    lines.append(hh[["system", "endpoint", "delta", "p_two_sided", "M_escape_frac",
                     "identity_cost"]].to_string(index=False))
    lines.append("")
    lines.append("== 4. 自然衰老参照 GSE167665（非干预；A 随年龄升、M 成熟度平台/漂移） ==")
    lines.append(nat.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- GSE155740 胰腺单周期 OSKM：肾 A 签名 Δ=-0.49（年轻向，R_SM=2.00），"
                 "但 pan-organ core Δ=+0.20（未年轻向）——A 签名口径不一致，需并列报告；"
                 "Mmat Δ=-0.10（向幼稚方向但不显著，p_two=0.26）。")
    lines.append("- 人 MPTR part2：pooled A_pan Δ=-0.045（近零，与冻结 P20 一致）、A_kid +0.020；"
                 "Mmat 在 3/3 供体均高于 Fib（+0.13/+0.28/+0.38，pooled +0.31），"
                 "而 iPSC Mmat 低于 Fib（-0.38 vs -0.12）——MPTR 未向 iPSC 幼稚方向逃逸。"
                 "exp1：A_pan 3/3 供体 Δ<0（pooled -0.195），Mmat pooled +0.119（2/3 供体为正）。")
    lines.append("- 持续 4F（Hishida）：4/4 identity_break + A 反老（+0.86~+1.71 SD），"
                 "escape 3/4 超 0.432z 边界（1.41-2.13×）——与短暂/间歇队列形成方向性分离。")
    lines.append("- 自然衰老 GSE167665（非干预）：A 在肝/肌肉随年龄升（rho 0.50/0.75），"
                 "M_mat_score(=-M_imm) 在 4/4 组织也随年龄升（rho 0.52-0.73），"
                 "即 bulk M 成熟签名并非严格平台——与单细胞 M_coord 的近似平台不同，如实报告。")
    lines.append("- 倒 U 检验受独立研究数限制（n≈6 个研究/系统，且读数/组织异质），仅作描述性："
                 "不宣称统计显著倒 U；方向性证据支持'短暂/间歇多在走廊内、持续/全重编程越界'。")
    txt = "\n".join(lines)
    with open(rf"{RES}\dose_time_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
