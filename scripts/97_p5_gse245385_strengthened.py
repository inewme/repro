# -*- coding: utf-8 -*-
"""P5 GSE245385 回放加强（task133）：NSC 身份读数 + 性别/孔位协变量 + 逐鼠配对。

在 task126 基础回放上增加：
  - NSC 身份标志物（Nes/Sox2/Sox1/Pax6/Fabp7/Slc1a3/Gfap/Vim/Prom1/Hes1/Notch1/
    Egfr/Cd44/Ly6a/Aldh1l1/Aqp4/S100b）与分化标志物（Tubb3/Dcx/Map2/Rbfox3/
    Syn1/Syp/Nefl/Nefm/Stmn2/Tubb2b/Mbp/Olig2/Pdgfra）签名；
  - 性别（series matrix，按样本顺序对齐）、孔位 row/col、mouse；
  - 逐鼠配对 Dox 效应（old Dox − old untr，按 mouse 配对）与 OLS 协变量校正
    （treat + sex + row + col + medium×time）。
输出：results/gse245385_strengthened.csv
      results/gse245385_strengthened_summary.txt
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
CNT = rf"{DIR}\kaggle_kernel\gse245385_fetch\out\GSE245385_countTable.csv.gz"
MAT = rf"{DIR}\data\raw\GSE245385\GSE245385_series_matrix.txt.gz"
GTF = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
SIG_A = rf"{DIR}\results\panorgan_core_shell.csv"
M_CORR = rf"{DIR}\results\m_axis_gene_corr.csv"
RES = rf"{DIR}\results"
OLD_MICE = {940, 946, 966, 967}
YOUNG_MICE = {1892, 1893, 1894, 1914, 1926}

NSC = "Nes Sox2 Sox1 Pax6 Fabp7 Slc1a3 Gfap Vim Prom1 Hes1 Notch1 Egfr Cd44 Ly6a Aldh1l1 Aqp4 S100b".split()
DIFF = "Tubb3 Dcx Map2 Rbfox3 Syn1 Syp Nefl Nefm Stmn2 Tubb2b Mbp Olig2 Pdgfra".split()


def load_ens2sym():
    m = {}
    with gzip.open(GTF, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', p[8])
            gn = re.search(r'gene_name "([^"]+)"', p[8])
            if gid and gn:
                m[gid.group(1).split(".")[0]] = gn.group(1).upper()
    return m


def parse_meta(cols):
    rows = []
    for c in cols:
        m = re.match(r"^([A-H]\d+)_(\d+)_(A|D)(6h|18h|48h)_(Dox|untr)_chim$", c)
        assert m, c
        well, mouse, medium, time, treat = m.groups()
        mouse = int(mouse)
        rows.append({"sample": c, "well": well, "mouse": mouse,
                     "medium": "NSC" if medium == "A" else "DIFF",
                     "time": time, "treat": treat,
                     "age": "old" if mouse in OLD_MICE else "young",
                     "row": well[0], "col": int(well[1:])})
    return pd.DataFrame(rows)


def sex_by_order(n):
    txt = gzip.open(MAT, "rt", errors="ignore").read()
    m = re.search(r"!Sample_characteristics_ch1\t(.*Sex:.*)", txt)
    # find line containing Sex:
    sexline = None
    for ln in txt.splitlines():
        if ln.startswith("!Sample_characteristics_ch1") and "Sex:" in ln:
            sexline = ln
            break
    vals = [x.strip('"').replace("Sex: ", "") for x in sexline.split("\t")[1:]]
    assert len(vals) == n, (len(vals), n)
    return vals


def ols_coef(y, X, names):
    """Minimal OLS with t p-values; returns DataFrame."""
    y = np.asarray(y, float); X = np.asarray(X, float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    dof = n - k
    sigma2 = float(resid @ resid) / dof if dof > 0 else np.nan
    cov = sigma2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    t = beta / se
    p = 2 * stats.t.sf(np.abs(t), dof)
    return pd.DataFrame({"term": names, "coef": beta, "se": se, "t": t, "p": p})


def main():
    meta = parse_meta([c for c in pd.read_csv(CNT, index_col=0, nrows=1).columns
                       if c not in ("Length", "Geneid")])
    sex = sex_by_order(len(meta))
    meta["sex"] = sex
    print("sex per sample:", meta.groupby(["age", "sex"]).size().to_dict(), flush=True)
    # mouse→sex consistency check
    chk = meta.groupby("mouse")["sex"].nunique()
    print("mice with multiple sex:", int((chk > 1).sum()), flush=True)

    ens2sym = load_ens2sym()
    raw = pd.read_csv(CNT, index_col=0).drop(columns=["Length"])
    sym = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in raw.index], index=raw.index)
    cnt = raw[sym.notna()].copy()
    cnt.index = sym[sym.notna()].values
    cnt = cnt.groupby(level=0).sum()
    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    L = np.log1p(cpm)
    Z = L.sub(L.mean(axis=1), axis=0).div(L.std(axis=1, ddof=0).replace(0, 1.0), axis=0)

    s = pd.read_csv(SIG_A); s = s[s["status"] == "core"]
    a_up = set(s.loc[s["direction"] == "up", "gene"].astype(str).str.upper())
    a_dn = set(s.loc[s["direction"] == "dn", "gene"].astype(str).str.upper())
    mc = pd.read_csv(M_CORR, index_col=0).iloc[:, 0]
    m_imm = set(mc.sort_values(ascending=False).head(500).index.astype(str).str.upper())
    m_mat = set(mc.sort_values().head(500).index.astype(str).str.upper())
    idx = set(cnt.index)
    def sel(S): return [g for g in idx if g in S]
    A_sig = Z.loc[sel(a_up)].mean() - Z.loc[sel(a_dn)].mean()
    Mmat = Z.loc[sel(m_mat)].mean() - Z.loc[sel(m_imm)].mean()
    nsc = [g for g in idx if g in set(x.upper() for x in NSC)]
    diff = [g for g in idx if g in set(x.upper() for x in DIFF)]
    NSC_score = Z.loc[nsc].mean()
    DIFF_score = Z.loc[diff].mean()
    sc = pd.DataFrame({"sample": cnt.columns, "A_sig": A_sig.values, "Mmat": Mmat.values,
                       "NSC_score": NSC_score.values, "DIFF_score": DIFF_score.values})
    sc = meta.merge(sc, on="sample", how="left")
    sc.to_csv(rf"{RES}\gse245385_strengthened.csv", index=False)
    print(f"hits: A up {len(sel(a_up))}/{len(a_up)}, dn {len(sel(a_dn))}/{len(a_dn)}; "
          f"M {len(sel(m_imm))}/{len(m_imm)},{len(sel(m_mat))}/{len(m_mat)}; "
          f"NSC {len(nsc)}, DIFF {len(diff)}", flush=True)

    lines = ["P5 GSE245385 回放加强（task133）：NSC 身份读数 + 性别/孔位协变量 + 逐鼠配对",
             "=" * 78]
    lines.append(f"命中：NSC 身份标志 {len(nsc)}/{len(NSC)}；分化标志 {len(diff)}/{len(DIFF)}")
    lines.append(f"样本性别：{meta.groupby(['age','sex']).size().to_dict()}；"
                 f"同一 mouse 多性别数={int((chk>1).sum())}")
    lines.append("")
    # 1) old vs young untr: age gap for A, M, NSC, DIFF
    rows = []
    for (medium, time), g in sc.groupby(["medium", "time"]):
        y = g[(g["age"] == "young") & (g["treat"] == "untr")]
        o = g[(g["age"] == "old") & (g["treat"] == "untr")]
        t = g[(g["age"] == "old") & (g["treat"] == "Dox")]
        if len(y) and len(o):
            rec = {"medium": medium, "time": time, "n_y": len(y), "n_o": len(o), "n_t": len(t)}
            for col in ["A_sig", "Mmat", "NSC_score", "DIFF_score"]:
                rec[f"age_gap_{col}"] = round(float(o[col].mean() - y[col].mean()), 4)
                rec[f"p_age_{col}"] = float(stats.ttest_ind(o[col], y[col], equal_var=False).pvalue)
            if len(t):
                for col in ["A_sig", "Mmat", "NSC_score", "DIFF_score"]:
                    rec[f"dox_{col}"] = round(float(t[col].mean() - o[col].mean()), 4)
                    rec[f"p_dox_{col}"] = float(stats.ttest_ind(t[col], o[col], equal_var=False).pvalue)
            rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\gse245385_strengthened_by_group.csv", index=False)
    lines.append("1) 分组年龄 gap 与 Dox 效应（Welch 双侧 p；Δ=old−young 或 Dox−old_untr）：")
    lines.append(out.to_string(index=False))
    lines.append("")
    # 2) per-mouse paired Dox effect (old only)
    lines.append("2) 逐鼠配对 Dox 效应（old Dox − old untr，同 mouse 配对；每 medium×time）：")
    paired_rows = []
    for (medium, time), g in sc[sc["age"] == "old"].groupby(["medium", "time"]):
        o = g[g["treat"] == "untr"].set_index("mouse")
        t = g[g["treat"] == "Dox"].set_index("mouse")
        common = sorted(set(o.index) & set(t.index))
        if len(common) >= 2:
            rec = {"medium": medium, "time": time, "n_pairs": len(common)}
            for col in ["A_sig", "Mmat", "NSC_score", "DIFF_score"]:
                d = t.loc[common, col].to_numpy() - o.loc[common, col].to_numpy()
                rec[f"mean_d_{col}"] = round(float(d.mean()), 4)
                rec[f"p_paired_{col}"] = float(stats.ttest_rel(t.loc[common, col], o.loc[common, col]).pvalue)
                rec[f"p_wilcox_{col}"] = float(stats.wilcoxon(d).pvalue) if np.any(d != 0) else np.nan
            paired_rows.append(rec)
    paired = pd.DataFrame(paired_rows)
    paired.to_csv(rf"{RES}\gse245385_paired_dox.csv", index=False)
    lines.append(paired.to_string(index=False) if len(paired) else "  （无 ≥2 配对组）")
    lines.append("")
    # 3) OLS covariate-adjusted Dox effect on old samples
    lines.append("3) OLS 协变量校正（old 样本：treat + sex + row + col + medium×time）：")
    old = sc[sc["age"] == "old"].copy()
    old["is_dox"] = (old["treat"] == "Dox").astype(float)
    old["is_diff"] = (old["medium"] == "DIFF").astype(float)
    old["is_f"] = (old["sex"] == "F").astype(float)
    old["row_num"] = old["row"].map({c: i for i, c in enumerate("ABCDEFGH")}).astype(float)
    # design: intercept, treat, sex, row, col, medium, time dummies (18/48 vs 6), medium×time
    times = sorted(old["time"].unique())
    Xcols = [np.ones(len(old)), old["is_dox"].to_numpy(), old["is_f"].to_numpy(),
             old["row_num"].to_numpy(), old["col"].to_numpy(), old["is_diff"].to_numpy()]
    names = ["intercept", "treat_Dox", "sex_F", "row", "col", "medium_DIFF"]
    for tt in times[1:]:
        Xcols.append((old["time"] == tt).astype(float).to_numpy()); names.append(f"time_{tt}")
    for tt in times[1:]:
        Xcols.append(((old["medium"] == "DIFF") & (old["time"] == tt)).astype(float).to_numpy())
        names.append(f"DIFF×{tt}")
    X = np.column_stack(Xcols)
    ols_rows = []
    for col in ["A_sig", "Mmat", "NSC_score", "DIFF_score"]:
        res = ols_coef(old[col].to_numpy(), X, names)
        r = res[res["term"] == "treat_Dox"].iloc[0]
        ols_rows.append({"score": col, "coef_treat": round(float(r["coef"]), 4),
                         "se": round(float(r["se"]), 4), "t": round(float(r["t"]), 3),
                         "p": float(r["p"]), "n": len(old)})
    ols = pd.DataFrame(ols_rows)
    ols.to_csv(rf"{RES}\gse245385_ols_covariates.csv", index=False)
    lines.append(ols.to_string(index=False))
    lines.append("")
    lines.append("判读（如实）：")
    lines.append("- 本加强版仍为体外 NSC 探索性回放，不构成 P23 体内验证。")
    lines.append("- NSC/DIFF 为 bulk 标志物签名（非逐细胞类型 identity cost）；若 Dox 使 A 年轻向同时 NSC 身份下降/分化上升，提示身份代价。")
    lines.append("- 逐鼠配对与协变量校正用于排除性别/孔位/鼠间差异；样本量仍小（old n=4/组），p 值仅作方向参考。")
    txt = "\n".join(lines)
    with open(rf"{RES}\gse245385_strengthened_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt, flush=True)


if __name__ == "__main__":
    main()
