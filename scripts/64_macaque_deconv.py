# -*- coding: utf-8 -*-
"""task51 脚本 64：恒河猴 bulk「组成 vs 固有」正式反卷积（预注册 R3-M / M-D1/M-D2）。

数据：%TEMP%/rnaData.Rdata（22507 ENSMMUG x 500 样本，32 组织 x 17 猴 3-27y）
参考：results/deconv_ref_profiles.csv（S_z marker 并集）+ deconv_ref_typescore.csv（Ā_k）
      + deconv_ref_immunegroup.csv（免疫列）
硬对照：逐组织 A_sig rho 必须逐位复现 results/task47_tissue_rhos.csv（同一打分链）。
预注册：results/preregistered_panorgan_deconv_gtex_macaque.md
输出：results/macaque_deconv_composition.csv / macaque_deconv_summary.csv
      / macaque_deconv_types.csv + 判读打印
"""
import os
import re
import warnings

import numpy as np
import pandas as pd
import rdata
from scipy import stats
from scipy.optimize import nnls

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
OUT = os.path.join(DIR, "results")
RNA = os.path.join(os.environ["TEMP"], "rnaData.Rdata").replace("\\", "/")

# 覆盖分诊（预注册 R2.2 同款规则，猴侧映射）
# covered：肝/肺/肌/肾/血管（参考含主导隔室）；其余 coverage-limited（下限解读）
COVERED = {"Liver", "Lung", "Muscle", "Kidney", "Abdominal_aorta",
           "Arteria_cruralis", "Arteria_carotis", "Femoral_vein"}

# ---------- 载入 ----------
conv = rdata.read_rda(RNA)
rd = conv["rnaData"]
hdr = conv["headers"]
arr = rd["rawCounts.whole"]
info = rd["rawCounts.whole.info"]
X = np.asarray(arr.values, dtype=np.float64)          # genes x samples
genes = np.asarray(arr.coords["dim_0"].values)
samples = np.asarray(arr.coords["dim_1"].values)
print(f"counts: {X.shape}, samples: {len(samples)}")

# ENSMMUG -> symbol（headers 索引 = gene_id，task47 同链）
sym_arr = pd.Series(genes).map(
    hdr.set_index("gene_id")["gene_name"]).fillna("").astype(str).str.upper().values

# ---------- 参考与签名 ----------
S = pd.read_csv(os.path.join(OUT, "deconv_ref_profiles.csv"), index_col=0)
ts = pd.read_csv(os.path.join(OUT, "deconv_ref_typescore.csv"))
ig = pd.read_csv(os.path.join(OUT, "deconv_ref_immunegroup.csv"))
COLUMNS = list(S.columns)                              # "source|type"
K = len(COLUMNS)
IMMUNE_COLS = ig[ig["immune"]]["column"].tolist()
IMM_IDX = [COLUMNS.index(c) for c in IMMUNE_COLS]
print(f"参考: {S.shape[0]} genes x {K} 列; 免疫列 {len(IMM_IDX)}: {IMMUNE_COLS}")

sig = {"up": [], "dn": []}
sig_df = pd.read_csv(os.path.join(OUT, "panorgan_core_shell.csv"))
for _, row in sig_df.iterrows():
    if row["status"] == "core":
        sig[row["direction"]].append(row["gene"].upper())
SIG_UP, SIG_DN = set(sig["up"]), set(sig["dn"])

# 参考基因 -> 猴 symbol 大写直配
syms_set = set(s for s in sym_arr if s)
S_syms = set(S.index.astype(str).str.upper())
hit_ref = sorted(S_syms & syms_set)
print(f"参考基因猴直配命中: {len(hit_ref)}/{S.shape[0]} "
      f"({len(hit_ref)/S.shape[0]:.0%})")
ref_idx = {i for i, s in enumerate(sym_arr) if s in S_syms}
sig_syms = (SIG_UP | SIG_DN) & syms_set
print(f"签名猴直配命中: up={len(SIG_UP & syms_set)}/{len(SIG_UP)} "
      f"dn={len(SIG_DN & syms_set)}/{len(SIG_DN)}")

# 上标：基因行 -> S 行
S_up = S.copy()
S_up.index = S_up.index.astype(str).str.upper()
S_up = S_up[~S_up.index.duplicated(keep="first")]
gene_to_srow = {}
for i, s in enumerate(sym_arr):
    if s in S_up.index and s:
        gene_to_srow[i] = S_up.index.get_loc(s)
rowset = sorted(gene_to_srow)
S_mat = S_up.iloc[[gene_to_srow[i] for i in rowset]].values  # G x K
G = len(rowset)
print(f"NNLS 基因集: G={G}")

# Ā_k 对齐 COLUMNS 顺序
ts = ts.set_index("column").loc[COLUMNS]
A_k = ts["a_score"].values.astype(float)

# 硬对照基准
ref47 = pd.read_csv(os.path.join(OUT, "task47_tissue_rhos.csv"))

# 元数据
info = info.set_index("Samplename")
sidx = {s: i for i, s in enumerate(samples)}
ages_all = info["age"].astype(float)
tis_all = info["tissues"].astype(str)

# log1p CPM（全基因，一次算好）
lib = X.sum(axis=0)
lib[lib == 0] = 1.0
L = np.log1p(X / lib * 1e6)

# z 基准逐组织（task47 同款：组织内逐基因 z across samples）
comp_rows, type_rows, sum_rows = [], [], []
fatal = []
for tissue in sorted(set(tis_all)):
    m = tis_all == tissue
    subs = [sidx[s] for s in info.index[m]]
    n = len(subs)
    ages_t = ages_all[m].values.astype(float)
    if n < 5:
        print(f"  {tissue}: n={n} <5 跳过")
        continue
    # A_obs（task47 冻结链精确复刻：签名空间 CPM——lib = 签名基因子集和）
    iu = [i for i, s in enumerate(sym_arr) if s in SIG_UP]
    idn = [i for i, s in enumerate(sym_arr) if s in SIG_DN]
    Xs = X[np.array(iu + idn)][:, subs].astype(np.float64)
    libs = Xs.sum(axis=0)
    libs[libs == 0] = 1.0
    Ls = np.log1p(Xs / libs * 1e6)
    mus = Ls.mean(axis=1, keepdims=True)
    sds = Ls.std(axis=1, ddof=0, keepdims=True)
    sds[sds == 0] = 1.0
    Zs = (Ls - mus) / sds
    nu_ = len(iu)
    a_obs = Zs[:nu_].mean(axis=0) - Zs[nu_:].mean(axis=0)
    rho_obs, p_obs = stats.spearmanr(a_obs, ages_t)
    # 硬对照
    r47 = ref47[ref47["tissue"] == tissue]
    if len(r47) and not np.isnan(r47["rho"].iloc[0]):
        if abs(float(r47["rho"].iloc[0]) - rho_obs) > 1e-8:
            fatal.append((tissue, float(r47["rho"].iloc[0]), rho_obs))
    # NNLS（z 空间，marker 空间 CPM——与 task47 签名空间 CPM 同一约定族）
    Xm = X[rowset][:, subs].astype(np.float64)
    libm = Xm.sum(axis=0)
    libm[libm == 0] = 1.0
    Lm = np.log1p(Xm / libm * 1e6)
    mum = Lm.mean(axis=1, keepdims=True)
    sdm = Lm.std(axis=1, ddof=0, keepdims=True)
    sdm[sdm == 0] = 1.0
    b = ((Lm - mum) / sdm).T              # n x G
    P = np.zeros((n, K))
    rel_res = np.zeros(n)
    for j in range(n):
        p, rnorm = nnls(S_mat, b[j])
        ssum = p.sum()
        P[j] = p / ssum if ssum > 0 else p
        rel_res[j] = rnorm / (np.linalg.norm(b[j]) + 1e-12)
    a_pred = P @ A_k
    # OLS 校准分解（预注册 R3）
    sl, ic = np.polyfit(a_pred, a_obs, 1)
    fitted = sl * a_pred + ic
    resid = a_obs - fitted
    r_fit, p_fit = stats.spearmanr(fitted, ages_t)
    r_res, p_res = stats.spearmanr(resid, ages_t)
    r_ap, p_ap = stats.spearmanr(a_pred, ages_t)
    R2 = np.corrcoef(a_obs, a_pred)[0, 1] ** 2
    # E1 免疫占比
    p_imm = P[:, IMM_IDX].sum(axis=1)
    r_imm, p_immage = stats.spearmanr(p_imm, ages_t)
    tag = "covered" if tissue in COVERED else "coverage_limited"
    sum_rows.append(dict(
        tissue=tissue, n=n, coverage=tag,
        rho_age_a_obs=rho_obs, p_a_obs=p_obs,
        rho_age_a_pred=r_ap, rho_age_fitted=r_fit, p_fitted=p_fit,
        rho_age_resid=r_res, p_resid=p_res,
        R2_a_obs_a_pred=R2, ratio=abs(r_fit) / (abs(rho_obs) + 1e-12),
        rho_age_immune=r_imm, p_immune=p_immage,
        rel_resid_med=float(np.median(rel_res)),
        sd_pred_over_obs=float(a_pred.std() / (a_obs.std() + 1e-12))))
    for j, sname in enumerate(info.index[m]):
        row = dict(tissue=tissue, sample=sname,
                   age=float(ages_t[j]),
                   p_immune=float(p_imm[j]),
                   rel_resid=float(rel_res[j]))
        for k2, col in enumerate(COLUMNS):
            short = col.split("|", 1)[1].replace(" ", "_")[:28]
            row[f"p_{short}"] = float(P[j, k2])
        comp_rows.append(row)
    for j, col in enumerate(COLUMNS):
        type_rows.append(dict(tissue=tissue, column=col,
                              p_mean=float(P[:, j].mean()),
                              rho_age_type=float(stats.spearmanr(
                                  P[:, j], ages_t)[0]) if n >= 5 else np.nan))
    print(f"  {tissue}: n={n} rho_obs={rho_obs:.3f} rho_fit={r_fit:.3f} "
          f"rho_resid={r_res:.3f} R2={R2:.2f} imm={r_imm:+.3f}(p={p_immage:.3f}) "
          f"resid={np.median(rel_res):.2f} [{tag}]")

print("\n硬对照（task47 rho 逐位）:", "PASS" if not fatal else f"FATAL {fatal}")

# ---------- 判读 ----------
S_df = pd.DataFrame(sum_rows)
S_df.to_csv(os.path.join(OUT, "macaque_deconv_summary.csv"), index=False)
pd.DataFrame(comp_rows).to_csv(
    os.path.join(OUT, "macaque_deconv_composition.csv"), index=False)
pd.DataFrame(type_rows).to_csv(
    os.path.join(OUT, "macaque_deconv_types.csv"), index=False)

cov = S_df[S_df["coverage"] == "covered"]
print(f"\n判定集（covered）: {len(cov)}/{len(S_df)} 组织")

# M-D1：免疫占比随龄符号检验（全 32 组织 + covered）
for name, d in [("all32", S_df), ("covered", cov)]:
    pos = int((d["rho_age_immune"] > 0).sum())
    neg = int((d["rho_age_immune"] < 0).sum())
    from math import comb
    k = max(pos, neg)
    p_bin = sum(comb(pos + neg, i) for i in range(k, pos + neg + 1)) / \
        2 ** (pos + neg) * 2
    z = (d["rho_age_immune"] * np.sqrt(d["n"])).sum() / np.sqrt(d["n"].sum())
    p_st = 2 * stats.norm.sf(abs(z))
    print(f"[{name}] 免疫正 {pos} / 负 {neg} / ns 中性 "
          f"{len(d)-pos-neg}；二项 p={p_bin:.4f}；Stouffer z={z:.2f} p={p_st:.2e}")

# M-D2：A 分解描述性
print("\nM-D2 A 分解（描述性，n=17 功效限制如实）：")
print(S_df[["tissue", "n", "rho_age_a_obs", "rho_age_fitted",
            "rho_age_resid", "R2_a_obs_a_pred", "ratio", "coverage"]]
      .round(3).to_string())
print(f"\ncovered 中位 ratio={cov['ratio'].median():.2f}，"
      f"同号率={float((np.sign(cov['rho_age_fitted'])==np.sign(cov['rho_age_a_obs'])).mean()):.2f}")
