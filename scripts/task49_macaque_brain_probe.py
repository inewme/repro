# -*- coding: utf-8 -*-
"""task49：猴脑反例子分析（post-hoc 解释性，机械口径）。

P21 中恒河猴脑区不复刻 GTEx 脑正漂移（5 区仅 1 区正）。三个候选
解释逐一定量（判读先于运行陈述于本文件头）：
  H1 功效不足：n=15-17 每组织（且样本按个体聚类非独立），
     GTEx 脑区效应量 rho 0.13-0.36 在 n=17 下不可检出。
  H2 聚类结构：500 样本来自 17 个体 × 30 组织——同一组织内
     样本跨个体独立，但全脑池化须按个体处理（逐猴脑均值检验
     才是无伪影推断）。
  H3 年龄覆盖差：猴 3-27 岁 ≈ 人 9-86 岁换算（弥猴换算
     1:3.2 倍寿命近似，如实标注为近似）；幼龄端 3-6 岁为
     少年期而非成人档，与 GTEx 20-29 成人档不可比。
输出：results/task49_macaque_brain_probe.csv + 判读打印。
"""
import csv
import os

import numpy as np
import rdata
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RNA = os.path.join(os.environ["TEMP"], "rnaData.Rdata").replace("\\", "/")
OUT = os.path.join(DIR, "results", "task49_macaque_brain_probe.csv")

SIG_UP, SIG_DN = [], []
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            (SIG_UP if row["direction"] == "up" else SIG_DN).append(
                row["gene"].upper())
SIG_UP, SIG_DN = set(SIG_UP), set(SIG_DN)
print("core:", len(SIG_UP), len(SIG_DN), flush=True)

conv = rdata.read_rda(RNA)
rd = conv["rnaData"]
hdr = conv["headers"].set_index("gene_id")["gene_name"]
arr = rd["rawCounts.whole"]
info = rd["rawCounts.whole.info"].set_index("Samplename")
X = np.asarray(arr.values)
genes = np.asarray(arr.coords["dim_0"].values)
samples = np.asarray(arr.coords["dim_1"].values)
syms = pd_fill = None
import pandas as pd
syms = pd.Series(genes).map(hdr).fillna("").astype(str).str.upper().values
iu = np.array([i for i, s in enumerate(syms) if s in SIG_UP])
idn = np.array([i for i, s in enumerate(syms) if s in SIG_DN])
print("hit:", len(iu), len(idn), flush=True)

ages = info["age"].astype(float).values
tis = info["tissues"].astype(str).values
sidx = {s: i for i, s in enumerate(samples)}

BRAIN = ["Frontal_pole", "Hippocampus", "Hypothalamus",
         "Superior_temporal_gyrus", "Supramarginal_gyrus"]
ALL_TISSUES = sorted(set(tis))


def score(tissues_sel):
    """打分：返回 (samples, a_sig, ages, monkey_ids)。"""
    m = np.isin(tis, tissues_sel)
    sels = [sidx[s] for s in info.index[m]]
    Xs = X[iu.tolist() + idn.tolist()][:, sels].astype(np.float64)
    lib = Xs.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(Xs / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1
    Z = (L - mu) / sd
    a = Z[:len(iu)].mean(axis=0) - Z[len(iu):].mean(axis=0)
    mids = info["id"].astype(str).values[m]  # 个体 ID 列名 id
    return np.array(sels), a, ages[m], mids


# ---- 1. 逐脑区：原始 rho + 个体聚类 bootstrap CI ----
rows = []
rng = np.random.default_rng(42)
per_tissue = {}
for t in BRAIN:
    sels, a, ag, mids = score([t])
    rho, p = stats.spearmanr(ag, a)
    uniq_ids = np.unique(mids)
    boots = []
    for _ in range(5000):
        pick = rng.choice(uniq_ids, len(uniq_ids), replace=True)
        av, av2 = [], []
        for pid in pick:
            m2 = mids == pid
            av.append(ag[m2])
            av2.append(a[m2])
        av = np.concatenate(av)
        av2 = np.concatenate(av2)
        if np.std(av) == 0:
            continue
        boots.append(stats.spearmanr(av, av2)[0])
        # 体重抽样：个体可以有多个组织样本? 每组织每猴 1 样本
        boots[-1] = stats.spearmanr(av, av2)[0]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    m_t = tis == t
    per_tissue[t] = dict(zip(info.index[m_t], a))
    rows.append(dict(analysis="brain_tissue", tissue=t, n=len(ag),
                     rho=round(float(rho), 3), p=f"{p:.3g}",
                     boot_ci=f"[{lo:.3f},{hi:.3f}]",
                     ci_excl_0="no" if lo <= 0 <= hi else "yes"))
    print(f"  {t}: n={len(ag)} rho={rho:+.3f} p={p:.3g} "
          f"bootCI[{lo:.3f},{hi:.3f}]", flush=True)

# ---- 2. 逐猴脑均值（诚实聚类推断，n=17）----
ids = np.unique(info["id"].astype(str).values)
brain_mean = []
age_of = {}
for pid in ids:
    av = []
    for t in BRAIN:
        mask = (info["id"].astype(str).values == pid) & \
               (tis == t)
        if mask.any():
            s = info.index[mask][0]
            if s in per_tissue[t]:
                av.append(per_tissue[t][s])
    if av:
        brain_mean.append(np.mean(av))
        age_of[pid] = ages[(info["id"].astype(str).values == pid)][0]
bm = np.array(brain_mean)
bag = np.array([age_of[p] for p in ids if p in age_of])
rho_p, p_p = stats.spearmanr(bag, bm)
print(f"\nper-monkey brain mean: n={len(bm)} rho={rho_p:+.3f} "
      f"p={p_p:.3g}", flush=True)
rows.append(dict(analysis="per_monkey_brain_mean", tissue="pooled",
                 n=len(bm), rho=round(float(rho_p), 3),
                 p=f"{p_p:.3g}", boot_ci="", ci_excl_0=""))

# ---- 3. 功效：n 下 80% 功效可检 rho（近似公式）----
z_a = stats.norm.ppf(0.975)
z_b = stats.norm.ppf(0.8)
for n in (15, 16, 17, 30, 50, 139, 246):
    rho_det = (z_a + z_b) / np.sqrt(n - 3)
    rows.append(dict(analysis="power_80pct", tissue=f"n={n}",
                     n=n, rho=round(float(rho_det), 3), p="",
                     boot_ci="", ci_excl_0=""))
    print(f"  power80 n={n}: detectable rho>={rho_det:.3f}", flush=True)

# GTEx 脑区效应量参照（task44）
for t, r in (("Amygdala", 0.333), ("Hypothalamus", 0.361),
             ("Hippocampus", 0.198), ("Cortex", 0.075)):
    print(f"  GTEx {t} rho={r}", flush=True)

with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["analysis", "tissue", "n", "rho",
                                      "p", "boot_ci", "ci_excl_0"])
    w.writeheader()
    w.writerows(rows)
print("\nPROBE-DONE ->", OUT, flush=True)
