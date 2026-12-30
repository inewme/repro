# -*- coding: utf-8 -*-
"""task50 T1：独立复现审计第一批——恒河猴 32 组织独立重实现对照。

口径（冻结）：不经冻结 kernel 代码路径（kaggle_kernel/task47_*/），
从预注册判据文本独立实现打分与检验，与 results/task47_tissue_rhos.csv
逐数字对照。精度分级：|Δrho|<1e-9 数值一致；否则 FAIL 如实列出。
"""
import csv
import os

import numpy as np
import rdata
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RNA = os.path.join(os.environ["TEMP"], "rnaData.Rdata").replace("\\", "/")
REF = os.path.join(DIR, "results", "task47_tissue_rhos.csv")

# ---- 独立实现（不 import 原 kernel）----
sig_up, sig_dn = [], []
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        if r["status"] == "core":
            (sig_up if r["direction"] == "up" else sig_dn).append(
                r["gene"].upper())
sig_up, sig_dn = set(sig_up), set(sig_dn)

conv = rdata.read_rda(RNA)
rd = conv["rnaData"]
hdr = conv["headers"]
sym_by_id = dict(zip(hdr["gene_id"].astype(str),
                     hdr["gene_name"].astype(str)))
arr = rd["rawCounts.whole"]
info = rd["rawCounts.whole.info"].set_index("Samplename")

X = np.asarray(arr.values)
gids = np.asarray(arr.coords["dim_0"].values)
smp = np.asarray(arr.coords["dim_1"].values)
symbols = np.array([sym_by_id.get(g, "").upper() for g in gids])
sel = np.isin(symbols, list(sig_up)) | np.isin(symbols, list(sig_dn))
Xs = X[sel].astype(np.float64)
syms_sel = symbols[sel]
is_up = np.isin(syms_sel, list(sig_up))

ages = info["age"].astype(float).values
tis = info["tissues"].astype(str).values
pos = {s: i for i, s in enumerate(smp)}


def score_columns(subs):
    """冻结口径：组织子集内 log1p(CPM) -> 逐基因 z -> A_sig。"""
    Xsub = Xs[:, subs]
    lib = Xsub.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(Xsub / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1
    Z = (L - mu) / sd
    return Z[is_up].mean(axis=0) - Z[~is_up].mean(axis=0)


def bh(ps):
    n = len(ps)
    idx = np.argsort(ps)
    q = np.empty(n)
    prev = 1.0
    for r_, i in enumerate(idx[::-1]):
        prev = min(prev, ps[i] * n / (n - r_))
        q[i] = prev
    return q


meas = sorted(set(tis))  # 全部组织名
# 机械准入 n>=5（同冻结口径）
res = {}
for t in meas:
    ss = [pos[s] for s in info.index[tis == t]]
    if len(ss) < 5:
        continue
    a_sig = score_columns(ss)
    rho, p = stats.spearmanr(ages[tis == t], a_sig)
    res[t] = (rho, p, len(ss))
qs = bh([v[1] for v in res.values()])
for t, q in zip(res, qs):
    res[t] = res[t] + (q,)

# ---- 对照 ----
with open(REF, encoding="utf-8-sig") as f:
    ref = {r["tissue"]: r for r in csv.DictReader(f)}

bad = 0
rows = []
for t, (rho, p, n, q) in sorted(res.items()):
    r = ref.get(t)
    dr = abs(rho - float(r["rho"])) if r else None
    dp = abs(p - float(r["p"])) if r else None
    dq = abs(q - float(r["q"])) if r else None
    ok = r is not None and dr < 1e-9 and dp < 1e-9 and dq < 1e-9
    if not ok:
        bad += 1
    rows.append(dict(tissue=t, n=n, rho=rho, rho_ref=r["rho"] if r else "",
                     d_rho=dr, d_p=dp, d_q=dq, match="OK" if ok else "FAIL"))
    print(f"  {t}: d_rho={dr:.2e} d_p={dp:.2e} d_q={dq:.2e} "
          f"{'OK' if ok else 'FAIL'}", flush=True)

print(f"\nT1: {len(res)} tissues audited, FAIL={bad}", flush=True)
with open(os.path.join(DIR, "results", "replication_audit_t1.csv"), "w",
          newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["tissue", "n", "rho", "rho_ref",
                                      "d_rho", "d_p", "d_q", "match"])
    w.writeheader()
    w.writerows(rows)
print("T1-DONE", flush=True)
