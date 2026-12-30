# -*- coding: utf-8 -*-
"""生成 task47 冻结 kernel（P21 恒河猴 30 组织第三物种外推）。

判据见 preregistered_prediction_cards_p19_p20_p21.md（冻结）。
数据 = audit kernel task47-macaque-audit 输出的 rnaData.Rdata
（22,507 ENSMMUG x 500 样本；info 含 age/tissues/batch）。
解析链如实记录：pyreadr 读不出 S4 -> rdata 包（纯 Python）成功；
rawCounts.whole 为 xarray DataArray + rawCounts.whole.info 元数据。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task47_macaque_frozen")
os.makedirs(KDIR, exist_ok=True)

sig = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])
print("sig up/dn:", len(sig["up"]), len(sig["dn"]))

SCRIPT = r'''"""task47 冻结 kernel：P21 恒河猴 30 组织 A 轴年龄梯度（预注册判据）。

Li/Kong et al., Nature Methods 2025（figshare 26963386，MIT）。
判据见 preregistered_prediction_cards_p19_p20_p21.md。
"""
import subprocess

subprocess.run(["pip", "install", "-q", "rdata"], check=True)
import glob

import numpy as np
import pandas as pd
import rdata
from scipy import stats

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

# GO/NO-GO 前置条件（冻结阈值：up/dn 任一 >=60% 且两方向均 >=50%）
files = glob.glob("/kaggle/input/**/rnaData.Rdata", recursive=True)
print("mounted rnaData:", files, flush=True)
assert files, "rnaData.Rdata 未挂载"
conv = rdata.read_rda(files[0])
rd = conv["rnaData"]
hdr = conv["headers"]
syms = set(str(s).upper() for s in hdr["gene_name"])
hu = len(syms & SIG_UP)
hd = len(syms & SIG_DN)
print(f"mapping hit: up={hu}/363 ({hu/363:.0%}) "
      f"dn={hd}/227 ({hd/227:.0%})", flush=True)
GO = (hu / 363 >= 0.5 and hd / 227 >= 0.5 and
      (hu / 363 >= 0.6 or hd / 227 >= 0.6))
print("GO/NO-GO:", "GO" if GO else "NO-GO -> NOT-TESTABLE", flush=True)
if not GO:
    with open("/kaggle/working/task47_verdict.txt", "w") as f:
        f.write("NOT TESTABLE\nmapping: up=%d/363 dn=%d/227\n" % (hu, hd))
    raise SystemExit(0)

# counts 矩阵 + 元数据
arr = rd["rawCounts.whole"]
info = rd["rawCounts.whole.info"]
X = np.asarray(arr.values)          # 22507 genes x 500 samples
genes = np.asarray(arr.coords["dim_0"].values)
samples = np.asarray(arr.coords["dim_1"].values)
print("counts:", X.shape, "genes:", len(genes), flush=True)

# ENSMMUG -> symbol（headers 索引 = gene_id）
hdr_i = hdr.set_index("gene_id")
gid_series = pd.Series(genes)
merged = gid_series.map(hdr.set_index("gene_id")["gene_name"])
sym_arr = merged.fillna("").astype(str).str.upper().values
iu = [i for i, s in enumerate(sym_arr) if s in SIG_UP]
idn = [i for i, s in enumerate(sym_arr) if s in SIG_DN]
print(f"hit in matrix: up={len(iu)} dn={len(idn)}", flush=True)

info = info.set_index("Samplename")
sidx = {s: i for i, s in enumerate(samples)}
ages = info["age"].astype(float)
tis = info["tissues"].astype(str)

# 逐组织打分
rows = []
for tissue in sorted(set(tis)):
    m = tis == tissue
    subs = [sidx[s] for s in info.index[m]]
    n = len(subs)
    ages_t = ages[m].values.astype(float)
    if n < 5:
        print(f"  {tissue}: n={n} <5 -> 如实跳过（不入 BH 判据集）",
              flush=True)
        rows.append(dict(tissue=tissue, n=n, rho=np.nan, p=np.nan,
                         q=np.nan, measurable=False))
        continue
    Xs = X[iu + idn][:, subs].astype(np.float64)
    lib = Xs.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(Xs / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (L - mu) / sd
    nu = len(iu)
    a_sig = Z[:nu].mean(axis=0) - Z[nu:].mean(axis=0)
    rho, p = stats.spearmanr(ages_t, a_sig)
    rows.append(dict(tissue=tissue, n=n, rho=float(rho), p=float(p),
                     q=np.nan, measurable=True))
    print(f"  {tissue}: n={n} rho={rho:+.3f} p={p:.2e}", flush=True)

meas = [r for r in rows if r["measurable"]]

# BH FDR（机械规则：仅可测组织 n>=5）
def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r_, i in enumerate(idx[::-1]):
        rank = n - r_
        val = ps[i] * n / rank
        prev = min(prev, val)
        qs[i] = prev
    return qs

q = bh_fdr([r["p"] for r in meas])
for r_, qq in zip(meas, q):
    r_["q"] = float(qq)

import csv as _csv
with open("/kaggle/working/task47_tissue_rhos.csv", "w",
          newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["tissue", "n", "rho", "p", "q",
                                       "measurable"])
    w.writeheader()
    w.writerows(rows)

n_meas = len(meas)
n_pos = sum(1 for r_ in meas if r_["rho"] > 0)
n_sigpos = sum(1 for r_ in meas if r_["rho"] > 0 and r_["q"] < 0.05)
# 脑区 = 数据中实际出现的脑区分区名（机械名单；冒烟时按名称核对，
# 含 Frontal_pole/Hippocampus/Hypothalamus/颞上回/缘上回 5 区）
BRAIN_NAMES = {"Frontal_pole", "Hippocampus", "Hypothalamus",
               "Superior_temporal_gyrus", "Supramarginal_gyrus"}
brain = [r_ for r_ in meas if r_["tissue"] in BRAIN_NAMES]
b_pos = sum(1 for r_ in brain if r_["rho"] > 0)
b_sig = sum(1 for r_ in brain if r_["rho"] > 0 and r_["q"] < 0.05)
print("\nbrain tissues:", [(r_["tissue"], round(r_["rho"], 3),
                            round(r_["q"], 4)) for r_ in brain],
      flush=True)

print("\n=== P21 VERDICT ===", flush=True)
print(f"N_measurable={n_meas}/32 pos_dir={n_pos} "
      f"sig_pos={n_sigpos}", flush=True)
print(f"pred1 (pos>=15/30): {n_pos} -> {n_pos >= 15}", flush=True)
print(f"pred2 (brain majority pos & >=1 sig): b_pos={b_pos}/"
      f"{len(brain)} b_sig={b_sig} -> "
      f"{len(brain) > 0 and b_pos > len(brain) / 2 and b_sig >= 1}",
      flush=True)
p1 = n_pos >= 15
p2 = len(brain) > 0 and b_pos > len(brain) / 2 and b_sig >= 1
if p1 and p2:
    verdict = "SUPPORTED"
elif n_pos >= 8:
    verdict = "PARTIAL"
else:
    verdict = "NOT SUPPORTED"
print("VERDICT:", verdict, flush=True)
with open("/kaggle/working/task47_verdict.txt", "w") as f:
    f.write(f"{verdict}\nn_meas={n_meas}\nn_pos={n_pos}\n"
            f"n_sigpos={n_sigpos}\nbrain_pos={b_pos}/{len(brain)}\n"
            f"brain_sig={b_sig}\n")
print("DONE", flush=True)
'''
SCRIPT = SCRIPT.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__", SIG_DN)

with open(os.path.join(KDIR, "task47_macaque_frozen.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task47-macaque-frozen",
    "title": "task47 macaque frozen",
    "code_file": "task47_macaque_frozen.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
    "competition_sources": [],
    "kernel_sources": ["williamhlq/task47-macaque-audit"],
    "dataset_sources": [],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
