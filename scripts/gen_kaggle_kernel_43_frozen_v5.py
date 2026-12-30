# -*- coding: utf-8 -*-
"""生成 task43 v5 kernel：读 v4 已完成甲基化输出（挂载），只修 RNA
index 映射（打印风格 + Ensembl/uppercase 机械适配）+ 分离判读汇总。
冻结口径不变（RNA 判据同预注册）。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task43_frozen_v7")
os.makedirs(KDIR, exist_ok=True)

import csv
core = {}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        core.setdefault(row["status"], {})[row["gene"]] = row["direction"]
UP = sorted(g for g, d in core["core"].items() if d == "up")
DN = sorted(g for g, d in core["core"].items() if d == "dn")

SCRIPT = '''"""task43 v5：甲基化结果复现（读 v4 输出）+ RNA index 机械映射 + 分离判读。"""
import glob, gzip, json, os, re, sys, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

W = "/kaggle/working"
UP = set({UP_JSON})
DN = set({DN_JSON})

# ---- 甲基化：读 v4 输出（v4 COMPLETE，口径未变）----
by_t = glob.glob("/kaggle/input/**/task43_meth_by_tissue.csv",
                 recursive=True)
print("meth by_tissue found:", by_t, flush=True)
res = pd.read_csv(by_t[0])
print(res.to_string(), flush=True)
n_hit = int(((res["R_reset"] >= 0.30) & (res["p_welch"] < 0.05)).sum())
print(f"METHYL RESET VERDICT: {'SUPPORTED' if n_hit >= 2 else 'NOT SUPPORTED'} "
      f"(R>=0.30 & p<0.05 in {n_hit}/3 tissues)", flush=True)

# ---- RNA：GSE155740 RPKM 矩阵，index 机械映射 ----
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/suppl/"
fn = "GSE155740_Estimated_RPKM_matrix.txt.gz"
urllib.request.urlretrieve(base + fn, f"{W}/{fn}")
df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python", index_col=0)
print("RPKM shape:", df.shape, "cols:", list(df.columns)[:5], flush=True)
print("row0:", {k: str(v) for k, v in list(df.iloc[0].items())[:4]},
      flush=True)
# 符号列探测（机械适配）：某列与签名基因匹配率>0.3 → 用作 index
best, best_hit = None, 0.0
for c in df.columns:
    try:
        hit = df[c].astype(str).str.upper().isin(UP | DN).mean()
    except Exception:
        continue
    if hit > best_hit:
        best, best_hit = c, float(hit)
print("best symbol col:", best, "hit:", round(best_hit, 3), flush=True)
if best is not None and best_hit > 0.3:
    df.index = df[best].astype(str)
    df = df.drop(columns=[best])
print("index head:", list(df.index[:10]), flush=True)
print("index sample mid:", list(df.index[len(df)//2:len(df)//2+10]), flush=True)

idx = pd.Series(df.index.astype(str))
if idx.str.match(r"^\\d+$").mean() > 0.5:
    style = "entrez"
elif idx.str.startswith("ENSMUS").mean() > 0.5:
    style = "ensembl"
else:
    style = "symbol"
print("index style:", style, flush=True)

gene_map = None
if style == "entrez":
    # 数字 index 实为 Ensembl 基因 ID 数字部分（ENSMUSG+11位补零）
    # → 签名 symbol 经 REST symbol-lookup 得 Ensembl ID → 数字匹配
    sig_genes = sorted(UP | DN)
    sym2num = {}
    for k in range(0, len(sig_genes), 100):
        batch = ",".join(sig_genes[k:k+100])
        try:
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/symbol/mus_musculus?"
                "syms=" + batch + "&expand=0",
                headers={"Content-Type": "application/json"})
            data = json.load(urllib.request.urlopen(req, timeout=120))
            for j, d in enumerate(data):
                if isinstance(d, dict) and d.get("id"):
                    gid = d["id"]  # ENSMUSG000xxxxx
                    sym2num[sig_genes[k + j]] = int(
                        gid.replace("ENSMUSG", "").lstrip("0") or "0")
        except Exception as ex:
            print("REST sym batch err:", repr(ex), flush=True)
    print("sig ensembl mapped:", len(sym2num), "/", len(sig_genes),
          flush=True)
    num_set = set(sym2num.values())
    hit = sum(1 for i in df.index
              if int(str(i)) in num_set)
    print("matrix index hits vs sig nums:", hit, "/", len(df.index),
          flush=True)
    df["__sym__"] = [str(sym2num.get(int(str(i)), "NA"))
                     for i in df.index]
    df.index = df["__sym__"]
    df = df.drop(columns=["__sym__"])
elif style == "ensembl":
    ids = [i.split(".")[0] for i in df.index]
    ids_u = list(dict.fromkeys(ids))
    syms = {}
    for k in range(0, len(ids_u), 100):
        batch = ",".join(ids_u[k:k+100])
        try:
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/id/mus_musculus?ids="
                + batch + ";expand=0",
                headers={"Content-Type": "application/json"})
            data = json.load(urllib.request.urlopen(req, timeout=120))
            for d in data:
                if isinstance(d, dict) and d.get("symbol"):
                    syms[d["id"]] = d["symbol"]
        except Exception as ex:
            print("REST batch err:", repr(ex), flush=True)
    print("mapped symbols:", len(syms), "/", len(ids_u), flush=True)
    df.index = [syms.get(ids[i]) for i in range(len(ids))]

df.index = [str(g) for g in df.index]
df = df.loc[[g != "nan" and g != "None" for g in df.index]]
df.index = [g.upper() for g in df.index]
df = df.loc[~df.index.duplicated()]
L = df.T  # 样本 x 基因（RPKM 已归一化，log1p 直接打分）
L = np.log1p(L.clip(lower=0))
pnl = set(L.columns)
ui = [g for g in UP if g in pnl]; di = [g for g in DN if g in pnl]
print("RNA sig overlap: up", len(ui), "dn", len(di), flush=True)

def zs(genes):
    sub = L[genes].to_numpy()
    return ((sub - sub.mean(0)) / (sub.std(0) + 1e-12)).mean(1)
A = zs(ui) - zs(di)

# 条件按 series matrix 顺序对齐（列顺序 = 样本顺序，机械核对打印）
sm = gzip.decompress(urllib.request.urlopen(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/"
    "matrix/GSE155740_series_matrix.txt.gz", timeout=60).read()
).decode(errors="replace")
titles, conds = [], []
for line in sm.splitlines():
    if line.startswith("!Sample_title"):
        titles = [t.strip('"') for t in line.rstrip().split("\\t")[1:]]
    if line.startswith("!Sample_characteristics_ch1") and "condition" in line:
        conds = [t.strip('"').split(": ")[-1] for t in line.rstrip().split("\\t")[1:]]
print("cond list:", conds, flush=True)
print("columns:", list(L.index), flush=True)
assert len(conds) == L.shape[0], "column/condition count mismatch"
rr = pd.DataFrame({"col": L.index, "cond": conds, "A_sig": A})
print(rr.to_string(), flush=True)
olds = rr[rr["cond"] == "Old_untreated"]["A_sig"].to_numpy()
oskm = rr[rr["cond"] == "Old_OSKM.treated"]["A_sig"].to_numpy()
yng = rr[rr["cond"] == "Young_untreated"]["A_sig"].to_numpy()
dA = float(np.median(oskm) - np.median(olds))
_, p = stats.ttest_ind(oskm, olds, equal_var=False)
band = ("NOT-RESET" if abs(dA) <= 0.05 else
        "PARTIAL" if abs(dA) <= 0.15 else "RESET")
direction = "toward-young" if dA < 0 else "toward-old"
print(f"RNA A-AXIS: dA={dA:.4f} p={p:.3g} band={band} dir={direction} "
      f"(n={len(oskm)}v{len(olds)}); young median={np.median(yng):.4f}",
      flush=True)
rr.to_csv(f"{W}/task43_rna_asig.csv", index=False)
print("SEPARATION VERDICT: methyl=", "SUPPORTED" if n_hit >= 2 else "NO",
      "| RNA A-axis=", band, direction, flush=True)
print("DONE", flush=True)
'''

SCRIPT = (SCRIPT.replace("{UP_JSON}", json.dumps(UP))
                .replace("{DN_JSON}", json.dumps(DN)))
with open(os.path.join(KDIR, "task43_frozen_v11.py"), "w", encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task43-frozen-v11",
    "title": "task43 frozen v11",
    "code_file": "task43_frozen_v11.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
    "kernel_sources": ["williamhlq/task43-frozen"],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
