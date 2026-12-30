# -*- coding: utf-8 -*-
"""生成两个 kernel：
1) task50-signature-release：签名工具化数据集借 kernel output 发布
   （datasets 上传端点在本环境不可用——3 次挂起，如实记录）。
   CSV 经 gzip+base64 嵌入。
2) task50-gtex-audit-t2：GTEx 46 单元独立重算（T2 复现审计）。
"""
import base64
import csv
import gzip
import json
import os

DIR = r"D:\code\bioinformatics\repro"
K1 = os.path.join(DIR, "kaggle_kernel", "task50_signature_release")
K2 = os.path.join(DIR, "kaggle_kernel", "task50_gtex_audit_t2")
os.makedirs(K1, exist_ok=True)
os.makedirs(K2, exist_ok=True)

# ---------- kernel 1：签名发布 ----------
csv_path = os.path.join(DIR, "results", "panorgan_core_shell.csv")
gz = gzip.compress(open(csv_path, "rb").read())
b64 = base64.b64encode(gz).decode()
print("embedded csv b64:", len(b64), flush=True)

scorer_src = open(os.path.join(DIR, "kaggle_dataset",
                               "panorgan-core-signature",
                               "score_a_axis.py"),
                  encoding="utf-8").read()
readme_src = open(os.path.join(DIR, "kaggle_dataset",
                               "panorgan-core-signature", "README.md"),
                  encoding="utf-8").read()

K1_SCRIPT = (
    '"""task50：panorgan core 签名发布（借 kernel output；datasets\n'
    '上传端点不可用的备选通道，如实记录）。\n\n'
    '输出 = 可引用数据包：panorgan_core_shell.csv（CC0）+\n'
    'score_a_axis.py（MIT）+ README.md。kernel URL 版本化。\n'
    '"""\n'
    f'_B64 = "{b64}"\n\n'
    "import base64, gzip\n"
    "\n"
    "open('/kaggle/working/panorgan_core_shell.csv', 'wb').write(\n"
    "    gzip.decompress(base64.b64decode(_B64)))\n"
    "\n"
    f"SCORER = {scorer_src!r}\n"
    "open('/kaggle/working/score_a_axis.py', 'w', encoding='utf-8'"
    ").write(SCORER)\n"
    f"README = {readme_src!r}\n"
    "open('/kaggle/working/README.md', 'w', encoding='utf-8')"
    ".write(README)\n"
    "print('RELEASE-DONE')\n"
)
with open(os.path.join(K1, "task50_signature_release.py"), "w",
          encoding="utf-8") as f:
    f.write(K1_SCRIPT)
with open(os.path.join(K1, "kernel-metadata.json"), "w") as f:
    json.dump({"id": "williamhlq/task50-signature-release",
               "title": "task50 signature release",
               "code_file": "task50_signature_release.py",
               "language": "python", "kernel_type": "script",
               "enable_gpu": False, "enable_internet": False,
               "competition_sources": [], "kernel_sources": [],
               "dataset_sources": []}, f, indent=1)

# ---------- kernel 2：T2 GTEx 独立重算 ----------
sig = {"up": [], "dn": []}
with open(csv_path, encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])

K2_SCRIPT = r'''"""task50 T2：GTEx 46 单元独立重算（复现审计）。

独立实现声明：本 kernel 不复用冻结 kernel（task44/task47 系列）
代码路径；仅按预注册文本（preregistered_gtex_age_gradient.md）
重新实现——pandas read_csv 全表读取（替代流式字节定位）、
向量化打分、独立 BH。单元内逐基因 z 基准（T1 审计已证其为
结论必要组成）。对照 = 本地 results/gtex_tissue_rhos.csv。
"""
import io
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats

BASE = "https://storage.googleapis.com/adult-gtex"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}


def fetch(url):
    return urllib.request.urlopen(
        urllib.request.Request(url), timeout=900).read()


pheno = pd.read_csv(io.BytesIO(fetch(
    BASE + "/annotations/v8/metadata-files/"
           "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")),
    sep="\t")
attrs = pd.read_csv(io.BytesIO(fetch(
    BASE + "/annotations/v8/metadata-files/"
           "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")),
    sep="\t")
meta = attrs.merge(pheno[["SUBJID", "AGE", "SEX"]],
                   # SUBJID = SAMPID 前 2 段（GTEX-1117F）；v1 用
                   # rsplit 取到第 4 段导致 join 全空（0 样本），
                   # v2 修复如实
                   left_on=attrs["SAMPID"].str.split("-")
                   .str[:2].str.join("-"),
                   right_on="SUBJID", how="left")
meta = meta[meta["AGE"].isin(AGE_BINS)]
print("samples with age:", len(meta), flush=True)

counts = meta.groupby(["SMTSD", "AGE"]).size().unstack(fill_value=0)
adm = counts[(counts.sum(axis=1) >= 100) &
             (counts[AGE_BINS].ge(5).sum(axis=1) >= 5)]
units = sorted(adm.index)
print("admissible units:", len(units), flush=True)

SPECIAL = {"brain_spinal_cord_cervical_c_1":
           "brain_spinal_cord_cervical_c-1",
           "cells_ebv_transformed_lymphocytes":
           "cells_ebv-transformed_lymphocytes"}


def slug(u):
    import re
    k = re.sub(r"[^a-z0-9]+", "_", u.lower()).strip("_")
    return SPECIAL.get(k, k)


rows = []
for k, u in enumerate(units):
    url = (f"{BASE}/bulk-gex/v8/rna-seq/tpms-by-tissue/"
           f"gene_tpm_2017-06-05_v8_{slug(u)}.gct.gz")
    try:
        raw = fetch(url)
        df = pd.read_csv(io.BytesIO(raw), sep="\t", skiprows=2,
                         compression="gzip")
    except Exception as ex:
        print(f"[{k+1}/{len(units)}] {u} FETCH-ERR {ex!r}", flush=True)
        continue
    symcol = "Description"
    df[symcol] = df[symcol].astype(str).str.upper()
    sub = df[df[symcol].isin(SIG_UP) | df[symcol].isin(SIG_DN)]
    sub = sub.drop_duplicates(subset=[symcol])
    X = sub.iloc[:, 3:].T.astype(float)   # samples x genes
    is_up = sub[symcol].isin(SIG_UP).values
    meta_u = meta[meta["SMTSD"] == u].set_index("SAMPID")
    X = X[X.index.isin(meta_u.index)]
    ag = meta_u.loc[X.index, "AGE"].map(AGE_BINS.index).values
    if len(ag) < 100 or pd.Series(ag).value_counts().ge(5).sum() < 5:
        print(f"[{k+1}/{len(units)}] {u} excluded at final "
              f"(n={len(ag)})", flush=True)
        continue
    L = np.log1p(X.values)
    mu = L.mean(axis=0, keepdims=True)
    sd = L.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = 1
    Z = (L - mu) / sd
    a_sig = Z[:, is_up].mean(axis=1) - Z[:, ~is_up].mean(axis=1)
    rho, p = stats.spearmanr(ag, a_sig)
    rows.append(dict(smtsd=u, n=len(ag), rho=float(rho), p=float(p)))
    print(f"[{k+1}/{len(units)}] {u} n={len(ag)} rho={rho:+.4f} "
          f"p={p:.3e}", flush=True)


def bh(ps):
    n = len(ps)
    idx = np.argsort(ps)
    q = np.empty(n)
    prev = 1.0
    for r_, i in enumerate(idx[::-1]):
        prev = min(prev, ps[i] * n / (n - r_))
        q[i] = prev
    return q


qs = bh([r["p"] for r in rows])
for r_, qq in zip(rows, qs):
    r_["q"] = float(qq)
pd.DataFrame(rows).to_csv("/kaggle/working/task50_gtex_recompute.csv",
                          index=False)
n_pos = sum(r_["rho"] > 0 and r_["q"] < 0.05 for r_ in rows)
n_neg = sum(r_["rho"] < 0 and r_["q"] < 0.05 for r_ in rows)
print("\n=== T2 VERDICT ===", flush=True)
print(f"N={len(rows)} sig_pos={n_pos} sig_neg={n_neg}", flush=True)
print("SUPPORTED" if (len(rows) >= 10 and n_pos >= 6 and n_pos > n_neg)
      else "OTHER", flush=True)
print("T2-DONE", flush=True)
'''
K2_SCRIPT = K2_SCRIPT.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__",
                                                             SIG_DN)
with open(os.path.join(K2, "task50_gtex_audit_t2.py"), "w",
          encoding="utf-8") as f:
    f.write(K2_SCRIPT)
with open(os.path.join(K2, "kernel-metadata.json"), "w") as f:
    json.dump({"id": "williamhlq/task50-gtex-audit-t2",
               "title": "task50 gtex audit t2",
               "code_file": "task50_gtex_audit_t2.py",
               "language": "python", "kernel_type": "script",
               "enable_gpu": False, "enable_internet": True,
               "competition_sources": [], "kernel_sources": [],
               "dataset_sources": []}, f, indent=1)
print("both kernel packages ready")
