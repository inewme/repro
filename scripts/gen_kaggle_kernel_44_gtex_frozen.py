# -*- coding: utf-8 -*-
"""生成 task44 GTEx 冻结 kernel：人体多组织年龄梯度 A 轴检验。

预注册：results/preregistered_gtex_age_gradient.md（冻结判据）。
分析单元 = SMTSD（逐 gct 文件，文件内统一 z 基准）。
签名 = panorgan bulk core（up 363 / dn 227，鼠源大写直配）。
主检验 = 逐单元 A_sig vs 年龄档序数 Spearman + BH FDR。
次检验 = SMTS Stouffer / 性别分层 / 脑区 / 批次警示 / DTHHRDY。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task44_gtex_frozen")
os.makedirs(KDIR, exist_ok=True)

# ---- 签名（panorgan core，大写嵌入）----
sig = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
print("sig up/dn:", len(sig["up"]), len(sig["dn"]))

SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])

SCRIPT = r'''"""task44：GTEx V8 人体年龄梯度 A 轴检验（预注册冻结口径）。

单元 = SMTSD 逐 gct 文件；A_sig = mean(z_up) - mean(z_dn)（log1p TPM，
文件内逐基因 z）。主检验判据见 preregistered_gtex_age_gradient.md。
"""
import gzip
import re
import urllib.request

import numpy as np
from scipy import stats

BASE = "https://storage.googleapis.com/adult-gtex"
ANNO = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
SUBJ = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
TPM_DIR = BASE + "/bulk-gex/v8/rna-seq/tpms-by-tissue/"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}


def fetch(url):
    req = urllib.request.Request(url)
    return urllib.request.urlopen(req, timeout=600).read()


# ---- 0. 注释 join ----
stxt = fetch(SUBJ).decode("utf-8").rstrip("\n").split("\n")
shdr = stxt[0].split("\t")
j_sub, j_age, j_sex, j_dth = (shdr.index("SUBJID"), shdr.index("AGE"),
                              shdr.index("SEX"), shdr.index("DTHHRDY"))
subj = {}
for ln in stxt[1:]:
    p = ln.split("\t")
    subj[p[j_sub]] = (p[j_age], p[j_sex], p[j_dth])

txt = fetch(ANNO).decode("utf-8").rstrip("\n").split("\n")
hdr = txt[0].split("\t")
i_smpl, i_smts, i_smsd, i_bch = (hdr.index("SAMPID"), hdr.index("SMTS"),
                                 hdr.index("SMTSD"), hdr.index("SMNABTCH"))
smeta = {}
for ln in txt[1:]:
    p = ln.split("\t")
    sid = p[i_smpl]
    sub = "-".join(sid.split("-")[:2])
    a, s, d = subj.get(sub, ("NA", "NA", "NA"))
    if a in AGE_BINS:
        smeta[sid] = (p[i_smts], p[i_smsd], a, s, d, p[i_bch])
print("annotated RNA samples with age:", len(smeta), flush=True)

# SMTSD -> 文件 slug（机械规范化 + 2 个特例）
SPECIAL = {"brain_spinal_cord_cervical_c_1": "brain_spinal_cord_cervical_c-1",
           "cells_ebv_transformed_lymphocytes":
               "cells_ebv-transformed_lymphocytes"}


def norm_slug(smtsd):
    key = re.sub(r"[^a-z0-9]+", "_", smtsd.lower()).strip("_")
    return SPECIAL.get(key, key)


from collections import Counter, defaultdict
cnt = defaultdict(Counter)
for sid, (smts, smsd, a, s, d, b) in smeta.items():
    cnt[smsd][a] += 1
print("SMTSD units:", len(cnt), flush=True)


def admissible(cc):
    """冻结规则：总样本>=100 且 >=5 档每档>=5。"""
    tot = sum(cc.values())
    nb = sum(1 for a in AGE_BINS if cc.get(a, 0) >= 5)
    return tot >= 100 and nb >= 5, tot, nb


cand, excl = [], {}
for smsd, cc in cnt.items():
    ok, tot, nb = admissible(cc)
    if ok:
        cand.append(smsd)
    else:
        excl[smsd] = (tot, nb)
cand.sort()
print("candidate units (annotation prefilter):", len(cand), flush=True)
for u in cand:
    print("  CAND", u, dict(cnt[u]), flush=True)
print("excluded units:", len(excl), flush=True)
for u, (tot, nb) in sorted(excl.items()):
    print(f"  EXCL {u} tot={tot} nbins>=5={nb}", flush=True)

# ---- 1. 逐单元下载 gct 并打分 ----


def score_unit(smtsd):
    """下载逐组织 gct，流式过滤签名基因，返回 (cols, A_sig, n_up, n_dn)。"""
    slug = norm_slug(smtsd)
    url = f"{TPM_DIR}gene_tpm_2017-06-05_v8_{slug}.gct.gz"
    req = urllib.request.Request(url)
    op = urllib.request.urlopen(req, timeout=1800)
    gz = gzip.GzipFile(fileobj=op)
    gz.readline()  # #1.2/#1.3
    gz.readline()  # 维度行
    h = gz.readline().decode().rstrip("\n").split("\t")
    # symbol 列机械定位：v1.2 全量 = Name/Description（列 1）；
    # v1.3 逐组织 = id/Name/Description（列 2）
    sym_idx = h.index("Description")
    cols = h[sym_idx + 1:]
    want_up, want_dn = [], []
    n_up, n_dn = 0, 0
    for line in gz:
        # 定位第 sym_idx 个 tab，symbol 在其后一段
        pos = -1
        for _ in range(sym_idx):
            pos = line.find(b"\t", pos + 1)
        p2 = line.find(b"\t", pos + 1)
        sym = line[pos + 1:p2].decode().upper()
        if sym in SIG_UP:
            n_up += 1
            want_up.append(np.fromstring(line[p2 + 1:].decode(), sep="\t"))
        elif sym in SIG_DN:
            n_dn += 1
            want_dn.append(np.fromstring(line[p2 + 1:].decode(), sep="\t"))
    op.close()
    X = np.vstack(want_up + want_dn).astype(np.float64)
    Z = np.log1p(X)
    mu = Z.mean(axis=1, keepdims=True)
    sd = Z.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (Z - mu) / sd
    nu = len(want_up)
    a_sig = Z[:nu].mean(axis=0) - Z[nu:].mean(axis=0)
    return cols, a_sig, n_up, n_dn


rows_main = []
rows_bins = []
unit_scores = {}
for k, smsd in enumerate(cand):
    try:
        cols, a_sig, n_up, n_dn = score_unit(smsd)
    except Exception as ex:
        print(f"[{k+1}/{len(cand)}] {smsd} FETCH-ERR {ex!r}", flush=True)
        continue
    ages, sexes, dths, batch = [], [], [], []
    keep = []
    for j, sid in enumerate(cols):
        m = smeta.get(sid)
        if m is None:
            continue
        keep.append(j)
        ages.append(m[2]); sexes.append(m[3]); dths.append(m[4])
        batch.append(m[5])
    a_sig = a_sig[keep]
    n_eff = len(keep)
    ok, tot, nb = admissible(Counter(ages))
    smts = smeta[cols[keep[0]]][0]
    print(f"[{k+1}/{len(cand)}] {smsd} n={n_eff}/{tot} up_hit={n_up} "
          f"dn_hit={n_dn} adm={ok}", flush=True)
    if not ok:
        print(f"  -> excluded at final stage (bins={dict(Counter(ages))})",
              flush=True)
        continue
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(ai, a_sig)
    rows_main.append(dict(smtsd=smsd, smts=smts, n=n_eff, up_hit=n_up,
                          dn_hit=n_dn, rho=float(rho), p=float(p)))
    unit_scores[smsd] = (a_sig, ages, sexes, dths, batch, smts)
    for a in AGE_BINS:
        m = np.array([x == a for x in ages])
        if m.sum() > 0:
            rows_bins.append(dict(smtsd=smsd, age=a, n=int(m.sum()),
                                  mean=float(a_sig[m].mean()),
                                  sd=float(a_sig[m].std())))
    print(f"  rho={rho:.4f} p={p:.3e}", flush=True)

# BH FDR（主检验单元集）
def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r, i in enumerate(idx[::-1]):
        rank = n - r
        val = ps[i] * n / rank
        prev = min(prev, val)
        qs[i] = prev
    return qs

if rows_main:
    q = bh_fdr([r["p"] for r in rows_main])
    for r, qq in zip(rows_main, q):
        r["q"] = float(qq)
        r["rho_dir"] = "pos" if r["rho"] > 0 else "neg"
        r["sig_pos"] = (r["rho"] > 0 and qq < 0.05)
        r["sig_neg"] = (r["rho"] < 0 and qq < 0.05)
    import csv as _csv
    with open("/kaggle/working/gtex_tissue_rhos.csv", "w", newline="") as f:
        w = _csv.DictWriter(f, fieldnames=list(rows_main[0].keys()))
        w.writeheader()
        w.writerows(rows_main)
    with open("/kaggle/working/gtex_age_bin_means.csv", "w",
              newline="") as f:
        w = _csv.DictWriter(f, fieldnames=["smtsd", "age", "n", "mean", "sd"])
        w.writeheader()
        w.writerows(rows_bins)

    n_t = len(rows_main)
    n_pos = sum(r["sig_pos"] for r in rows_main)
    n_neg = sum(r["sig_neg"] for r in rows_main)
    n_posdir = sum(r["rho"] > 0 for r in rows_main)
    print("\n=== MAIN VERDICT ===", flush=True)
    print(f"N_t={n_t}  sig_pos(q<0.05)={n_pos}  sig_neg={n_neg}  "
          f"pos_dir={n_posdir}/{n_t}", flush=True)
    if n_t < 10:
        verdict = "DOWNGRADED(N_t<10)"
    elif n_pos >= 6 and n_pos > n_neg:
        verdict = "SUPPORTED"
    elif n_pos >= 3:
        verdict = "PARTIAL"
    else:
        verdict = "NOT SUPPORTED"
    print("VERDICT:", verdict, flush=True)

# ---- 2. 次检验 ----
import csv as _csv

# a. SMTS Stouffer 合并
bysmts = defaultdict(list)
for r in rows_main:
    bysmts[r["smts"]].append(r)
with open("/kaggle/working/gtex_smts_stouffer.csv", "w",
          newline="") as f:
    w = _csv.writer(f)
    w.writerow(["smts", "n_units", "stouffer_z", "stouffer_p",
                "rho_min", "rho_max", "n_sig_pos"])
    for smts, rs in sorted(bysmts.items()):
        zs = [stats.norm.ppf(1 - r["p"]) * (1 if r["rho"] > 0 else -1)
              for r in rs]
        z = np.sum(zs) / np.sqrt(len(zs))
        w.writerow([smts, len(rs), float(z),
                    float(1 - stats.norm.cdf(z)),
                    min(r["rho"] for r in rs),
                    max(r["rho"] for r in rs),
                    sum(r["sig_pos"] for r in rs)])

# b. 性别分层（每性别 >=30 的单元）
rows_sex = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    for sex in ("1", "2"):
        m = np.array([s == sex for s in sexes])
        if m.sum() < 30:
            continue
        ai = np.array([AGE_BINS.index(a) for a in ages])[m]
        rho, p = stats.spearmanr(ai, a_sig[m])
        rows_sex.append(dict(smtsd=smsd, smts=smts, sex=sex, n=int(m.sum()),
                             rho=float(rho), p=float(p)))
with open("/kaggle/working/gtex_sex_split.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "smts", "sex", "n",
                                       "rho", "p"])
    w.writeheader()
    w.writerows(rows_sex)
both = defaultdict(dict)
for r in rows_sex:
    both[r["smtsd"]][r["sex"]] = r
n_same_dir = sum(1 for d in both.values() if len(d) == 2 and
                 d["1"]["rho"] > 0 and d["2"]["rho"] > 0)
print(f"sex split: units both-sex={len(both)} same-positive-dir="
      f"{n_same_dir}", flush=True)

# c. 脑区专项
with open("/kaggle/working/gtex_brain_regions.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "n", "rho", "p", "q"])
    w.writeheader()
    qmap = {r["smtsd"]: r["q"] for r in rows_main}
    for r in rows_main:
        if r["smtsd"].startswith("Brain"):
            w.writerow({k: r[k] for k in ["smtsd", "n", "rho", "p"]} |
                       {"q": qmap[r["smtsd"]]})

# d. 批次-年龄警示（SMNABTCH 含非数字如 BP-43693，类别码化）
import pandas as _pd
rows_b = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    bi = _pd.factorize(batch)[0].astype(np.float64)
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(bi, ai)
    rows_b.append(dict(smtsd=smsd, rho_batch_age=float(rho), p=float(p)))
with open("/kaggle/working/gtex_batch_age.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "rho_batch_age", "p"])
    w.writeheader()
    w.writerows(rows_b)

# e. DTHHRDY 弱参照
rows_d = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    di = np.array([int(d) if d.isdigit() else -1 for d in dths])
    m = di > 0
    if m.sum() < 30:
        continue
    rho, p = stats.spearmanr(di[m], a_sig[m])
    rows_d.append(dict(smtsd=smsd, n=int(m.sum()), rho=float(rho),
                       p=float(p)))
with open("/kaggle/working/gtex_dthhrdy.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "n", "rho", "p"])
    w.writeheader()
    w.writerows(rows_d)

print("\nFINAL VERDICT:", verdict if rows_main else "NO-UNITS", flush=True)
print("DONE", flush=True)
'''

SCRIPT = SCRIPT.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__", SIG_DN)

with open(os.path.join(KDIR, "task44_gtex_frozen.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task44-gtex-frozen",
    "title": "Task44 gtex frozen",
    "code_file": "task44_gtex_frozen.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
    "competition_sources": [],
    "kernel_sources": [],
    "dataset_sources": [],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
