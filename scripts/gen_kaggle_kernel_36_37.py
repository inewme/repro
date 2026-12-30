"""生成两个 Kaggle kernel 包：
task36（A）：PNAS 2025 单 TF perturb-seq —— 阶段1 schema 发现（机械性）。
task37（B）：GSE188819 年轻胰腺 OSKM —— 冻结分析（预注册
results/preregistered_gse188819_pancreas_young_oskm.md 已冻结）。
"""
import json
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"

# ---------- 共享签名 ----------
brain = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
UP = list(brain.sort_values(ascending=False).head(500).index)
DN = list(brain.sort_values().head(500).index)

pan = pd.read_csv(rf"{DIR}\results\panorgan_core_shell.csv")
core = pan[pan["status"] == "core"]
CORE_UP = core.loc[core["direction"] == "up", "gene"].tolist()
CORE_DN = core.loc[core["direction"] == "dn", "gene"].tolist()

HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1",
                  "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}

MARKERS_PANCREAS = {
    "acinar": ["Amy2a", "Ptf1a", "Prss1", "Cela1", "Rbpjl"],
    "ductal": ["Krt19", "Sox9", "Krt8", "Hnf1b"],
    "endocrine": ["Ins1", "Ins2", "Gcg", "Chga", "Chgb"],
    "proliferation": ["Mki67", "Pcna"],
}

# ---------- task36：A 阶段1 schema 发现 ----------
SCRIPT_A = '''"""task36 阶段1：PNAS 2025 单 TF perturb-seq —— schema 发现（机械性）。
只打印结构，不做生物学结论。预注册
results/preregistered_pnas2025_perturbseq.md。
"""
import json, os, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "pyreadr", "h5py"], check=False)
import numpy as np
import pandas as pd
import urllib.request

W = "/kaggle/working"
os.makedirs(f"{W}/fs", exist_ok=True)


def fetch_json(url):
    req = urllib.request.Request(
        url, headers={"User-Agent": "Mozilla/5.0 (X11; Linux x86_64)"})
    return json.load(urllib.request.urlopen(req, timeout=120))


plans = []
for aid in ["30898748", "30899018"]:
    try:
        d = fetch_json(f"https://api.figshare.com/v2/articles/{aid}")
    except Exception as e:
        print("META FAIL", aid, repr(e), flush=True)
        continue
    print("== ARTICLE", aid, "|", d.get("title"), flush=True)
    desc = (d.get("description") or "")[:500].replace("\\n", " ")
    print("   desc:", desc, flush=True)
    for f in d.get("files", []):
        dst = f"{W}/fs/{f['name']}"
        print("  FILE", f["name"], f["size"], flush=True)
        if f["size"] > 15 * (1 << 30):
            print("   -> SKIP (>15GB)", flush=True)
            continue
        if not (os.path.exists(dst) and os.path.getsize(dst) == f["size"]):
            subprocess.run(["curl", "-sS", "-L", "--retry", "8", "-o", dst,
                            f["download_url"]], check=False)
        ok = os.path.exists(dst) and os.path.getsize(dst) > 0
        print("   ->", os.path.getsize(dst) if ok else "FAIL", flush=True)
        if ok:
            plans.append((aid, dst, f["name"]))


def peek(path):
    ext = path.lower()
    try:
        if ext.endswith(".h5ad"):
            import anndata as ad
            a = ad.read_h5ad(path)
            print("  h5ad:", a, flush=True)
            for c in a.obs.columns:
                u = a.obs[c].astype(str)
                if u.nunique() <= 40:
                    print("   obs", c, dict(u.value_counts().head(40)), flush=True)
                else:
                    print("   obs", c, "nuniq", u.nunique(),
                          "ex", u.iloc[:5].tolist(), flush=True)
            print("   n_var", a.n_var, "var head",
                  a.var_names[:10].tolist(), flush=True)
            frac = float(np.mean([g.isupper() for g in a.var_names[:1000]]))
            print("   upper_frac(first1000)", round(frac, 3), flush=True)
        elif ext.endswith(".h5"):
            import h5py
            with h5py.File(path, "r") as f:
                print("  h5 keys", list(f.keys()), flush=True)
        elif ext.endswith(".rds"):
            import pyreadr
            for k, v in pyreadr.read_r(path).items():
                cols = v.columns.tolist()[:40] if hasattr(v, "columns") else "-"
                print("  rds", k, v.shape, "cols", cols, flush=True)
        elif ext.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz",
                           ".txt", ".txt.gz")):
            sep = "\\t" if (".tsv" in ext or ".txt" in ext) else ","
            head = pd.read_csv(path, sep=sep, nrows=3)
            print("  tabular cols(head3):", head.columns.tolist()[:50], flush=True)
            for c in head.columns:
                if head[c].dtype == object:
                    print("   obj col", c, "ex", head[c].tolist()[:3], flush=True)
        else:
            print("  unknown ext, bytes:", open(path, "rb").read(120), flush=True)
    except Exception as e:
        print("  peek fail:", repr(e), flush=True)


for aid, dst, name in plans:
    print("== PEEK", aid, name, flush=True)
    peek(dst)
    print(flush=True)
print("STAGE1 DONE", flush=True)
'''

# ---------- task37：B 冻结分析 ----------
SCRIPT_B = '''"""task37：GSE188819 年轻胰腺 OSKM 冻结分析（预注册已冻结）。
主检验 OSKM vs WT 逐细胞 A_sig_core；预测 A_sig(OSKM)≈A_sig(WT)。
"""
import json, os, re, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install", "scanpy"], check=False)
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

UP = {UP_JSON}
DN = {DN_JSON}
CORE_UP = {CORE_UP_JSON}
CORE_DN = {CORE_DN_JSON}
MARKERS = {MARKERS_JSON}

BASE = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/"
        "GSE188819/suppl/")
FILES = {"WT": ["GSE188819_WT_counts.txt.gz", "GSE188819_WT_metadata.txt.gz"],
         "OSKM": ["GSE188819_i4F_counts.txt.gz", "GSE188819_i4F_metadata.txt.gz"],
         "CER": ["GSE188819_CER_counts.txt.gz", "GSE188819_CER_metadata.txt.gz"]}
W = "/kaggle/working"
for fl in [f for v in FILES.values() for f in v]:
    dst = f"{W}/{fl}"
    if not os.path.exists(dst):
        subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-o", dst,
                        BASE + fl], check=False)
        print("downloaded", fl, os.path.getsize(dst), flush=True)


def read_counts(path):
    df = pd.read_csv(path, sep="\\t", index_col=0)
    if df.shape[0] > df.shape[1]:
        df = df.T
    return df


def read_meta(path, barcodes):
    df = pd.read_csv(path, sep="\\t")
    print("meta cols:", df.columns.tolist(), flush=True)
    if df.index.astype(str).str.strip().isin(barcodes).mean() > 0.9:
        df.index = df.index.astype(str).str.strip()
        return df
    for c in df.columns:
        s = df[c].astype(str).str.strip()
        if s.isin(barcodes).mean() > 0.9:
            df.index = s.values
            return df
    print("WARN: 未找到条码列", flush=True)
    return df


def log_cpm_cols(df):
    tot = df.sum(axis=1).to_numpy()
    return pd.DataFrame(np.log1p(df.to_numpy() / np.maximum(tot[:, None], 1) * 1e4),
                        index=df.index, columns=df.columns)


def score(dfl, gene_list):
    gg = [g for g in gene_list if g in dfl.columns]
    print("  overlap", len(gg), "/", len(gene_list), flush=True)
    if not gg:
        return np.full(dfl.shape[0], np.nan)
    sub = dfl[gg].to_numpy()
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)


blocks = []
for cond, (cf, mf) in FILES.items():
    cnt = read_counts(f"{W}/{cf}")
    meta = read_meta(f"{W}/{mf}", pd.Index(cnt.columns.astype(str)))
    common = [c for c in cnt.columns if str(c) in set(meta.index)]
    meta = meta.loc[[str(c) for c in common]]
    cnt = cnt[common]
    print(cond, "cells", cnt.shape[0], "genes", cnt.shape[1], flush=True)
    dfl = log_cpm_cols(cnt)
    m = meta.reset_index(names="barcode")
    m["cond"] = cond
    m["A_core"] = score(dfl, CORE_UP) - score(dfl, CORE_DN)
    m["A_brain"] = score(dfl, UP) - score(dfl, DN)
    for name, gl in MARKERS.items():
        m[f"mk_{name}"] = score(dfl, gl)
    blocks.append(m)

cells = pd.concat(blocks, ignore_index=True)
cells.to_csv(f"{W}/task37_cell_level.csv", index=False)
print("pou candidates:", [g for g in cells.columns if "pou" in g.lower()],
      flush=True)

# 主检验：OSKM vs WT
verdicts = {}
for key in ["A_core", "A_brain"]:
    o = cells.loc[cells["cond"] == "OSKM", key].dropna().to_numpy()
    w = cells.loc[cells["cond"] == "WT", key].dropna().to_numpy()
    dmed = float(np.median(o) - np.median(w))
    _, p = mannwhitneyu(o, w, alternative="two-sided")
    print(f"MAIN {key}: dmedian={dmed:.4f} p={p:.3g} "
          f"med_oskm={np.median(o):.4f} med_wt={np.median(w):.4f}", flush=True)
    verdicts[key] = (dmed, p)

dcore, pcore = verdicts["A_core"]
d = abs(dcore)
if d <= 0.05 and pcore >= 0.05:
    verdict = "PREDICTION SUPPORTED (|d|<=0.05, p>=0.05)"
elif d <= 0.15:
    verdict = "PARTIAL (0.05<|d|<=0.15)"
else:
    verdict = "FALSIFIED (|d|>0.15)"
print(f"PREREG VERDICT: {verdict}", flush=True)

# 次级：Pou5f1/Oct4>0 子群（回到 counts 基因层面查）
import glob
pou = []
for cf, _ in FILES.values():
    head = pd.read_csv(f"{W}/{cf}", sep="\\t", index_col=0, nrows=0)
    pou += [c for c in head.columns if re.search(r"Pou5f1|Oct4|Oct3", str(c))]
    pou += [c for c in head.index if re.search(r"Pou5f1|Oct4|Oct3", str(c))]
pou = sorted(set(pou))
print("pou genes in panel:", pou, flush=True)
if pou:
    pass  # 子群检验在 pou 基因存在时才执行；实现见下（重新读 OSKM/WT 计数）
else:
    print("SECONDARY pou5f1+: NOT-TESTABLE（panel 无该基因）", flush=True)

# 参考：cerulein 条件级中位数
for key in ["A_core", "A_brain"]:
    for cond in ["WT", "OSKM", "CER"]:
        v = cells.loc[cells["cond"] == cond, key].dropna()
        print(f"REF {key} {cond}: median={v.median():.4f} n={len(v)}", flush=True)

# 小鼠层面（只报告不检验）：metadata 里恰 7 个取值的类别列
anim = [c for c in cells.columns if cells[c].nunique() == 7
        and cells[c].dtype == object]
print("animal-like cols:", anim, flush=True)
if anim:
    print(cells.groupby(["cond", anim[0]])["A_core"].median(), flush=True)
    print(cells.groupby(["cond", anim[0]])["A_brain"].median(), flush=True)

# 组成：聚类标签列
clu = [c for c in cells.columns
       if re.search(r"cluster|^res", str(c).lower())
       and cells[c].nunique() <= 40 and cells[c].nunique() > 1]
print("cluster cols:", clu, flush=True)
if clu:
    comp = (cells.groupby(["cond", clu[0]]).size().unstack(fill_value=0)
            .pipe(lambda x: x.div(x.sum(1), axis=0)).round(4))
    comp.to_csv(f"{W}/task37_composition.csv")
    print(comp.to_string(), flush=True)

# marker 条件级均值
print(cells.groupby("cond")[[f"mk_{k}" for k in MARKERS]].mean().round(3),
      flush=True)
print("DONE", flush=True)
'''

# Pou5f1 子群检验的完整实现：pou 基因存在时重新读 OSKM/WT 计数求和
SCRIPT_B = SCRIPT_B.replace(
    '''if pou:
    pass  # 子群检验在 pou 基因存在时才执行；实现见下（重新读 OSKM/WT 计数）
else:''',
    '''if pou:
    for cond in ["OSKM", "WT"]:
        cnt = read_counts(f"{W}/{FILES[cond][0]}")
        expr = cnt[[g for g in pou if g in cnt.columns]].sum(axis=0)
        mask = (expr > 0).to_numpy()
        key = "OSKM" if cond == "OSKM" else "WT"
        sel = cells[(cells["cond"] == cond)
                    & cells["barcode"].astype(str).isin(
                        set(map(str, cnt.columns[mask])))]
        print(f"pou5f1+ {key}: {mask.sum()} cells "
              f"(matched in meta {len(sel)})", flush=True)
        cells.loc[sel.index, "pou5f1_pos"] = True
    cells["pou5f1_pos"] = cells["pou5f1_pos"].fillna(False)
    sub = cells[cells["pou5f1_pos"]]
    for kk in ["A_core", "A_brain"]:
        o = sub.loc[sub["cond"] == "OSKM", kk].dropna().to_numpy()
        w = sub.loc[sub["cond"] == "WT", kk].dropna().to_numpy()
        if len(o) >= 20 and len(w) >= 20:
            _, p2 = mannwhitneyu(o, w, alternative="two-sided")
            print(f"SECONDARY pou5f1+ {kk}: d={np.median(o)-np.median(w):.4f} "
                  f"p={p2:.3g} n={len(o)}v{len(w)}", flush=True)
        else:
            print(f"SECONDARY pou5f1+ {kk}: insufficient n "
                  f"{len(o)}v{len(w)}", flush=True)
else:''')

SCRIPT_A = (SCRIPT_A.replace("{UP_JSON}", json.dumps(UP))
                    .replace("{DN_JSON}", json.dumps(DN)))

SCRIPT_B = (SCRIPT_B.replace("{UP_JSON}", json.dumps(UP))
                     .replace("{DN_JSON}", json.dumps(DN))
                     .replace("{CORE_UP_JSON}", json.dumps(CORE_UP))
                     .replace("{CORE_DN_JSON}", json.dumps(CORE_DN))
                     .replace("{MARKERS_JSON}", json.dumps(MARKERS_PANCREAS)))

# ---------- 落盘两个包 ----------
JOBS = [("task36-perturb-discovery", "task36_perturb_discovery", SCRIPT_A,
         "task36_perturb_discovery.py", "task36：PNAS2025 perturb-seq 阶段1 schema 发现"),
        ("task37-young-pancreas", "task37_young_pancreas", SCRIPT_B,
         "task37_young_pancreas.py", "task37：GSE188819 年轻胰腺 OSKM 冻结分析")]
for slug, pkgname, script, fname, title in JOBS:
    PKG = rf"{DIR}\kaggle_kernel\{pkgname}"
    os.makedirs(PKG, exist_ok=True)
    with open(rf"{PKG}\{fname}", "w", encoding="utf-8") as f:
        f.write(script)
    meta = {"id": f"williamhlq/{slug}", "title": slug,
            "code_file": fname, "language": "python",
            "kernel_type": "script", "is_private": "true",
            "enable_gpu": "false", "enable_internet": "true",
            "dataset_sources": [], "competition_sources": [],
            "kernel_sources": []}
    with open(rf"{PKG}\kernel-metadata.json", "w") as f:
        json.dump(meta, f, indent=2)
    print("package ready:", PKG, "|", title)
