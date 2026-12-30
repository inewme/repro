# -*- coding: utf-8 -*-
"""生成 task43 冻结 kernel：GSE156558 表观-转录层分离检验。
预注册 results/preregistered_gse156558_meth_sep.md（2026-12-08 冻结）。
甲基化：数据内 age-axis（ctrl 构造）投影，逐染色体分块省内存。
RNA：GSE155740 同批动物胰腺，panorgan core A 轴。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task43_frozen")
os.makedirs(KDIR, exist_ok=True)

# 签名嵌入（panorgan core）
core = {}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        core.setdefault(row["status"], {})[row["gene"]] = row["direction"]
UP = sorted([g for g, d in core["core"].items() if d == "up"])
DN = sorted([g for g, d in core["core"].items() if d == "dn"])
print("core sig:", len(UP), "up,", len(DN), "dn")

SCRIPT = '''"""task43 冻结：表观-转录层分离（预注册 gse156558_meth_sep 口径）。
阶段1 schema 确认（cov 列序/RNA suppl 结构，机械适配）→ 阶段2 冻结分析。
"""
import glob, gzip, os, re, sys, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

W = "/kaggle/working"
UP = set({UP_JSON})
DN = set({DN_JSON})
print("sig:", len(UP), "up", len(DN), "dn", flush=True)

# ============ 阶段1a：cov 格式确认 ============
cov_files = sorted(glob.glob("/kaggle/input/**/*.cov.gz", recursive=True))
if not cov_files:
    # 兜底：从 v3 输出直链重新下载（45 个 ~1GB）
    import subprocess
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "requests"],
                   check=False)
    import requests, json as _json
    cred = _json.load(open("/kaggle/input/kaggle-credentials/kaggle.json")) \
        if os.path.exists("/kaggle/input/kaggle-credentials/kaggle.json") \
        else None
    print("cov glob empty; trying output listing via public API", flush=True)
    # 公开 kernel 输出 API 不需鉴权（public kernel）:
    r = requests.get(
        "https://www.kaggle.com/api/v1/kernels/output?"
        "userName=williamhlq&kernelSlug=task43-meth-audit-v3", timeout=120)
    files = r.json().get("files", [])
    print("v3 output files:", len(files), flush=True)
    os.makedirs("/tmp/cov", exist_ok=True)
    for fobj in files:
        if fobj["fileName"].endswith(".cov.gz"):
            out = "/tmp/cov/" + fobj["fileName"]
            with requests.get(fobj["url"], stream=True, timeout=600) as resp:
                resp.raise_for_status()
                with open(out, "wb") as fo:
                    for ch in resp.iter_content(1 << 20):
                        fo.write(ch)
            cov_files.append(out)
    print("cov downloaded:", len(cov_files), flush=True)
cov_files = sorted(cov_files)
print("cov files:", len(cov_files), flush=True)
print("cov files:", len(cov_files), flush=True)
with gzip.GzipFile(cov_files[0], "rb") as f:
    for i, line in enumerate(f):
        print("COVHEAD:", line.decode().rstrip()[:150], flush=True)
        if i >= 2:
            break

def parse_meth(parts):
    """机械适配：bismark cov(chrom s e pct n) 或 pilot(chrom s e C T)。"""
    c4, c5 = float(parts[3]), float(parts[4]) if len(parts) > 4 else None
    if c4 <= 100 and c5 is not None and c5 >= 1 and float(c5).is_integer():
        return c4 / 100.0, c5
    if c5 is not None and c4 >= 1 and c5 >= 1:
        return c4 / (c4 + c5), c4 + c5
    return c4, 1.0

def sample_group(path):
    b = os.path.basename(path)
    if "_young_ctrl_" in b: return "young"
    if "_old_ctrl_" in b: return "old"
    return "oskm"
def sample_tissue(path):
    b = os.path.basename(path)
    for t in ["pancreas", "spleen", "liver"]:
        if t in b: return t
    return "?"

CHROMS = [str(c) for c in list(range(1, 20)) + ["X", "Y", "MT"]]
paths = cov_files
groups = [sample_group(p) for p in paths]
tissues = [sample_tissue(p) for p in paths]
meta = pd.DataFrame({"path": paths, "group": groups, "tissue": tissues})
print(meta.to_string(), flush=True)

# ============ 阶段1b+2：逐染色体分块构造 age-axis ============
# 每染色体内：矩阵 M[45, n_g]（cov>=5），共享>=40 过滤；插补列均值
# d_g = old_mean - young_mean；s_i = sum((x_i-young_mean)*d)/sum(d^2)
contrib = np.zeros(len(paths)); denom_tot = 0.0
s_loo_err = np.zeros(len(paths))          # LOO 敏感性（ctrl 样本）
chrom_stats = []
rng = np.random.default_rng(43)
half_mask_global = {}                      # 分半敏感性按 chrom 收集
proj_half = np.zeros(len(paths)); den_half_tot = 0.0

for chrom in CHROMS:
    per = {}                               # key(start) -> [45 floats + cnt]
    any_data = False
    for i, p in enumerate(paths):
        with gzip.GzipFile(p, "rb") as f:
            for line in f:
                pt = line.decode().rstrip().split("\\t")
                if pt[0] != chrom:
                    continue
                frac, cov = parse_meth(pt)
                if cov < 5:
                    continue
                key = int(pt[1])
                if key not in per:
                    per[key] = [np.nan] * len(paths)
                if np.isnan(per[key][i]):
                    per[key][i] = frac
                any_data = True
    if not any_data or len(per) < 1000:
        chrom_stats.append((chrom, len(per)))
        continue
    keys = np.array(sorted(per.keys()))
    M = np.array([per[k] for k in keys], dtype=np.float32).T  # 45 x n_g
    del per
    ok = (~np.isnan(M)).sum(0) >= 40
    M = M[:, ok]
    keys = keys[ok]
    if M.shape[1] < 1000:
        chrom_stats.append((chrom, M.shape[1])); continue
    col_mu = np.nanmean(M, 0)
    idx = np.where(np.isnan(M))
    M[idx] = np.take(col_mu, idx[1])
    yi = [j for j, g in enumerate(groups) if g == "young"]
    oi = [j for j, g in enumerate(groups) if g == "old"]
    ym, om = M[yi].mean(0), M[oi].mean(0)
    d = om - ym
    dd = float((d * d).sum())
    if dd <= 0:
        chrom_stats.append((chrom, M.shape[1])); continue
    contrib += (M - ym) @ d
    denom_tot += dd
    # 分半 CpG
    hm = rng.random(M.shape[1]) < 0.5
    if hm.sum() >= 500:
        dh = d[hm]; ddh = float((dh * dh).sum())
        proj_half += (M[:, hm] - ym[hm]) @ dh
        den_half_tot += ddh
    # ctrl LOO 敏感性
    for j in yi + oi:
        ym2 = np.delete(M[yi], [k for k, x in enumerate(yi) if x == j], 0).mean(0) if j in yi else ym
        om2 = np.delete(M[oi], [k for k, x in enumerate(oi) if x == j], 0).mean(0) if j in oi else om
        d2 = om2 - ym2; dd2 = float((d2 * d2).sum())
        s2 = float((M[j] - ym2) @ d2 / dd2)
        s_full = float((M[j] - ym) @ d / dd)
        s_loo_err[j] = max(s_loo_err[j], abs(s2 - s_full))
    chrom_stats.append((chrom, M.shape[1]))
    print(f"chrom {chrom}: {M.shape[1]} CpGs kept", flush=True)

meta["s"] = contrib / max(denom_tot, 1e-12)
meta["s_half"] = proj_half / max(den_half_tot, 1e-12)
meta["loo_err"] = s_loo_err
print("chrom_stats:", chrom_stats, flush=True)
print(meta[["group", "tissue", "s", "s_half", "loo_err"]].to_string(), flush=True)
print("half-set spearman:",
      stats.spearmanr(meta["s"], meta["s_half"]).statistic, flush=True)

res = []
for t in ["pancreas", "spleen", "liver"]:
    sub = meta[meta["tissue"] == t]
    oy, oo, ox = (sub[sub["group"] == g]["s"].to_numpy()
                  for g in ["young", "old", "oskm"])
    R = (oo.mean() - ox.mean()) / max(oo.mean() - oy.mean(), 1e-12)
    _, p = stats.ttest_ind(ox, oo, equal_var=False)
    res.append({"tissue": t, "n_y": len(oy), "n_o": len(oo), "n_x": len(ox),
                "s_young": round(float(oy.mean()), 4),
                "s_old": round(float(oo.mean()), 4),
                "s_oskm": round(float(ox.mean()), 4),
                "R_reset": round(float(R), 3), "p_welch": float(p)})
res = pd.DataFrame(res)
print(res.to_string(), flush=True)
n_hit = int(((res["R_reset"] >= 0.30) & (res["p_welch"] < 0.05)).sum())
print(f"METHYL RESET VERDICT: {'SUPPORTED' if n_hit >= 2 else 'NOT SUPPORTED'} "
      f"(R>=0.30 & p<0.05 in {n_hit}/3 tissues)", flush=True)
res.to_csv(f"{W}/task43_meth_by_tissue.csv", index=False)
meta.to_csv(f"{W}/task43_meth_sample_scores.csv", index=False)

# ============ RNA：GSE155740 同批动物 A 轴 ============
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/suppl/"
html = urllib.request.urlopen(base, timeout=60).read().decode(errors="replace")
files = re.findall(r'href="(GSE155740[^"]+)"', html)
print("RNA suppl files:", files, flush=True)
cnt = None
for fn in files:
    if fn.endswith((".txt.gz", ".tsv.gz", ".csv.gz")):
        urllib.request.urlretrieve(base + fn, f"{W}/{fn}")
        df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python",
                         index_col=0, nrows=5)
        print("RNAFILE:", fn, list(df.columns)[:6], df.shape, flush=True)
        df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python", index_col=0)
        # genes x samples 或 samples x genes（机械适配）
        if df.shape[0] > df.shape[1] and df.shape[0] > 20000:
            cnt = df
        else:
            cnt = df.T
        break
if cnt is None:
    print("RNA: no counts file -> RNA part NOT-TESTABLE", flush=True)
else:
    cnt = cnt.loc[~cnt.index.duplicated()]
    L = np.log1p(cnt / cnt.sum(0).clip(lower=1) * 1e4).T  # 样本 x 基因
    pnl = set(L.columns)
    ui = [g for g in UP if g in pnl]; di = [g for g in DN if g in pnl]
    print("RNA sig overlap: up", len(ui), "dn", len(di), flush=True)
    def zs(genes):
        sub = L[genes].to_numpy()
        return ((sub - sub.mean(0)) / (sub.std(0) + 1e-12)).mean(1)
    A = zs(ui) - zs(di)
    # 样本条件：从文件名列/series matrix 映射（阶段1打印，机械适配）
    sm = gzip.decompress(urllib.request.urlopen(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/"
        "matrix/GSE155740_series_matrix.txt.gz", timeout=60).read()
    ).decode(errors="replace")
    titles, conds = [], []
    for line in sm.splitlines():
        if line.startswith("!Sample_title"):
            titles = [t.strip('"') for t in line.rstrip("\\n").split("\\t")[1:]]
        if line.startswith("!Sample_characteristics_ch1") and "condition" in line:
            conds = [t.strip('"').split(": ")[-1] for t in
                     line.rstrip("\\n").split("\\t")[1:]]
    print("RNA titles:", titles, flush=True)
    print("RNA conds:", conds, flush=True)
    def cond_of(name):
        for t, c in zip(titles, conds):
            gsm = re.search(r"GSM\\d+", str(name))
            if gsm and gsm.group(0) in t:
                return c
        return None
    # 文件名列可能带 GSM 前缀；否则按顺序对齐（机械性，打印核对）
    labs = [cond_of(c) for c in cnt.columns]
    if all(x is None for x in labs):
        labs = conds[:len(cnt.columns)]
    rr = pd.DataFrame({"col": cnt.columns, "cond": labs, "A_sig": A})
    print(rr.to_string(), flush=True)
    grp = rr.groupby("cond")["A_sig"]
    print(grp.median(), flush=True)
    olds = rr[rr["cond"] == "Old_untreated"]["A_sig"].to_numpy()
    oskm = rr[rr["cond"] == "Old_OSKM.treated"]["A_sig"].to_numpy()
    yng = rr[rr["cond"] == "Young_untreated"]["A_sig"].to_numpy()
    if len(olds) >= 2 and len(oskm) >= 2:
        dA = float(np.median(oskm) - np.median(olds))
        _, p = stats.ttest_ind(oskm, olds, equal_var=False)
        band = ("NOT-RESET" if abs(dA) <= 0.05 else
                "PARTIAL" if abs(dA) <= 0.15 else "RESET")
        direction = "toward-young" if dA < 0 else "toward-old"
        print(f"RNA A-AXIS: dA={dA:.4f} p={p:.3g} band={band} "
              f"dir={direction} (n={len(oskm)}v{len(olds)}); "
              f"young median={np.median(yng):.4f}", flush=True)
        rr.to_csv(f"{W}/task43_rna_asig.csv", index=False)
print("DONE", flush=True)
'''

SCRIPT = (SCRIPT.replace("{UP_JSON}", json.dumps(UP))
                .replace("{DN_JSON}", json.dumps(DN)))

with open(os.path.join(KDIR, "task43_frozen.py"), "w", encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task43-frozen",
    "title": "task43 frozen",
    "code_file": "task43_frozen.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
    "kernel_sources": ["williamhlq/task43-meth-audit-v3"],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
