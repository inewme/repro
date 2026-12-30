# -*- coding: utf-8 -*-
"""生成 task45/46/47 三张前瞻预测卡的审计 kernel（仅 schema/可及性）。

P19 = GSE162802 小鼠 DR 8 组织；P20 = GSE165177 人 MPTR；
P21 = Macaca 30 组织（figshare，WAF 可及性验证）。
审计仅覆盖：文件可及性、格式、样本网格、签名命中率。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
OUT = os.path.join(DIR, "kaggle_kernel")

sig = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])
print("sig up/dn:", len(sig["up"]), len(sig["dn"]))


def write_pkg(name, code_file, script):
    kdir = os.path.join(OUT, name)
    os.makedirs(kdir, exist_ok=True)
    script = script.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__",
                                                           SIG_DN)
    with open(os.path.join(kdir, code_file), "w", encoding="utf-8") as f:
        f.write(script)
    meta = {
        "id": f"williamhlq/{name}",
        "title": name.replace("-", " ").replace("task4", "Task4").title()
        .replace("Dr", "DR").replace("Mptr", "MPTR"),
        "code_file": code_file,
        "language": "python",
        "kernel_type": "script",
        "enable_gpu": False,
        "enable_internet": True,
        "competition_sources": [],
        "kernel_sources": [],
        "dataset_sources": [],
    }
    with open(os.path.join(kdir, "kernel-metadata.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print("kernel package ready:", kdir)


# ================= task45-dr-audit =================
S45 = r'''"""task45 审计：GSE162802 小鼠 DR 8 组织——schema/样本网格/命中率。"""
import gzip
import re
import urllib.request

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

SUPPL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/"
         "GSE162802/suppl/")
req = urllib.request.Request(SUPPL)
html = urllib.request.urlopen(req, timeout=600).read().decode()
files = re.findall(r'href="(GSE162802[^"]+\.txt\.gz)"', html)
files = sorted(set(files))
print("suppl files:", len(files))
for f in files:
    print("  ", f)

# 样本网格：文件名 = GSE162802_<Tissue>_<Group>_rep<N>.txt.gz（待核）
grid = {}
for f in files:
    m = re.match(r"GSE162802_(.+?)_(Young|Old|LTDR|STDR)_rep(\d+)", f)
    if m is None:
        m = re.match(r"GSE162802_(.+?)_(.+?)_rep(\d+)", f)
        if m:
            print("  UNPARSED-group:", f, "->", m.group(2))
            grid.setdefault(m.group(1), {}).setdefault(m.group(2), 0)
            grid[m.group(1)][m.group(2)] += 1
        continue
    grid.setdefault(m.group(1), {}).setdefault(m.group(2), 0)
    grid[m.group(1)][m.group(2)] += 1
print("\nsample grid (tissue x group):")
for t, g in sorted(grid.items()):
    print(f"  {t}: {g}")

# 下载 2 个代表文件确认格式 + 命中率
for fname in files[:2] + files[-1:]:
    url = SUPPL + fname
    data = gzip.decompress(urllib.request.urlopen(url, timeout=600).read())
    lines = data.decode().rstrip("\n").split("\n")
    hit_up = hit_dn = 0
    syms = set()
    for ln in lines:
        p = ln.split("\t")
        sym = p[0].upper()
        syms.add(sym)
    hit_up = len(syms & SIG_UP)
    hit_dn = len(syms & SIG_DN)
    print(f"\n{fname}: n_rows={len(lines)} unique_sym={len(syms)} "
          f"hit up={hit_up}/363 dn={hit_dn}/227")
    for ln in lines[:3]:
        print("  head:", ln[:80])
    # htseq 尾部统计行确认
    print("  tail:", lines[-5:])
print("\nAUDIT-DONE")
'''
write_pkg("task45_dr_audit", "task45_dr_audit.py", S45)

# ================= task46-mptr-audit =================
S46 = r'''"""task46 审计：GSE165177 人 MPTR——矩阵 schema/分组/命中率。"""
import gzip
import urllib.request
from collections import Counter

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

M1 = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165177/"
      "suppl/GSE165177%5FLog2%5FRPM%5FTransient%5Freprogramming.txt.gz")
M2 = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165177/"
      "suppl/GSE165177%5FLog2%5FRPM%5FTransient%5Freprogramming_"
      "part2%5F170621.txt.gz")

for tag, url in [("matrix1(exp1)", M1), ("part2(ex2)", M2)]:
    data = gzip.decompress(urllib.request.urlopen(url, timeout=1800).read())
    lines = data.decode().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    # 样本列 = 从第一个含 "_" 且匹配已知组名模式的列起（前 12 列为注释）
    print(f"\n=== {tag} ===")
    print("n_rows:", len(lines) - 1)
    print("n_cols:", len(hdr))
    print("comment cols:", hdr[:12])
    samples = hdr[12:]
    print("n_samples:", len(samples))
    grp = Counter()
    for s in samples:
        if "Fib" in s and "_" not in s.strip():
            grp["Fib_baseline"] += 1
        elif "iPSC" in s:
            grp["iPSC"] += 1
        elif "intermediate" in s:
            grp["intermediate"] += 1
        elif "transiently_reprogrammed" in s:
            grp["MPTR_success"] += 1
        elif "failed" in s:
            grp["failed"] += 1
        elif "negative_control" in s:
            grp["negative_control"] += 1
        else:
            grp["other:" + s[:40]] += 1
    print("groups:", dict(grp))
    for s in samples:
        print("  SAMPLE", s)
    # 命中率（Probe = symbol 列 0）
    hit_up = hit_dn = dup = 0
    seen = Counter()
    for ln in lines[1:]:
        p = ln.split("\t", 2)
        sym = p[0].upper()
        seen[sym] += 1
    hit_up = len(set(seen) & SIG_UP)
    hit_dn = len(set(seen) & SIG_DN)
    dup = sum(1 for v in seen.values() if v > 1)
    print(f"hit up={hit_up}/363 dn={hit_dn}/227 dup_symbols={dup}")
print("\nAUDIT-DONE")
'''
write_pkg("task46_mptr_audit", "task46_mptr_audit.py", S46)

# ================= task47-macaque-audit =================
S47 = r'''"""task47 审计：Macaca 30 组织——figshare WAF 可及性 + RData schema。"""
import io
import subprocess
import urllib.request

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

subprocess.run(["pip", "install", "-q", "pyreadr"], check=True)
import pyreadr

URLS = [
    ("springernature-ndown", "https://springernature.figshare.com/"
     "ndownloader/articles/26963386/versions/1"),
    ("figshare-ndown", "https://ndownloader.figshare.com/articles/"
     "26963386/versions/1"),
]
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36"}

zip_path = "/kaggle/working/Macaca_30tissue_aging.zip"
ok = False
for tag, url in URLS:
    for hdrs in (UA, {}):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            op = urllib.request.urlopen(req, timeout=300)
            print(f"[{tag} hdr={bool(hdrs)}] status={op.status} "
                  f"len={op.headers.get('Content-Length')}")
            data = op.read()
            print(f"  downloaded {len(data)} bytes; "
                  f"head={data[:120]!r}")
            if data[:2] == b"PK":
                with open(zip_path, "wb") as f:
                    f.write(data)
                print("  -> ZIP OK")
                ok = True
                break
        except Exception as ex:
            print(f"[{tag} hdr={bool(hdrs)}] FAIL {ex!r}")
    if ok:
        break

if not ok:
    print("ACCESS-FAIL: figshare 在 Kaggle 出口亦不可达 -> P21 NOT-TESTABLE")
else:
    import zipfile
    zf = zipfile.ZipFile(zip_path)
    names = zf.namelist()
    print("zip entries:", len(names))
    for n in names:
        print("  ", n)
    # 解出 rnaData.Rdata 与基因注释
    rna_name = [n for n in names if "rnaData" in n][0]
    info_name = [n for n in names if "ensemble_symbol_biotype" in n]
    zf.extract(rna_name, "/kaggle/working/")
    if info_name:
        zf.extract(info_name[0], "/kaggle/working/")
    res = pyreadr.read_r("/kaggle/working/" + rna_name)
    for k, df in res.items():
        print(f"\nRData object {k!r}: shape={df.shape}")
        print("first cols:", list(df.columns[:8]))
        print("first rows index:", list(df.index[:8]))
        syms = set(str(s).upper() for s in df.index)
        print("unique syms:", len(syms))
        print(f"hit up={len(syms & SIG_UP)}/363 dn={len(syms & SIG_DN)}/227")
    if info_name:
        with open("/kaggle/working/" + info_name[0],
                  encoding="utf-8", errors="replace") as f:
            for i, ln in enumerate(f):
                if i < 5:
                    print("geneInfo:", ln.rstrip()[:120])
print("\nAUDIT-DONE")
'''
write_pkg("task47_macaque_audit", "task47_macaque_audit.py", S47)
