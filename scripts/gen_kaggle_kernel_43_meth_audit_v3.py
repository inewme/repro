# -*- coding: utf-8 -*-
"""生成 task43 v3 kernel：SOFT 元数据确认 old_post 定义 + coverage
结构探查 + 45 个 cov.gz 落 working 供冻结 kernel 挂载。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task43_meth_audit_v3")
os.makedirs(KDIR, exist_ok=True)

SCRIPT = r'''"""task43 v3：SOFT 元数据 + coverage 结构探查 + 数据落盘。"""
import glob
import gzip
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request

W = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/"
       "GSE156558/suppl/GSE156558_RAW.tar")
TAR = "/tmp/gse156558_raw.tar"

# ---- 1. SOFT 元数据（series_matrix，确认 old_post 定义/年龄/方案）----
for u in ["https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/"
          "GSE156558/matrix/GSE156558_series_matrix.txt.gz"]:
    print("== SOFT:", u, flush=True)
    try:
        raw = urllib.request.urlopen(u, timeout=120).read()
        txt = gzip.decompress(raw).decode(errors="replace")
        for line in txt.splitlines():
            ls = line.strip()
            if (ls.startswith("!Series_") or ls.startswith("!Sample_title")
                    or ls.startswith("!Sample_characteristics")
                    or ls.startswith("!Sample_source")):
                print(ls[:400], flush=True)
    except Exception as ex:
        print("SOFT-ERR:", repr(ex), flush=True)

# ---- 2. tar 下载（挂载缓存则跳过）----
if not os.path.exists(TAR):
    print("downloading tar...", flush=True)
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "requests"],
                   check=False)
    import requests
    with requests.get(URL, stream=True, timeout=600) as r:
        r.raise_for_status()
        with open(TAR, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
print("tar size:", os.path.getsize(TAR), flush=True)

# ---- 3. 45 个 cov.gz 解出到 working（冻结 kernel 可挂载）----
n_out = 0
with tarfile.open(TAR, mode="r:") as tf:
    for m in tf:
        base = os.path.basename(m.name)
        if base.endswith(".cov.gz"):
            with open(os.path.join(W, base), "wb") as fo:
                shutil.copyfileobj(tf.extractfile(m), fo)
            n_out += 1
print("extracted:", n_out, "cov.gz files", flush=True)

# ---- 4. coverage 结构探查（GzipFile 修复版）----
for base in ["GSM4733521_10_old_ctrl_pancreas.cov.gz",
             "GSM4733558_71_old_post_liver.cov.gz"]:
    p = os.path.join(W, base)
    print("== PROBE", base, os.path.getsize(p), flush=True)
    with gzip.GzipFile(p, "rb") as op:
        for i, line in enumerate(op):
            print(line.decode(errors="replace").rstrip()[:200], flush=True)
            if i >= 4:
                break
    # 染色体分布粗计（前 50 万行）
    from collections import Counter
    c = Counter()
    with gzip.GzipFile(p, "rb") as op:
        for i, line in enumerate(op):
            if i >= 500000:
                break
            c[line.split(b"\t")[0].decode()] += 1
    print("chrom dist (first 500k):", dict(list(c.items())[:10]),
          "n_chrom:", len(c), flush=True)
print("DONE", flush=True)
'''

with open(os.path.join(KDIR, "task43_meth_audit_v3.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task43-meth-audit-v3",
    "title": "task43 meth audit v3",
    "code_file": "task43_meth_audit_v3.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
