"""task43 v2：GSE156558_RAW.tar 全量清单 + 代表样本结构探查。"""
import gzip
import glob
import os
import subprocess
import sys
import tarfile
import urllib.request

URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/"
       "GSE156558/suppl/GSE156558_RAW.tar")
TAR = "/tmp/gse156558_raw.tar"

if not os.path.exists(TAR):
    print("downloading 1GB tar...", flush=True)
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "requests"],
                   check=False)
    import requests
    with requests.get(URL, stream=True, timeout=600) as r:
        r.raise_for_status()
        n = 0
        with open(TAR, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
                n += 1
                if n % 200 == 0:
                    print(f"  {n*1.0/1024:.0f} MB", flush=True)
print("tar size:", os.path.getsize(TAR), flush=True)

entries = []
with tarfile.open(TAR, mode="r:") as tf:
    for m in tf:
        entries.append((m.name, m.size))
print(f"TOTAL {len(entries)} members", flush=True)
for n, s in entries:
    print(f"{n}\t{s}", flush=True)

# 样本命名结构汇总（条件 x 组织计数）
from collections import Counter
tags = Counter()
for n, _ in entries:
    base = os.path.basename(n)
    parts = base.replace(".cov.gz", "").split("_")
    # GSMxxxxxxxx_<idx>_<cond>_<tissue>.cov.gz 假设；打印分割便于人工核对
    tags[base] = 0
print("--- all basenames (for manual grouping) listed above ---", flush=True)

# 探查两个代表文件：一个 old_ctrl，一个含 reprog/oskm/youth 字样
cands = {}
for n, s in entries:
    b = n.lower()
    if "old_ctrl" in b and "old_ctrl" not in cands:
        cands["old_ctrl"] = (n, s)
    if ("oskm" in b or "reprog" in b or "dox" in b) and "reprog" not in cands:
        cands["reprog"] = (n, s)
if "reprog" not in cands and len(entries) > 1:
    cands["second"] = entries[1]
print("probe candidates:", cands, flush=True)

with tarfile.open(TAR, mode="r:") as tf:
    for tag, (n, s) in cands.items():
        print(f"== PROBE {tag}: {n} ({s}B)", flush=True)
        f = tf.extractfile(tf.getmember(n))
        op = gzip.open(fileobj=f, mode="rb")
        for i, line in enumerate(op):
            print(line.decode(errors="replace").rstrip(), flush=True)
            if i >= 4:
                break
        op.close()
print("DONE", flush=True)
