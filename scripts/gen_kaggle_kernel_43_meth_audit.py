# -*- coding: utf-8 -*-
"""生成 task43 甲基化审计 kernel：GSE156558_RAW.tar 流式审计。
目的（A 项）：确认老年底物 OSKM 超系列的甲基化 coverage 文件
清单与样本分组结构，为"表观-转录层分离"预注册做准备。
纪律：纯元数据发现，不做生物学结论；时钟系数在冻结阶段从公开源取。
技巧：GEO RAW.tar 通常未压缩 → HTTP Range 跳读 512B tar header，
几乎零下载；若实际为 gzip 则回退流式。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task43_meth_audit")
os.makedirs(KDIR, exist_ok=True)

SCRIPT = r'''"""task43：GSE156558 甲基化 coverage 审计（纯发现）。
未压缩 tar → Range 跳读 header；gzip → 流式。单样本结构探查。
"""
import gzip
import json
import os
import tarfile
import urllib.request

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156558/suppl/GSE156558_RAW.tar"
W = "/kaggle/working"


def head(url):
    req = urllib.request.Request(url, method="HEAD")
    r = urllib.request.urlopen(req, timeout=60)
    return dict(r.headers)


h = head(URL)
size = int(h.get("Content-Length", 0))
ctype = h.get("Content-Type", "")
print("HEAD:", size, "bytes,", ctype, "accept-ranges:",
      h.get("Accept-Ranges"), flush=True)


def fetch_range(start, end):
    req = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{end}"})
    return urllib.request.urlopen(req, timeout=120).read()


if "tar" in ctype.lower() and size > 0:
    # 未压缩 tar：Range 跳读 header（512B 块）
    entries, pos = [], 0
    while pos < size:
        blk = fetch_range(pos, pos + 511)
        if len(blk) < 512 or blk == b"\0" * 512:
            break
        name = blk[0:100].rstrip(b"\0").decode(errors="replace")
        try:
            fsize = int(blk[124:136].rstrip(b"\0 ").decode())
        except Exception:
            break
        entries.append((name, fsize, pos))
        pos += 512 + ((fsize + 511) // 512) * 512
        if len(entries) % 20 == 0:
            print(f"...{len(entries)} entries scanned", flush=True)
    print(f"TOTAL {len(entries)} entries", flush=True)
    for n, s, p in entries:
        print(f"{n}\t{s}", flush=True)
else:
    # gzip：流式列 header（下载全量，兜底）
    print("compressed fallback: streaming...", flush=True)
    req = urllib.request.Request(URL)
    with urllib.request.urlopen(req, timeout=600) as r:
        with tarfile.open(fileobj=r, mode="r|*") as tf:
            n = 0
            for m in tf:
                print(m.name, m.size, flush=True)
                n += 1
                if n > 400:
                    break

# 单样本结构探查：下载最小的 1-2 个 coverage 文件
if os.path.exists(f"{W}/gse_raw.tar") is False and size > 0:
    try:
        small = sorted(entries, key=lambda e: e[1])
        cand = [e for e in small if e[0].endswith(".gz")][:1]
        if cand:
            n, s, p = cand[0]
            print("PROBE:", n, s, flush=True)
            buf = fetch_range(p + 512, p + 512 + s - 1)
            with open(f"{W}/probe.bin", "wb") as fo:
                fo.write(buf)
            op = gzip.open(f"{W}/probe.bin", "rb")
            for i, line in enumerate(op):
                print(line.decode(errors="replace").rstrip(), flush=True)
                if i >= 5:
                    break
            op.close()
            os.remove(f"{W}/probe.bin")
    except Exception as ex:
        print("PROBE-ERR:", repr(ex), flush=True)
print("DONE", flush=True)
'''

with open(os.path.join(KDIR, "task43_meth_audit.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task43-meth-audit",
    "title": "task43 methylation audit GSE156558",
    "code_file": "task43_meth_audit.py",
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
