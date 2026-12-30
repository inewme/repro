"""task40 阶段1：③ AD 锚点 schema 发现（机械性，不做生物学结论）。
主锚点 GSE174367：下载 snRNA cell_meta（全量解析）+ h5 结构探查
次锚点 GSE138852：下载 covariates（已知 schema）+ counts 结构探查
"""
import glob
import gzip
import io
import json
import re
import time
import urllib.error
import urllib.request
from collections import Counter

import numpy as np
import pandas as pd

FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=300, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "task40/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


print("==== GSE174367 cell_meta 全量解析 ====", flush=True)
m = gzip.decompress(get(
    f"{FTP}/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_cell_meta.csv.gz"
)).decode("utf-8", "ignore")
meta = pd.read_csv(io.StringIO(m))
print("DISC meta shape:", meta.shape, flush=True)
print("DISC meta cols:", meta.columns.tolist(), flush=True)
for c in ["Diagnosis", "Cell.Type", "Age", "Sex", "Batch",
          "Tangle.Stage", "Plaque.Stage"]:
    vc = meta[c].value_counts(dropna=False)
    print(f"DISC meta [{c}] distinct={vc.shape[0]}:", dict(vc.head(15)), flush=True)
print("DISC meta donors:", meta.groupby(["SampleID", "Diagnosis", "Age"]).size(),
      flush=True)

print("==== GSE174367 h5 下载 + 结构 ====", flush=True)
h5b = get(f"{FTP}/series/GSE174nnn/GSE174367/suppl/"
          f"GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5", timeout=600)
open("/kaggle/working/gse174367_snRNA.h5", "wb").write(h5b)
import h5py
with h5py.File("/kaggle/working/gse174367_snRNA.h5", "r") as f:
    def walk(name, obj):
        if isinstance(obj, h5py.Dataset):
            print("H5", name, obj.shape, obj.dtype, flush=True)
    f.visititems(walk)
    root = list(f.keys())
    print("H5 root keys:", root, flush=True)
    # 10x matrix：shape/基因名样例
    try:
        g = f[root[0]]
        if "shape" in g:
            print("H5 matrix shape:", g["shape"][:], flush=True)
        if "gene_names" in g:
            print("H5 gene sample:", [x.decode() for x in g["gene_names"][:5]], flush=True)
    except Exception as e:
        print("H5 inspect err:", e, flush=True)

print("==== GSE138852 counts 结构 ====", flush=True)
cb = get(f"{FTP}/series/GSE138nnn/GSE138852/suppl/GSE138852_counts.csv.gz",
         timeout=600)
open("/kaggle/working/gse138852_counts.csv.gz", "wb").write(cb)
import gzip as _gz
try:
    with _gz.GzipFile(fileobj=io.BytesIO(cb)) as _zf:
        head = _zf.read(4000000).decode("utf-8", "ignore").splitlines()
except Exception as _e:
    head = [f"HEAD FAILED: {type(_e).__name__} {_e}"]
print("DISC138 first line (first 400 chars):", head[0][:400], flush=True)
print("DISC138 line2 (first 300 chars):", head[1][:300], flush=True)
ncol = head[0].count(",") + 1
print("DISC138 approx ncol:", ncol, flush=True)
print("DONE", flush=True)
