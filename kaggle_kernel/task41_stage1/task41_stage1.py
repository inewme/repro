"""task41 阶段1：GSE176206 老年×SOKM h5ad schema 发现（机械性）。
adipo_sokm（9.1GB gz）+ msc_sokm（5.2GB gz）：流式 gunzip 到 /tmp，
打印 obs/var 结构与 age x treatment 分组计数，不保存大文件。
"""
import glob, gzip, os, shutil, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "h5py"], check=False)
import h5py
import numpy as np
from collections import Counter
import urllib.request
from scipy import sparse as sp

FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176206/suppl/"
FILES = ["GSE176206_adipo_sokm.h5ad.gz", "GSE176206_msc_sokm.h5ad.gz"]

def dl(url, dst, retries=4):
    import time
    for i in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=1800) as r, open(dst, "wb") as f:
                shutil.copyfileobj(r, f, 1024 * 1024 * 8)
            return
        except Exception as e:
            print(f"DL retry {i+1}: {type(e).__name__}", flush=True)
            time.sleep(10 * (i + 1))
    raise RuntimeError("download failed")

for fname in FILES:
    gzp = f"/tmp/{fname}"
    print(f"==== {fname} 下载 ====", flush=True)
    dl(FTP + fname, gzp)
    print("DL done size GB:", round(os.path.getsize(gzp) / 1e9, 2), flush=True)
    dst = gzp[:-3]
    print("gunzip ...", flush=True)
    with gzip.open(gzp, "rb") as fi, open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo, 1024 * 1024 * 8)
    os.remove(gzp)
    print("decompressed GB:", round(os.path.getsize(dst) / 1e9, 2), flush=True)
    with h5py.File(dst, "r") as f:
        def walk(name, obj):
            if isinstance(obj, h5py.Dataset):
                print("H5", name, obj.shape, obj.dtype, flush=True)
        f.visititems(walk)
        Xg = f["X"]
        print("H5 X dense?" , isinstance(Xg, h5py.Dataset), flush=True)
        if isinstance(Xg, h5py.Dataset):
            print("H5 X shape:", Xg.shape, Xg.dtype, flush=True)
        else:
            print("H5 X sparse shape:", Xg["shape"][:], flush=True)
        # 分类列计数（obs/<col> int8 索引 + obs/__categories/<col>）
        if "obs/__categories" in f:
            cg = f["obs/__categories"]
            for col in cg.keys():
                cats = [c.decode() if isinstance(c, bytes) else str(c)
                        for c in cg[col][:]]
                vals = f[f"obs/{col}"][:]
                from collections import Counter as _C
                cnt_ = _C(vals.tolist())
                print(f"DISC obs[{col}]:",
                      {c: int(cnt_.get(i, 0)) for i, c in enumerate(cats)},
                      flush=True)
        for col in f["obs"].keys():
            if col in ("_index", "__categories"):
                continue
            item = f[f"obs/{col}"]
            if isinstance(item, h5py.Dataset) and item.dtype.kind in "fbiu":
                continue
        vi = f["var/_index"][:]
        print("H5 var sample:", [x.decode() for x in vi[:10]], flush=True)
        print("H5 var dup:", len(vi) - len(set(x.decode() for x in vi)),
              flush=True)
    os.remove(dst)
    print("removed tmp; disk GB free:", round(shutil.disk_usage("/tmp").free / 1e9, 1), flush=True)
print("DONE", flush=True)
