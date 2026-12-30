# -*- coding: utf-8 -*-
"""生成 task47 审计 v2：修 v1 嵌套 zip 坑，落盘解包数据供冻结 kernel 挂载。"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task47_macaque_audit")
os.makedirs(KDIR, exist_ok=True)

sig_up = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig_up[row["direction"]].append(row["gene"].upper())
SIG_UP = ", ".join(f'"{g}"' for g in sig_up["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig_up["dn"])

SCRIPT = r'''"""task47 审计 v2：Macaca 30 组织——嵌套 zip 解包 + RData schema + 年龄。

v1 bug 链如实：figshare 从 Kaggle 可达（ndownloader.figshare.com 200，
331MB），但下载的是嵌套 zip（外层只含同名内层 zip）→ IndexError。
v2 机械修复 + 解包数据落盘供冻结 kernel 挂载。
"""
import os
import subprocess
import urllib.request
import zipfile

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

subprocess.run(["pip", "install", "-q", "pyreadr"], check=True)
import pyreadr

URL = ("https://ndownloader.figshare.com/articles/26963386/versions/1")
zip_path = "/kaggle/working/Macaca_outer.zip"
data = urllib.request.urlopen(
    urllib.request.Request(URL, headers={
        "User-Agent": "Mozilla/5.0"}), timeout=1800).read()
print("downloaded:", len(data), flush=True)
with open(zip_path, "wb") as f:
    f.write(data)

# 解外层（可能是嵌套 zip）；v2 bug 修复（如实）：外层可含多条目
# （内层 zip + Readme.md），凡 .zip 条目一律解出重开
def unwrap(path, dest):
    zf = zipfile.ZipFile(path)
    names = zf.namelist()
    print("entries:", names, flush=True)
    inner = [n for n in names if n.endswith(".zip")]
    if inner:
        for n in inner:
            p = zf.extract(n, dest)
            print("nested zip ->", p, flush=True)
        return zipfile.ZipFile(p)
    return zf

zf = unwrap(zip_path, "/kaggle/working/")
print("final entries:", zf.namelist(), flush=True)
for n in zf.namelist():
    print("  entry:", n, zf.getinfo(n).file_size, flush=True)

# 解出 rnaData.Rdata + 基因注释 + 其他小文件（含可能的年龄元数据）
for n in zf.namelist():
    base = os.path.basename(n)
    if base.lower().endswith((".rdata", ".txt", ".md", ".csv", ".rds")):
        zf.extract(n, "/kaggle/working/unpacked")
        print("extracted:", n, flush=True)

# 列出解包结果
for root, _, fs in os.walk("/kaggle/working/unpacked"):
    for f in fs:
        print("file:", os.path.join(root, f),
              os.path.getsize(os.path.join(root, f)), flush=True)

# 读 RData：打印全部对象 schema
import glob
for rd in glob.glob("/kaggle/working/unpacked/**/*.Rdata",
                    recursive=True) + glob.glob(
        "/kaggle/working/unpacked/**/*.rds", recursive=True):
    print("\n=== RData:", rd, flush=True)
    try:
        res = pyreadr.read_r(rd)
    except Exception as ex:
        print("  pyreadr FAIL:", ex, flush=True)
        continue
    for k, obj in res.items():
        try:
            import pandas as pd
            if isinstance(obj, pd.DataFrame):
                print(f"  object {k!r}: DataFrame shape={obj.shape}",
                      flush=True)
                print("    index[:8]:", list(obj.index[:8]), flush=True)
                print("    columns[:10]:", list(obj.columns[:10]),
                      flush=True)
                syms = set(str(s).upper() for s in obj.index)
                print(f"    unique idx up={len(syms)} "
                      f"hit_up={len(syms & SIG_UP)}/363 "
                      f"hit_dn={len(syms & SIG_DN)}/227", flush=True)
            else:
                print(f"  object {k!r}: type={type(obj)} "
                      f"len={len(obj) if hasattr(obj, '__len__') else '?'}",
                      flush=True)
                print("    head:", str(obj)[:800], flush=True)
        except Exception as ex:
            print("  inspect FAIL:", ex, flush=True)

# 基因注释表头
for tp in glob.glob("/kaggle/working/unpacked/**/*biotype*",
                    recursive=True):
    print("\n=== gene info:", tp, flush=True)
    with open(tp, encoding="utf-8", errors="replace") as f:
        for i, ln in enumerate(f):
            if i < 5:
                print("  ", ln.rstrip()[:150], flush=True)

# 清理 zip（内核输出只留解包数据，供冻结 kernel 挂载）
import glob as _glob
for p in _glob.glob("/kaggle/working/**/*.zip", recursive=True):
    os.remove(p)
    print("removed zip:", p, flush=True)

print("\nAUDIT-DONE", flush=True)
'''
SCRIPT = SCRIPT.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__", SIG_DN)

with open(os.path.join(KDIR, "task47_macaque_audit.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task47-macaque-audit",
    "title": "task47 macaque audit",
    "code_file": "task47_macaque_audit.py",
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
