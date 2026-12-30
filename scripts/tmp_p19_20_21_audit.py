# -*- coding: utf-8 -*-
"""P19/P20/P21 候选数据集冻结前审计：仅 schema/元数据，不跑生物学。"""
import gzip
import io
import json
import urllib.request

def fetch(url):
    req = urllib.request.Request(url, headers={
        "User-Agent": "Mozilla/5.0 (research audit)"})
    return urllib.request.urlopen(req, timeout=600).read()

# ---- P20: GSE165177 log2 RPM 矩阵头 ----
url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165177/suppl/"
       "GSE165177%5FLog2%5FRPM%5FTransient%5Freprogramming.txt.gz")
data = gzip.decompress(fetch(url))
lines = data.decode("utf-8", errors="replace").split("\n")
print("=== P20 GSE165177 matrix1 ===")
print("header:", lines[0][:600])
for ln in lines[1:4]:
    print("row:", ln[:200])
print("n_rows:", len([l for l in lines if l.strip()]))

# ---- P19: GSE162802 htseq-count 单文件头 ----
url = ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4960nnn/GSM4960171/"
       "suppl/GSM4960171%5FKidney%5FOld%5Frep1%2Etxt%2Egz")
data = gzip.decompress(fetch(url))
lines = data.decode("utf-8", errors="replace").split("\n")
print("\n=== P19 GSE162802 htseq-count (Kidney_Old_rep1) ===")
for ln in lines[:5]:
    print("row:", ln[:120])
print("n_rows:", len([l for l in lines if l.strip()]))

# ---- P21: figshare 文件清单 + Readme ----
d = json.loads(fetch("https://api.figshare.com/v2/articles/26963386"))
print("\n=== P21 figshare files ===")
for f in d.get("files", []):
    print(f["name"], f["size"], f["download_url"])
for f in d.get("files", []):
    if f["name"].lower().startswith("readme"):
        txt = fetch(f["download_url"]).decode("utf-8", errors="replace")
        print("\n--- Readme ---")
        print(txt[:4000])
