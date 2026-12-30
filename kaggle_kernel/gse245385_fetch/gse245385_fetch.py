"""task125 fetch：从 NCBI 下载 GSE245385 NSC bulk RNA-seq count table 并完整输出。

目的：本地到 ftp.ncbi 的连接极慢（~5KB/s），改由 Kaggle 高速下载后取回。
验证：gzip 完整解压 + Content-Length 2,745,316 + 65 样本列。
"""
import gzip
import os
import urllib.request

W = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/"
       "GSE245385/suppl/GSE245385_countTable.csv.gz")
OUT = f"{W}/GSE245385_countTable.csv.gz"

req = urllib.request.Request(URL, method="HEAD")
with urllib.request.urlopen(req, timeout=60) as r:
    cl = int(r.headers["Content-Length"])
print("Content-Length:", cl, flush=True)
assert cl == 2745316, f"unexpected size {cl}"

urllib.request.urlretrieve(URL, OUT)
print("downloaded:", os.path.getsize(OUT), flush=True)

import pandas as pd  # noqa: E402
with gzip.open(OUT, "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
print("n columns:", len(cols), flush=True)
print("columns:", cols, flush=True)
df = pd.read_csv(OUT, index_col=0)
print("shape:", df.shape, flush=True)
print("index head:", list(df.index[:5]), flush=True)
assert df.shape[1] == 65, f"expected 65 sample columns, got {df.shape[1]}"
print("FETCH OK", flush=True)
