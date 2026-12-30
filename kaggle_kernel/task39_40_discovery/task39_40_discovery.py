"""task39/40 阶段1：schema 发现（机械性，不做生物学结论）。
② GSE156558（Chondronasiou 超系列）：子系列映射 + RAW.tar 内容流式列举
   （不落盘大文件）→ 肝/脾 bulk RNA 文件定位
③ GSE138852 covariates/counts schema 探查；GSE174367 cell_meta/h5 探查
"""
import io
import json
import re
import struct
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=120, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "task39/40-discovery/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def head_size(url):
    try:
        req = urllib.request.Request(url, method="HEAD",
                                     headers={"User-Agent": "x/1.0"})
        r = urllib.request.urlopen(req, timeout=60)
        return r.headers.get("Content-Length")
    except Exception as e:
        return f"HEAD FAILED: {type(e).__name__}"


def esearch_accn(term):
    """esearch → GSE accession 映射（uid-2000000000=GSE号）。"""
    u = (f"{BASE}/esearch.fcgi?db=gds&term={urllib.parse.quote(term)}"
         f"&retmax=40&retmode=json")
    time.sleep(0.5)
    ids = json.loads(get(u))["esearchresult"].get("idlist", [])
    out = []
    for i in ids:
        n = int(i)
        if 2000000000 <= n < 2100000000:
            out.append("GSE" + str(n - 2000000000))
    return out


print("==== ② 子系列发现（esearch idlist 映射）====", flush=True)
for term in ["Chondronasiou[PS]", "GSE156558[ACCN] AND Chondronasiou[PS]",
             "Ocampo[PS] AND reprogramming"]:
    accs = esearch_accn(term)
    print(f"DISC esearch[{term}] -> {accs}", flush=True)

print("==== ② RAW.tar 内容流式列举（不落盘）====", flush=True)
tar_url = f"{FTP}/series/GSE156nnn/GSE156558/suppl/GSE156558_RAW.tar"
print("DISC tar size:", head_size(tar_url), flush=True)
try:
    stream = urllib.request.urlopen(urllib.request.Request(
        tar_url, headers={"User-Agent": "x/1.0"}), timeout=300)
    names = []
    while True:
        hdr = stream.read(512)
        if len(hdr) < 512:
            break
        name = hdr[0:100].rstrip(b"\x00").decode("utf-8", "ignore")
        size_field = hdr[124:136].rstrip(b"\x00 ")
        try:
            size = int(size_field, 8) if size_field else 0
        except ValueError:
            break
        if name and name != "./":
            names.append((name, size))
        if size == 0 and (not name or name in ("", "./")):
            continue
        stream.read(((size + 511) // 512) * 512)
    stream.close()
    print(f"DISC tar entries: {len(names)}", flush=True)
    for n, s in names:
        print(f"DISC   {n} {s}", flush=True)
except Exception as e:
    print(f"DISC tar listing FAILED: {type(e).__name__} {e}", flush=True)

print("==== ③ GSE138852 schema ====", flush=True)
cov_url = f"{FTP}/series/GSE138nnn/GSE138852/suppl/GSE138852_covariates.csv.gz"
cnt_url = f"{FTP}/series/GSE138nnn/GSE138852/suppl/GSE138852_counts.csv.gz"
print("DISC covariates size:", head_size(cov_url), flush=True)
print("DISC counts size:", head_size(cnt_url), flush=True)
import gzip as gz
try:
    cov = gz.decompress(get(cov_url, timeout=300)).decode("utf-8", "ignore")
    lines = cov.splitlines()
    print("DISC cov rows:", len(lines) - 1, flush=True)
    print("DISC cov header:", lines[0], flush=True)
    for l in lines[1:4]:
        print("DISC cov row:", l[:300], flush=True)
    import csv as _csv
    rdr = _csv.DictReader(io.StringIO("\n".join(lines)))
    from collections import Counter
    cols = rdr.fieldnames
    for c in cols:
        vals = Counter(r[c].strip() for r in rdr if r[c] is not None)
        print(f"DISC cov col[{c}] distinct={len(vals)} top={list(vals.items())[:6]}", flush=True)
        rdr = _csv.DictReader(io.StringIO("\n".join(lines)))
except Exception as e:
    print(f"DISC cov FAILED: {type(e).__name__} {e}", flush=True)

print("==== ③ GSE174367 cell_meta schema ====", flush=True)
meta_url = f"{FTP}/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_cell_meta.csv.gz"
h5_url = f"{FTP}/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5"
print("DISC meta size:", head_size(meta_url), flush=True)
print("DISC h5 size:", head_size(h5_url), flush=True)
try:
    m = gz.decompress(get(meta_url, timeout=300)).decode("utf-8", "ignore")
    lines = m.splitlines()
    print("DISC meta rows:", len(lines) - 1, flush=True)
    print("DISC meta header:", lines[0][:400], flush=True)
    for l in lines[1:4]:
        print("DISC meta row:", l[:300], flush=True)
    rdr = _csv.DictReader(io.StringIO("\n".join(lines[:20000])))
    from collections import Counter
    for c in rdr.fieldnames:
        vals = Counter(r[c] for r in rdr if r[c])
        print(f"DISC meta col[{c}] distinct={len(vals)} top={list(vals.items())[:6]}", flush=True)
except Exception as e:
    print(f"DISC meta FAILED: {type(e).__name__} {e}", flush=True)

print("DONE", flush=True)
