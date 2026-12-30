# -*- coding: utf-8 -*-
"""本地 SOFT 字节直读探测：GSE155735-155745 邻居编号 + GSE155740 关系列。
找 Chondronasiou 组的肝/脾 RNA-seq 子系列 accession。
"""
import gzip
import re
import urllib.request

def soft_head(acc):
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        raw = urllib.request.urlopen(u, timeout=60).read()
        txt = gzip.decompress(raw).decode("utf-8", "ignore")
    except Exception as e:
        print(f"{acc}: FAILED {type(e).__name__}")
        return
    title = re.search(r"!Series_title = (.+)", txt)
    rel = re.findall(r"!Series_relation = (.+)", txt)
    gsm = len(re.findall(r"\^SAMPLE = GSM", txt))
    sup = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    chars = re.findall(r"!Sample_characteristics_ch1 = (.+)", txt)
    tissues = sorted(set(c.split(":")[0] for c in chars))
    print(f"{acc}: n_gsm={gsm} | {title.group(1).strip()[:110] if title else '?'}")
    for r in rel:
        print(f"    rel: {r.strip()}")
    for s in sup[:3]:
        print(f"    suppl: {s.strip()}")
    if chars:
        print(f"    char keys: {tissues[:8]}")

for n in list(range(155735, 155746)):
    soft_head(f"GSE{n}")
print("---")
soft_head("GSE155740")
