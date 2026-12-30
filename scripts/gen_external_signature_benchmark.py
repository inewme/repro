# -*- coding: utf-8 -*-
"""外部签名基准对比：panorgan bulk core (up363/dn227) vs 已发表
衰老/衰老相关签名（MSigDB 全集按名称机械筛选）。

机械选集规则（先冻结再算，避免挑选嫌疑）：
- 测试集 = MSigDB Hs symbols GMT 全部名称匹配
  (?i)(aging|ageing|senescence|sasp|sen_mayo) 的集合
- 外加方向锚 HALLMARK_INFLAMMATORY_RESPONSE（组装敏感轴定位对照）
- 检验 = 超几何重叠（universe = GMT 全部 human symbols），BH FDR
- 结论性解读仅限描述性（无前瞻判据），如实标注 post-hoc
"""
import csv
import os
import urllib.request

import numpy as np
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
GMT_URL = ("https://data.broadinstitute.org/gsea-msigdb/msigdb/"
           "release/2024.1.Hs/msigdb.v2024.1.Hs.symbols.gmt")
GMT_PATH = os.path.join(DIR, "results", "msigdb.v2024.1.Hs.symbols.gmt")

sig = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
SIG_UP = set(sig["up"])
SIG_DN = set(sig["dn"])
print("core up/dn:", len(SIG_UP), len(SIG_DN), flush=True)

if not os.path.exists(GMT_PATH):
    print("downloading GMT...", flush=True)
    data = urllib.request.urlopen(GMT_URL, timeout=900).read()
    with open(GMT_PATH, "wb") as f:
        f.write(data)
    print("saved", len(data), flush=True)

sets = {}
universe = set()
with open(GMT_PATH, encoding="utf-8") as f:
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        name = p[0]
        genes = set(p[2:])
        sets[name] = genes
        universe |= genes
print("GMT sets:", len(sets), "universe:", len(universe), flush=True)

import re
PAT = re.compile(r"aging|ageing|senescence|sasp|sen_mayo", re.I)
ANCHORS = {"HALLMARK_INFLAMMATORY_RESPONSE",
           "HALLMARK_APOPTOSIS",
           "KEGG_RIBOSOME"}
tested = [n for n in sets if PAT.search(n)]
for a in ANCHORS:
    if a in sets:
        tested.append(a)
tested = sorted(set(tested))
print("tested sets:", len(tested), flush=True)
for n in tested:
    print("  ", n, len(sets[n]), flush=True)

N = len(universe)
K = len(SIG_UP | SIG_DN)
rows = []
for name in tested:
    S = sets[name] & universe
    n = len(S)
    for label, Kset in (("up", SIG_UP), ("dn", SIG_DN),
                        ("union", SIG_UP | SIG_DN)):
        k = len(S & Kset)
        # 超几何 P(X >= k)
        if k > 0:
            p = stats.hypergeom.sf(k - 1, N, len(Kset), n)
        else:
            p = 1.0
        rows.append(dict(set_name=name, set_size=n, direction=label,
                         overlap=k, overlap_frac=round(k / n, 3)
                         if n else 0.0,
                         p=float(p)))

# BH（按 direction 家族分别校正）
def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r, i in enumerate(idx[::-1]):
        rank = n - r
        prev = min(prev, ps[i] * n / rank)
        qs[i] = prev
    return qs

out = []
for label in ("up", "dn", "union"):
    fam = [r for r in rows if r["direction"] == label]
    q = bh_fdr([r["p"] for r in fam])
    for r, qq in zip(fam, q):
        r["q"] = float(qq)
        out.append(r)

cols = ["set_name", "set_size", "direction", "overlap", "overlap_frac",
        "p", "q"]
out.sort(key=lambda r: r["p"])
with open(os.path.join(DIR, "results",
                       "external_signature_benchmark.csv"), "w",
          newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(out)

print("\n=== TOP overlaps (union) ===")
for r in out:
    if r["direction"] == "union" and r["q"] < 0.05:
        print(f"  {r['set_name']}  n={r['set_size']} k={r['overlap']} "
              f"({r['overlap_frac']:.0%}) q={r['q']:.1e}", flush=True)

# 核心增量量化：core union 的独有占比（不在任何被测衰老集中）
tested_genes = set()
for name in tested:
    tested_genes |= sets[name]
core = SIG_UP | SIG_DN
uniq = core - tested_genes
print(f"\ncore union {len(core)} genes; overlapped-with-tested "
      f"{len(core & tested_genes)} ({len(core & tested_genes)/len(core):.0%})"
      f"; unique {len(uniq)} ({len(uniq)/len(core):.0%})", flush=True)
print("BENCHMARK-DONE", flush=True)
