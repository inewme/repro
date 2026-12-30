# -*- coding: utf-8 -*-
"""GEO 审计（只查元数据，不下数据）：
② 老年动物 in vivo OSK/OSKM bulk RNAseq 候选检索
③ AD + 年龄梯度 scRNA GEO 平替审计（GSE138852 / GSE140829）
"""
import json
import re
import urllib.request
import urllib.parse

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def get(url):
    for _ in range(3):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "ignore")
        except Exception as e:
            err = e
    raise err

def esearch(term, db="gds", retmax=20):
    u = (f"{BASE}/esearch.fcgi?db={db}&term={urllib.parse.quote(term)}"
         f"&retmax={retmax}&retmode=json")
    return json.loads(get(u))["esearchresult"].get("idlist", [])

def esummary(ids, db="gds"):
    u = (f"{BASE}/esummary.fcgi?db={db}&id={','.join(ids)}&retmode=json")
    d = json.loads(get(u))["result"]
    out = []
    for i in d.get("uids", []):
        r = d[i]
        out.append({
            "accession": r.get("accession"),
            "title": r.get("title", "")[:160],
            "summary": (r.get("summary") or "")[:300],
            "n_samples": r.get("n_samples"),
            "gtype": r.get("gtype"),
            "pdat": r.get("pdat"),
        })
    return out

print("=" * 30, "② 老年 in vivo OSK/OSKM bulk RNAseq 候选", "=" * 30)
for term in [
    "Ocampo reprogramming RNA-seq",
    "partial reprogramming aged mice RNA-seq",
    "OSK reprogramming in vivo aged bulk",
]:
    print("\n-- term:", term)
    ids = esearch(term)
    if not ids:
        print("   (no hits)")
        continue
    for r in esummary(ids[:8]):
        if r["gtype"] != "GSE":
            continue
        print(f"   {r['accession']} n={r['n_samples']} [{r['pdat']}] {r['title']}")
        print(f"      {r['summary'][:220]}")

print()
print("=" * 30, "③ AD scRNA GEO 平替", "=" * 30)
for acc in ["GSE138852", "GSE140829"]:
    print("\n--", acc)
    ids = esearch(f"{acc}[ACCN]")
    if not ids:
        print("   (not found)")
        continue
    for r in esummary(ids):
        print(f"   {r['accession']} n={r['n_samples']} [{r['pdat']}] {r['title']}")
        print(f"      {r['summary'][:280]}")

# SOFT 级：样本结构 + suppl 文件清单
print()
print("=" * 30, "SOFT 元数据明细", "=" * 30)
for acc in ["GSE138852", "GSE140829"]:
    print("\n--", acc)
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    txt = get(u)
    # GSM 列表 + 特征
    gsms = re.findall(r"\^SAMPLE = (GSM\d+)", txt)
    chars = re.findall(r"!Sample_characteristics_ch1 = (.+)", txt)
    from collections import Counter
    print("   n GSM:", len(gsms))
    for k, v in Counter([c.strip() for c in chars]).most_common(12):
        print("   char:", v, "x", k)
    suppl = re.findall(r"!Series_supplementary_file = (.+)", txt)
    for s in set(suppl):
        print("   suppl:", s)
    titles = re.findall(r"!Sample_title = (.+)", txt)
    print("   sample titles (first 8):")
    for t in titles[:8]:
        print("     ", t.strip())
