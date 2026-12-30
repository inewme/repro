# -*- coding: utf-8 -*-
"""GEO 审计 v2（只查元数据）：
② 老年 in vivo OSK/OSKM bulk RNAseq——换检索词：作者名 + 直接 accession 验证
③ AD+年龄梯度 scRNA 平替——GSE138852 已确认；检索 Leng/Del-Aguila/Sun 等候选
"""
import json
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def get(url):
    err = None
    for _ in range(3):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "ignore")
        except Exception as e:
            err = e
    raise err

def esearch(term, db="gds", retmax=15):
    u = (f"{BASE}/esearch.fcgi?db={db}&term={urllib.parse.quote(term)}"
         f"&retmax={retmax}&retmode=json")
    return json.loads(get(u))["esearchresult"].get("idlist", [])

def esummary(ids, db="gds"):
    if not ids:
        return []
    u = (f"{BASE}/esummary.fcgi?db={db}&id={','.join(ids)}&retmode=json")
    d = json.loads(get(u))["result"]
    out = []
    for i in d.get("uids", []):
        r = d[i]
        out.append({
            "accession": r.get("accession"),
            "title": r.get("title", "")[:170],
            "summary": (r.get("summary") or "")[:260],
            "n_samples": r.get("n_samples"),
            "gtype": r.get("gtype"),
        })
    return out

def show(term, ids, n=6):
    print("\n-- term:", term)
    if not ids:
        print("   (no hits)")
        return
    for r in esummary(ids[:n]):
        if r["gtype"] != "GSE":
            continue
        print(f"   {r['accession']} n={r['n_samples']} {r['title']}")
        print(f"      {r['summary'][:240]}")

print("=" * 28, "② 老年 in vivo OSKM bulk 候选 v2", "=" * 28)
show("Ocampo[PS] AND reprogramming", esearch("Ocampo[PS] AND reprogramming"))
show("Rodriguez-Matellan[PS]", esearch("Rodriguez-Matellan[PS]"))
show("Chondronasiou[PS]", esearch("Chondronasiou[PS]"))
show('"partial reprogramming"[Title] AND aged',
     esearch('"partial reprogramming"[Title] AND aged'))
show('reprogramming AND aged AND "RNA-seq"[Title] AND rejuvenat*',
     esearch('reprogramming AND aged AND "RNA-seq"[Title] AND rejuvenation'))
show("rejuvenation AND in vivo AND reprogramming AND mouse",
     esearch("rejuvenation AND in vivo AND reprogramming AND mouse[Title]"))
# 直接验证候选 accession（含记忆里的猜测值）
for acc in ["GSE156558", "GSE94648", "GSE73519", "GSE144115"]:
    show(f"{acc}[ACCN]", esearch(f"{acc}[ACCN]", retmax=1), n=1)

print()
print("=" * 28, "③ AD+年龄梯度 scRNA 平替 v2", "=" * 28)
show("Leng[PS] AND frontal cortex AND single cell",
     esearch("Leng[PS] AND frontal cortex AND single cell"))
show('"single nucleus"[Title] AND Alzheimer AND cortex',
     esearch('"single nucleus"[Title] AND Alzheimer AND cortex'))
show('"single-cell"[Title] AND Alzheimer AND aging AND cortex',
     esearch('"single-cell"[Title] AND Alzheimer AND aging AND cortex'))
show("Del-Aguila[PS] AND Alzheimer", esearch("Del-Aguila[PS] AND Alzheimer"))
for acc in ["GSE157827", "GSE174367", "GSE138260", "GSE163673"]:
    show(f"{acc}[ACCN]", esearch(f"{acc}[ACCN]", retmax=1), n=1)
