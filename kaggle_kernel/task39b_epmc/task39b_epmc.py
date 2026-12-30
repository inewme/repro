"""task39b：② 老年 OSK/OSKM bulk RNA 论文级检索（Europe PMC，稳定）。
策略：Europe PMC 检索候选论文 → 从全文提取 GSE 号 → SOFT 直读逐个验证
（组织/年龄/条件/补充文件），筛出可用老年底物 bulk RNA 数据集。
纯发现，不做生物学结论。
"""
import gzip
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=120, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "task39b/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def epmc_search(query, fmt="json", pagesize=25):
    u = (f"{EPMC}/search?query={urllib.parse.quote(query)}"
         f"&format={fmt}&pageSize={pagesize}")
    return json.loads(get(u))


print("==== Europe PMC 论文检索 ====", flush=True)
queries = [
    'TITLE:"partial reprogramming" AND (aged OR aging OR rejuvenat*)',
    'TITLE:"transient reprogramming"',
    'TITLE:"OSKM" AND (aging OR aged OR rejuvenat*)',
    '"Ocampo Izpisua Belmonte" AND reprogramming AND aged',
    '"induced pluripotency" AND "in vivo" AND aged AND transcriptom*',
]
pmids = set()
for q in queries:
    try:
        r = epmc_search(q)
        hits = r.get("resultList", {}).get("result", [])
        print(f"EPMC query[{q}] hits={r.get('hitCount')}", flush=True)
        for h in hits[:25]:
            info = f"{h.get('pmid')} | {h.get('title','')[:100]} | {h.get('journalTitle','')} {h.get('pubYear','')}"
            print(f"EPMC   {info}", flush=True)
            if h.get("pmid"):
                pmids.add(h["pmid"])
    except Exception as e:
        print(f"EPMC query[{q}] FAILED: {type(e).__name__} {e}", flush=True)

print(f"==== 全文提取 GSE 号（{len(pmids)} 篇）====", flush=True)
gse_papers = {}
for pmid in sorted(pmids):
    try:
        u = f"{EPMC}/{pmid}/fullTextXML"
        raw = get(u, timeout=60)
        txt = raw.decode("utf-8", "ignore")
    except Exception:
        continue
    gs = set(re.findall(r"GSE\d{5,6}", txt))
    if gs:
        gse_papers[pmid] = sorted(gs)
        print(f"EPMC pmid {pmid} GSEs: {sorted(gs)}", flush=True)

print("==== 候选 GSE SOFT 验证 ====", flush=True)
all_gse = sorted({g for v in gse_papers.values() for g in v})
# 优先探查我们已知会相关的 + 全部
all_gse = [g for g in all_gse if g not in
           ("GSE155740", "GSE156558", "GSE188819", "GSE106340", "GSE201710",
            "GSE224438", "GSE144600", "GSE291605", "GSE295416")]
print("SWEEP candidate GSEs:", all_gse, flush=True)
for acc in all_gse[:40]:
    u = f"{FTP}/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        txt = gzip.decompress(get(u)).decode("utf-8", "ignore")
    except Exception as e:
        print(f"SWEEP {acc}: SOFT FAILED {type(e).__name__}", flush=True)
        continue
    title = re.search(r"!Series_title = (.+)", txt)
    gsm = len(re.findall(r"\^SAMPLE = GSM", txt))
    chars = [c.strip() for c in re.findall(r"!Sample_characteristics_ch1 = (.+)", txt)]
    sup = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    keys = sorted({c.split(":")[0].strip() for c in chars})[:8]
    print(f"SWEEP {acc}: n_gsm={gsm} | {title.group(1).strip()[:130] if title else '?'}", flush=True)
    print(f"SWEEP   keys={keys}", flush=True)
    for s in sup[:3]:
        print(f"SWEEP   suppl: {s.strip()}", flush=True)
print("DONE", flush=True)
