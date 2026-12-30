"""task39c：② 论文全文数据可用性提取（Europe PMC fullTextXML + NCBI gds HTML 兜底）。
对 task39b 发现的候选 PMID 逐个提取 GSE/SRP/PRJNA，SOFT 验证。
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

# task39b sweep 的候选 PMID（部分重编程/OSKM/老年相关）
PMIDS = [
    "40816266", "41114535", "39259812", "38553563", "38553564", "42248561",
    "39037528", "39864409", "40899274", "41162985", "42647204", "41597242",
    "42907856", "41672073", "41862988", "40899516", "39587064", "39426381",
    "35235716", "35390271", "28455313", "42360485",
]


def get(url, timeout=90, retries=3):
    req = urllib.request.Request(url, headers={"User-Agent": "task39c/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def epmc_fulltext(pmid):
    try:
        raw = get(f"{EPMC}/{pmid}/fullTextXML", timeout=60)
        return "FULL", raw.decode("utf-8", "ignore")
    except Exception as e:
        return f"NO({type(e).__name__})", ""


print("==== 逐 PMID 全文提取数据可用性 ====", flush=True)
gse_hits, sra_hits = {}, {}
for pmid in PMIDS:
    status, txt = epmc_fulltext(pmid)
    gs = sorted(set(re.findall(r"GSE\d{5,6}", txt)))
    srp = sorted(set(re.findall(r"(?:SRP|ERP)\d{6}", txt)))
    prj = sorted(set(re.findall(r"PRJ[NAE][XD]\d+", txt)))
    print(f"DATA pmid {pmid}: {status} | GSE={gs[:8]} | SRA={srp[:4]} | PRJ={prj[:4]}", flush=True)
    if gs:
        gse_hits[pmid] = gs
    if srp or prj:
        sra_hits[pmid] = srp + prj

print("==== NCBI gds HTML 兜底抓取（绕开 eutils）====", flush=True)
for term in ["partial reprogramming", "OSKM aged", "in vivo reprogramming aged"]:
    try:
        u = ("https://www.ncbi.nlm.nih.gov/gds/?term="
             + urllib.parse.quote(term))
        html = get(u, timeout=90).decode("utf-8", "ignore")
        gs = sorted(set(re.findall(r"GSE\d{5,6}", html)))
        print(f"GDSHTML [{term}] -> {gs[:20]}", flush=True)
        for g in gs:
            gse_hits.setdefault("html:" + term, []).append(g)
    except Exception as e:
        print(f"GDSHTML [{term}] FAILED: {type(e).__name__} {e}", flush=True)

print("==== 候选 GSE SOFT 验证 ====", flush=True)
all_gse = sorted({g for v in gse_hits.values() for g in v
                  if g not in ("GSE155740", "GSE156558", "GSE188819",
                               "GSE106340", "GSE201710", "GSE224438",
                               "GSE144600", "GSE291605", "GSE295416")})
print("SWEEP candidates:", all_gse, flush=True)
for acc in all_gse[:30]:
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
