"""GEO 审计 kernel（纯元数据发现，不下表达数据，不做生物学结论）。
② 老年 in vivo OSK/OSKM bulk RNAseq 候选检索
③ AD+年龄梯度 scRNA 平替检索
数据中心 IP 走 eutils/FTP，规避本地限速。
"""
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=90, retries=5):
    req = urllib.request.Request(url, headers={"User-Agent": "geo-audit/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read().decode(
                "utf-8", "ignore")
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))  # eutils 限速：指数退避重试
                continue
            raise
    raise RuntimeError("unreachable")


def esearch(term, db="gds", retmax=20):
    u = (f"{BASE}/esearch.fcgi?db={db}&term={urllib.parse.quote(term)}"
         f"&retmax={retmax}&retmode=json")
    time.sleep(0.5)  # eutils 3 rps 限速：每次调用间节流
    return json.loads(get(u))["esearchresult"].get("idlist", [])


def esummary(ids, db="gds"):
    if not ids:
        return []
    u = (f"{BASE}/esummary.fcgi?db={db}&id={','.join(ids)}&retmode=json")
    time.sleep(0.5)
    d = json.loads(get(u))["result"]
    out = []
    for i in d.get("uids", []):
        r = d[i]
        out.append((r.get("accession"), r.get("gtype"), r.get("n_samples"),
                    (r.get("title") or "")[:170],
                    (r.get("summary") or "")[:260]))
    return out


def show(term, ids=None):
    print(f"AUDIT term: {term}", flush=True)
    try:
        if ids is None:
            ids = esearch(term)
        if not ids:
            print("AUDIT   (no hits)", flush=True)
            return
        for acc, g, n, t, s in esummary(ids):
            if g != "GSE":
                continue
            print(f"AUDIT   {acc} n={n} {t}", flush=True)
            print(f"AUDIT     {s}", flush=True)
    except Exception as e:
        print(f"AUDIT   FAILED: {e}", flush=True)


def soft(acc):
    """SOFT family：样本数/特征/补充文件/样本标题。"""
    u = f"{FTP}/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        raw = get(u, timeout=180)
        import gzip
        txt = gzip.decompress(raw.encode("latin1")).decode("utf-8", "ignore")
    except Exception as e:
        print(f"AUDIT SOFT {acc} FAILED: {e}", flush=True)
        return
    gsms = re.findall(r"\^SAMPLE = (GSM\d+)", txt)
    chars = [c.strip() for c in re.findall(
        r"!Sample_characteristics_ch1 = (.+)", txt)]
    titles = [t.strip() for t in re.findall(r"!Sample_title = (.+)", txt)]
    suppl = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    gsm_suppl = sorted(set(re.findall(r"!Sample_supplementary_file = (.+)", txt)))
    print(f"AUDIT SOFT {acc}: n_gsm={len(gsms)}", flush=True)
    for k, v in Counter(chars).most_common(15):
        print(f"AUDIT   char({v}): {k}", flush=True)
    for t in titles[:10]:
        print(f"AUDIT   title: {t}", flush=True)
    for s in suppl[:10]:
        print(f"AUDIT   series suppl: {s}", flush=True)
    for s in gsm_suppl[:10]:
        print(f"AUDIT   gsm suppl: {s}", flush=True)


print("=" * 20, "② aged in vivo OSKM bulk 候选", "=" * 20, flush=True)
for term in [
    "Ocampo[PS] AND reprogramming",
    "Rodriguez-Matellan[PS]",
    "Chondronasiou[PS]",
    '"partial reprogramming"[Title] AND aged',
    '"in vivo reprogramming"[Title] AND aged',
    "rejuvenation[Title] AND reprogramming AND mouse",
    "OSKM[Title] AND aged",
    "Beltran[PS] AND reprogramming AND aged",
    "Yamanaka[PS] AND aging AND RNA-seq",
]:
    show(term, esearch(term))
for acc in ["GSE156558", "GSE155740", "GSE94648", "GSE73519", "GSE144115"]:
    show(f"{acc}[ACCN]", esearch(f"{acc}[ACCN]", retmax=1))

print("=" * 20, "③ AD + 年龄梯度 scRNA 平替", "=" * 20, flush=True)
for term in [
    "Leng[PS] AND frontal cortex AND single cell",
    '"single nucleus"[Title] AND Alzheimer AND cortex',
    '"single-cell"[Title] AND Alzheimer AND aging AND cortex',
    "Del-Aguila[PS] AND Alzheimer",
    "Mathys[PS] AND Alzheimer",
    "Grubman[PS]",
    "snRNA-seq[Title] AND Alzheimer AND aging",
]:
    show(term, esearch(term))
for acc in ["GSE157827", "GSE174367", "GSE138260", "GSE163673", "GSE138852"]:
    show(f"{acc}[ACCN]", esearch(f"{acc}[ACCN]", retmax=1))

print("=" * 20, "SOFT 明细（候选）", "=" * 20, flush=True)
for acc in ["GSE138852", "GSE156558"]:
    soft(acc)

print("DONE", flush=True)
