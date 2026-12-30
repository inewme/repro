"""task39 阶段1：② 老年 in vivo OSK/OSKM bulk RNA 全面检索扫描。
策略：esearch（作者/标题词）→ uid→GSE 映射 → 逐个 SOFT 直读
（标题/组织/年龄/条件/补充文件），判断是否存在可用的老年底物 bulk RNA。
纯发现，不做生物学结论。GSE155741 重试。
"""
import gzip
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=120, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "task39-sweep/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def esearch_accn(term):
    u = (f"{BASE}/esearch.fcgi?db=gds&term={urllib.parse.quote(term)}"
         f"&retmax=60&retmode=json")
    time.sleep(0.6)
    try:
        ids = json.loads(get(u))["esearchresult"].get("idlist", [])
    except Exception as e:
        print(f"SWEEP esearch[{term}] FAILED: {e}", flush=True)
        return []
    return ["GSE" + str(int(i) - 2000000000) for i in ids
            if 2000000000 <= int(i) < 2100000000]


def soft_probe(acc, max_chars=6):
    u = f"{FTP}/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        txt = gzip.decompress(get(u)).decode("utf-8", "ignore")
    except Exception as e:
        print(f"SWEEP {acc}: SOFT FAILED {type(e).__name__}", flush=True)
        return
    title = re.search(r"!Series_title = (.+)", txt)
    gsm = len(re.findall(r"\^SAMPLE = GSM", txt))
    rel = [r.strip() for r in re.findall(r"!Series_relation = (.+)", txt)]
    chars = [c.strip() for c in re.findall(r"!Sample_characteristics_ch1 = (.+)", txt)]
    sup = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    print(f"SWEEP {acc}: n_gsm={gsm} | {title.group(1).strip()[:130] if title else '?'}", flush=True)
    for r in rel[:4]:
        print(f"SWEEP   rel: {r}", flush=True)
    seen = set()
    for c in chars:
        k = c.split(":")[0].strip()
        if k not in seen:
            seen.add(k)
            if len(seen) > max_chars:
                break
    print(f"SWEEP   char keys: {sorted(seen)}", flush=True)
    for s in sup[:4]:
        print(f"SWEEP   suppl: {s.strip()}", flush=True)


TERMS = [
    "Ocampo[PS] AND reprogramming",
    "Rodriguez-Matellan[PS]",
    "reprogramming[Title] AND aging[Title] AND mouse",
    "OSK[Title] AND reprogramming[Title]",
    '"partial reprogramming"',
    "reprogramming[Title] AND rejuvenat*[Title]",
    "Sarkar[PS] AND reprogramming AND aging",
    "Beltran[PS] AND reprogramming",
]
accs = []
for t in TERMS:
    a = esearch_accn(t)
    print(f"SWEEP esearch[{t}] -> {a[:25]}", flush=True)
    accs += [x for x in a if x not in accs]

# 感兴趣的未知编号 + 关键候选
for acc in ["GSE155741"]:
    accs = [acc] + accs
for acc in accs[:45]:
    soft_probe(acc)
print("DONE", flush=True)
