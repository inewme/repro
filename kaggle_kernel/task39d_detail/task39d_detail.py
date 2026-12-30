"""task39d：② 候选数据集细探（SOFT 全特征 + 逐样本表 + 补充文件大小）。
候选：GSE176206（老年脂肪 OSKM h5ad）、GSE297234（Cell2025 衰老成纤维 OSKM scRNA）、
GSE231853（Ercc1 加速老化鼠 重编程 bulk counts）、GSE103938（衰老 IMR90+OSKM±rapa bulk）、
GSE300625（体内化学重编程）、GSE212496（Nutlin3a 衰老 MEF+OSKM scRNA）。
纯发现，不做生物学结论。
"""
import gzip
import re
import time
import urllib.error
import urllib.request

FTP = "https://ftp.ncbi.nlm.nih.gov/geo"

CANDS = ["GSE176206", "GSE297234", "GSE231853", "GSE103938", "GSE300625", "GSE212496"]


def get(url, timeout=120, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "task39d/1.0"})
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
        return urllib.request.urlopen(req, timeout=60).headers.get("Content-Length")
    except Exception as e:
        return f"HEADFAIL:{type(e).__name__}"


for acc in CANDS:
    u = f"{FTP}/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        txt = gzip.decompress(get(u)).decode("utf-8", "ignore")
    except Exception as e:
        print(f"DETAIL {acc}: FAILED {type(e).__name__}", flush=True)
        continue
    print("=" * 10, flush=True)
    print(f"DETAIL {acc}: {re.search(r'!Series_title = (.+)', txt).group(1).strip()[:150]}", flush=True)
    summ = re.search(r"!Series_summary = (.+)", txt)
    if summ:
        print(f"DETAIL   summary: {summ.group(1).strip()[:300]}", flush=True)
    chars = [c.strip() for c in re.findall(r"!Sample_characteristics_ch1 = (.+)", txt)]
    titles = [t.strip() for t in re.findall(r"!Sample_title = (.+)", txt)]
    gsm_ids = re.findall(r"\^SAMPLE = (GSM\d+)", txt)
    from collections import Counter
    print(f"DETAIL   n_gsm={len(gsm_ids)}", flush=True)
    for k, v in Counter(chars).most_common(25):
        print(f"DETAIL   char({v}): {k}", flush=True)
    for t in titles[:14]:
        print(f"DETAIL   sample: {t[:140]}", flush=True)
    suppl = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    for s in suppl:
        sz = head_size(s.strip())
        print(f"DETAIL   suppl[{sz}]: {s.strip()}", flush=True)
    gsm_sup = sorted(set(re.findall(r"!Sample_supplementary_file = (.+)", txt)))
    for s in gsm_sup[:5]:
        print(f"DETAIL   gsm suppl: {s.strip()}", flush=True)
print("DONE", flush=True)
