"""GEO 审计 v3：绕开限速的 eutils 为主（SOFT 字节直读），eutils 仅诊断。
SOFT family 文件包含样本标题/特征（年龄、AD 状态）/补充文件——审计所需全部信息。
"""
import gzip
import re
import time
import urllib.error
import urllib.request
from collections import Counter

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def get(url, timeout=120, retries=4):
    req = urllib.request.Request(url, headers={"User-Agent": "geo-audit/1.0"})
    for i in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and i < retries - 1:
                time.sleep(2 * (i + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def soft_detail(acc):
    """SOFT 字节直读：样本数/特征/标题/补充文件。"""
    u = f"{FTP}/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz"
    try:
        raw = get(u)
        txt = gzip.decompress(raw).decode("utf-8", "ignore")
    except Exception as e:
        print(f"AUDIT SOFT {acc} FAILED: {type(e).__name__} {e}", flush=True)
        return
    gsms = re.findall(r"\^SAMPLE = (GSM\d+)", txt)
    chars = [c.strip() for c in re.findall(
        r"!Sample_characteristics_ch1 = (.+)", txt)]
    titles = [t.strip() for t in re.findall(r"!Sample_title = (.+)", txt)]
    suppl = sorted(set(re.findall(r"!Series_supplementary_file = (.+)", txt)))
    gsm_suppl = sorted(set(re.findall(r"!Sample_supplementary_file = (.+)", txt)))
    s_title = re.search(r"!Series_title = (.+)", txt)
    print(f"AUDIT SOFT {acc}: n_gsm={len(gsms)} | title={s_title.group(1).strip()[:150] if s_title else '?'}", flush=True)
    for k, v in Counter(chars).most_common(20):
        print(f"AUDIT   char({v}): {k}", flush=True)
    for t in titles[:12]:
        print(f"AUDIT   sample: {t}", flush=True)
    for s in suppl[:12]:
        print(f"AUDIT   series suppl: {s}", flush=True)
    for s in gsm_suppl[:6]:
        print(f"AUDIT   gsm suppl: {s}", flush=True)


def eutils_probe(term):
    """eutils 诊断：打印原始响应前 300 字符。"""
    u = (f"{BASE}/esearch.fcgi?db=gds&term={urllib.parse.quote(term)}"
         f"&retmax=10&retmode=json")
    try:
        raw = get(u)
        print(f"PROBE esearch[{term}] -> {raw[:300]}", flush=True)
        time.sleep(0.6)
    except Exception as e:
        print(f"PROBE esearch[{term}] FAILED: {type(e).__name__} {e}", flush=True)


import urllib.parse  # noqa: E402
print("==== eutils 诊断（原始响应）====", flush=True)
eutils_probe("GSE156558[ACCN]")
print("==== SOFT 直读（② 候选）====", flush=True)
for acc in ["GSE156558", "GSE94648", "GSE73519", "GSE144115", "GSE155740"]:
    soft_detail(acc)
print("==== SOFT 直读（③ 候选）====", flush=True)
for acc in ["GSE138852", "GSE157827", "GSE174367", "GSE138260", "GSE163673"]:
    soft_detail(acc)
print("DONE", flush=True)
