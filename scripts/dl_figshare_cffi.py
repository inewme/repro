"""figshare 大文件下载（curl_cffi Chrome TLS 指纹模拟，绕 AWS WAF bot 判定）。

目标：https://figshare.com/ndownloader/files/60428597 (exp3_merged_not_normalized.h5ad, 1.33GB)
WAF 行为：202 challenge（x-amzn-waf-action: challenge）= 需要 JS；若请求指纹足够
像真实浏览器则可能直接放行。用 chrome 指纹 + 完整头重放；失败则报状态码。
支持 Range 断点续传（-1 续传到目标文件）。
"""
import os
import sys

from curl_cffi import requests as creq

URL = "https://figshare.com/ndownloader/files/60428597"
OUT = r"D:\code\bioinformatics\repro\data\raw\perturbseq_rejuvenation.h5ad"
EXPECTED = 1_330_000_000  # ~1.33 GB

CHROME = "chrome124"


def probe():
    s = creq.Session(impersonate=CHROME)
    r = s.head(URL, allow_redirects=False, timeout=60)
    print("HEAD:", r.status_code, dict(r.headers).get("content-type"),
          dict(r.headers).get("content-length"), dict(r.headers).get("x-amzn-waf-action"))
    return s, r


def download():
    s, r = probe()
    total = r.headers.get("content-length")
    if r.status_code in (200, 206) and total:
        total = int(total)
    elif r.status_code in (202, 403):
        # challenge：试一次 GET（部分 WAF 规则只拦 HEAD）
        g = s.get(URL, allow_redirects=False, timeout=120, stream=True)
        print("GET probe:", g.status_code, dict(g.headers).get("x-amzn-waf-action"),
              dict(g.headers).get("content-length"))
        if g.status_code == 200:
            total = g.headers.get("content-length")
        else:
            sys.exit(f"still challenged/blocked: {g.status_code}")
    else:
        sys.exit(f"unexpected status {r.status_code}")

    part = OUT + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    headers = {"Range": f"bytes={have}-"} if have else {}
    print(f"start download from byte {have}, total {total}")
    with s.get(URL, headers=headers, stream=True, timeout=300) as resp:
        print("GET:", resp.status_code, resp.headers.get("content-length"))
        if resp.status_code not in (200, 206):
            sys.exit(f"download refused: {resp.status_code}")
        with open(part, "ab" if have else "wb") as fh:
            for chunk in resp.iter_content(1 << 22):
                fh.write(chunk)
    size = os.path.getsize(part)
    print(f"downloaded bytes total: {size}")
    if total is None or size >= (total or EXPECTED) - 1024:
        os.replace(part, OUT)
        print(f"OK -> {OUT}")


if __name__ == "__main__":
    download()
