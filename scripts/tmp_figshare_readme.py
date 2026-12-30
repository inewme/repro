# -*- coding: utf-8 -*-
"""figshare P21 文件链接探测（页面 HTML -> ndownloader id -> Readme 下载）。"""
import re
import urllib.request

UA = {"User-Agent": ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
                     "AppleWebKit/537.36 (KHTML, like Gecko) "
                     "Chrome/120.0 Safari/537.36"),
      "Accept": "text/html,application/xhtml+xml"}


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=300).read()


html = fetch("https://springernature.figshare.com/articles/dataset/"
             "_/26963386").decode("utf-8", errors="replace")
ids = re.findall(r"ndownloader/files/(\d+)", html)
print("file ids found:", sorted(set(ids)))
# 逐个探测：先下载小的（Readme ~5KB），zip 316MB 不下载
import urllib.error
for fid in sorted(set(ids), key=int):
    url = f"https://ndownloader.figshare.com/files/{fid}"
    try:
        data = fetch(url)
        head = data[:800].decode("utf-8", errors="replace")
        print(f"\n=== file {fid} ({len(data)} bytes) head ===")
        print(head)
        if len(data) < 100000:
            print(f"\n=== file {fid} FULL ===")
            print(data.decode("utf-8", errors="replace")[:6000])
    except urllib.error.HTTPError as e:
        print(fid, "HTTP", e.code)
