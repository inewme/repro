# -*- coding: utf-8 -*-
"""列出 GSE138852 suppl 目录索引（确认 covariates 文件名）。"""
import re
import urllib.request

url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl/"
html = urllib.request.urlopen(url, timeout=90).read().decode()
for m in re.findall(r'href="([^"]+)"', html):
    if not m.startswith("?") and not m.startswith("/"):
        print(m)
