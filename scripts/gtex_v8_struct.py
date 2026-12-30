# -*- coding: utf-8 -*-
"""检查 GTEx V8 在 API 文件树中的路径结构。"""
import json

d = json.load(open(r"D:\code\bioinformatics\repro\gtex_filelist.json"))

def show(node, depth=0, maxdepth=4):
    print("  " * depth, node.get("type"), "| name:", node.get("name", "")[:60],
          "| subpath:", node.get("subpath"))
    if depth >= maxdepth:
        return
    for c in (node.get("filesets") or [])[:3]:
        show(c, depth + 1, maxdepth)
    for c in (node.get("files") or [])[:3]:
        show(c, depth + 1, maxdepth)

for v in d:
    if v.get("release") == "v8":
        show(v, 0, 5)
        break
