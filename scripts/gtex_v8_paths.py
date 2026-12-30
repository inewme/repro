# -*- coding: utf-8 -*-
"""从 GTEx portal API 文件树提取 V8 关键文件路径（审计用）。"""
import json

d = json.load(open(r"D:\code\bioinformatics\repro\gtex_filelist.json"))

def walk(node, path, out):
    t = node.get("type")
    name = node.get("name", "")
    if t == "dataset_version":
        path = path + [node.get("subpath", name)]
    elif t == "fileset":
        path = path + [node.get("subpath") or name]
    elif t == "file":
        out.append(("/".join(path), name, node.get("size", "")))
        return
    for c in node.get("filesets", []) or []:
        walk(c, path, out)
    for c in node.get("files", []) or []:
        walk(c, path, out)

out = []
for v in d:
    walk(v, [], out)

for p, n, s in out:
    if p.startswith("gtex_analysis_v8") and (
            "gene_tpm" in n.lower() or "Annotations" in n or
            "gene_reads" in n.lower()):
        print(f"https://storage.googleapis.com/adult-gtex/{p}/{n}\t{s}")
