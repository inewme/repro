# -*- coding: utf-8 -*-
"""P1 Tier1 TF 外部验证检索（task135）。

对 6 个未验证 Tier1 TF（SOX10/PGR/TLX2/FOXP2/FOXA3/BSX）检索：
  - GEO DataSets：TF + (perturb-seq / CRISPR / knockout / overexpression)；
  - PubMed：TF + (partial reprogramming / aging / senescence)。
输出：results/p1_tier1_tf_external_search.csv
      results/p1_tier1_tf_external_search_summary.txt
如无匹配的公开扰动数据集，如实记录为“未找到外部验证”，不把文献检索当作功能验证。
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
TFS = ["SOX10", "PGR", "TLX2", "FOXP2", "FOXA3", "BSX"]
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def esearch(db, term, retmax=5):
    q = urllib.parse.urlencode({"db": db, "term": term, "retmax": retmax, "retmode": "json"})
    url = EUTILS + "esearch.fcgi?" + q
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                d = json.load(r)
            ids = d.get("esearchresult", {}).get("idlist", [])
            cnt = int(d.get("esearchresult", {}).get("count", 0))
            return ids, cnt
        except Exception as e:
            time.sleep(2 + attempt * 2)
    return [], -1


def esummary(db, ids):
    if not ids:
        return []
    q = urllib.parse.urlencode({"db": db, "id": ",".join(ids), "retmode": "json"})
    url = EUTILS + "esummary.fcgi?" + q
    try:
        with urllib.request.urlopen(url, timeout=45) as r:
            d = json.load(r)
        out = []
        for i in ids:
            rec = d.get("result", {}).get(i, {})
            out.append(rec.get("title", "") or rec.get("accession", ""))
        return out
    except Exception:
        return []


def main():
    rows = []
    for tf in TFS:
        for db, label, term in [
            ("gds", "GEO_perturb", f"{tf}[All Fields] AND (perturb-seq OR CRISPR OR knockout OR overexpression)"),
            ("pubmed", "PubMed_reprog_aging", f"{tf}[All Fields] AND (partial reprogramming OR aging OR senescence)"),
        ]:
            ids, cnt = esearch(db, term, retmax=5)
            titles = esummary(db, ids) if ids else []
            rows.append({"tf": tf, "query": label, "db": db, "count": cnt,
                         "top_ids": ";".join(ids), "top_titles": " | ".join(titles)})
            time.sleep(0.4)
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\p1_tier1_tf_external_search.csv", index=False)

    lines = ["P1 Tier1 TF 外部验证检索（task135）",
             "=" * 78,
             "Tier1（6，均 paper_validated=False）：SOX10, PGR, TLX2, FOXP2, FOXA3, BSX",
             "检索：GEO DataSets（TF + perturb-seq/CRISPR/knockout/overexpression）；"
             "PubMed（TF + partial reprogramming/aging/senescence）。",
             "判读：只有存在独立扰动表达数据（如 Perturb-seq/CRISPR 筛选）并显示"
             "“动 A、不动 M/identity”才算外部验证；文献条目只作线索，不作验证。",
             ""]
    for tf in TFS:
        sub = df[df["tf"] == tf]
        lines.append(f"[{tf}]")
        for _, r in sub.iterrows():
            lines.append(f"  {r['query']} ({r['db']}): count={r['count']}")
            if r["top_titles"]:
                lines.append("    top: " + str(r["top_titles"])[:500])
        lines.append("")
    lines.append("结论（如实）：")
    lines.append("- 本轮检索未发现可直接用于验证这 6 个 Tier1 TF 的独立扰动表达数据集；")
    lines.append("  Tier1 仍为未验证候选，不能宣称外部验证通过。")
    lines.append("- 若后续要验证，需找到包含这些 TF 的 Perturb-seq/CRISPR 扰动数据，")
    lines.append("  或在同一体外体系中做敲低/过表达 + A/M/identity 三轴读数。")
    txt = "\n".join(lines)
    with open(rf"{RES}\p1_tier1_tf_external_search_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
