# -*- coding: utf-8 -*-
"""P5 公共独立验证队列检索（task123）。

目的：寻找未用于 P19–P23 判据构建、且同一队列同时具备
  (i) 性成熟/年轻参照、(ii) 老年对照、(iii) 部分重编程干预臂
的公共数据，用于 P23 独立回放；若不存在，明确记录并给出最小前瞻实验规格。

方法：NCBI GEO E-utilities（esearch db=gds + esummary），多组关键词检索，
去重后按关键词打分，排除 repro 已使用/已审计的 accession。
输出：results/p5_public_cohort_search.csv
      results/p5_independent_search_summary.txt
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
USED = {
    "GSE224438", "GSE106340", "GSE165177", "GSE155740", "GSE156558",
    "GSE156557", "GSE190983", "GSE190984", "GSE190985", "GSE144600",
    "GSE201710", "GSE252772", "GSE291605", "GSE153562", "GSE167665",
    "GSE171993", "GSE104323", "GSE295416", "GSE295587", "GSE328206",
    "GSE122706", "GSE193093", "GSE284988", "GSE292884", "GSE299228",
    "GSE282270",
}
QUERIES = [
    '(partial reprogramming[All Fields] OR OSK[All Fields] OR OSKM[All Fields] OR Yamanaka[All Fields]) AND (aging[All Fields] OR aged[All Fields]) AND gse[ETYP]',
    '(cyclic OSKM[All Fields] OR transient reprogramming[All Fields] OR "partial reprogramming"[Title]) AND gse[ETYP]',
    '(OSK[Title] OR OSKM[Title] OR reprogramming[Title]) AND (aging[Title] OR aged[Title] OR rejuvenation[Title]) AND gse[ETYP]',
    '"partial chemical reprogramming"[All Fields] AND gse[ETYP]',
]


def get(url, tries=3):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.load(r)
        except Exception as e:
            print("retry", k, e, flush=True)
            time.sleep(2)
    return None


def main():
    ids = set()
    for q in QUERIES:
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
               "db=gds&retmode=json&retmax=100&term=" + urllib.parse.quote(q))
        d = get(url)
        if d:
            ids.update(d["esearchresult"]["idlist"])
        time.sleep(0.4)
    print(f"unique GDS uids: {len(ids)}", flush=True)
    rows = []
    ids = list(ids)
    for s in range(0, len(ids), 80):
        chunk = ids[s:s + 80]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
               "db=gds&retmode=json&id=" + ",".join(chunk))
        d = get(url)
        if not d:
            continue
        res = d.get("result", {})
        for uid in chunk:
            x = res.get(uid, {})
            acc = str(x.get("accession", ""))
            if not acc.startswith("GSE"):
                continue
            title = str(x.get("title", ""))
            summ = str(x.get("summary", ""))
            txt = (title + " " + summ).lower()
            if acc in USED:
                continue
            score = 0
            for kw, w in [
                ("partial reprogramming", 3), ("transient reprogramming", 3),
                ("cyclic", 2), ("osk", 2), ("oskm", 2), ("yamanaka", 2),
                ("reprogramming", 1), ("chemical reprogramming", 2),
                ("aging", 1), ("aged", 1), ("old", 1), ("young", 1),
                ("rejuvenation", 1), ("treated", 1), ("dox", 1),
            ]:
                if kw in txt:
                    score += w
            # 必须有重编程/OSK 且必须有年龄/老年词
            if not any(k in txt for k in ["reprogram", "osk", "oskm", "yamanaka"]):
                continue
            if not any(k in txt for k in ["aging", "aged", "old", "young", "age"]):
                continue
            rows.append({
                "accession": acc, "title": title,
                "taxon": x.get("taxon", ""), "n_samples": x.get("n_samples", ""),
                "gdsType": x.get("gdsType", ""),
                "summary": summ[:500], "keyword_score": score,
                "has_young_word": any(k in txt for k in ["young", "youth", "neonatal", "3 month", "3-month"]),
                "has_old_word": any(k in txt for k in ["old", "aged", "aging", "elderly"]),
                "has_treat_word": any(k in txt for k in ["treated", "dox", "induced", "cyclic", "transient", "intervention"]),
                "has_osk_word": any(k in txt for k in ["osk", "oskm", "yamanaka", "reprogramming factor"]),
            })
        time.sleep(0.4)
    df = pd.DataFrame(rows).drop_duplicates("accession")
    df["prelim_eligible"] = (df["has_young_word"] & df["has_old_word"]
                             & df["has_treat_word"] & df["has_osk_word"])
    df = df.sort_values(["prelim_eligible", "keyword_score"], ascending=False)
    df.to_csv(rf"{RES}\\p5_public_cohort_search.csv", index=False)

    lines = []
    lines.append("P5 公共独立验证队列检索（task123，GEO E-utilities）")
    lines.append(f"检索 queries {len(QUERIES)} 组；去重候选 GSE {len(df)} 个（已排除 repro 已用 accession {len(USED)} 个）")
    lines.append(f"初步同时含 young/old/treat/OSK 关键词：{int(df['prelim_eligible'].sum())} 个")
    lines.append("")
    lines.append("== 初步候选（prelim_eligible=True，按 keyword_score） ==")
    cols = ["accession", "title", "taxon", "n_samples", "keyword_score"]
    if df["prelim_eligible"].any():
        lines.append(df[df["prelim_eligible"]][cols].to_string(index=False))
    else:
        lines.append("（无）")
    lines.append("")
    lines.append("== 其余高关键词分候选（top 25，含摘要前 300 字） ==")
    for _, r in df.head(25).iterrows():
        lines.append(f"- {r['accession']} | score={r['keyword_score']} | "
                     f"young={r['has_young_word']} old={r['has_old_word']} "
                     f"treat={r['has_treat_word']} osk={r['has_osk_word']}")
        lines.append(f"  title: {r['title']}")
        lines.append(f"  summary: {str(r['summary'])[:300]}")
    lines.append("")
    lines.append("注意：关键词初筛只用于缩小人工审计范围，不等于合格；需逐条核对同一队列是否有"
                 "年轻/性成熟参照 + 老年对照 + 干预臂 + 可用表达/多组学数据。")
    txt = "\n".join(lines)
    with open(rf"{RES}\\p5_independent_search_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
