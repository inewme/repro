"""解析 GSE252772 series matrix，生成逐样本元数据 CSV。

输出: data/GSE252772_meta.csv
列: gsm, assay, age, sex, strain, genotype, title
年龄梯度：E16.5 / newborn(P0) / 3w / 12w / 52w / 92w
"""
import csv
import gzip
import re

SERIES_MATRIX = r"D:\code\bioinformatics\repro\data\raw\GSE252772_series_matrix.txt.gz"
OUT = r"D:\code\bioinformatics\repro\data\GSE252772_meta.csv"

AGE_PATTERNS = [
    (r"e16\.?5", "E16.5"),
    (r"newborn|\bP0\b|NMK0", "newborn"),
    (r"week\s*3\b|\b3w\b|\bW3\b", "3w"),
    (r"week\s*12\b|\b12w\b|\bW12\b", "12w"),
    (r"week\s*52\b|\b52w\b|\bW52\b", "52w"),
    (r"week\s*92\b|\b92w\b|\bW92\b", "92w"),
]


def split_line(line):
    return [v.strip().strip('"') for v in line.split("\t")][1:]


def main():
    gsm, titles, chars_all = [], [], []
    with gzip.open(SERIES_MATRIX, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_geo_accession"):
                gsm = split_line(line)
            elif line.startswith("!Sample_title"):
                titles = split_line(line)
            elif line.startswith("!Sample_characteristics_ch1"):
                chars_all.append(split_line(line))

    assert gsm and len(gsm) == len(titles), "matrix 解析失败"

    def parse_title(title):
        m = re.search(r"\((snRNA|snATAC)", title)
        assay = m.group(1) if m else ""
        sex = "Female" if re.search(r",\s*female", title, re.I) else "Male"
        return assay, sex

    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gsm", "assay", "age", "sex", "strain", "genotype", "title"])
        for g, title, chars in zip(gsm, titles, [dict() for _ in gsm]):
            # chars 这里不可用 zip 直接取（chars_all 是按行的），改为索引
            pass

    # 重建：按样本索引聚合所有特征值
    rows = []
    for i, g in enumerate(gsm):
        values = [row[i] if i < len(row) else "" for row in chars_all]
        blob = " | ".join(v for v in values if v)
        assay, sex = parse_title(titles[i])
        age = ""
        for pat, lab in AGE_PATTERNS:
            if re.search(pat, blob, re.I) or re.search(pat, titles[i], re.I):
                age = lab
                break
        strain = next((v.split(":", 1)[1].strip() for v in values
                       if v.lower().startswith("strain")), "")
        genotype = next((v.split(":", 1)[1].strip() for v in values
                         if v.lower().startswith("genotype")), "")
        rows.append([g, assay, age, sex, strain, genotype, titles[i]])

    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gsm", "assay", "age", "sex", "strain", "genotype", "title"])
        w.writerows(rows)
    print(f"写入 {len(rows)} 条 -> {OUT}")
    from collections import Counter
    print(Counter((r[1], r[2], r[3]) for r in rows))


if __name__ == "__main__":
    main()
