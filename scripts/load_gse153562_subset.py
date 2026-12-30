"""加载 GSE153562（MCA 发育-衰老图谱）kidney/brain dge 子集 → h5ad。

dge.txt.gz 格式（dropseq 风格）：
  第一列 = gene name，其余列 = 每个细胞一列（数字 barcode），值为 counts。
输出: data/processed/GSE153562_kidney_brain.h5ad
obs 元数据: sample, tissue, age（从文件名解析）
"""
from __future__ import annotations

import glob
import os
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

RAW_DIR = r"D:\code\bioinformatics\repro\data\raw\GSE153562"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE153562_kidney_brain.h5ad"

AGE_MAP = [
    (r"E9\.?5|Fetal", "E9.5"),
    (r"Adult(?!.*OneYear)", "adult_2m"),
    (r"OneYear", "1y"),
    (r"EighteenMonths", "18m"),
    (r"TwoYears", "2y"),
]


def parse_sample(fname: str) -> dict:
    m = re.match(r"(GSM\d+)_(.+)_dge\.txt\.gz", os.path.basename(fname))
    label = m.group(2)
    tissue = "brain" if "Brain" in label else ("kidney" if "Kidney" in label else "other")
    age = "unknown"
    for pat, lab in AGE_MAP:
        if re.search(pat, label):
            age = lab
            break
    return {"gsm": m.group(1), "sample": label, "tissue": tissue, "age": age}


def load_dge(path: str) -> ad.AnnData:
    df = pd.read_csv(path, sep="\t", index_col=0)
    # 列名是细胞 barcode；行是基因
    X = sp.csr_matrix(df.values.T)  # cells × genes
    obs = pd.DataFrame(index=[str(c) for c in df.columns])
    var = pd.DataFrame(index=df.index.astype(str))
    return ad.AnnData(X=X, obs=obs, var=var)


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    files = sorted(glob.glob(os.path.join(RAW_DIR, "*_dge.txt.gz")))
    if not files:
        sys.exit("未找到 dge 文件")
    parts = []
    for f in files:
        meta = parse_sample(f)
        a = load_dge(f)
        for k, v in meta.items():
            a.obs[k] = v
        # MCA barcode 为纯数字，跨样本必冲突，加样本前缀
        a.obs_names = [f"{meta['sample']}_{b}" for b in a.obs_names]
        a.var_names_make_unique()
        print(f"{meta['sample']} ({meta['tissue']}/{meta['age']}): {a.shape}")
        parts.append(a)
    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    merged.write_h5ad(OUT)
    print(f"合并完成: {merged.shape} -> {OUT}")


if __name__ == "__main__":
    main()
