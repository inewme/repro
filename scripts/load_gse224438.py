"""加载 GSE224438（Xu 2024 SVZ 部分重编程）MTX/TSV → h5ad。

样本设计（10样本，来自 GEO 页面）：
  GSM7022367_1: 组1（1个样本）
  GSM7022368_2-1, GSM7022369_2-2, GSM7022370_2-3: 组2
  GSM7022371_3-1 ... GSM7022376_3-6: 组3
确切分组（old-vehicle / old-reprogramming 等）由 GEO SOFT 核对后写入
data/GSE224438_meta.csv（待下载 SOFT 后自动合并）。

输出: data/processed/GSE224438.h5ad（合并 counts 矩阵 + 样本元数据）
"""
from __future__ import annotations

import glob
import gzip
import os
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

RAW_DIR = r"D:\code\bioinformatics\repro\data\raw\GSE224438"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE224438.h5ad"


def load_one_10x(mtx_gz: str) -> ad.AnnData:
    base = re.sub(r"_(barcodes|features|matrix)\.(tsv|mtx)\.gz$", "", mtx_gz)
    bc = pd.read_csv(base + "_barcodes.tsv.gz", header=None, sep="\t")
    feats = pd.read_csv(base + "_features.tsv.gz", header=None, sep="\t")
    with gzip.open(base + "_matrix.mtx.gz", "rb") as f:
        M = scipy.io.mmread(f)
    X = sp.csr_matrix(M).T.tocsr()  # mtx 是 genes×cells，转置为 cells×genes
    var = pd.DataFrame(index=feats[1].astype(str).values)
    var["gene_name"] = feats[1].astype(str).values
    obs = pd.DataFrame(index=bc[0].astype(str).values)
    return ad.AnnData(X=X, obs=obs, var=var)


# 条件标签：SVZ 靶向队列 lane 条件纯净（GSM7022371-76）；
# 全身队列 lane 混编（young/old/reprogrammed 池化），单独标记
LANE_CONDITIONS = {
    "GSM7022367": "whole_body_mixed",
    "GSM7022368": "whole_body_mixed",
    "GSM7022369": "whole_body_mixed",
    "GSM7022370": "whole_body_mixed",
    "GSM7022371": "young_control",
    "GSM7022372": "old_control",
    "GSM7022373": "old_reprogrammed",
    "GSM7022374": "young_control",
    "GSM7022375": "old_control",
    "GSM7022376": "old_reprogrammed",
}


def gzip_ok(path: str) -> bool:
    import zlib
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 20):
                pass
        return True
    except (OSError, zlib.error, EOFError):
        return False


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    samples = sorted(glob.glob(os.path.join(RAW_DIR, "*_matrix.mtx.gz")))
    if not samples:
        sys.exit("未找到 mtx 文件，请先解包 GSE224438_RAW.tar")
    parts = []
    skipped = []
    for mtx in samples:
        base = re.sub(r"_matrix\.mtx\.gz$", "", mtx)
        gsm = os.path.basename(base).split("_")[0]
        label = os.path.basename(base).replace(gsm + "_", "")
        if not gzip_ok(mtx):
            skipped.append(gsm)
            print(f"SKIP {gsm} {label}: 损坏，待重下")
            continue
        a = load_one_10x(mtx)
        a.obs["gsm"] = gsm
        a.obs["sample"] = label
        a.obs["condition"] = LANE_CONDITIONS.get(gsm, "unknown")
        # barcode 跨样本会重复，加样本前缀保证 obs_names 唯一
        a.obs_names = [f"{label}_{b}" for b in a.obs_names]
        a.var_names_make_unique()
        print(f"{gsm} {label}: {a.shape}")
        parts.append(a)
    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    merged.write_h5ad(OUT)
    print(f"合并完成: {merged.shape} -> {OUT}")
    print(merged.obs["condition"].value_counts())
    if skipped:
        print(f"注意：跳过损坏样本 {skipped}，重下完成后重跑本脚本再合并")


if __name__ == "__main__":
    main()
