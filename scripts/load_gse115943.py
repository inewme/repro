"""加载 GSE115943（Schiebinger 2019 MEF→iPSC 重编程时程）10x h5 → h5ad。

文件: GSM*_D{t}_Dox_C{rep}_gene_bc_mat.h5（serum 条件）与 GSM*_D{t}_2i_C{rep}_gene_bc_mat.h5（2i 条件）
obs 元数据: gsm, sample, day（重编程天数）, condition（serum/2i）
输出: data/processed/GSE115943.h5ad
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

RAW_DIR = r"D:\code\bioinformatics\repro\data\raw\GSE115943"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE115943.h5ad"


def load_10x_h5(path: str) -> ad.AnnData:
    import h5py
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        barcodes = [b.decode() for b in g["barcodes"][:]]
        # gene names：10x v2 为 features/gene_name（可能与gene_ids重复，用gene_ids保唯一）
        gene_ids = [g.decode() for g in g["shape" and "genes"][:]] if "genes" in g else []
        if "features" in g:
            if "gene_names" in g["features"]:
                names = [x.decode() for x in g["features/gene_names"][:]]
            else:
                names = [x.decode() for x in g["features/gene_ids"][:]]
        else:
            names = gene_ids
        shape = g["shape"][:]
        data = g["data"][:]
        indices = g["indices"][:]
        indptr = g["indptr"][:]
    M = sp.csc_matrix((data, indices, indptr), shape=(shape[0], shape[1]))
    X = sp.csr_matrix(M.T)  # cells × genes
    obs = pd.DataFrame(index=barcodes)
    var = pd.DataFrame(index=names)
    return ad.AnnData(X=X, obs=obs, var=var)


def parse_sample(fname: str) -> dict:
    m = re.match(r"(GSM\d+)_(.+)_gene_bc_mat\.h5", os.path.basename(fname))
    label = m.group(2)  # e.g. D0_Dox_C1 / D7_2i_C2
    day_m = re.match(r"D(\d+\.?\d*)", label)
    day = float(day_m.group(1)) if day_m else -1.0
    cond = "2i" if "_2i_" in label else "serum"
    return {"gsm": m.group(1), "sample": label, "day": day, "condition": cond}


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    files = sorted(glob.glob(os.path.join(RAW_DIR, "*_gene_bc_mat.h5")))
    if not files:
        sys.exit("未找到 h5 文件，请先解包 GSE115943_RAW.tar")
    parts = []
    for f in files:
        meta = parse_sample(f)
        a = load_10x_h5(f)
        for k, v in meta.items():
            a.obs[k] = v
        a.var_names_make_unique()
        print(f"{meta['sample']}: {a.shape}")
        parts.append(a)
    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    merged.write_h5ad(OUT)
    print(f"合并完成: {merged.shape} -> {OUT}")


if __name__ == "__main__":
    main()
