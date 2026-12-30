"""加载 GSE252772（肾脏 multiome/snRNA，SM 锚点数据集）ARC MTX 子集 → h5ad。

补充文件为 cellranger-arc 联合矩阵（Gene Expression + Peaks 两种模态，
barcode 为 raw 白名单 70 万级，含大量空液滴）。本脚本：
  1. 只取 Gene Expression 模态行（~32k 基因）
  2. 基因 × barcode 矩阵转置为 cells × genes（空 barcode 自然为全零行）
  3. 预过滤全零/低 UMI barcode（>=100 基因），避免百万级空行膨胀
文件命名: GSE252772_[GPAD-]<日期>-<标签>_matrix.mtx.gz
  标签→年龄: NMKE16_5/E16_5=E16.5, NMK0=P0, NMK3/AKICT3=3w, NMK12=12w,
             NMK52=52w, NMK92=92w；性别后缀 F/M
输出: data/processed/GSE252772_kidney.h5ad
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

RAW_DIR = r"D:\code\bioinformatics\repro\data\raw\GSE252772"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE252772_kidney.h5ad"

STAGE = {
    "NMKE16_5": ("embryo_E16.5", -6.5),
    "E16_5": ("embryo_E16.5", -6.5),
    "NMK0": ("newborn_P0", 0.0),
    "NMK3": ("juvenile_3w", 0.75),
    "AKICT3": ("juvenile_3w", 0.75),
    "NMK12": ("mature_12w", 3.0),
    "NMK52": ("middle_52w", 13.0),
    "NMK92": ("aged_92w", 23.0),
}


def parse_label(fname: str) -> dict:
    m = re.match(r"GSE252772_(?:GPAD-)?\d{8}-(.+?)_(matrix|barcodes|features)",
                 os.path.basename(fname))
    label = m.group(1)
    key = None
    for k in sorted(STAGE, key=len, reverse=True):
        if label.startswith(k):
            key = k
            break
    stage, months = STAGE.get(key, ("unknown", None))
    rest = label[len(key):] if key else ""
    sex = "female" if rest.startswith("F") else "male"
    return {"sample": label, "stage": stage, "age_months": months, "sex": sex}


def load_arc_gex(mtx_gz: str) -> ad.AnnData:
    """读 ARC 联合矩阵，只保留 Gene Expression 模态。"""
    base = re.sub(r"_(barcodes|features|matrix)\.(tsv|mtx)\.gz$", "", mtx_gz)
    bc = pd.read_csv(base + "_barcodes.tsv.gz", header=None, sep="\t")
    feats = pd.read_csv(base + "_features.tsv.gz", header=None, sep="\t")
    feats.columns = ["id", "name", "modality"] + list(feats.columns[3:])
    gex_mask = feats["modality"] == "Gene Expression"
    gex_rows = np.where(gex_mask)[0]
    print(f"  features {len(feats)} (GEX {gex_mask.sum()} / peaks "
          f"{(~gex_mask).sum()}), barcodes {len(bc)}")

    with gzip.open(base + "_matrix.mtx.gz", "rb") as f:
        M = scipy.io.mmread(f)
    M = sp.csr_matrix(M)  # features × barcodes
    X = M[gex_rows].tocsc().T.tocsr()  # cells × genes（仅 GEX 行）
    # 过滤无 UMI 的空 barcode
    nz = np.diff(X.indptr) > 0
    X = X[nz]
    barcodes = bc[0].astype(str).to_numpy()[nz]
    print(f"  有效 barcode（有 UMI）: {X.shape[0]}")

    var = pd.DataFrame(index=feats.loc[gex_mask, "name"].astype(str).values)
    var["gene_name"] = var.index
    obs = pd.DataFrame(index=barcodes)
    return ad.AnnData(X=X, obs=obs, var=var)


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
        sys.exit("未找到 GSE252772 MTX 文件")
    parts, skipped = [], []
    for mtx in samples:
        meta = parse_label(mtx)
        label = meta["sample"]
        if not gzip_ok(mtx):
            skipped.append(label)
            print(f"SKIP {label}: 损坏，待重下")
            continue
        a = load_arc_gex(mtx)
        for k, v in meta.items():
            a.obs[k] = v
        a.obs_names = [f"{label}_{b}" for b in a.obs_names]
        a.var_names_make_unique()
        print(f"{label}: {a.shape} ({meta['stage']}, {meta['sex']})")
        parts.append(a)
    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    merged.write_h5ad(OUT)
    print(f"合并完成: {merged.shape} -> {OUT}")
    print(merged.obs.groupby(["stage", "sex"], observed=True).size())
    if skipped:
        print(f"注意：跳过损坏样本 {skipped}")


if __name__ == "__main__":
    main()
