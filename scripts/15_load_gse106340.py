"""加载 GSE106340（10x MEF→iPSC 全重编程时序，O'Malley/„fate bifurcation" 数据）。

RAW.tar 内为 per-sample 10x 三件套（features×cells），时间点：
  D0（MEF 基线）→ D2/D4/D6/D8（OSKM 诱导）→ D9-D12/D16（2i/serum 分叉）→ iPSCs
用途：模块4 标定全重编程的 M 轴逃逸边界（身份丢失阈值参照）。
QC: 200<=n_genes<=6000, mt<=15%（与计划 1.2 一致）。
输出: data/processed/GSE106340_qc.h5ad（layers counts + log1p X）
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

RAW = r"D:\code\bioinformatics\repro\data\raw\GSE106340"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE106340_qc.h5ad"
MIN_GENES, MAX_GENES, MAX_MT = 200, 6000, 15.0


def parse_timepoint(gsm_label: str) -> dict:
    """GSM2836267_D0 -> {'tp': 'D0', 'route': 'serum'}"""
    tp = re.sub(r"GSM\d+_", "", gsm_label)
    route = "2i" if "2i" in tp else "serum"
    day = re.match(r"D(\d+)", tp)
    if tp.startswith("iPSC"):
        return {"tp": "iPSC", "route": route, "day": 18.0}
    if tp.startswith("MEF"):
        return {"tp": "D0", "route": route, "day": 0.0}
    if day:
        return {"tp": f"D{day.group(1)}", "route": route,
                "day": float(day.group(1))}
    return {"tp": tp, "route": route, "day": np.nan}


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    mtxs = sorted(glob.glob(os.path.join(RAW, "GSM*.matrix.mtx.gz")))
    if not mtxs:
        sys.exit("未找到 GSE106340 MTX（先解压 GSE106340_RAW.tar 到 data/raw/GSE106340）")
    parts, stats = [], []
    for mtx in mtxs:
        base = mtx[: -len(".matrix.mtx.gz")]
        label = os.path.basename(base)
        meta = parse_timepoint(label)
        bc = pd.read_csv(base + ".barcodes.tsv.gz", header=None, sep="\t")[0].astype(str).to_numpy()
        genes = pd.read_csv(base + ".genes.tsv.gz", header=None, sep="\t")
        with gzip.open(mtx, "rb") as f:
            M = scipy.io.mmread(f)
        X = sp.csc_matrix(M).T.tocsr()  # cells × genes
        print(f"{label}: {X.shape} ({meta['tp']}, {meta['route']})")

        var = pd.DataFrame(index=genes[1].astype(str).values)
        var["gene_id"] = genes[0].astype(str).values
        obs = pd.DataFrame(index=[f"{label}_{b}" for b in bc])
        a = ad.AnnData(X=X.astype(np.float32), obs=obs, var=var)
        a.var_names_make_unique()
        a.obs["sample"] = label
        for k, v in meta.items():
            a.obs[k] = v
        # QC
        a.var["mt"] = a.var_names.str.startswith(("mt-", "MT-"))
        import scanpy as sc
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                                   log1p=False, inplace=True)
        keep = ((a.obs["n_genes_by_counts"] >= MIN_GENES)
                & (a.obs["n_genes_by_counts"] <= MAX_GENES)
                & (a.obs["pct_counts_mt"] <= MAX_MT))
        a = a[keep].copy()
        stats.append((meta["tp"], meta["route"], int(keep.sum()), a.shape[0]))
        parts.append(a)
        del a, M, X
    merged = ad.concat(parts, join="outer", merge="same", fill_value=0)
    merged.X = sp.csr_matrix(merged.X)
    merged.var_names_make_unique()
    # log1p X（counts 保留层）
    X = merged.X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    merged.layers["counts"] = merged.X.copy()
    merged.X = X
    merged.write_h5ad(OUT)
    st = pd.DataFrame(stats, columns=["tp", "route", "n_qc", "n_total"])
    print(st.groupby(["tp", "route"], observed=True).sum().to_string())
    print(f"完成: {merged.shape} -> {OUT}")


if __name__ == "__main__":
    main()
