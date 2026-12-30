"""从 GSE252772 ARC 联合矩阵提取 scATAC 模态 → 肾脏 ATAC h5ad（流式合并版）。

第一版在 ad.concat(outer) 处 OOM（8 矩阵驻留 + int64 索引 3.3GB 分配失败）。
本版改为：
  Phase 1 逐样本 mmread → 立即存 tmp h5ad（可断点续跑，tmp 存在则跳过 mmread）
  Phase 2 流式扫描：峰并集 + 检出率累计（单次读盘）
  Phase 3 预分配全局 CSR（float32 data + int32 indices），逐样本散布合并；
          1% 检出过滤的 nnz 剔除在散布时完成，无二次大拷贝
输出: data/processed/GSE252772_atac.h5ad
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
QC_FILE = r"D:\code\bioinformatics\repro\data\processed\GSE252772_qc.h5ad"
TMP_DIR = r"D:\code\bioinformatics\repro\data\processed\tmp_atac"
OUT = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"


def gzip_ok(path: str) -> bool:
    import zlib
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 20):
                pass
        return True
    except (OSError, zlib.error, EOFError):
        return False


def load_one(mtx: str, label: str, wanted: list[str]) -> ad.AnnData:
    """单个样本：Peaks 行 × wanted barcode → cells × peaks csr（counts float32）。"""
    base = re.sub(r"_(barcodes|features|matrix)\.(tsv|mtx)\.gz$", "", mtx)
    bc = pd.read_csv(base + "_barcodes.tsv.gz", header=None, sep="\t")[0].astype(str).to_numpy()
    feats = pd.read_csv(base + "_features.tsv.gz", header=None, sep="\t")
    feats.columns = ["id", "name", "modality", "chrom", "start", "end"]
    pk = np.where(feats["modality"].values == "Peaks")[0]

    bc_map = {b: i for i, b in enumerate(bc)}
    missing = [b for b in wanted if b not in bc_map]
    if missing:
        print(f"  {label}: {len(missing)} QC barcode 未在 raw 矩阵中")
    qc_idx = np.array([bc_map[b] for b in wanted if b in bc_map], dtype=np.int64)

    with gzip.open(mtx, "rb") as f:
        M = scipy.io.mmread(f)
    M = sp.csr_matrix(M)
    Mp = M[pk].tocsc()[:, qc_idx].T.tocsr()
    del M
    print(f"{label}: peaks {len(pk)}, cells {Mp.shape[0]}")

    a = ad.AnnData(X=Mp.astype(np.float32),
                   obs=pd.DataFrame(index=[f"{label}_{b}" for b in wanted if b in bc_map]),
                   var=pd.DataFrame(index=feats["name"].values[pk].astype(str)))
    a.var_names_make_unique()
    return a


def main():
    os.makedirs(TMP_DIR, exist_ok=True)
    qc = ad.read_h5ad(QC_FILE)
    print(f"QC cells: {qc.shape[0]}")
    qc_bc: dict[str, list[str]] = {}
    for s in qc.obs["sample"].unique():
        sub = qc.obs_names[qc.obs["sample"] == s]
        qc_bc[s] = [n[len(s) + 1:] for n in sub]
        print(f"  {s}: {len(qc_bc[s])} cells")

    # ---------- Phase 1: 逐样本落盘 tmp ----------
    samples = sorted(glob.glob(os.path.join(RAW_DIR, "*_matrix.mtx.gz")))
    if not samples:
        sys.exit("未找到 GSE252772 MTX 文件")
    tmp_files = []
    for mtx in samples:
        base = re.sub(r"_(barcodes|features|matrix)\.(tsv|mtx)\.gz$", "", mtx)
        label = os.path.basename(base).split("-", 1)[1]
        tmp = os.path.join(TMP_DIR, f"{label}.h5ad")
        if os.path.exists(tmp):
            print(f"{label}: tmp 已存在，跳过 mmread")
            tmp_files.append(tmp)
            continue
        if not gzip_ok(mtx):
            print(f"SKIP {label}: 损坏")
            continue
        a = load_one(mtx, label, sorted(qc_bc[label]))
        a.write_h5ad(tmp)
        del a
        print(f"{label}: tmp 已存")
        tmp_files.append(tmp)

    # ---------- Phase 2: 流式扫描 → 峰并集 + 检出率 ----------
    obs_parts, colmaps = [], []
    var_names_all, dets = [], []
    nnz_upper = 0
    for tmp in tmp_files:
        a = ad.read_h5ad(tmp)
        vn = a.var_names.astype(str).to_numpy()
        n0 = len(vn)
        okname = np.array([re.fullmatch(r"chr[\w]+:\d+-\d+$", v) is not None
                           for v in vn])
        if not okname.all():
            print(f"  {os.path.basename(tmp)}: 剔除 {n0 - okname.sum()} 个异常峰名")
            a = a[:, okname].copy()
            vn = vn[okname]
        assert len(set(vn)) == len(vn), f"{tmp} 存在重复峰名"
        var_names_all.append(vn)
        dets.append(np.bincount(a.X.indices, minlength=len(vn)))
        obs_parts.append(a.obs)
        nnz_upper += int(a.X.nnz)
        del a
        print(f"  scan {os.path.basename(tmp)}: {len(vn)} peaks")

    union = np.array(sorted(set().union(*[set(v) for v in var_names_all])))
    n_cells = len(pd.concat(obs_parts))
    print(f"峰并集: {len(union)}, 总细胞: {n_cells}, nnz 上界 {nnz_upper}")

    uidx = pd.Index(union)
    det_union = np.zeros(len(union), dtype=np.int64)
    for vn, det in zip(var_names_all, dets):
        cm = uidx.get_indexer(vn)
        assert (cm >= 0).all()
        det_union += np.bincount(cm, weights=det, minlength=len(union)).astype(np.int64)
        colmaps.append(cm)
    keep = det_union >= 0.01 * n_cells
    n_pk = int(keep.sum())
    print(f"1% 检出过滤: {len(union)} -> {n_pk} 峰")

    # ---------- Phase 3: 预分配全局 CSR + 逐样本散布 ----------
    rank = np.full(len(union), -1, dtype=np.int64)
    rank[np.where(keep)[0]] = np.arange(n_pk)
    data = np.empty(nnz_upper, dtype=np.float32)
    indices = np.empty(nnz_upper, dtype=np.int32)
    indptr = np.zeros(n_cells + 1, dtype=np.int64)
    off, r0 = 0, 0
    for tmp, cm in zip(tmp_files, colmaps):
        a = ad.read_h5ad(tmp)
        X = a.X.tocsr()
        order = np.argsort(cm, kind="stable")
        cm_s = cm[order]
        Xs = X.tocsc()[:, order].tocsr()      # 列按全局位置升序
        nrow = Xs.shape[0]
        gcol = rank[cm_s[Xs.indices]]          # 每个 nnz 的全局列
        sel = gcol >= 0                        # 1% 过滤剔除
        nnz_kept = int(sel.sum())
        data[off:off + nnz_kept] = Xs.data[sel]
        indices[off:off + nnz_kept] = gcol[sel].astype(np.int32)
        kept_pos = np.where(sel)[0]
        row_of = np.searchsorted(Xs.indptr, kept_pos, side="right") - 1
        cnt = np.bincount(row_of, minlength=nrow)
        indptr[r0:r0 + nrow + 1] = off + np.concatenate(
            ([0], np.cumsum(cnt).astype(np.int64)))
        off += nnz_kept
        r0 += nrow
        print(f"  merge {os.path.basename(tmp)}: rows {nrow}, kept nnz {nnz_kept}")
        del a, X, Xs, gcol, sel, kept_pos, row_of, cnt

    data = data[:off]
    indices = indices[:off]
    indptr[-1] = off
    Xm = sp.csr_matrix((data, indices, indptr), shape=(n_cells, n_pk))
    print(f"合并矩阵: {Xm.shape}, nnz {Xm.nnz} ({Xm.nnz * 8 / 1e9:.2f} GB)")

    # ---------- obs / var ----------
    obs = pd.concat(obs_parts)             # 行序与散布顺序一致
    obs = qc.obs.loc[obs.index].copy()
    union_kept = union[keep]
    chrom = np.array([n.split(":")[0] for n in union_kept])
    start = np.array([int(n.split(":")[1].split("-")[0]) for n in union_kept],
                     dtype=np.int64)
    end = np.array([int(n.split(":")[1].split("-")[1]) for n in union_kept],
                   dtype=np.int64)
    var = pd.DataFrame({"chrom": chrom, "start": start, "end": end},
                       index=union_kept)
    adata = ad.AnnData(X=Xm, obs=obs, var=var)
    adata.write_h5ad(OUT)
    print(f"完成: {adata.shape} -> {OUT}")
    print(adata.obs.groupby("stage", observed=True).size())


if __name__ == "__main__":
    main()
