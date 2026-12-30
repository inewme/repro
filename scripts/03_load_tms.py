"""加载 TMS 官方 processed h5ad（FACS brain / droplet kidney）→ 子集 h5ad。

TMS processed 对象 obs 关键列（动态探测）:
  cell_ontology_class / free_annotation（官方注释）、method（facs/droplet）、
  age（"1m"/"3m"... 或数字）、sex、tissue。
仅保留 brain/kidney 相关组织与 Marepro 关心的列，输出统一 schema：
  obs: sample(=cell_id), tissue, age(标准化 "1m"/"3m"...), age_months,
       cell_type(官方), method, dataset("TMS_facs"/"TMS_droplet")
输出: data/processed/TMS_brain.h5ad, data/processed/TMS_kidney.h5ad
"""
from __future__ import annotations

import re
import sys

import anndata as ad
import pandas as pd
import scipy.sparse as sp

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

FILES = [
    (r"D:\code\bioinformatics\repro\data\raw\TMS\Brain_NonMyeloid.h5ad",
     "brain", "TMS_facs"),
    (r"D:\code\bioinformatics\repro\data\raw\TMS\Brain_Myeloid.h5ad",
     "brain", "TMS_facs"),
    (r"D:\code\bioinformatics\repro\data\raw\TMS\Kidney.h5ad",
     "kidney", "TMS_droplet"),
]

OUT_MAP = {
    r"D:\code\bioinformatics\repro\data\raw\TMS\Brain_NonMyeloid.h5ad":
        r"D:\code\bioinformatics\repro\data\processed\TMS_brain_nonmyeloid.h5ad",
    r"D:\code\bioinformatics\repro\data\raw\TMS\Brain_Myeloid.h5ad":
        r"D:\code\bioinformatics\repro\data\processed\TMS_brain_myeloid.h5ad",
    r"D:\code\bioinformatics\repro\data\raw\TMS\Kidney.h5ad":
        r"D:\code\bioinformatics\repro\data\processed\TMS_kidney.h5ad",
}


def parse_age(v) -> tuple[str, float | None]:
    """TMS age 形如 '1m','3m','24m' 或数字。返回 (标准化标签, 月龄)。"""
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return "unknown", None
    s = str(v).strip().lower()
    m = re.match(r"^(\d+(?:\.\d+)?)\s*m$", s)
    if m:
        return f"{m.group(1)}m", float(m.group(1))
    try:
        n = float(s)
        return f"{n:g}m", n
    except ValueError:
        return "unknown", None


def load_one(path: str, tissue: str, dataset: str) -> ad.AnnData:
    a = ad.read_h5ad(path)
    print(f"{path}: {a.shape}, obs 列: {list(a.obs.columns)[:12]}")
    obs = pd.DataFrame(index=a.obs_names.astype(str))
    obs["tissue"] = tissue
    obs["dataset"] = dataset
    obs["method"] = dataset.split("_")[1] if "_" in dataset else dataset

    ct_col = next((c for c in ["cell_ontology_class", "cell_type",
                               "CellType"] if c in a.obs.columns), None)
    obs["cell_type"] = a.obs[ct_col].astype(str) if ct_col else "unknown"

    age_col = next((c for c in ["age", "Age"] if c in a.obs.columns), None)
    if age_col:
        parsed = [parse_age(v) for v in a.obs[age_col].astype(str)]
        obs["age"] = [p[0] for p in parsed]
        obs["age_months"] = [p[1] for p in parsed]
    else:
        obs["age"], obs["age_months"] = "unknown", None

    sex_col = next((c for c in ["sex", "Sex"] if c in a.obs.columns), None)
    if sex_col:
        obs["sex"] = a.obs[sex_col].astype(str)

    mid_col = next((c for c in ["mouse.id", "mouse_id"] if c in a.obs.columns),
                   None)
    if mid_col:
        obs["mouse_id"] = a.obs[mid_col].astype(str)

    # 精简矩阵：优先用 .raw 的原始 counts（scVI 训练需要），否则用 X
    if a.raw is not None:
        X = a.raw.X
        var = pd.DataFrame(index=a.raw.var_names.astype(str))
        var["gene_name"] = var.index
        print(f"  使用 raw counts 层: {X.shape}")
    else:
        X = a.X if not hasattr(a.X, "toarray") else sp.csr_matrix(a.X)
        var = pd.DataFrame(index=a.var_names.astype(str))
        var["gene_name"] = var.index
    out = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)
    out.obs_names_make_unique()
    out.var_names_make_unique()
    return out


def main():
    for path, tissue, dataset in FILES:
        a = load_one(path, tissue, dataset)
        out = OUT_MAP[path]
        a.write_h5ad(out)
        print(f"写出 {out}: {a.shape}")
        print(a.obs["age"].value_counts())


if __name__ == "__main__":
    main()
