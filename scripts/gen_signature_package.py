# -*- coding: utf-8 -*-
"""生成 panorgan core 签名工具化数据集包（Kaggle dataset 上传用）。

内容：core/shell 基因清单 CSV + 独立打分函数 + README（用法与
溯源）。许可证 CC0（清单）/MIT（代码）。
"""
import csv
import os
import shutil

DIR = r"D:\code\bioinformatics\repro"
PKG = os.path.join(DIR, "kaggle_dataset", "panorgan-core-signature")
os.makedirs(PKG, exist_ok=True)

# ---- 1. 基因清单（canonical：results/panorgan_core_shell.csv）----
shutil.copy(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
            os.path.join(PKG, "panorgan_core_shell.csv"))

# ---- 2. 独立打分脚本 ----
SCORER = '''# -*- coding: utf-8 -*-
"""panorgan bulk core A 轴打分（独立实现，无框架依赖）。

输入：X (基因 x 样本 numpy float)，symbols (长度=基因数 list[str])，
up_genes / dn_genes（本数据集 gene list，直接传入）。
口径（与论文一致）：log1p(TPM 或 CPM) -> 矩阵内逐基因 z ->
A_sig = mean(z_up) - mean(z_dn)。A_sig 高 = 年老。
"""
import numpy as np


def score_a_axis(X, symbols, up_genes, dn_genes):
    symbols = np.array([str(s).upper() for s in symbols])
    iu = np.array([i for i, s in enumerate(symbols) if s in up_genes])
    idn = np.array([i for i, s in enumerate(symbols) if s in dn_genes])
    lib = X.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(X / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (L - mu) / sd
    return Z[iu].mean(axis=0) - Z[idn].mean(axis=0), len(iu), len(idn)
'''
with open(os.path.join(PKG, "score_a_axis.py"), "w",
          encoding="utf-8") as f:
    f.write(SCORER)

# ---- 3. README ----
n_core = {"up": 0, "dn": 0}
with open(os.path.join(PKG, "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            n_core[row["direction"]] += 1

README = f"""# panorgan bulk core signature (A-axis aging score)

Gene list + standalone scorer for the pan-organ aging axis (A-axis)
described in "SNC framework" (single-cell separable development/
maturation vs aging axes; see paper_core_numbers.md in the
accompanying repository).

## Contents

- `panorgan_core_shell.csv` — canonical gene list.
  Columns: gene (mouse symbol; uppercase to human ortholog),
  direction (up = increases with age / A_sig positive;
  dn = decreases with age), status (core / shell).
  Core: up {n_core['up']} / dn {n_core['dn']} ({n_core['up']+n_core['dn']} genes).
- `score_a_axis.py` — dependency-free scorer.

## Usage

```python
import numpy as np
from score_a_axis import score_a_axis

# X: genes x samples expression (raw counts or TPM), symbols: gene ids
a_sig, n_up, n_dn = score_a_axis(X, symbols, up_genes, dn_genes)
# correlate a_sig with chronological age (Spearman)
```

Scoring convention: log1p(TPM or CPM) -> gene-wise z within matrix ->
A_sig = mean(z_up) - mean(z_dn). Higher A_sig = older. Normalization
is within-matrix (per dataset), so cross-dataset comparison uses
rank/ordinal correlations, not raw z values.

## Provenance

Derived from mouse bulk aging multi-tissue data (13-month model),
pan-organ; validated prospectively in human (GTEx V8, 46 tissue
units, positive drift in 26/46), macaque (26/32 tissues), calorie
restriction (no reset), human partial reprogramming (no reset,
iPSC no reset). Benchmarked against SenMayo/SASP (weak overlap,
68% unique genes). Full frozen-criteria chain: see repository
results/preregistered_*.md and Kaggle kernel series task41-task49.

## License

- Gene list (CSV): CC0-1.0
- Code (score_a_axis.py): MIT
"""
with open(os.path.join(PKG, "README.md"), "w", encoding="utf-8") as f:
    f.write(README)

# ---- 4. 数据集元数据 ----
meta = {
    "title": "Panorgan Bulk Core Signature (A-Axis Aging Score)",
    "id": "williamhlq/panorgan-core-signature",
    "licenses": [{"name": "CC0-1.0"}],
}
import json
with open(os.path.join(PKG, "dataset-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("dataset package ready:", PKG)
print("core:", n_core)
