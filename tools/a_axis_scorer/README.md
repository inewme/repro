# A-axis scorer — pan-organ aging-axis signature

Standalone, dependency-light tool for scoring bulk expression samples against the
pan-organ aging axis (A axis) of the two-axis maturation/aging framework.
A higher score means an older / more aged-drifting sample.

## Contents

| File | What |
|---|---|
| `panorgan_core_shell.csv` | Canonical signature: `gene`, `direction` (up/dn), `status` (core/shell/intermediate/other) |
| `score_a_axis.py` | Scorer: Python API (`score_a_axis`) + CLI |
| `example_input.csv` | Small example matrix (20 core genes × 4 samples) |
| `example_scores.csv` | Expected output for the example |
| `test_score_a_axis.py` | Regression test (`python test_score_a_axis.py`) |

## Quick start

```bash
python score_a_axis.py --input example_input.csv --output scores.csv
# -> sample,a_score,n_up,n_dn
```

Input: CSV with a header row and a first column of gene symbols, genes × samples
(raw counts or TPM/CPM). If your matrix is samples × genes, add `--samples-in-rows`.

```python
import numpy as np
from score_a_axis import load_signature, score_a_axis

up, dn = load_signature("panorgan_core_shell.csv")          # core by default
scores, n_up, n_dn = score_a_axis(X, symbols, up, dn)       # X: genes x samples
```

## Scoring convention (identical to the manuscript)

1. `CPM = X / library_size * 1e6`; `L = log1p(CPM)`
2. gene-wise z-score across samples (`ddof=0`)
3. `A_sig = mean(z_up) - mean(z_dn)`; **higher = older**

Normalization is within-matrix (per dataset), so cross-dataset comparisons should
use rank/ordinal correlations rather than raw score values.

## Provenance

Derived from the mouse multi-tissue aging bulk data (pan-organ 13-month model),
validated prospectively in human (GTEx V8) and macaque bulk tissues, and
benchmarked against SenMayo/SASP (68% unique genes). Full frozen-criteria chain
and per-figure outputs are in the accompanying analysis repository.

## Licence

Gene list: CC0. Code: MIT.
