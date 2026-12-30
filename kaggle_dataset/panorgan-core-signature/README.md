# panorgan bulk core signature (A-axis aging score)

Gene list + standalone scorer for the pan-organ aging axis (A-axis)
described in "SNC framework" (single-cell separable development/
maturation vs aging axes; see paper_core_numbers.md in the
accompanying repository).

## Contents

- `panorgan_core_shell.csv` — canonical gene list.
  Columns: gene (mouse symbol; uppercase to human ortholog),
  direction (up = increases with age / A_sig positive;
  dn = decreases with age), status (core / shell).
  Core: up 363 / dn 227 (590 genes).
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
