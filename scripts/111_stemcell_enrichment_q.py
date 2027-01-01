"""BH correction for the pan-organ pathway enrichment table cited in Discussion.

Reads the frozen hypergeometric table (results/panorgan_pathway_enrichment.csv,
280 set x pathway tests) and computes Benjamini-Hochberg q values across all
280 tests. Outputs:
  results/m18_stemcell_enrichment_q.csv
  results/m18_stemcell_enrichment_q.txt
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

RES = r"D:\code\bioinformatics\repro\results"

df = pd.read_csv(os.path.join(RES, "panorgan_pathway_enrichment.csv"))
p = df["hypergeom_p"].to_numpy(float)
order = np.argsort(p)
n = len(p)
q = np.empty(n)
prev = 1.0
for rank in range(n, 0, -1):
    idx = order[rank - 1]
    prev = min(prev, p[idx] * n / rank)
    q[idx] = prev
df["bh_q_all"] = q
df.to_csv(os.path.join(RES, "m18_stemcell_enrichment_q.csv"), index=False)

lines = [f"BH across all {n} set-pathway tests"]
for _, r in df[(df["set"] == "core_up") & df["reference"].isin(["mhc2_ap", "complement"])].iterrows():
    lines.append(
        f"core_up {r['reference']}: {int(r['overlap'])}/{int(r['n_ref_in_bg'])}, "
        f"p={r['hypergeom_p']:.3g}, q={r['bh_q_all']:.3g}")
txt = "\n".join(lines)
open(os.path.join(RES, "m18_stemcell_enrichment_q.txt"), "w", encoding="utf8").write(txt + "\n")
print(txt)
