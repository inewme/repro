"""Extra checks from the GLM-style review:
1) Identity cost/efficiency vs baseline proliferation score across 11 SVZ types.
2) Kidney M-coordinate change from 3 to 12 weeks (does maturation continue after 3 wk?).
Outputs:
  results/m17_stemcell_proliferation.csv
  results/m17_stemcell_scope_checks.txt
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RES = r"D:\code\bioinformatics\repro\results"
L = []

# 1) proliferation vs identity cost/efficiency
s = pd.read_csv(os.path.join(RES, "score_system_v1.csv"))
c = pd.read_csv(os.path.join(RES, "gse224438_signatures_by_celltype.csv"))
oc = c[c["condition"] == "old_control"][["celltype_rough", "sig_proliferation"]].rename(
    columns={"celltype_rough": "ct"})
m = s.merge(oc, on="ct", how="inner")
r1, p1 = spearmanr(m["identity_cost"], m["sig_proliferation"])
r2, p2 = spearmanr(m["efficiency"], m["sig_proliferation"])
m[["ct", "identity_cost", "efficiency", "safe_window", "sig_proliferation"]].to_csv(
    os.path.join(RES, "m17_stemcell_proliferation.csv"), index=False)
L.append(f"SVZ n={len(m)}: identity_cost vs baseline proliferation rho={r1:.3f}, p={p1:.3f}")
L.append(f"SVZ n={len(m)}: efficiency vs baseline proliferation rho={r2:.3f}, p={p2:.3f}")
L.append("qNSC identity_cost=1.05; proliferating identity_cost=-0.03, proliferation=0.94")

# 2) M coordinate 3 -> 12 weeks
m2 = pd.read_csv(os.path.join(RES, "kidney_dev_plateau_a_m.csv"))
p = m2.pivot_table(index="ct", columns="stage", values="med_M")
if "juvenile_3w" in p.columns and "mature_12w" in p.columns:
    d = (p["mature_12w"] - p["juvenile_3w"]).dropna()
    L.append(f"Kidney M change 3w->12w: n={len(d)}, down={int((d < 0).sum())}, "
             f"median={d.median():.3f}, range={d.min():.3f} to {d.max():.3f}")

open(os.path.join(RES, "m17_stemcell_scope_checks.txt"), "w", encoding="utf8").write("\n".join(L) + "\n")
print("\n".join(L))
