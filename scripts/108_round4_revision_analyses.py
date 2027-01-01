"""Round-4 revision checks requested by reviewer:
1) SVZ overshoot sensitivity: which safe-window types move beyond the young median,
   and the window count if overshoot is treated as unsafe.
2) Perturb-seq validated-TF ranking/AUROC and leave-4-out safe-window enrichment.
Outputs:
  results/m16_overshoot_sensitivity.csv
  results/m16_overshoot_summary.txt
  results/m16_perturb_validated_rank.csv
  results/m16_perturb_validated_rank.txt
"""
from __future__ import annotations

import os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact

RES = r"D:\code\bioinformatics\repro\results"

# ---- 1) SVZ overshoot ----
s = pd.read_csv(os.path.join(RES, "score_system_v1.csv")).dropna(subset=["shift_to_young"]).copy()
s["overshoot"] = s["reprog_median"] < s["young_median"]
s["window_if_overshoot_unsafe"] = s["safe_window"] & (~s["overshoot"])
cols = ["ct", "young_median", "old_median", "reprog_median", "shift_to_young",
        "identity_cost", "safe_window", "overshoot", "window_if_overshoot_unsafe"]
s[cols].to_csv(os.path.join(RES, "m16_overshoot_sensitivity.csv"), index=False)
lines = [
    f"safe_window (original): {int(s['safe_window'].sum())}/{len(s)}",
    f"overshoot among safe-window types: "
    + ", ".join(s.loc[s["safe_window"] & s["overshoot"], "ct"].astype(str)),
    f"window if overshoot treated as unsafe: "
    f"{int(s['window_if_overshoot_unsafe'].sum())}/{len(s)}",
    "all overshoot types: " + ", ".join(s.loc[s["overshoot"], "ct"].astype(str)),
    "",
    s[cols].to_string(index=False),
]
open(os.path.join(RES, "m16_overshoot_summary.txt"), "w", encoding="utf8").write("\n".join(lines))

# ---- 2) Perturb-seq validated TF ranking / AUROC / leave-4-out ----
pm = pd.read_csv(os.path.join(RES, "perturbseq_tf_framework_map.csv")).copy()
pm["is_val"] = pm["paper_validated"].astype(bool)
# score for "youngward safe": more negative A_shift = stronger youngward
pm["rank_youngward"] = pm["A_shift"].rank(method="min", ascending=True).astype(int)
n = len(pm)
val = pm[pm["is_val"]].sort_values("A_shift")
val_out = val[["pert", "tf", "mode", "A_shift", "identity_cost", "safety_call",
               "rank_youngward", "n_cells"]].copy()
val_out["rank_of"] = f"of {n}"
val_out.to_csv(os.path.join(RES, "m16_perturb_validated_rank.csv"), index=False)
# AUROC: validated vs rest using -A_shift (higher = more youngward)
score = -pm["A_shift"].to_numpy()
pos = pm["is_val"].to_numpy()
u = mannwhitneyu(score[pos], score[~pos], alternative="two-sided")
auc = u.statistic / (pos.sum() * (~pos).sum())
# safe-window enrichment (fixed calls): 4/4 validated vs 38/367 remaining
tab = [[4, 0], [38, 367 - 38]]
or_, p_fisher = fisher_exact(tab, alternative="greater")
lines2 = [
    f"n={n}; validated={int(pos.sum())}",
    val_out.to_string(index=False),
    f"AUROC (A_shift youngward score, validated vs rest) = {auc:.3f} (MWU two-sided p={u.pvalue:.4g})",
    f"leave-4-out: {int((~pos).sum())} remaining perturbations, "
    f"{int((pm['safety_call'].eq('safe') & ~pos).sum())} safe calls; "
    f"validated 4/4 safe; Fisher exact enrichment of safe calls in validated "
    f"vs remaining OR={or_:.2f}, one-sided p={p_fisher:.4g}",
]
open(os.path.join(RES, "m16_perturb_validated_rank.txt"), "w", encoding="utf8").write("\n".join(lines2))
print("\n".join(lines))
print("\n".join(lines2))
