"""仅重生成 Supplementary Table 1（results/robustness_summary.csv），不跑 47 的 ED 画图段。

ED 图拼装已由 scripts/75_ed_restructure.py 接管；此处仅导入
scripts/47_extended_data.py 的 ROBUSTNESS 定义并写表，
随后同步到 submission_NatureAging/SupplementaryTable1_robustness_summary.csv。
"""
from __future__ import annotations

import importlib.util
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

spec = importlib.util.spec_from_file_location(
    "ed47", os.path.join(HERE, "47_extended_data.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

import pandas as pd

df = pd.DataFrame(mod.ROBUSTNESS, columns=[
    "conclusion", "dataset", "n", "test", "effect_size",
    "uncertainty_permutation_ci", "sensitivity_notes", "source_csv"])

out = os.path.join(ROOT, "results", "robustness_summary.csv")
df.to_csv(out, index=False)
print("saved", out, df.shape)

dst = os.path.join(ROOT, "submission_NatureAging",
                   "SupplementaryTable1_robustness_summary.csv")
os.makedirs(os.path.dirname(dst), exist_ok=True)
shutil.copyfile(out, dst)
print("copied", dst)
