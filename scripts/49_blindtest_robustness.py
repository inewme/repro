"""盲测稳健性扫描（事后分析，非预注册内容——诚实标注）。

验证盲测阴性结论不依赖冻结参数的具体取值：对 QC（mt 上限、基因数上下限）
与签名宽度（top-K）做变体扫描。base 变体 = 冻结参数，必须与
results/blindtest_wholebody_v1.csv 逐字一致（同 rng 种子 0）。

输出: results/blindtest_robustness.csv
"""
from __future__ import annotations

import gc
import importlib.util

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location(
    "bt48", r"D:\code\bioinformatics\repro\scripts\48_blindtest_wholebody.py")
bt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bt)

DIR = bt.DIR

# (variant, mt_max, gene_min, gene_max, sig_top)
VARIANTS = [
    ("base_frozen",  15, 200, 6000, 200),
    ("mt_le_10",     10, 200, 6000, 200),
    ("mt_le_20",     20, 200, 6000, 200),
    ("gene_ge_100",  15, 100, 6000, 200),
    ("gene_le_8000", 15, 200, 8000, 200),
    ("sig_top100",   15, 200, 6000, 100),
    ("sig_top300",   15, 200, 6000, 300),
    ("sig_top500",   15, 200, 6000, 500),
]


def summarize(variant: str, df: pd.DataFrame) -> list[dict]:
    out = []
    for cohort, g in df.groupby("cohort"):
        g = g[g["reprog_vs_old_p"].notna()]
        youngward_p05 = int(((g["reprog_vs_old_p"] < 0.05)
                             & (g["med_reprog"] < g["med_old"])).sum())
        mic = g[g["ct"] == "Microglia"]
        idcol = g["identity_cost"].dropna()
        out.append({
            "variant": variant, "cohort": cohort,
            "n_types_assessed": len(g),
            "n_MWU_p05_youngward": youngward_p05,
            "microglia_mwu_p": (float(mic["reprog_vs_old_p"].iloc[0])
                                if len(mic) else np.nan),
            "microglia_perm_p_youngward": (float(mic["perm_p_youngward"].iloc[0])
                                           if len(mic) else np.nan),
            "n_identity_lt_0.5": int((idcol < 0.5).sum()),
            "n_identity_total": len(idcol),
            "n_safe_window": int(g["safe_window"].fillna(False).sum()),
            "max_meddiff_abs": float(
                (g["med_reprog"] - g["med_old"]).abs().max()),
        })
    return out


def main():
    sig = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)
    s = sig.iloc[:, 0]

    rows = []
    for variant, mt_max, gene_min, gene_max, n_top in VARIANTS:
        sig_up = list(s.sort_values(ascending=False).head(n_top).index)
        sig_dn = list(s.sort_values().head(n_top).index)
        dfs = []
        for cohort in ("cohort1", "cohort2"):
            rng = np.random.default_rng(0)  # 每变体独立种子，base 与冻结一致
            dfs.append(bt.run_cohort(cohort, sig_up, sig_dn, mt_max=mt_max,
                                     gene_min=gene_min, gene_max=gene_max,
                                     rng=rng))
            gc.collect()
        df = pd.concat(dfs, ignore_index=True)
        rows.extend(summarize(variant, df))
        print(f"[{variant}] done: "
              f"{[r['n_MWU_p05_youngward'] for r in rows[-2:]]} "
              f"youngward p<0.05 (c1, c2)")
        gc.collect()

    out = rf"{DIR}\results\blindtest_robustness.csv"
    res = pd.DataFrame(rows)
    res.to_csv(out, index=False)
    print(res.to_string(index=False))
    print(f"已存 {out}")


if __name__ == "__main__":
    main()
