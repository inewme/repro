# -*- coding: utf-8 -*-
"""44 脚本 bug 链修正（post-hoc，task52 执行记录）：位置错位 spearmanr 伪影。

受污染结果 2：expr_vs_promoterBeta_*（基因级表达 × 启动子 β 跨样本耦合，
44 脚本按位置 spearmanr(expr.loc[g], pb)，expr 列序 M1..M18 ≠ β 文件行序
M14 开头乱序）。此处按索引对齐重算（正确口径）。
"""
import gzip
import warnings

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
BETA = rf"{DIR}\data\raw\GSE295416_beta.txt.gz"
GPL = rf"{DIR}\data\raw\GPL32543_full.txt"
RNA = rf"{DIR}\data\raw\GSE295587_rna.csv.gz"
TSS_DIST = 2000
YOUNG = ["M1", "M2", "M3", "M4", "M10", "M11", "M12", "M13"]
OLD = ["M5", "M6", "M7", "M8", "M9", "M14", "M15", "M16", "M17", "M18"]


def parse_gpl():
    rows = []
    in_table = False
    with open(GPL, encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not in_table:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            if p[0] == "ID":
                continue
            try:
                rows.append((p[0], p[2], int(p[18]), p[4],
                             int(p[5]) if p[5] not in ("", "NA") else -1))
            except (ValueError, IndexError):
                continue
    df = pd.DataFrame(rows, columns=["cpg", "sym", "dist_tss", "chr", "start"])
    print(f"GPL: {df.shape[0]} CpGs")
    return df


def main():
    beta = pd.read_csv(BETA, index_col=0)
    ann = parse_gpl().drop_duplicates("cpg").set_index("cpg")
    common = [c for c in beta.columns if c in ann.index]
    beta = beta[common]
    ann = ann.loc[common]
    print(f"beta {beta.shape} annotated")

    rna = pd.read_csv(RNA, index_col=0).set_index("gene_short_name")
    expr = rna[[c for c in rna.columns
                if c in [f"M{i}" for i in range(1, 19)]]].astype(float)
    expr = expr.groupby(level=0).mean()
    print(f"RNA {expr.shape} col order: {list(expr.columns)[:5]}...")
    print(f"beta row order: {list(beta.index)[:5]}...")

    sig = pd.read_csv(rf"{RES}\maca_tissue_aging_signatures.csv")
    sig_liv = sig[sig["organ"] == "liver"]
    up_genes = set(sig_liv[sig_liv["direction"] == "up"]["gene"])
    dn_genes = set(sig_liv[sig_liv["direction"] == "down"]["gene"])

    prom = ann[ann["dist_tss"].abs() <= TSS_DIST]
    dmp_prom_syms = set(prom["sym"])
    common_genes = [g for g in sorted(dmp_prom_syms) if g in expr.index]
    print(f"paired genes: {len(common_genes)}")

    rhos = []
    sets = {"sig_up": [], "sig_dn": [], "other": []}
    prom_by_gene = {g: prom.index[prom["sym"] == g] for g in common_genes}
    for g in common_genes:
        cpgs = [c for c in prom_by_gene[g] if c in beta.columns]
        if not cpgs:
            continue
        pb = beta[cpgs].mean(axis=1)                      # beta 行序
        pb = pb.reindex(expr.columns)                     # ★ 按索引对齐
        r, p = stats.spearmanr(expr.loc[g], pb)
        if np.isnan(r):
            continue
        rhos.append(r)
        key = ("sig_up" if g in up_genes else
               "sig_dn" if g in dn_genes else "other")
        sets[key].append(r)
    rhos = np.array(rhos)
    w, pw = stats.wilcoxon(rhos)
    print(f"\n★ corrected expr×promoter coupling (aligned): n={len(rhos)} "
          f"median rho={np.median(rhos):.4f} "
          f"neg_frac={(rhos < 0).mean():.2f} wilcoxon p={pw:.3g}")
    for tag, rs in sets.items():
        if len(rs) >= 5:
            rs = np.array(rs)
            w2, p2 = stats.wilcoxon(rs)
            print(f"  {tag}: n={len(rs)} median rho={np.median(rs):.4f} "
                  f"neg_frac={(rs < 0).mean():.2f} p={p2:.3g}")

    pd.DataFrame({
        "set": ["all"] + [t for t, v in sets.items() if len(v) >= 5],
        "n_genes": [len(rhos)] + [len(v) for v in sets.values() if len(v) >= 5],
        "median_rho": [float(np.median(rhos))]
        + [float(np.median(v)) for v in sets.values() if len(v) >= 5],
        "frac_negative": [float((rhos < 0).mean())]
        + [float((np.array(v) < 0).mean()) for v in sets.values() if len(v) >= 5],
        "wilcoxon_p": [float(pw)]
        + [float(stats.wilcoxon(np.array(v))[1]) for v in sets.values()
           if len(v) >= 5],
    }).to_csv(rf"{RES}\methylation_pairing_coupling_corrected.csv", index=False)
    print("saved: methylation_pairing_coupling_corrected.csv")


if __name__ == "__main__":
    main()
