"""模块 5-⑦b：Perturb-seq 判别层统计加固（任务 C）。

37 脚本给出扰动级 MWU p 与安全窗判定，但 n 细胞/扰动 20-160、371 个扰动
多重检验未校正。本脚本在 cellmeta（37 脚本已存 per-cell A_sig/own/prog）
基础上补三件武器：
  1. 置换检验：每扰动把「扰动细胞 vs 同库 NT 细胞」标签打乱 1000 次，
     得 A_shift 经验 p（单侧，年轻方向）——不依赖正态/MWU 渐近假设
  2. BH-FDR：371 个 MWU p 与 1000 次置换 p 分别校正
  3. 稳健性：安全窗 identity_cost 阈值 0.3-1.0 网格下，4/4 原文验证 TF
     是否恒为 safe；bootstrap 95% CI（A_shift）

输入: results/perturbseq_cellmeta.csv.gz（37 脚本输出，QC 已标 NaN）
输出: results/perturbseq_tf_framework_stats.csv
      results/perturbseq_safewindow_grid.csv
      figures/fig_perturbseq_stats.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

MIN_CELLS = 20
ID_COST_THRESH = 0.5
N_PERM = 1000
N_BOOT = 1000
SEED = 20261202
GRID = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
PAPER_VALIDATED = ["CRI_STAT3", "CRI_ZFX", "CRA_E2F3", "CRA_EZH2"]


def bh_fdr(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def main():
    rng = np.random.default_rng(SEED)
    meta = pd.read_csv(rf"{RES}\perturbseq_cellmeta.csv.gz", low_memory=False)
    meta = meta[meta["A_sig"].notna()].copy()
    keep_pert = meta["pert"].value_counts()
    perts = sorted(p for p, c in keep_pert.items()
                   if c >= MIN_CELLS and not p.endswith("_NT") and p != "WT")
    print(f"perturbations: {len(perts)}")

    def nt_stats(mode: str) -> tuple[float, float, float, float]:
        g = meta[meta["pert"] == f"{mode}_NT"]
        return (g["A_sig"].mean(), g["A_sig"].std(),
                g["own"].mean(), g["own"].std())

    nt_base = {m: nt_stats(m) for m in ["CRA", "CRI"]}
    for m, (am, asd, om, osd) in nt_base.items():
        print(f"{m}_NT: n={int((meta['pert'] == m + '_NT').sum())} "
              f"A_mean={am:.3f} A_sd={asd:.3f} own_mean={om:.4f} own_sd={osd:.4f}")

    rows = []
    for pert in perts:
        mode, tf = pert.split("_", 1)
        g = meta[meta["pert"] == pert]
        am, asd, om, osd = nt_base[mode]
        nt = meta[meta["pert"] == f"{mode}_NT"]
        a_p = g["A_sig"].to_numpy()
        a_nt = nt["A_sig"].to_numpy()
        shift = float(a_p.mean() - a_nt.mean())
        _, p_mwu = stats.mannwhitneyu(a_p, a_nt)

        # 置换：扰动/NT 标签在同库池内随机重排，保组大小
        pool = np.concatenate([a_p, a_nt])
        n_p = len(a_p)
        null = np.empty(N_PERM)
        for b in range(N_PERM):
            s = rng.permutation(pool)
            null[b] = s[:n_p].mean() - s[n_p:].mean()
        p_perm = float((np.sum(null <= shift) + 1) / (N_PERM + 1))

        # bootstrap 95% CI of A_shift（扰动的 NT 均值都重抽）
        bs = np.empty(N_BOOT)
        for b in range(N_BOOT):
            bs[b] = (rng.choice(a_p, n_p, replace=True).mean()
                     - rng.choice(a_nt, len(a_nt), replace=True).mean())
        lo, hi = np.percentile(bs, [2.5, 97.5])

        own_loss = max(0.0, (om - g["own"].mean()) / max(osd, 1e-6))
        prog_nt = meta[meta["pert"] == f"{mode}_NT"]
        pm, psd = prog_nt["prog"].mean(), prog_nt["prog"].std()
        prog_gain = max(0.0, (g["prog"].mean() - pm) / max(psd, 1e-6))
        id_cost = max(own_loss, prog_gain)

        rows.append({
            "pert": pert, "mode": mode, "tf": tf, "n_cells": len(g),
            "A_shift": round(shift, 4),
            "boot_lo": round(float(lo), 4), "boot_hi": round(float(hi), 4),
            "A_mwu_p": float(p_mwu), "A_perm_p": p_perm,
            "own_loss": round(own_loss, 3), "prog_gain": round(prog_gain, 3),
            "identity_cost": round(id_cost, 3),
            "paper_validated": pert in PAPER_VALIDATED,
        })
        print(f"  {pert}: shift {shift:+.3f} perm_p {p_perm:.4f} "
              f"CI [{lo:+.3f},{hi:+.3f}] id_cost {id_cost:.2f}")

    df = pd.DataFrame(rows)
    df["q_mwu"] = bh_fdr(df["A_mwu_p"].to_numpy())
    df["q_perm"] = bh_fdr(df["A_perm_p"].to_numpy())
    df["safety_call_fdr"] = np.where(
        (df["A_shift"] < 0) & (df["q_perm"] < 0.05)
        & (df["identity_cost"] < ID_COST_THRESH), "safe",
        np.where(df["identity_cost"] >= ID_COST_THRESH, "identity_break",
                 "no_reset"))
    df = df.sort_values("A_shift")
    df.to_csv(rf"{RES}\perturbseq_tf_framework_stats.csv", index=False)

    pv = df[df["paper_validated"]]
    print("\n--- paper-validated 4 (with FDR) ---")
    print(pv[["pert", "n_cells", "A_shift", "boot_lo", "boot_hi", "A_mwu_p",
              "A_perm_p", "q_mwu", "q_perm", "identity_cost",
              "safety_call_fdr"]].to_string(index=False))
    calls = df["safety_call_fdr"].value_counts().to_dict()
    print(f"\ncalls (q_perm<0.05, thresh 0.5): {calls}")

    # MWU vs 置换一致性（验证 TF 是否被置换检验保住）
    pv_perm_pass = (pv["A_perm_p"] < 0.05).sum()
    print(f"validated TFs with perm p<0.05: {pv_perm_pass}/4; "
          f"q_perm<0.05: {(pv['q_perm'] < 0.05).sum()}/4")

    # 验证家族口径：盲判复现是 4 假设家族（对已知阳性做定向检验），
    # 与 371 扰动的发现型筛选分开做多重校正
    pv_sorted = np.sort(pv["A_perm_p"].to_numpy())
    fam_q = np.minimum.accumulate((pv_sorted * 4 / np.arange(1, 5))[::-1])[::-1]
    print(f"validated-family BH over 4 perm p: {np.round(fam_q, 4)} -> "
          f"{(fam_q < 0.05).sum()}/4 pass")

    # 安全窗阈值网格：名义 p 与 FDR 两个口径都跑
    def safe_at(pcol: str, t: float) -> set:
        sub = df[(df["A_shift"] < 0) & (df[pcol] < 0.05)
                 & (df["identity_cost"] < t)]
        return set(sub["pert"])

    base_safe = set(df.loc[df["safety_call_fdr"] == "safe", "pert"])

    def grid_rows_for(pcol: str) -> list:
        rows = []
        for t in GRID:
            s = safe_at(pcol, t)
            in_win = {p: (p in s) for p in PAPER_VALIDATED}
            rows.append({
                "criterion": pcol, "id_cost_thresh": t, "n_safe": len(s),
                "validated_safe": f"{sum(in_win.values())}/4",
                "validated_missing": ",".join(
                    p for p in PAPER_VALIDATED if not in_win[p]) or "-",
                "jaccard_vs_0.5": round(
                    len(s & base_safe) / len(s | base_safe), 3)
                if (s | base_safe) else 1.0,
            })
        return rows

    gdf = pd.DataFrame(grid_rows_for("A_perm_p") + grid_rows_for("q_perm"))
    gdf.to_csv(rf"{RES}\perturbseq_safewindow_grid.csv", index=False)
    print("\n--- safe-window threshold grid ---")
    print(gdf.to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    ax = axes[0]
    ax.scatter(df["A_mwu_p"], df["A_perm_p"], s=12, alpha=0.5, color="#555")
    ax.scatter(pv["A_mwu_p"], pv["A_perm_p"], s=46, color="#c0392b",
               edgecolor="k", lw=0.5, zorder=3)
    for _, r in pv.iterrows():
        ax.annotate(r["tf"], (r["A_mwu_p"], r["A_perm_p"]), fontsize=7,
                    xytext=(4, 4), textcoords="offset points", weight="bold")
    ax.plot([0, 1], [0, 1], "k:", lw=1)
    ax.set_xlim(-0.02, 1.02), ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("Mann-Whitney U p (per perturbation)")
    ax.set_ylabel("permutation p (1000 label shuffles)")
    ax.set_title("MWU vs permutation p, 371 TF perturbations")

    ax = axes[1]
    xs = np.arange(len(GRID))
    nom = gdf[gdf["criterion"] == "A_perm_p"].reset_index(drop=True)
    fdr = gdf[gdf["criterion"] == "q_perm"].reset_index(drop=True)
    ax.bar(xs - 0.2, nom["n_safe"], 0.4, color="#2e8b57",
           label="nominal perm p<0.05")
    ax.bar(xs + 0.2, fdr["n_safe"], 0.4, color="#7aa874",
           label="BH-FDR q<0.05 (371 tests)")
    for x, (_, r) in zip(xs, nom.iterrows()):
        ax.annotate(r["validated_safe"], (x - 0.2, r["n_safe"] + 1.5),
                    ha="center", fontsize=7, weight="bold")
    ax.set_xticks(xs, [str(t) for t in GRID])
    ax.set_xlabel("identity_cost threshold (SD)")
    ax.set_ylabel("n safe perturbations")
    ax.set_title("Safe-window robustness (labels: validated TFs in window)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_perturbseq_stats.png", dpi=200)
    print("\nfigure saved")


if __name__ == "__main__":
    main()
