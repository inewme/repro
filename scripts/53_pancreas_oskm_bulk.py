"""任务①：老年胰腺瞬时 OSKM 激活的 A 轴复位 bulk 检验（53 脚本）。

预注册：results/preregistered_gse155740_pancreas_oskm.md（2026-12-04 冻结，
触碰结局数据之前）。方法/口径/终点以预注册为准。

数据：data/raw/GSE155740/GSE155740_Estimated_RPKM_matrix.txt.gz
  （casper RPKM，行 = Entrez ID，13 样本；young 13w n=4 / old 55w n=5 /
   old+OSKM 58w n=4）
映射：data/raw/GSE155740/biomart_mouse_entrez_to_symbol.tsv
签名：results/a_axis_signature_v3.csv top500 up/dn（23 脚本 bulk 口径）

输出: results/gse155740_pancreas_oskm_v1.csv,
      figures/fig_gse155740_pancreas_oskm.png
"""
from __future__ import annotations

import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

DIR = r"D:\code\bioinformatics\repro"
MAT = rf"{DIR}\data\raw\GSE155740\GSE155740_Estimated_RPKM_matrix.txt.gz"
ENTREZ_MAP = rf"{DIR}\data\raw\GSE155740\biomart_mouse_entrez_to_symbol.tsv"
A_SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
OUT = rf"{DIR}\results\gse155740_pancreas_oskm_v1.csv"
FIG = rf"{DIR}\figures\fig_gse155740_pancreas_oskm.png"
N_TOP = 500          # 23 脚本 GSE167665 bulk 口径
N_PERM = 1000
RNG = np.random.default_rng(0)   # 冻结种子（48 脚本同源）

# 样本列名 → 条件（机械映射，冻结于预注册；来自 Sample_title 文本）
COND_MAP = {
    "JCX1025": "old_reprogrammed", "JCX1027": "old_reprogrammed",
    "JXC384": "old_reprogrammed", "JCX1011": "old_reprogrammed",
    "JCX1155": "young_control", "JCX1163": "young_control",
    "JCX1158": "young_control", "JCX1164": "young_control",
    "JCX1000": "old_control", "JCX1001": "old_control",
    "JCX1002": "old_control", "JCX1051": "old_control",
    "JCX1003": "old_control",
}
CONDS = ["young_control", "old_control", "old_reprogrammed"]


def load_matrix() -> pd.DataFrame:
    """Entrez × 样本 → symbol × 样本（同 symbol 多 Entrez 取均值）。"""
    with gzip.open(MAT, "rt") as f:
        df = pd.read_csv(f, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    print(f"原始矩阵: {df.shape}")
    m = pd.read_csv(ENTREZ_MAP, sep="\t", header=None,
                    names=["entrez", "symbol"], dtype=str)
    m["entrez"] = m["entrez"].str.strip()
    m = m.drop_duplicates(subset="entrez", keep="first")   # 冲突取首个
    m = dict(zip(m["entrez"], m["symbol"]))
    df.index = [m.get(i) for i in df.index]
    df = df[df.index.notna()]
    df = df.groupby(level=0).mean()
    print(f"symbol 映射后: {df.shape}")
    return df


def main():
    expr = load_matrix()

    # 尺度判定（预注册机械规则）
    lo, hi = float(expr.to_numpy().min()), float(expr.to_numpy().max())
    is_log = hi <= 100.0
    print(f"尺度: min={lo:.3f}, max={hi:.3f} → "
          f"{'已 log 尺度，直接使用' if is_log else '线性 RPKM → log2(x+1)'}")
    if not is_log:
        expr = np.log2(expr + 1.0)

    # 每基因跨 13 样本 z 标准化 → A_score（预注册口径）
    Z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1) + 1e-12,
                                                axis=0)
    sig = pd.read_csv(A_SIG, index_col=0)["rho_resid_age"]
    up = list(sig.sort_values(ascending=False).head(N_TOP).index)
    dn = list(sig.sort_values().head(N_TOP).index)
    gset = set(Z.index)
    up_hit = [g for g in up if g in gset]
    dn_hit = [g for g in dn if g in gset]
    print(f"签名命中: up {len(up_hit)}/{len(up)}, dn {len(dn_hit)}/{len(dn)}")
    a_score = (Z.loc[up_hit].mean(axis=0) - Z.loc[dn_hit].mean(axis=0))

    cond = pd.Series({c: COND_MAP.get(str(c).strip(), None) for c in a_score.index})
    df = pd.DataFrame({"sample": a_score.index,
                       "cond": cond.reindex(a_score.index).values,
                       "A_score": a_score.to_numpy()})
    miss = df["cond"].isna().sum()
    if miss:
        raise SystemExit(f"条件映射缺失 {miss} 个样本，人工核查 COND_MAP")
    print(df.to_string(index=False))

    yc = df.loc[df["cond"] == "young_control", "A_score"].to_numpy()
    oc = df.loc[df["cond"] == "old_control", "A_score"].to_numpy()
    rp = df.loc[df["cond"] == "old_reprogrammed", "A_score"].to_numpy()

    # 门：young vs old 阳性对照
    gate_diff = float(np.median(oc) - np.median(yc))
    u_gate, p_gate = mannwhitneyu(oc, yc, alternative="two-sided")
    gate_pass = gate_diff > 0
    print(f"门（old>young）: median oc-yc = {gate_diff:.3f}, "
          f"MWU p={p_gate:.3f} → {'通过' if gate_pass else '失败'}")

    # 主终点：rp vs oc
    shift = float((np.median(rp) - np.median(oc))
                  / (np.median(yc) - np.median(oc) + 1e-12))
    u, p_mwu = mannwhitneyu(rp, oc, alternative="two-sided")
    obs_stat = np.median(oc) - np.median(rp)     # 年轻复位方向
    pool = np.concatenate([rp, oc])
    n_rp = len(rp)
    cnt = 0
    for _ in range(N_PERM):
        idx = RNG.permutation(len(pool))
        if (np.median(pool[idx[n_rp:]]) - np.median(pool[idx[:n_rp]])
                ) >= obs_stat:
            cnt += 1
    p_perm = (cnt + 1) / (N_PERM + 1)
    print(f"主终点: shift_to_young={shift:.3f}, MWU p={p_mwu:.3g}, "
          f"置换 p(年轻复位)={p_perm:.4f}")

    rows = [
        {"endpoint": "gate_old_vs_young", "n_rp": None, "n_oc": len(oc),
         "n_yc": len(yc), "median_young": round(float(np.median(yc)), 3),
         "median_old": round(float(np.median(oc)), 3),
         "median_reprog": None, "shift_to_young": None,
         "mwu_p": round(float(p_gate), 4), "perm_p_youngward": None,
         "gate_pass": bool(gate_pass)},
        {"endpoint": "reprog_vs_old", "n_rp": len(rp), "n_oc": len(oc),
         "n_yc": len(yc), "median_young": round(float(np.median(yc)), 3),
         "median_old": round(float(np.median(oc)), 3),
         "median_reprog": round(float(np.median(rp)), 3),
         "shift_to_young": round(shift, 3),
         "mwu_p": round(float(p_mwu), 4),
         "perm_p_youngward": round(float(p_perm), 4),
         "gate_pass": bool(gate_pass)},
    ]
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)

    # 图：每样本 A_score 按条件排布 + 中位线
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    colors = {"young_control": "#55a868", "old_control": "#c44e52",
              "old_reprogrammed": "#4c72b0"}
    for i, c in enumerate(CONDS):
        vals = df.loc[df["cond"] == c, "A_score"].to_numpy()
        ax.scatter(np.full(len(vals), i) + RNG.uniform(-0.06, 0.06, len(vals)),
                   vals, s=32, color=colors[c], alpha=0.85, zorder=3)
        ax.hlines(np.median(vals), i - 0.22, i + 0.22, color="k", lw=1.6,
                  zorder=4)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["young\n(13w, n=4)", "old\n(55w, n=5)",
                        "old+OSKM\n(58w, n=4)"])
    ax.set_ylabel("A-axis signature score\n(z-mean up - z-mean dn)")
    ax.set_title("GSE155740 pancreas bulk (kidney A-axis signature)\n"
                 f"old-vs-young MWU p={p_gate:.3f} (gate); "
                 f"OSKM-vs-old perm p={p_perm:.3f}")
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    print(f"已存 {OUT} / {FIG}")


if __name__ == "__main__":
    main()
