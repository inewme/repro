"""模块4a：GSE106340 MEF 全重编程的 M 轴逃逸曲线（身份丢失边界标定）。

流程：GSE106340 QC 数据 → scArches 投影到肾 M 轴模型（m_axis_kidney_v2，
dataset 映射 "TMS"、ct 统一 "fibroblast"）→ M-subspace（dims 0/3/10/8/1）
在查询集内 z 标准化 → 各时间点相对 D0 质心的偏移量（中位数）。
身份丢失阈值 = 0.2 × iPSC 偏移（计划 4.2：全重编程参照的 20%）。
输出: results/m_escape_gse106340.csv, figures/fig_mescape_gse106340.png
"""
from __future__ import annotations

import gc

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scvi

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

IN = r"D:\code\bioinformatics\repro\data\processed\GSE106340_qc.h5ad"
MODEL_DIR = r"D:\code\bioinformatics\repro\models\m_axis_kidney_v2"
RES = r"D:\code\bioinformatics\repro\results"
FIG = r"D:\code\bioinformatics\repro\figures"

M_DIMS = [0, 3, 10, 8, 1]
TP_ORDER = ["D0", "D2", "D4", "D6", "D8",
            "D9", "D10", "D11", "D12", "D16", "iPSC"]
CAP = 8000  # 每时间点投影细胞上限（内存控制）


def main():
    a = ad.read_h5ad(IN)
    print(f"GSE106340: {a.shape}")
    a.obs["ct"] = "fibroblast"       # 见训练类别（fibroblast 在 08 训练集）
    a.obs["dataset"] = "TMS"         # batch 映射到已见类别
    # 每 (tp, route) 下采样
    rng = np.random.default_rng(0)
    idx = []
    for key, grp in a.obs.groupby(["tp", "route"], observed=True):
        take = grp.index.to_numpy() if len(grp) <= CAP else rng.choice(
            grp.index.to_numpy(), CAP, replace=False)
        idx.append(take)
    a = a[pd.Index(np.concatenate(idx))].copy()
    print(f"投影子集: {a.shape}")

    scvi.model.SCVI.prepare_query_anndata(a, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=a)
    lat = qm.get_latent_representation()
    del qm
    gc.collect()

    obs = a.obs.copy()
    Msub = lat[:, M_DIMS].astype(np.float64)
    Msub_z = (Msub - Msub.mean(axis=0)) / (Msub.std(axis=0) + 1e-12)
    obs["M0"] = Msub_z[:, 0]
    obs["Mmean"] = Msub_z.mean(axis=1)

    d0_mask = (obs["tp"] == "D0").to_numpy()
    d0_cent = Msub_z[d0_mask].mean(axis=0)
    rows = []
    for tp in TP_ORDER:
        for route in ["serum", "2i"]:
            m = ((obs["tp"] == tp) & (obs["route"] == route)).to_numpy()
            if m.sum() < 50:
                continue
            esc = np.linalg.norm(Msub_z[m] - d0_cent, axis=1)
            rows.append({
                "tp": tp, "route": route, "n": int(m.sum()),
                "escape_median": round(float(np.median(esc)), 3),
                "escape_iqr_lo": round(float(np.percentile(esc, 25)), 3),
                "escape_iqr_hi": round(float(np.percentile(esc, 75)), 3),
            })
    df = pd.DataFrame(rows)
    # iPSC 参照（两路线合并取最大）
    esc_ipsc = df.loc[df["tp"] == "iPSC", "escape_median"].max()
    esc_d8 = df.loc[df["tp"] == "D8", "escape_median"].max()
    df["escape_iPSC_ref"] = esc_ipsc
    df["identity_loss_thresh_20pct_iPSC"] = round(0.2 * esc_ipsc, 3)
    df["identity_loss_thresh_20pct_D8"] = round(0.2 * esc_d8, 3)
    df.to_csv(f"{RES}\\m_escape_gse106340.csv", index=False)
    print(df.to_string(index=False))
    print(f"\nM 轴逃逸参照: iPSC {esc_ipsc:.2f}, D8 {esc_d8:.2f}; "
          f"身份丢失阈值(20%) = {0.2 * esc_ipsc:.2f}")

    # 图：逃逸曲线（两路线）
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6, 4))
    for route, colr, mk in [("serum", "#4c78a8", "o"), ("2i", "#d62728", "s")]:
        g = df[df["route"] == route].set_index("tp").reindex(TP_ORDER)
        xs = range(len(TP_ORDER))
        ax.plot(xs, g["escape_median"], marker=mk, color=colr, label=route)
        ax.fill_between(xs, g["escape_iqr_lo"], g["escape_iqr_hi"],
                        color=colr, alpha=0.15)
    ax.axhline(0.2 * esc_ipsc, ls="--", c="gray", lw=1)
    ax.text(0.1, 0.2 * esc_ipsc, "identity-loss threshold (20% iPSC)",
            fontsize=7, va="bottom")
    ax.set_xticks(range(len(TP_ORDER)), TP_ORDER, rotation=30, ha="right",
                  fontsize=8)
    ax.set_xlabel("reprogramming day")
    ax.set_ylabel("M-axis escape (z, L2 from D0 centroid)")
    ax.set_title("Full reprogramming: M-axis identity loss trajectory (GSE106340)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{FIG}\\fig_mescape_gse106340.png")
    plt.close(fig)
    print(f"已存 {RES}\\m_escape_gse106340.csv")


if __name__ == "__main__":
    main()
