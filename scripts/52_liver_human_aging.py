"""增量 A：鼠肝衰老（GSE328206）A 轴签名供者级外测（52 脚本）。

预注册：results/preregistered_gse328206_liver_rna.md（2026-12-04 冻结，
含物种更正修订——数据为小鼠肝，签名直接用鼠符号）。

数据（Kaggle 中转提取，sha256 已验证）：Kupffer / endothelial_Kupffer02 /
myeloid / T_ILC 四对象；X=counts → log1p CPM；年龄为五档序数
young<mid_age<old<pre_geriatric<geriatric。

输出: results/gse328206_liver_rna_v1.csv, figures/fig_gse328206_liver_rna.png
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
from scipy.stats import spearmanr

DIR = r"D:\code\bioinformatics\repro"
SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
BASE = rf"{DIR}\data\raw\GSE328206\kaggle_extract\out"
OUT = rf"{DIR}\results\gse328206_liver_rna_v1.csv"
FIG = rf"{DIR}\figures\fig_gse328206_liver_rna.png"
N_TOP = 200
MIN_DONOR_CELLS = 200
MIN_CT_CELLS = 150
TIER = {"young": 1, "mid_age": 2, "old": 3, "pre_geriatric": 4,
        "geriatric": 5}

DATASETS = {
    "kupffer": (rf"{BASE}\Kupffer.h5ad", "celltype_sub"),
    "endothelial": (rf"{BASE}\endothelial_Kupffer02.h5ad", "endo_subcluster"),
    "myeloid": (rf"{BASE}\myeloid.h5ad", "celltype_myeloid"),
    "t_ilc": (rf"{BASE}\T_ILC.h5ad", "celltype_T"),
}


def lognorm_inplace(a: ad.AnnData) -> None:
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    a.X = X


def score_genes_lowmem(a: ad.AnnData, gene_list: list[str],
                       gene_pool: list[str], *, ctrl_size: int = 50,
                       n_bins: int = 25, score_name: str) -> None:
    """sc.tl.score_genes 低内存等价实现（54 脚本同款，见其 docstring）。"""
    np.random.seed(0)
    var_names = pd.Index(a.var_names)
    glist = pd.Index(gene_list).intersection(var_names)
    gpool = pd.Index(gene_pool).intersection(var_names)
    X = a.X
    if np.isnan(X.data).any():
        raise ValueError("X 含 NaN")
    col_sums = np.asarray(X.sum(axis=0)).ravel()
    obs_avg = pd.Series(col_sums[var_names.get_indexer(gpool)] / X.shape[0],
                        index=gpool)
    obs_avg = obs_avg[np.isfinite(obs_avg)]
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    control = pd.Index([], dtype="string")
    for cut in np.unique(obs_cut.loc[glist]):
        r = obs_cut[obs_cut == cut].index
        if ctrl_size < len(r):
            r = r.to_series().sample(ctrl_size).index
        control = control.union(r.difference(glist))
    w1 = np.zeros(X.shape[1]); w1[var_names.get_indexer(glist)] = 1.0
    w2 = np.zeros(X.shape[1]); w2[var_names.get_indexer(control)] = 1.0
    m_list = np.asarray(X.dot(w1)).ravel() / len(glist)
    m_ctrl = np.asarray(X.dot(w2)).ravel() / len(control)
    a.obs[score_name] = m_list - m_ctrl
    print(f"score_genes_lowmem[{score_name}]: {len(glist)} genes, "
          f"{len(control)} control")


def main():
    sig = pd.read_csv(SIG, index_col=0)["rho_resid_age"]
    up_h = list(sig.sort_values(ascending=False).head(N_TOP).index)
    dn_h = list(sig.sort_values().head(N_TOP).index)
    print(f"签名(鼠符号直接使用): up {len(up_h)}, dn {len(dn_h)}")

    rows, per_frames = [], []
    for name, (path, ct_col) in DATASETS.items():
        print(f"\n=== {name} ===")
        a = ad.read_h5ad(path)
        a.var_names_make_unique()
        X = a.X
        if not sp.issparse(X):
            X = sp.csr_matrix(X)
        if X.dtype != np.float32:
            X = X.astype(np.float32)
        if X.indices.dtype == np.int64:
            X.indices = X.indices.astype(np.int32)
        a.X = X
        a = a[a.obs["predicted_doublets"].astype(str) == "False"].copy()
        print(f"剔 doublet 后: {a.shape}")
        if float(X.data.max()) > 20.0:
            lognorm_inplace(a)
            print("X 为 counts → log1p CPM")
        a.obs["tier"] = a.obs["age"].astype(str).map(TIER)
        n_t = int(a.obs["tier"].isna().sum())
        if n_t:
            print(f"警告: 档位映射缺失 {n_t}")
        vi = pd.Index(a.var_names)
        up_i = [g for g in up_h if g in vi]
        dn_i = [g for g in dn_h if g in vi]
        pool = list(vi)          # 全 var 基因宇宙作参考（11/39 口径）
        print(f"命中: up {len(up_i)}, dn {len(dn_i)}, pool {len(pool)}")
        score_genes_lowmem(a, up_i, pool, score_name="sig_up")
        score_genes_lowmem(a, dn_i, pool, score_name="sig_down")
        obs = a.obs[["tier", ct_col, "sig_up", "sig_down", "sex",
                     "sample"]].copy()
        obs["sig_score"] = obs["sig_up"] - obs["sig_down"]
        obs["dataset"] = name
        del a
        gc.collect()

        cnt = obs.groupby("sample", observed=True).size()
        good = cnt[cnt >= MIN_DONOR_CELLS].index
        per = (obs[obs["sample"].isin(good)]
               .groupby("sample", observed=True)
               .agg(tier=("tier", "first"), score=("sig_score", "mean"),
                    n=("sig_score", "size")))
        rho, p = spearmanr(per["score"], per["tier"])
        rows.append({"dataset": name, "level": "per_donor", "group": "overall",
                     "n": len(per), "rho": round(float(rho), 3),
                     "p": float(p), "weighted_rho": None})
        print(f"per-donor overall: rho={rho:.3f}, p={p:.3g}, n={len(per)}")
        pf = per.reset_index()
        pf["dataset"] = name
        per_frames.append(pf[["dataset", "sample", "tier", "score", "n"]])

        zs = []
        for ct, grp in obs.groupby(ct_col, observed=True):
            tiers = grp["tier"].dropna().unique()
            if len(grp) < MIN_CT_CELLS or len(tiers) < 3:
                continue
            r2, p2 = spearmanr(grp["sig_score"], grp["tier"])
            zs.append((str(ct), len(grp), r2, p2))
            rows.append({"dataset": name, "level": "subtype", "group": str(ct),
                         "n": len(grp), "rho": round(float(r2), 3),
                         "p": float(p2), "weighted_rho": None})
        if zs:
            w = np.array([z[1] for z in zs])
            r = np.array([z[2] for z in zs])
            rows.append({"dataset": name, "level": "subtype",
                         "group": "_weighted", "n": int(w.sum()), "rho": None,
                         "p": None,
                         "weighted_rho": round(float((r * w).sum() / w.sum()),
                                               3)})

    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print("\n" + df.to_string())

    per_all = pd.concat(per_frames, ignore_index=True)
    tier_lab = {1: "young", 2: "mid_age", 3: "old", 4: "pre_ger", 5: "geriatric"}
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.4))
    for ax, name in zip(axes, DATASETS):
        sub = per_all[per_all["dataset"] == name]
        sub = sub.sort_values("tier")
        ax.scatter(sub["tier"], sub["score"], s=20, alpha=0.75)
        lr = np.polyfit(sub["tier"], sub["score"], 1)
        xs = np.array([sub["tier"].min(), sub["tier"].max()])
        ax.plot(xs, np.polyval(lr, xs), "r--", lw=1)
        ax.set_xticks([1, 2, 3, 4, 5])
        ax.set_xticklabels([tier_lab[i] for i in [1, 2, 3, 4, 5]],
                           fontsize=7, rotation=30)
        ax.set_title(f"{name} (n={len(sub)})")
    axes[0].set_ylabel("A-axis signature score")
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    print(f"已存 {OUT} / {FIG}")


if __name__ == "__main__":
    main()
