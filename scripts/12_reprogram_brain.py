"""脑 A 轴签名拟合 + GSE224438 重编程假说检验。

背景：肾衰老签名跨组织检验显示组织特异性（脑胶质/内皮反向，11 脚本），
因此脑验证必须用脑自身签名。

Part A（TMS 脑拟合）：合并 TMS_brain_nonmyeloid + myeloid，log1p，
  残差化 ct/src one-hot，逐基因 Spearman vs age(3m/18m/24m) → 脑衰老签名
  （top500 |rho|，up/down 各 200）。
Part B（GSE224438 检验）：条件 young_control / old_control / old_reprogrammed。
  假说"部分重编程 = A轴重置 + 身份保留"：
  - A轴：old_reprogrammed 的脑衰老签名得分应显著低于 old_control，
    并向 young_control 水平移动；
  - 身份保留：按 celltype_rough 组成与已有 score_* 身份打分不应出现
    系统性去分化（qNSC↑/neuron↓ 等模式需检验）。
输出: results/brain_aging_signature.csv, results/reprogram_a_axis_brain_v1.csv,
      figures/fig_reprogram_a_axis_v1.png
"""
from __future__ import annotations

import gc
import sys

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro

DIR = r"D:\code\bioinformatics\repro"
N_HVG = 4000
N_SIG = 500
N_HALF = 200
MIN_CT_N = 100


def lognorm_inplace(a: ad.AnnData):
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    a.X = X
    return a


def resid_spearman_rho(Xd, age, cov):
    """残差化协变量后逐基因 Spearman vs age（向量化秩相关）。"""
    C = np.hstack([cov, np.ones((len(age), 1))])
    coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr = Xd - C @ coef
    ar = np.argsort(np.argsort(age, kind="stable"))
    age_rank = np.empty(len(age), dtype=float)
    age_rank[np.argsort(ar, kind="stable")] = np.arange(len(age))
    order = np.argsort(Xr, axis=0, kind="stable")
    rnk = np.empty_like(Xr)
    rnk[order, np.arange(Xr.shape[1])[None, :]] = np.arange(len(Xr))[:, None]
    Xt = rnk - rnk.mean(axis=0, keepdims=True)
    at = age_rank - age_rank.mean()
    rho = (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum()) + 1e-12)
    return rho, Xr


def part_a_signature():
    parts = []
    for name in ("TMS_brain_nonmyeloid", "TMS_brain_myeloid"):
        a = ad.read_h5ad(rf"{DIR}\data\processed\{name}.h5ad")
        a = a[a.obs["age"].isin(["3m", "18m", "24m"])].copy()
        a.obs["age_num"] = a.obs["age"].map(
            {"3m": 3.0, "18m": 18.0, "24m": 24.0}).astype(float)
        a.obs["ct"] = a.obs["cell_type"].astype(str)
        a.obs["src"] = name
        parts.append(a)
        del a
        gc.collect()
    a = ad.concat(parts, join="outer", merge="same", fill_value=0)
    del parts
    gc.collect()
    print(f"TMS 脑合并: {a.shape}")
    lognorm_inplace(a)

    sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="cell_ranger")
    forced = [g for gs in (list(marepro.AGING_GENESETS.values())
                           + [marepro.IDENTITY_MARKERS["brain"]])
              for g in gs if g in a.var_names]
    panel = sorted(set(a.var_names[a.var["highly_variable"]]) | set(forced))
    print(f"面板: {len(panel)} (HVG {N_HVG} + 强制 {len(set(forced))})")

    av = a[:, panel].copy()
    Xd = av.X.toarray() if sp.issparse(av.X) else av.X
    cov = np.hstack([pd.get_dummies(a.obs["ct"], dtype=float).to_numpy(),
                     pd.get_dummies(a.obs["src"], dtype=float).to_numpy()])
    age = a.obs["age_num"].to_numpy()
    rho, _ = resid_spearman_rho(Xd.astype(np.float64), age, cov)
    # 零膨胀噪声过滤：检出率过低的基因 Spearman 秩相关不稳定
    det = np.asarray((Xd > 0).mean(axis=0)).ravel()
    rho[det < 0.05] = 0.0
    sig = pd.Series(rho, index=av.var_names)
    sig.to_csv(rf"{DIR}\results\brain_aging_signature.csv",
               header=["rho_resid_age"])
    up = list(sig.sort_values(ascending=False).head(N_HALF).index)
    down = list(sig.sort_values().head(N_HALF).index)
    print("脑签名 up top15:", sig.sort_values(ascending=False).head(15).to_dict())
    print("脑签名 down top15:", sig.sort_values().head(15).to_dict())
    del a, av, Xd
    gc.collect()
    return up, down


def part_b_reprogram(up, down):
    a = ad.read_h5ad(rf"{DIR}\data\processed\GSE224438_qc.h5ad")
    print(f"GSE224438: {a.shape}, X log1p 直接打分")
    up_i = [g for g in up if g in a.var_names]
    dn_i = [g for g in down if g in a.var_names]
    sc.tl.score_genes(a, up_i, score_name="sig_up")
    sc.tl.score_genes(a, dn_i, score_name="sig_down")
    a.obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)
    obs = a.obs

    conds = ["young_control", "old_control", "old_reprogrammed"]
    rows = []
    for ct, grp in obs.groupby("celltype_rough", observed=True):
        grp = grp[grp["condition"].isin(conds)]
        if len(grp) < MIN_CT_N:
            continue
        oc = grp[grp["condition"] == "old_control"]["sig_score"]
        orp = grp[grp["condition"] == "old_reprogrammed"]["sig_score"]
        yc = grp[grp["condition"] == "young_control"]["sig_score"]
        r = {"ct": ct, "n": len(grp),
             "med_young": round(float(yc.median()), 3) if len(yc) else None,
             "med_old": round(float(oc.median()), 3) if len(oc) else None,
             "med_reprog": round(float(orp.median()), 3) if len(orp) else None}
        if len(orp) >= 20 and len(oc) >= 20:
            u, p = mannwhitneyu(orp, oc, alternative="two-sided")
            r["reprog_vs_old_p"] = float(p)
            # 效应：重编程向年轻方向移动的比例
            r["shift_to_young"] = round(
                float((orp.median() - oc.median())
                      / (yc.median() - oc.median() + 1e-12)), 3)
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(rf"{DIR}\results\reprogram_a_axis_brain_v1.csv", index=False)
    print(df.to_string())

    # 身份保留：各身份打分按条件的均值（脑 SVZ 谱系）
    idn_cols = [c for c in obs.columns if c.startswith("score_")
                and c not in ("score_neuron_exc", "score_neuron_inh")]
    idn = obs[obs["condition"].isin(conds)].groupby(
        "condition", observed=True)[idn_cols].mean().round(3)
    print("\n身份打分按条件均值:\n", idn.to_string())
    idn.to_csv(rf"{DIR}\results\reprogram_identity_brain_v1.csv")

    # 图：主要类型 sig_score 三条件对比
    major = [ct for ct in ["microglia", "oligodendrocyte", "endothelial",
                           "astrocyte", "neuroblast", "qNSC"]
             if ct in set(obs["celltype_rough"])]
    fig, axes = plt.subplots(1, len(major), figsize=(2.2 * len(major), 3.2),
                             sharey=False)
    for ax, ct in zip(np.atleast_1d(axes), major):
        data = [obs.loc[(obs["celltype_rough"] == ct)
                        & (obs["condition"] == c), "sig_score"].to_numpy()
                for c in conds]
        ax.boxplot(data, tick_labels=["Y", "O", "RP"], showfliers=False)
        ax.set_title(ct, fontsize=9)
    fig.suptitle("Brain A-axis signature: young vs old vs reprogrammed")
    fig.tight_layout()
    fig.savefig(rf"{DIR}\figures\fig_reprogram_a_axis_v1.png")
    plt.close(fig)
    print("已存 results/reprogram_a_axis_brain_v1.csv")


if __name__ == "__main__":
    up, down = part_a_signature()
    part_b_reprogram(up, down)
