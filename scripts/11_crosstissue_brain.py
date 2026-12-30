"""跨组织泛化检验 v1：肾来源的 A 轴签名 / M 轴坐标在 TMS 脑衰老数据上的表现。

科学意义：若肾衰老签名在脑组织中同样随年龄上升（按细胞类型分层），
则 A 轴漂移具有跨组织普适性——论文核心主张之一。
方法：
  1) 载入肾签名（results/a_axis_signature_v3.csv top500 |rho|）；
  2) TMS 脑（非髓系+髓系）合并，log1p 归一化；
  3) 签名得分 = up 基因得分 - down 基因得分（sc.tl.score_genes）；
  4) scArches 投影 → M-subspace 坐标（z 标准化）；
  5) 按细胞类型分层 Spearman vs age（3m/18m/24m）。
输出: results/crosstissue_brain_v1.csv, figures/fig_crosstissue_brain_v1.png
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
import scvi
from scipy.stats import spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
OUT = rf"{DIR}\results\crosstissue_brain_v1.csv"
FIG = rf"{DIR}\figures\fig_crosstissue_brain_v1.png"

M_DIMS = [0, 3, 10, 8, 1]
N_TOP = 200          # up/down 各取前 200
AGE_NUM = {"3m": 3.0, "18m": 18.0, "24m": 24.0}

CT_MAP = {
    "endothelial cell": "endothelial",
    "macrophage": "macrophage",
    "microglial cell": "macrophage",   # 脑常驻巨噬细胞系
    "lymphocyte": "lymphocyte",
    # 其余脑特异类型 → rare_others（训练类别兜底）
}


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


def main():
    sig = pd.read_csv(SIG, index_col=0)["rho_resid_age"]
    up = list(sig.sort_values(ascending=False).head(N_TOP).index)
    down = list(sig.sort_values().head(N_TOP).index)
    print(f"签名: up {len(up)}, down {len(down)}")

    parts = []
    for name in ("TMS_brain_nonmyeloid", "TMS_brain_myeloid"):
        a = ad.read_h5ad(rf"{DIR}\data\processed\{name}.h5ad")
        a = a[a.obs["age"].isin(AGE_NUM)].copy()
        a.obs["ct"] = a.obs["cell_type"].astype(str).map(CT_MAP).fillna(
            "rare_others")
        a.obs["age_num"] = a.obs["age"].map(AGE_NUM).astype(float)
        a.obs["dataset"] = "TMS"
        a.obs["src"] = name
        parts.append(a)
        del a
        gc.collect()
    adatas = ad.concat(parts, join="outer", merge="same", fill_value=0)
    del parts
    gc.collect()
    print(f"TMS 脑合并: {adatas.shape}")
    adatas.layers["counts"] = adatas.X.astype(np.float32).copy()  # 原始 counts（scVI 输入）
    lognorm_inplace(adatas)

    # 签名得分（限 up/down 基因存在者）
    up_i = [g for g in up if g in adatas.var_names]
    dn_i = [g for g in down if g in adatas.var_names]
    print(f"脑中命中: up {len(up_i)}/{len(up)}, down {len(dn_i)}/{len(down)}")
    sc.tl.score_genes(adatas, up_i, score_name="sig_up")
    sc.tl.score_genes(adatas, dn_i, score_name="sig_down")
    adatas.obs["sig_score"] = (adatas.obs["sig_up"]
                               - adatas.obs["sig_down"]).astype(np.float32)

    # scArches 投影 → M 坐标
    print("scArches 投影（跨组织）...")
    scvi.model.SCVI.prepare_query_anndata(adatas, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=adatas)
    lat = qm.get_latent_representation()
    del qm
    gc.collect()
    Msub = lat[:, M_DIMS].astype(np.float64)
    Msub_z = (Msub - Msub.mean(axis=0)) / (Msub.std(axis=0) + 1e-12)
    adatas.obs["M_coord"] = Msub_z.mean(axis=1).astype(np.float32)
    obs = adatas.obs

    # 分层评估
    rows = []
    for metric in ("sig_score", "M_coord"):
        for src, sub0 in obs.groupby("src", observed=True):
            zs = []
            for ct, grp in sub0.groupby("ct", observed=True):
                if len(grp) < 150 or grp["age_num"].nunique() < 3:
                    continue
                rho, p = spearmanr(grp[metric], grp["age_num"])
                zs.append((ct, len(grp), rho, p))
                rows.append({"src": src, "metric": metric, "ct": ct,
                             "n": len(grp), "rho": round(float(rho), 3),
                             "p": float(p), "weighted_rho": None})
            if zs:
                w = np.array([z[1] for z in zs])
                r = np.array([z[2] for z in zs])
                rows.append({"src": src, "metric": metric, "ct": "_weighted",
                             "n": int(w.sum()),
                             "rho": None, "p": None,
                             "weighted_rho": round(float(np.sum(r * w) / w.sum()), 3)})
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(df.to_string())

    # 图：各类型 sig_score 按年龄
    plt.rcParams.update({"figure.dpi": 150})
    cts = sorted(obs["ct"].unique())
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ages = [3.0, 18.0, 24.0]
    for ct in cts:
        med = [obs.loc[(obs["ct"] == ct) & (obs["age_num"] == g),
                       "sig_score"].median() for g in ages]
        if all(np.isnan(m) for m in med):
            continue
        ax.plot(ages, med, marker="o", ms=4, lw=1.2, label=ct)
    ax.set_xticks(ages, ["3m", "18m", "24m"])
    ax.set_xlabel("age"); ax.set_ylabel("kidney aging signature (median)")
    ax.legend(fontsize=7)
    ax.set_title("Cross-tissue: kidney A-axis signature in aging brain")
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    print(f"已存 {OUT} / {FIG}")


if __name__ == "__main__":
    main()
