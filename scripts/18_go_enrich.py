"""模块2.4 补充：M/A 双轴 top 基因的 GO 富集对比。

M 轴基因：GSE252772_dualaxis.h5ad 的 M_coord（M-subspace z 均值，10 脚本产物）
  与 log 表达的逐基因 Pearson 相关 top200（正=成熟上调，负=胚胎/祖细胞高）。
A 轴基因：results/a_axis_signature_v3.csv 的 rho top200（正负各半）。
富集：gseapy.enrichr → GO_Biological_Process_2023（Enrichr 在线库）。
输出: results/go_enrich_dualaxis.csv, figures/fig_go_dualaxis.png
"""
from __future__ import annotations

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

DIR = r"D:\code\bioinformatics\repro"
DUAL = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
SIGA = rf"{DIR}\results\a_axis_signature_v3.csv"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
N_TOP = 200
N_SAMPLE = 30000


def main():
    # ---------- M 轴基因（M_coord vs log 表达） ----------
    a = ad.read_h5ad(DUAL)
    print(f"dualaxis: {a.shape}")
    rng = np.random.default_rng(0)
    sel = rng.choice(a.shape[0], min(N_SAMPLE, a.shape[0]), replace=False)
    sub = a[sel].copy()
    del a
    X = sub.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    m = np.asarray(sub.obs["M_coord"], dtype=np.float32)
    m = m - m.mean()
    m /= (np.linalg.norm(m) + 1e-12)
    # 逐基因中心化后与 m 的内积 = Pearson 相关
    gm = np.asarray(X.mean(axis=0)).ravel()
    X.data -= gm[X.indices]  # 非零元素减去所在基因的均值
    corr = (np.asarray(X.T @ m)).ravel() / (
        np.sqrt(np.asarray(X.multiply(X).sum(axis=0))).ravel() + 1e-12)
    ser = pd.Series(corr, index=sub.var_names.astype(str))
    # M_coord 符号约定（10 脚本）：正值=胚胎/祖细胞，负值=成熟
    m_immat = ser.sort_values(ascending=False).head(N_TOP)
    m_mat = ser.sort_values().head(N_TOP)
    ser.to_csv(rf"{RES}\m_axis_gene_corr.csv", header=["corr_Mcoord"])
    print("M 成熟(负相关) top10:", m_mat.head(10).to_dict())
    print("M 幼稚(正相关) top10:", m_immat.head(10).to_dict())

    # ---------- A 轴签名（检出率 >=5% 过滤零膨胀伪影） ----------
    tms = ad.read_h5ad(rf"{DIR}\data\processed\TMS_kidney.h5ad")
    Xt = tms.X
    if not sp.issparse(Xt):
        Xt = sp.csr_matrix(Xt)
    Xt = Xt.tocsr()
    det = pd.Series(
        np.bincount(Xt.indices, minlength=Xt.shape[1]) / Xt.shape[0],
        index=tms.var_names.astype(str))
    del tms, Xt
    siga = pd.read_csv(SIGA, index_col=0).iloc[:, 0]
    siga = siga[[g for g in siga.index if det.get(g, 0) >= 0.05]]
    print(f"A 签名检出过滤后: {len(siga)}")
    a_up = siga.sort_values(ascending=False).head(N_TOP)
    a_dn = siga.sort_values().head(N_TOP)
    print("A up top10:", a_up.head(10).to_dict())
    print("A dn top10:", a_dn.head(10).to_dict())

    # ---------- GO 富集 ----------
    import gseapy
    sets = {"M_mature_up": m_mat.index, "M_immature_dn": m_immat.index,
            "A_age_up": a_up.index, "A_age_dn": a_dn.index}
    all_rows = []
    for name, genes in sets.items():
        try:
            er = gseapy.enrichr(list(genes), gene_sets=[
                "GO_Biological_Process_2023"], organism="mouse",
                outdir=None, no_plot=True)
            df = er.results
            df["set"] = name
            all_rows.append(df)
            print(f"{name}: {int((df['Adjusted P-value'] < 0.05).sum())} FDR<0.05 terms")
        except Exception as e:
            print(f"{name}: enrichr 失败 {e}")
    enr = pd.concat(all_rows)
    enr.to_csv(rf"{RES}\go_enrich_dualaxis.csv", index=False)

    # ---------- 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    for ax, name in zip(axes.ravel(),
                        ["M_mature_up", "M_immature_dn", "A_age_up", "A_age_dn"]):
        d = enr[(enr["set"] == name) & (enr["Adjusted P-value"] < 0.05)]
        d = d.sort_values("Adjusted P-value").head(10)
        d = d.iloc[::-1]
        ax.barh([t.split(" (GO")[0][:55] for t in d["Term"]],
                -np.log10(d["Adjusted P-value"]), color="#4c78a8")
        ax.set_title(name, fontsize=10)
        ax.tick_params(labelsize=7)
    fig.suptitle("GO-BP enrichment: M-axis (maturity) vs A-axis (aging drift)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_go_dualaxis.png")
    plt.close(fig)
    print("已存 go_enrich_dualaxis.csv + fig_go_dualaxis.png")


if __name__ == "__main__":
    main()
