"""task35①：GSE106340 全重编程 A 轴/通路模块动力学曲线（59）。

复用 16 脚本投影协议（同种子/同 CAP→同一批细胞），新增逐细胞打分：
  - A_sig：脑衰老签名 up−dn（results/brain_aging_signature.csv，与
    GSE224438 重置分析同一签名体系）
  - AGING_GENESETS 模块（senescence/inflammation_ifn/nfkb_ap1/
    heterochromatin，marepro.py 口径，逐基因 z 后取均值）
动力学终点：
  - K1: A_sig D0→D8 / D0→iPSC 中位偏移（D0=MEF 基线）
  - K2: A_sig 与 M-escape 各自达到 D0→iPSC 总变化 50% 的时间点
    （相位差=身份成本与复位的时间可分性）
  - K3: serum vs 2i 路线
输出: results/a_axis_kinetics_gse106340.csv + figures/fig_a_kinetics_gse106340.png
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
import scanpy as sc
import scvi

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
IN = rf"{DIR}\data\processed\GSE106340_qc.h5ad"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
M_DIMS = [0, 3, 10, 8, 1]
TP_ORDER = ["D0", "D2", "D4", "D6", "D8", "D9", "D10", "D11", "D12", "D16",
            "iPSC"]
CAP = 8000

MODULES = {
    "senescence": ["Cdkn1a", "Cdkn2a", "Cdkn2b", "Serpine1", "Gadd45a",
                   "Timp1", "Timp2", "Mmp12", "Mmp13", "Glb1", "Ccnd1"],
    "inflammation_ifn": ["Ifit1", "Ifit3", "Isg15", "Irf7", "Stat1",
                         "Mx1", "Oas1a", "Cxcl10", "Ifnb1"],
    "nfkb_ap1": ["Nfkbia", "Nfkb1", "Rela", "Tnf", "Il1b", "Fos", "Jun",
                 "Junb", "Atf3", "Egr1", "Egr2"],
    "heterochromatin": ["Hmga1", "Hmga2", "Hmgb2", "Suv39h1", "Setdb1",
                        "Kap1", "H3f3a"],
}


def load_signature():
    """brain_aging_signature.csv = gene × rho_resid_age（同 23/58 口径），
    up = top500 正、dn = top500 负。"""
    sig = pd.read_csv(rf"{RES}\brain_aging_signature.csv", index_col=0)
    rho = sig.iloc[:, 0]
    up = rho.sort_values(ascending=False).head(500).index.tolist()
    dn = rho.sort_values().head(500).index.tolist()
    return up, dn


def main():
    up, dn = load_signature()
    print(f"签名: up {len(up)} / dn {len(dn)}")

    a = ad.read_h5ad(IN)
    a.obs["ct"] = "fibroblast"
    a.obs["dataset"] = "TMS"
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
    d0_mask = (obs["tp"] == "D0").to_numpy()
    d0_cent = Msub_z[d0_mask].mean(axis=0)
    obs["m_escape"] = np.linalg.norm(Msub_z - d0_cent, axis=1)

    # 逐细胞打分（log1p X）
    genes = set(a.var_names)
    up_i = [g for g in up if g in genes]
    dn_i = [g for g in dn if g in genes]
    a.obs["sig_up"] = np.zeros(a.n_obs)
    sc.tl.score_genes(a, up_i, score_name="sig_up")
    sc.tl.score_genes(a, dn_i, score_name="sig_dn")
    obs["A_sig"] = (a.obs["sig_up"] - a.obs["sig_dn"]).to_numpy()
    print(f"A 基因命中 up {len(up_i)}/{len(up)} dn {len(dn_i)}/{len(dn)}")

    # 模块：逐基因跨细胞 z 后均值
    Xl = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    for name, gs in MODULES.items():
        gg = [g for g in gs if g in genes]
        Zg = (Xl[:, [a.var_names.get_loc(g) for g in gg]]
              - Xl[:, [a.var_names.get_loc(g) for g in gg]].mean(axis=0)) \
             / (Xl[:, [a.var_names.get_loc(g) for g in gg]].std(axis=0) + 1e-12)
        obs[f"mod_{name}"] = Zg.mean(axis=1)
        print(f"mod_{name}: {len(gg)}/{len(gs)}")

    rows = []
    for tp in TP_ORDER:
        for route in ["serum", "2i"]:
            m = ((obs["tp"] == tp) & (obs["route"] == route)).to_numpy()
            if m.sum() < 50:
                continue
            r = {"tp": tp, "route": route, "n": int(m.sum())}
            for col in ["A_sig", "m_escape", "mod_senescence",
                        "mod_inflammation_ifn", "mod_nfkb_ap1",
                        "mod_heterochromatin"]:
                v = obs.loc[m, col].astype(float)
                r[col] = round(float(v.median()), 3)
            rows.append(r)
    df = pd.DataFrame(rows)

    # z 相对 D0（各路线合并 D0 为基线）
    d0 = df[df["tp"] == "D0"]
    base = {c: d0[c].mean() for c in df.columns
            if c not in ("tp", "route", "n")}
    for c, b in base.items():
        df[f"{c}_rel_D0"] = (df[c] - b).round(3)

    # K2: 达到 D0→iPSC 总变化 50% 的时间点（血清路线主曲线）
    def half_cross(col):
        sub = df[df["route"] == "serum"].set_index("tp").reindex(TP_ORDER)
        v = sub[col].to_numpy()
        if np.isnan(v).all():
            return None
        total = v[-1] - v[0]
        if abs(total) < 1e-9:
            return None
        for x, tp in zip(v, TP_ORDER):
            if x == x and abs(x - v[0]) >= abs(total) / 2:
                return tp
        return None

    kinetics = {c: half_cross(f"{c}_rel_D0")
                for c in ["A_sig", "m_escape", "mod_inflammation_ifn",
                          "mod_senescence", "mod_nfkb_ap1"]}
    print("\n50% crossing (serum):", kinetics)

    df.to_csv(rf"{RES}\a_axis_kinetics_gse106340.csv", index=False)
    pd.DataFrame([kinetics]).to_csv(
        rf"{RES}\a_axis_kinetics_halfcross.csv", index=False)

    # 图
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for route, colr, mk in [("serum", "#4c78a8", "o"), ("2i", "#d62728", "s")]:
        g = df[df["route"] == route].set_index("tp").reindex(TP_ORDER)
        xs = range(len(TP_ORDER))
        ax.plot(xs, g["A_sig_rel_D0"], marker=mk, color=colr, label=route)
    ax.plot(range(len(TP_ORDER)),
            df[df["route"] == "serum"].set_index("tp").reindex(TP_ORDER)[
                "m_escape_rel_D0"], "--", color="#555555",
            label="M-escape (serum)")
    ax.axhline(0, c="k", lw=0.6)
    ax.set_xticks(range(len(TP_ORDER)), TP_ORDER, rotation=30, ha="right",
                  fontsize=8)
    ax.set_xlabel("reprogramming day")
    ax.set_ylabel("z shift rel. D0 (MEF baseline)")
    ax.set_title("A-axis & identity dynamics during full reprogramming\n"
                 "(GSE106340, brain aging signature)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_a_kinetics_gse106340.png")
    plt.close(fig)
    print(f"已存 {RES}\\a_axis_kinetics_gse106340.csv")


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    main()
