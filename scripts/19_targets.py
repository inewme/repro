"""模块5.3：候选靶点预测 —— 优先靶向衰老漂移、不触碰身份核心。

候选标准（三重证据交集）：
  1) A 轴衰老签名（a_axis_signature_v3 rho，|rho| 降序）且检出率 >=5%
     （TMS 肾细胞内统计，零膨胀过滤，12 脚本教训）
  2) 对重编程有响应：GSE224438 old_reprogrammed vs old_control 的逐 ct
     log2FC 中位数（OSKM 体内脉冲响应，|logFC|>=0.1 且 p<0.05）
  3) 不在身份核心基因黑名单：身份峰 nearest_gene（14 脚本）∪ 谱系 marker
输出: results/candidate_targets_v1.csv, figures/fig_targets_v1.png
"""
from __future__ import annotations

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

DIR = r"D:\code\bioinformatics\repro"
SIGA = rf"{DIR}\results\brain_aging_signature.csv"   # 脑 A 签名（12 产物，已过 det 过滤）
TMS = rf"{DIR}\data\processed\TMS_brain_nonmyeloid.h5ad"  # 仅用于对照，不用
QC224 = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
IDPK = None  # 脑上下文不用肾身份峰；黑名单改用脑 ct 特异基因 + marker
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

N_CAND = 200        # A 签名候选池（|rho| 降序）
MIN_CT_N = 150
BLACKLIST_EXTRA = [
    "Sox2", "Nestin", "Pax6", "Dcx", "Neurod2", "Slc17a7", "Gad1",
    "Gad2", "Aqp4", "Aldh1l1", "Mbp", "Pdgfra", "Foxj1",  # brain markers
]


def main():
    # ---------- 1) A 签名（脑，已 det 过滤）+ 候选池 ----------
    siga = pd.read_csv(SIGA, index_col=0).iloc[:, 0]
    cand = siga.reindex(siga.abs().sort_values(ascending=False).head(N_CAND).index)
    print(f"A 签名候选池: {len(cand)} (top|rho| "
          f"{np.abs(cand).min():.3f})")

    # ---------- 2) 身份核心黑名单：脑 ct 特异基因 top100 ∪ marker ----------
    a = ad.read_h5ad(QC224)
    obs = a.obs
    Xq = a.X
    if not sp.issparse(Xq):
        Xq = sp.csr_matrix(Xq)
    Xq = Xq.tocsr()
    genes = a.var_names.astype(str)
    base_ct = [c for c, n in obs["celltype_rough"].value_counts().items()
               if n >= MIN_CT_N]
    Xl = Xq[np.isin(obs["celltype_rough"], base_ct)
            & obs["condition"].isin(["young_control", "old_control"]).to_numpy()]
    ctl = obs.loc[np.isin(obs["celltype_rough"], base_ct)
                  & obs["condition"].isin(["young_control", "old_control"]),
                  "celltype_rough"]
    onehot = pd.get_dummies(pd.Series(ctl.values), dtype=float).to_numpy()
    Gm = np.asarray(Xl.T @ onehot) / onehot.sum(axis=0)
    glog = np.log2(Gm + 1e-6)
    black = set(BLACKLIST_EXTRA)
    for i, c in enumerate(base_ct):
        others = np.delete(glog, i, axis=1).mean(axis=1)
        top = genes[np.argsort(-(glog[:, i] - others))[:100]]
        black |= set(top)
    print(f"身份核心基因黑名单: {len(black)}")
    keep_ct = [c for c, n in obs["celltype_rough"].value_counts().items()
               if n >= MIN_CT_N]
    lfc_rows = []
    # ---------- 3) 重编程响应（GSE224438，逐 ct log2FC 中位数） ----------
    for c in keep_ct:
        m_oc = ((obs["celltype_rough"] == c)
                & (obs["condition"] == "old_control")).to_numpy()
        m_rp = ((obs["celltype_rough"] == c)
                & (obs["condition"] == "old_reprogrammed")).to_numpy()
        if m_oc.sum() < 30 or m_rp.sum() < 30:
            continue
        oc_idx = np.where(m_oc)[0]
        rp_idx = np.where(m_rp)[0]
        mo = np.asarray(Xq[oc_idx].mean(axis=0)).ravel()
        mr = np.asarray(Xq[rp_idx].mean(axis=0)).ravel()
        lfc_rows.append(mr - mo)
    L = np.vstack(lfc_rows)  # cts × genes
    # sanity：微胶细胞 top 签名基因响应应为负（12 脚本 A 重置结论）
    top5 = [g for g in cand.index[:5] if g in genes]
    gi = {g: genes.get_loc(g) for g in top5}
    print("sanity 微胶细胞 logFC:", {g: round(float(L[0, gi[g]]), 3) for g in top5})
    # 响应判定：至少 2 个 ct 同向 |log2FC|>=0.15（OSKM 响应是类型特异的）
    idx = genes.get_indexer([g for g in cand.index if g in genes])
    pool = [g for g in cand.index if g in genes]
    Lp = L[:, idx]                       # cts × pool
    vmax = np.abs(Lp).max(axis=0)
    dirg = np.sign(Lp[np.argmax(np.abs(Lp), axis=0), np.arange(Lp.shape[1])])
    n_consist = ((np.sign(Lp) == dirg[None, :])
                 & (np.abs(Lp) >= 0.15)).sum(axis=0)
    print(f"响应基因(>=2 ct 同向): {int((n_consist >= 2).sum())}/{len(pool)}")

    # ---------- 4) 汇总 ----------
    rows = []
    for j, (g, rho) in enumerate(cand.items()):
        if g not in genes:
            continue
        k = pool.index(g)
        rows.append({
            "gene": g,
            "rho_resid_age": round(float(rho), 3),
            "in_identity_blacklist": g in black,
            "reprog_max_abs_lfc": round(float(vmax[k]), 3),
            "reprog_n_cts_consistent": int(n_consist[k]),
        })
    df = pd.DataFrame(rows)
    df["passes"] = (~df["in_identity_blacklist"]) & \
        (df["reprog_n_cts_consistent"] >= 2)
    df = df.sort_values("rho_resid_age", key=np.abs, ascending=False)
    df.to_csv(rf"{RES}\candidate_targets_v1.csv", index=False)
    n_pass = int(df["passes"].sum())
    print(df.head(30).to_string(index=False))
    print(f"\n候选靶点(三重证据齐备): {n_pass}/{len(df)}")
    pass_up = df[df["passes"] & (df["rho_resid_age"] > 0)].head(20)
    pass_dn = df[df["passes"] & (df["rho_resid_age"] < 0)].head(20)
    print("上调(衰老开高, 重编程关闭)靶点:", pass_up["gene"].tolist())
    print("下调(衰老关低, 重编程开放)靶点:", pass_dn["gene"].tolist())

    # ---------- 5) 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    x = df["reprog_max_abs_lfc"]
    y = df["rho_resid_age"]
    colr = np.where(df["in_identity_blacklist"], "#999999",
                    np.where(df["passes"], "#2ca02c", "#bbbbbb"))
    ax.scatter(x, y, c=colr, s=18)
    for _, r in df[df["passes"]].head(12).iterrows():
        ax.annotate(r["gene"], (r["reprog_max_abs_lfc"], r["rho_resid_age"]),
                    fontsize=6, xytext=(3, 2), textcoords="offset points")
    ax.axhline(0, c="gray", lw=0.6); ax.axvline(0.15, c="gray", lw=0.6)
    ax.set_xlabel("OSKM response (max |log2FC| across cell types)")
    ax.set_ylabel("A-axis aging signature rho")
    ax.set_title("Candidate rejuvenation targets (green = pass all filters)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_targets_v1.png")
    plt.close(fig)
    print("已存 candidate_targets_v1.csv + fig_targets_v1.png")


if __name__ == "__main__":
    main()
