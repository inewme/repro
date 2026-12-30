"""模块5-①：安全窗口框架判别性验证（GSE144600，肝 4F 体内诱导 ±Dox）。

判别逻辑（dataset_inventory 模块5 第①项）：GSE224438 的安全窗口框架
（A 重置 + identity_cost<0.5 SD）是"温和部分重编程保留身份"的判据；
4F 持续诱导（肝细胞直接重编程，高可塑性场景）框架应判出**高身份代价**，
即框架具有判别力（能区分安全/破坏性可塑性），而非对所有干预都放行。

流程：
  minusDox/plusDox 两个 10x h5 → QC（200-6000 基因，mt<=15%）→
  rough 细胞类型（marker 得分 argmax）→ A 轴 = MACA 肝衰老签名
  （20 脚本产物 maca_tissue_aging_signatures.csv，up/down 各 200）→
  identity_cost = max(主谱系得分下降 own_loss, 非祖类型祖分获得 prog_gain)，
  参照 minusDox（同 17 脚本口径，阈值 0.5 SD）。
预期：Dox+ 肝细胞 identity_cost 显著超 0.5 SD（判别性验证阳性）。
输出: results/gse144600_liver_validation.csv,
      figures/fig_gse144600_validation.png
"""
from __future__ import annotations

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu

DIR = r"D:\code\bioinformatics\repro"
RAW = rf"{DIR}\data\raw\GSE144600"
SIG = rf"{DIR}\results\maca_tissue_aging_signatures.csv"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
ID_COST_MAX = 0.5
MIN_CT_N = 30

# 肝 rough 类型 marker（Hishida 2022 + 标准肝 marker）
MARKERS = {
    "hepatocyte": ["Alb", "Ttr", "Apob", "Cyp2e1", "Asgr1", "Hnf4a", "Tdo2",
                   "Serpina1c", "Arg1", "Cyp1a2"],
    "cholangiocyte": ["Krt19", "Krt7", "Sox9", "Epcam", "Cldn10"],
    "endothelial": ["Pecam1", "Cldn5", "Kdr", "Emcn"],
    "kupffer": ["Adgre1", "C1qa", "C1qb", "Lyz2", "Cd68"],
    "stellate": ["Col1a1", "Dcn", "Acta2", "Rgs5"],
    "immune": ["Cd3e", "Nkg7", "Cd8a", "Coro1a", "Ms4a1"],
    "lsec_like": ["Clec4g", "Fcgr2b", "Vwf"],
}
# 祖分（去分化标志：导管/双能祖细胞程序）
PROGENITOR_SCORES = ["score_cholangiocyte"]
# 增殖得分单独记录
PROLIF = ["Mki67", "Top2a", "Pcna", "Ube2c", "Ccna2"]


def main():
    adatas = {}
    for cond, fn in [("minusDox", "minusDox.h5"), ("plusDox", "plusDox.h5")]:
        a = sc.read_10x_h5(rf"{RAW}\{fn}")
        a.var_names_make_unique()
        a.obs["condition"] = cond
        adatas[cond] = a
        print(f"{cond}: {a.shape}")
    a = ad.concat([adatas["minusDox"], adatas["plusDox"]],
                  label="condition", keys=["minusDox", "plusDox"],
                  index_unique="-")
    a.var["mt"] = a.var_names.str.startswith(("mt-", "Mt-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = a.n_obs
    ng = a.obs["n_genes_by_counts"]
    a = a[(ng >= 200) & (ng <= 6000)
          & (a.obs["pct_counts_mt"] <= 15)].copy()
    print(f"QC: {n0} -> {a.n_obs}")

    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    raw_log = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)

    # marker 得分
    for ct, genes in MARKERS.items():
        gg = [g for g in genes if g in a.var_names]
        sc.tl.score_genes(a, gg, score_name=f"score_{ct}")
    sc.tl.score_genes(a, [g for g in PROLIF if g in a.var_names],
                      score_name="score_prolif")
    score_cols = [f"score_{ct}" for ct in MARKERS]
    scores = a.obs[score_cols]
    ct_idx = scores.values.argmax(axis=1)
    a.obs["ct_rough"] = pd.Categorical([list(MARKERS)[i] for i in ct_idx])
    print(a.obs["ct_rough"].value_counts().to_string())

    # A 轴签名（MACA 肝）
    sig = pd.read_csv(SIG)
    ls = sig[sig["organ"] == "liver"]
    up = [g for g in ls.loc[ls["direction"] == "up", "gene"]
          if g in a.var_names]
    dn = [g for g in ls.loc[ls["direction"] == "down", "gene"]
          if g in a.var_names]
    sc.tl.score_genes(a, up, score_name="sig_up")
    sc.tl.score_genes(a, dn, score_name="sig_down")
    a.obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)
    print(f"肝签名基因命中: up {len(up)}/200, down {len(dn)}/200")

    obs = a.obs
    rows = []
    for ct, grp in obs.groupby("ct_rough", observed=True):
        m = grp[grp["condition"] == "minusDox"]["sig_score"]
        p = grp[grp["condition"] == "plusDox"]["sig_score"]
        if len(m) < MIN_CT_N or len(p) < MIN_CT_N:
            continue
        sd_ref = m.std() if m.std() > 1e-6 else 1e-6
        # A 轴变化（Dox+ vs Dox-，正=更老方向）
        a_shift = float((p.median() - m.median()) / sd_ref)
        u, pv = mannwhitneyu(p, m, alternative="two-sided")
        # identity_cost：主谱系 own_loss + 祖分 prog_gain + 增殖获得
        comps = {}
        prim = f"score_{ct}"
        sd_o = grp[grp["condition"] == "minusDox"][prim].astype(float).std()
        om = grp[grp["condition"] == "minusDox"][prim].astype(float).mean()
        pm = grp[grp["condition"] == "plusDox"][prim].astype(float).mean()
        if sd_o > 1e-6:
            comps[f"own_loss({ct})"] = (om - pm) / sd_o
        for c in PROGENITOR_SCORES + ["score_prolif"]:
            if c == prim:
                continue
            s = grp[grp["condition"] == "minusDox"][c].astype(float).std()
            if s < 1e-6:
                continue
            o2 = grp[grp["condition"] == "minusDox"][c].astype(float).mean()
            p2 = grp[grp["condition"] == "plusDox"][c].astype(float).mean()
            comps[f"gain({c[6:]})"] = (p2 - o2) / s
        id_cost = max(comps.values()) if comps else np.nan
        id_line = max(comps, key=comps.get) if comps else None
        rows.append({
            "ct": ct, "n_minusDox": len(m), "n_plusDox": len(p),
            "minus_median": round(float(m.median()), 3),
            "plus_median": round(float(p.median()), 3),
            "A_axis_shift_SD": round(a_shift, 3),
            "plus_vs_minus_p": float(pv),
            "identity_cost": round(float(id_cost), 3),
            "identity_cost_line": id_line,
            "frame_judgement": ("identity_break"
                                if id_cost >= ID_COST_MAX else "within_window"),
        })
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\gse144600_liver_validation.csv", index=False)
    print("\n=== GSE144600 肝 4F ±Dox（判别性验证） ===")
    print(df.to_string(index=False))
    n_break = int((df["frame_judgement"] == "identity_break").sum())
    print(f"\n框架判为身份破坏: {n_break}/{len(df)} 类型 "
          f"(预期 4F 诱导为高身份代价场景)")
    hep = df[df["ct"] == "hepatocyte"]
    if len(hep):
        h = hep.iloc[0]
        print(f"hepatocyte: identity_cost={h['identity_cost']} "
              f"({h['identity_cost_line']}), A_shift={h['A_axis_shift_SD']}")

    # 图：identity_cost vs A 轴移动
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    x = df["identity_cost"].clip(upper=2.0)
    y = df["A_axis_shift_SD"].clip(-2, 3)
    ax.axvline(ID_COST_MAX, ls="--", c="gray", lw=1)
    ax.scatter(x, y, c=np.where(df["frame_judgement"] == "identity_break",
                                "#c44e52", "#2ca02c"), s=50, zorder=3)
    for _, r in df.iterrows():
        ax.annotate(r["ct"], (min(r["identity_cost"], 2.0),
                              min(max(r["A_axis_shift_SD"], -2), 3)),
                    fontsize=7, xytext=(4, 2), textcoords="offset points")
    ax.set_xlabel("Identity cost (lineage-score shift / minusDox SD)")
    ax.set_ylabel("A-axis shift (SD, plus vs minus Dox)")
    ax.set_title("GSE144600 liver 4F induction: framework discriminates\n"
                 "(expected: high identity cost under sustained 4F)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_gse144600_validation.png")
    plt.close(fig)
    print(f"已存 {RES}\\gse144600_liver_validation.csv "
          f"+ {FIG}\\fig_gse144600_validation.png")


if __name__ == "__main__":
    main()
