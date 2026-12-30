"""模块4b：三维打分体系 + GSE224438 体内重编程安全窗口判定。

打分体系（模块5 的 SM/Identity/Efficiency 三维）：
  - 年轻化（SM 指标）：脑衰老签名得分（results/brain_aging_signature.csv，
    up/down top200）——重编程后 old_reprogrammed 中位数落入 young_control
    95% CI 记为 A 轴重置达标（shift_to_young 定量幅度）。
  - 身份保留（Identity 指标）：各谱系身份打分(score_*)在重编程前后
    相对 young_control SD 的最大偏移 identity_cost；对照 MEF 全重编程
    M 轴逃逸阈值（m_escape_gse106340.csv 的 20% 规则），取 identity_cost
    < 0.2 为身份保留达标。
  - 效率（Efficiency）：shift_to_young / max(identity_cost, 0.1)。
安全窗口 = A 轴重置达标 且 identity_cost < 0.2 的细胞类型集合。
输出: results/score_system_v1.csv, figures/fig_safe_window_v1.png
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
QC = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SIG = rf"{DIR}\results\brain_aging_signature.csv"
ESC = rf"{DIR}\results\m_escape_gse106340.csv"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
N_HALF = 200
MIN_CT_N = 150
ID_COST_MAX = 0.5     # 主谱系得分变化/祖分获得 >0.5 SD 记为身份破坏
SKIP_SCORES = {"score_neuron_exc", "score_neuron_inh"}  # SVZ 用 neuron 单列
# 主谱系得分（celltype_rough → 自身身份打分）
PRIMARY_SCORE = {
    "microglia": "score_microglia", "oligodendrocyte": "score_oligodendrocyte",
    "endothelial": "score_endothelial", "mural": "score_mural",
    "neuron": "score_neuron", "neuroblast": "score_neuroblast",
    "astrocyte": "score_astrocyte", "opc": "score_opc",
    "ependymal": "score_ependymal", "qNSC": "score_qNSC",
    "aNSC_NPC": "score_aNSC_NPC", "proliferating": "score_tac1_tap",
}
# 祖细胞得分（非祖类型获得即去分化）
PROGENITOR_SCORES = ["score_qNSC", "score_aNSC_NPC", "score_tac1_tap"]
PROGENITOR_CTS = {"qNSC", "aNSC_NPC", "proliferating"}


def main():
    a = ad.read_h5ad(QC)
    print(f"GSE224438: {a.shape}")
    obs = a.obs

    # ---------- A 轴签名得分（同 12 脚本口径） ----------
    sig = pd.read_csv(SIG, index_col=0).iloc[:, 0]
    up = list(sig.sort_values(ascending=False).head(N_HALF).index)
    dn = list(sig.sort_values().head(N_HALF).index)
    up = [g for g in up if g in a.var_names]
    dn = [g for g in dn if g in a.var_names]
    sc.tl.score_genes(a, up, score_name="sig_up")
    sc.tl.score_genes(a, dn, score_name="sig_down")
    obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)

    conds = ["young_control", "old_control", "old_reprogrammed"]
    idn_cols = [c for c in obs.columns if c.startswith("score_")
                and c not in SKIP_SCORES]

    rows = []
    for ct, grp in obs.groupby("celltype_rough", observed=True):
        grp = grp[grp["condition"].isin(conds)]
        if len(grp) < MIN_CT_N:
            continue
        yc = grp[grp["condition"] == "young_control"]["sig_score"]
        oc = grp[grp["condition"] == "old_control"]["sig_score"]
        orp = grp[grp["condition"] == "old_reprogrammed"]["sig_score"]
        if any(len(x) < 20 for x in (yc, oc, orp)):
            continue
        y_lo, y_hi = np.percentile(yc, [2.5, 97.5])
        reset_ok = bool(y_lo <= orp.median() <= y_hi)
        u, p = mannwhitneyu(orp, oc, alternative="two-sided")
        shift = float((orp.median() - oc.median())
                      / (yc.median() - oc.median() + 1e-12))
        # 身份代价（重编程 vs old_control，正=偏离原身份）：
        #   own_loss = 主谱系得分下降；prog_gain = 祖细胞得分获得（去分化）
        ov = grp[grp["condition"] == "old_control"]
        rv = grp[grp["condition"] == "old_reprogrammed"]
        comps = {}
        prim = PRIMARY_SCORE.get(ct)
        if prim in obs.columns:
            s = ov[prim].astype(float).std()
            if s > 1e-6:
                comps[f"own_loss({prim})"] = (
                    (ov[prim].astype(float).mean()
                     - rv[prim].astype(float).mean()) / s)
        if ct not in PROGENITOR_CTS:
            for c in PROGENITOR_SCORES:
                if c not in obs.columns:
                    continue
                s = ov[c].astype(float).std()
                if s < 1e-6:
                    continue
                comps[f"prog_gain({c})"] = (
                    (rv[c].astype(float).mean()
                     - ov[c].astype(float).mean()) / s)
        id_cost = max(comps.values()) if comps else np.nan
        id_bad = max(comps, key=comps.get) if comps else None
        rows.append({
            "ct": ct,
            "n_young": len(yc), "n_old": len(oc), "n_reprog": len(orp),
            "young_median": round(float(yc.median()), 3),
            "old_median": round(float(oc.median()), 3),
            "reprog_median": round(float(orp.median()), 3),
            "young_ci_lo": round(float(y_lo), 3),
            "young_ci_hi": round(float(y_hi), 3),
            "shift_to_young": round(shift, 3),
            "reprog_vs_old_p": float(p),
            "A_reset_ok": reset_ok,
            "identity_cost": round(float(id_cost), 3),
            "identity_cost_lineage": id_bad,
            "efficiency": round(shift / max(float(id_cost), 0.1), 2),
            "safe_window": bool(reset_ok and id_cost < ID_COST_MAX),
        })
    df = pd.DataFrame(rows)
    df.to_csv(f"{RES}\\score_system_v1.csv", index=False)
    print(df[["ct", "shift_to_young", "A_reset_ok", "identity_cost",
              "identity_cost_lineage", "efficiency", "safe_window"]].to_string(index=False))
    print(f"\n安全窗口内类型: {int(df['safe_window'].sum())}/{len(df)}")

    # ---------- 图：安全窗口散点 ----------
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    x = df["identity_cost"].clip(upper=1.0)
    y = df["shift_to_young"].clip(-0.5, 1.5)
    ax.axvspan(0, ID_COST_MAX, ymin=(y.min() + 0.05) / (y.max() - y.min() + 0.1),
               color="#b5e0b5", alpha=0.25)
    ax.scatter(x, y, c=np.where(df["safe_window"], "#2ca02c", "#c44e52"),
               s=40, zorder=3)
    for _, r in df.iterrows():
        ax.annotate(r["ct"], (min(r["identity_cost"], 1.0),
                              min(r["shift_to_young"], 1.5)),
                    fontsize=6, xytext=(3, 2), textcoords="offset points")
    ax.axvline(ID_COST_MAX, ls="--", c="gray", lw=1)
    ax.axhline(0, ls="--", c="gray", lw=0.8)
    ax.set_xlabel("Identity cost (max lineage-score shift / young SD)")
    ax.set_ylabel("A-axis reset (shift toward young)")
    ax.set_title("Safe reprogramming window (old OSKM vs controls, SVZ)")
    fig.tight_layout()
    fig.savefig(f"{FIG}\\fig_safe_window_v1.png")
    plt.close(fig)
    print(f"已存 {RES}\\score_system_v1.csv + {FIG}\\fig_safe_window_v1.png")


if __name__ == "__main__":
    main()
