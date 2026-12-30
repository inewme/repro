"""跨干预定量总图：identity cost × A 轴复位 的统一象限图 + 群体层干预阶梯。

目的（ED 图）：把论文中全部干预数据点汇总到一张「身份代价 × A 轴复位」总图，
展示框架对干预的判别行为（safe / identity-break / no-reset）跨干预类型一致。

口径统一：
- 单细胞层（panel a）：x = identity_cost（SD，参照各库自身对照分布），
  y = A 轴位移（SD，负 = 向年轻复位）。
  - OSKM SVZ 脉冲（GSE224438 靶向队列）：A_shift_SD = (median_rp - median_oc)
    / SD(old_control)，签名 = 冻结脑衰老签名（brain_aging_signature.csv top200
    up/dn，与 12 脚本同口径）；identity_cost 直接取 17 脚本 score_system_v1.csv。
  - 4F 持续诱导（GSE144600 肝）：gse144600_liver_validation.csv 原值。
  - Perturb-seq（Sengstack，人成纤维细胞）：perturbseq_tf_framework_map.csv
    （A_shift 已是 SD，NT 参照）；4 个原文验证 TF 高亮，其余灰色云。
- 群体层（panel b）：A 轴效应 Δ（SD 或 Stouffer z，向年轻为负），逐干预
  横向阶梯（lollipop），显著性着色；identity cost 在 bulk 层不可测，如实注明。

输出: results/crossintervention_quant_map.csv + figures/ED_crossinterv_quant_map.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
N_HALF = 200

plt.rcParams["font.size"] = 8
C_SAFE, C_BREAK, C_NR = "#27ae60", "#c0392b", "#95a5a6"
C_OSKM, C_4F, C_TF = "#2c7fb8", "#d95f02", "#8e44ad"

# ------------------------------------------------------------------
# Part 1: OSKM 逐类型 A 轴 SD 位移（冻结签名重算，参照 old_control SD）
# ------------------------------------------------------------------
def oskm_a_shift_sd() -> pd.DataFrame:
    sig = pd.read_csv(rf"{RES}\brain_aging_signature.csv", index_col=0)
    up = list(sig.sort_values("rho_resid_age", ascending=False).head(N_HALF).index)
    dn = list(sig.sort_values("rho_resid_age").head(N_HALF).index)
    a = sc.read_h5ad(rf"{DIR}\data\processed\GSE224438_qc.h5ad")
    up_i = [g for g in up if g in a.var_names]
    dn_i = [g for g in dn if g in a.var_names]
    sc.tl.score_genes(a, up_i, score_name="sig_up", use_raw=False)
    sc.tl.score_genes(a, dn_i, score_name="sig_down", use_raw=False)
    a.obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)
    obs = a.obs
    rows = []
    conds = ("young_control", "old_control", "old_reprogrammed")
    for ct, grp in obs.groupby("celltype_rough", observed=True):
        grp = grp[grp["condition"].isin(conds)]
        oc = grp[grp["condition"] == "old_control"]["sig_score"].astype(float)
        rp = grp[grp["condition"] == "old_reprogrammed"]["sig_score"].astype(float)
        yc = grp[grp["condition"] == "young_control"]["sig_score"].astype(float)
        if len(rp) < 20 or len(oc) < 20:
            continue
        sd_oc = float(oc.std(ddof=1))
        rows.append({
            "intervention": "OSKM_pulse_SVZ", "unit": ct,
            "n_oc": len(oc), "n_rp": len(rp), "n_yc": len(yc),
            "A_shift_SD": round(float(rp.median() - oc.median()) / sd_oc, 3),
            "shift_to_young": round(float(rp.median() - oc.median())
                                    / (yc.median() - oc.median() + 1e-12), 3),
        })
    del a, obs
    return pd.DataFrame(rows)


def build_single_cell_layer() -> pd.DataFrame:
    oskm = oskm_a_shift_sd()
    chk = pd.read_csv(rf"{RES}\score_system_v1.csv")[
        ["ct", "shift_to_young", "identity_cost", "safe_window"]]
    m = oskm.merge(chk, left_on="unit", right_on="ct", suffixes=("_new", "_v1"))
    m["shift_to_young"] = m["shift_to_young_new"]
    m["identity_cost"] = m["identity_cost"]
    m["judgment"] = np.where(
        (m.A_shift_SD < 0) & (m.identity_cost < 0.5), "safe",
        np.where(m.identity_cost >= 0.5, "identity_break", "no_reset"))
    m["dataset"] = "GSE224438 targeted SVZ (Xu 2024)"

    f4 = pd.read_csv(rf"{RES}\gse144600_liver_validation.csv")
    f4 = f4.rename(columns={"ct": "unit", "A_axis_shift_SD": "A_shift_SD"})[
        ["unit", "A_shift_SD", "identity_cost", "frame_judgement"]]
    f4["intervention"] = "4F_sustained_liver"
    f4["judgment"] = f4["frame_judgement"]
    f4["dataset"] = "GSE144600 liver (4F +Dox)"
    f4["n_oc"] = f4["n_rp"] = f4["n_yc"] = f4["shift_to_young"] = np.nan
    f4["ct"] = f4["safe_window"] = np.nan

    tf = pd.read_csv(rf"{RES}\perturbseq_tf_framework_map.csv")
    tf = tf.rename(columns={"pert": "unit", "A_shift": "A_shift_SD"})[
        ["unit", "A_shift_SD", "identity_cost", "safety_call"]]
    tf["intervention"] = "TF_perturbseq_fibroblast"
    tf["judgment"] = tf["safety_call"]
    tf["dataset"] = "Sengstack Perturb-seq IMR90 (400 TF)"
    tf["n_oc"] = tf["n_rp"] = tf["n_yc"] = tf["shift_to_young"] = np.nan
    tf["ct"] = tf["safe_window"] = np.nan

    cols = ["intervention", "unit", "dataset", "A_shift_SD", "identity_cost",
            "judgment", "n_oc", "n_rp", "n_yc", "shift_to_young",
            "ct", "safe_window"]
    out = pd.concat([m[cols], f4[cols], tf[cols]], ignore_index=True)
    out.to_csv(rf"{RES}\crossintervention_quant_map_singlecell.csv", index=False)
    # sanity: OSKM shift_to_young 与 17 脚本一致性
    d = (m["shift_to_young_new"] - m["shift_to_young_v1"]).abs().max()
    print(f"[sanity] OSKM shift_to_young max |diff| vs score_system_v1 = {d:.3f}")
    return out


# ------------------------------------------------------------------
# Part 2: 群体层干预阶梯（paper_core_numbers.md 溯源值）
# ------------------------------------------------------------------
BULK_ROWS = [
    # (干预, 数据集, Δ 向年轻(SD/z), p, n, 注记)
    ("P16-OSK mouse (4 tissues)", "GSE201710 bulk", 0.061, 0.88, "Stouffer -0.06; per-tissue +0.006/+0.002/-0.121/+0.356"),
    ("EZH2 CRISPRa liver", "Sengstack PNAS bulk", 0.341, 0.023, "axis effect reverse (+0.341, older); gene-pattern R_rej=-0.206"),
    ("P16-OSK IMR90 (IFN axis)", "GSE201710 human", -2.130, 2.9e-6, "D125 P16OSK vs GFP; MHC-II -0.87 ns"),
    ("Rapamycin+Acarbose lifelong (F)", "GSE292884 ITP", -0.641, 0.025, "reset_frac 0.78; male rf 0.22 ns"),
    ("Late-start rapamycin (Stouffer z)", "GSE292884 ITP", -2.10, 0.036, "cross-sex Stouffer Z=-2.10; unit=z not SD"),
    ("HSC lifelong CR", "GSE284988", -0.287, 0.005, "CR_young_effect -0.231 also (diet program caveat)"),
    ("CR 8-week", "GSE299228", 0.172, 0.5, "all 8-week interventions ns"),
    ("Rapamycin 8-week", "GSE299228", -0.067, 0.8, "short-interval tier"),
    ("Metformin 8-week", "GSE299228", -0.128, 0.7, "short-interval tier"),
    ("Parabiosis (14-tissue pseudobulk, z)", "GSE193093", -1.149, 0.125, "10/14 tissues HA<IA; Stouffer z=-1.149 direction rejuv"),
    ("Parabiosis (endothelial, ct-res.)", "GSE193093", -1.800, 0.036, "Stouffer z across tissues (unit: z not SD)"),
    ("LINCS p38a inhibitors (top-12 4/4)", "LINCS L1000 Phase-2", -0.083, 2.2e-6, "enrichment p (hypergeometric); shallow conn"),
]


def build_bulk_layer() -> pd.DataFrame:
    rows = []
    for name, ds, delta, p, note in BULK_ROWS:
        rows.append({
            "intervention": name, "dataset": ds, "tier": "bulk/population",
            "A_effect_toward_young": delta, "p_value": p,
            "significant": p < 0.05, "identity_cost": np.nan,
            "note": note,
        })
    df = pd.DataFrame(rows)
    sc_df = pd.read_csv(rf"{RES}\crossintervention_quant_map_singlecell.csv")
    sc_df["tier"] = "single-cell"
    sc_df["p_value"] = np.nan
    sc_df["significant"] = np.nan
    sc_df["A_effect_toward_young"] = sc_df["A_shift_SD"]
    sc_df["note"] = sc_df["judgment"]
    sc_df = sc_df[["intervention", "dataset", "tier",
                   "A_effect_toward_young", "p_value", "significant",
                   "identity_cost", "note"]]
    out = pd.concat([df, sc_df], ignore_index=True)
    out.to_csv(rf"{RES}\crossintervention_quant_map.csv", index=False)
    return out


# ------------------------------------------------------------------
# Part 3: 总图
# ------------------------------------------------------------------
def plot_fig(sc_df: pd.DataFrame, bulk_df: pd.DataFrame):
    fig = plt.figure(figsize=(13.0, 5.6), dpi=110)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.30,
                          left=0.06, right=0.985, top=0.90, bottom=0.13)

    # panel a: 单细胞层象限
    ax = fig.add_subplot(gs[0, 0])
    oskm = sc_df[sc_df.intervention == "OSKM_pulse_SVZ"]
    f4 = sc_df[sc_df.intervention == "4F_sustained_liver"]
    tf = sc_df[sc_df.intervention == "TF_perturbseq_fibroblast"]

    ax.axvspan(0, 0.5, color=C_SAFE, alpha=0.08, zorder=0)
    ax.axhspan(-0.75, 0, xmin=0.0, xmax=0.5 / 3.0, color=C_SAFE, alpha=0.08, zorder=0)
    ax.axhline(0, color="k", lw=0.6, ls="--")
    ax.axvline(0.5, color="k", lw=0.6, ls="--")

    nr = tf[tf.judgment == "no_reset"]
    ax.scatter(nr.identity_cost, nr.A_shift_SD, s=8, c=C_NR, alpha=0.35, lw=0,
               label="TF no-reset (n=%d)" % len(nr))
    sf = tf[tf.judgment == "safe"]
    ax.scatter(sf.identity_cost, sf.A_shift_SD, s=14, c=C_TF, alpha=0.55, lw=0.3,
               edgecolors="none", label="TF safe (n=%d)" % len(sf))
    ax.scatter(oskm.A_shift_SD * 0 + oskm.identity_cost, oskm.A_shift_SD,
               s=52, c=C_OSKM, marker="o", edgecolors="k", lw=0.5,
               label="OSKM pulse, SVZ (per ct)")
    ax.scatter(f4.identity_cost, f4.A_shift_SD, s=52, c=C_4F, marker="s",
               edgecolors="k", lw=0.5, label="Sustained 4F, liver (per ct)")
    val = tf[tf.unit.isin(["CRI_ZFX", "CRA_E2F3", "CRA_EZH2", "CRI_STAT3"])]
    ax.scatter(val.identity_cost, val.A_shift_SD, s=95, marker="*", c="#8e44ad",
               edgecolors="k", lw=0.5, zorder=5,
               label="Validated TFs (4/4)")
    for _, r in oskm.iterrows():
        if r.unit in ("microglia", "neuron", "qNSC", "astrocyte", "proliferating"):
            ax.annotate(r.unit, (r.identity_cost, r.A_shift_SD),
                        textcoords="offset points", xytext=(5, 3),
                        fontsize=6, color=C_OSKM)
    for _, r in f4.iterrows():
        ax.annotate(r.unit, (r.identity_cost, r.A_shift_SD),
                    textcoords="offset points", xytext=(5, 3),
                    fontsize=6, color=C_4F)
    ax.text(0.03, 0.62, "safe window\n(cost < 0.5 SD,\nA-shift < 0)", fontsize=6.5,
            color="#1e8449", va="top",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1e8449", alpha=0.85))
    ax.text(1.85, 1.35, "4F: A-shift UP\n+ identity break\n(dedifferentiation /\nstress direction)",
            fontsize=6.2, color="#b35a00", ha="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="#fdf3e7", ec="#d95f02", alpha=0.9))
    ax.set_xlabel("Identity cost (SD, dataset-internal reference)")
    ax.set_ylabel("A-axis shift (SD; negative = reset toward young)")
    ax.set_xlim(-0.3, 3.1)
    ax.set_ylim(-1.0, 1.95)
    ax.legend(fontsize=6.3, loc="upper right", framealpha=0.92)
    ax.set_title("a  Single-cell interventions: one map separates safe / break / no-reset",
                 fontweight="bold", fontsize=10, loc="left", pad=3)

    # panel b: 群体层阶梯
    ax = fig.add_subplot(gs[0, 1])
    bb = bulk_df[bulk_df.tier == "bulk/population"].sort_values(
        "A_effect_toward_young")
    y = np.arange(len(bb))
    colors = ["#27ae60" if (r.p_value < 0.05 and r.A_effect_toward_young < 0)
              else "#c0392b" if r.p_value < 0.05 else "#95a5a6"
              for _, r in bb.iterrows()]
    for i, (_, r) in enumerate(bb.iterrows()):
        ax.plot([0, r.A_effect_toward_young], [i, i], color=colors[i], lw=1.4,
                alpha=0.85, solid_capstyle="round")
        ax.scatter(r.A_effect_toward_young, i, s=34, c=colors[i],
                   edgecolors="k", lw=0.4, zorder=3)
    ax.axvline(0, color="k", lw=0.8, ls="--")
    # OSKM 单细胞复位带（参照）
    oskm_rng = (oskm.A_shift_SD.min(), oskm.A_shift_SD.max())
    ax.axvspan(oskm_rng[0], oskm_rng[1], color=C_OSKM, alpha=0.10, zorder=0)
    ax.text(oskm_rng[0] - 0.05, len(bb) - 0.4, "OSKM per-ct reset range",
            fontsize=6, color=C_OSKM, ha="right")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.intervention}\n[p={r.p_value:g}]"
                        for _, r in bb.iterrows()], fontsize=5.6)
    ax.set_xlabel("Population-level A-axis effect (SD/z toward young; negative = reset)")
    ax.set_xlim(-2.6, 0.9)
    ax.set_title("b  Population-level interventions: reset dose ladder",
                 fontweight="bold", fontsize=10, loc="left", pad=3)

    fig.suptitle("Cross-intervention quantitative map: identity cost vs A-axis reset "
                 "(all interventions, unified axes)", fontsize=11, fontweight="bold")
    fig.savefig(rf"{FIG}\ED_crossinterv_quant_map.png", bbox_inches="tight")
    plt.close(fig)
    print("saved ED_crossinterv_quant_map.png")


if __name__ == "__main__":
    sc_df = build_single_cell_layer()
    bulk_df = build_bulk_layer()
    plot_fig(sc_df, bulk_df)
    print(sc_df.groupby(["intervention", "judgment"]).size().to_string())
