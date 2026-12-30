# -*- coding: utf-8 -*-
"""P23 走廊分析 (ii)：SVZ 统一度量走廊 + 全重编程边界统一尺度（task107）。

目标：把 SVZ targeted 队列的 M 位移与 A 复位放到与全重编程 M-escape 同一
肾参照 z 尺度下，给出每类型 (ΔM, R_SM, identity cost) 走廊，并检验
"高 identity cost 类型是否向幼稚方向偏移"。

口径：
  - SVZ targeted 22,632 细胞 → 真实 counts 层 → m_axis_kidney_v2 投影
    （同 scripts/79_a1_anchor_convergence.py）→ 肾参照 z（A1 冻结 mu/sd）；
  - M_coord = 5 维 z 均值；d5 = 到冻结锚点质心距离；escape = 到该类型
    old_control 质心的 5 维欧氏距离（肾参照 z）；
  - A 复位/identity cost 逐字取冻结 results/score_system_v1.csv
    （shift_to_young 即相对 3 月龄 young（性成熟刚达成参照）的复位分数 R_SM）；
  - 统一边界：GSE106340（D0/D8/iPSC，serum；另 2i iPSC）在肾参照 z 下重算
    M-escape，边界 = 0.2 × iPSC 中位 escape（20% 规则，与 16 脚本同定义，
    仅换成肾参照 z 以便与 SVZ 同一尺度）。
输出：results/svz_m_subspace_v1.npz（逐细胞 z，供复用）
      results/svz_corridor.csv, results/svz_corridor_summary.txt
      results/unified_m_escape_boundary.csv
"""
from __future__ import annotations

import gc
import os
import warnings

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scvi
from scipy.stats import mannwhitneyu, spearmanr

warnings.filterwarnings("ignore")
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
SVZ = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
G106 = rf"{DIR}\data\processed\GSE106340_qc.h5ad"
A1_CSV = rf"{DIR}\results\a1_anchor_convergence_svz.csv"
SCORE_CSV = rf"{DIR}\results\score_system_v1.csv"
RES = rf"{DIR}\results"

M_DIMS = [0, 3, 10, 8, 1]
MU = np.array([-0.516121, -0.653224, -0.603531, -0.065008, 0.218255])
SD = np.array([1.398168, 1.074271, 1.280342, 0.97179, 1.09015])
CENTROID = np.array([-0.62166, -0.174291, -0.421798, 0.071191, 0.496037])
CZ_MEAN = float(CENTROID.mean())
CONDS = ["young_control", "old_control", "old_reprogrammed"]
TARGETED_GSM = ["GSM7022371", "GSM7022372", "GSM7022373",
                "GSM7022374", "GSM7022375", "GSM7022376"]
CT_MAP_SVZ = {
    "microglia": "macrophage", "endothelial": "endothelial",
    "mural": "mesangial", "astrocyte": "rare_others",
    "oligodendrocyte": "rare_others", "opc": "rare_others",
    "neuron": "rare_others", "neuroblast": "rare_others",
    "qNSC": "rare_others", "aNSC_NPC": "rare_others",
    "proliferating": "rare_others", "tac1_tap": "rare_others",
    "ependymal": "rare_others",
}
MIN_N = 20
CAP = 3000
RNG = np.random.default_rng(0)


def encode_query(a: ad.AnnData, counts_mat, ct_map: dict | None = None,
                 batch_label: str = "TMS"):
    """同 scripts/79 encode_query：prepare_query_anndata → SCVI.load → latent。"""
    b = a.copy()
    counts = counts_mat.astype(np.float32)
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    b.X = counts
    b.layers["counts"] = counts
    if ct_map is not None:
        b.obs["ct"] = b.obs["celltype_rough"].astype(str).map(ct_map).fillna(
            "rare_others")
    b.obs["dataset"] = batch_label
    scvi.model.SCVI.prepare_query_anndata(b, MODEL_DIR)
    m = scvi.model.SCVI.load(MODEL_DIR, adata=b)
    lat = m.get_latent_representation()
    del m, b
    gc.collect()
    return np.asarray(lat, dtype=np.float64)


def project_svz():
    cache = rf"{RES}\svz_m_subspace_v1.npz"
    if os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        meta = pd.DataFrame({"celltype_rough": d["ct"].astype(str),
                             "condition": d["cond"].astype(str)})
        print(f"[svz] loaded cache {cache} {d['z'].shape}", flush=True)
        return d["z"].astype(np.float64), meta
    a = ad.read_h5ad(SVZ, backed="r")
    mask = a.obs["condition"].isin(CONDS)
    assert set(a.obs.loc[mask, "gsm"].unique()) <= set(TARGETED_GSM)
    sub = a[mask].to_memory()
    a.file.close()
    print(f"[svz] targeted {sub.n_obs} cells", flush=True)
    lat = encode_query(sub, sub.layers["counts"], CT_MAP_SVZ)
    z = (lat[:, M_DIMS].astype(np.float64) - MU[None, :]) / SD[None, :]
    meta = sub.obs[["condition", "celltype_rough"]].copy()
    meta["celltype_rough"] = meta["celltype_rough"].astype(str)
    meta["condition"] = meta["condition"].astype(str)
    np.savez_compressed(
        rf"{RES}\svz_m_subspace_v1.npz",
        z=z.astype(np.float32),
        ct=meta["celltype_rough"].to_numpy().astype(str),
        cond=meta["condition"].to_numpy().astype(str))
    print(f"[svz] saved svz_m_subspace_v1.npz {z.shape}", flush=True)
    return z, meta.reset_index(drop=True)


def project_gse106340():
    a = ad.read_h5ad(G106, backed="r")
    obs = a.obs
    tp = obs["tp"].astype(str).to_numpy()
    route = obs["route"].astype(str).to_numpy()
    idx = []
    for t in ["D0", "D8", "iPSC"]:
        for r in ["serum", "2i"]:
            m = np.where((tp == t) & (route == r))[0]
            if len(m) == 0:
                continue
            take = m if len(m) <= CAP else RNG.choice(m, CAP, replace=False)
            idx.append(take)
    idx = np.concatenate(idx)
    sub = a[idx].to_memory()
    a.file.close()
    sub.obs["ct"] = "fibroblast"
    lat = encode_query(sub, sub.layers["counts"], ct_map=None)
    z = (lat[:, M_DIMS].astype(np.float64) - MU[None, :]) / SD[None, :]
    meta = sub.obs[["tp", "route"]].copy()
    meta["tp"] = meta["tp"].astype(str)
    meta["route"] = meta["route"].astype(str)
    return z, meta.reset_index(drop=True)


def main():
    # ---------- 1. SVZ 投影 ----------
    z, meta = project_svz()
    M_coord = z.mean(axis=1)
    d5 = np.sqrt(((z - CENTROID[None, :]) ** 2).sum(axis=1))
    meta["M_coord"] = M_coord
    meta["d5"] = d5

    # 逐类型 escape（到 old_control 质心）
    rows = []
    for ct, g in meta.groupby("celltype_rough"):
        old = g[g["condition"] == "old_control"]
        if len(old) < MIN_N:
            continue
        old_cent = z[old.index.to_numpy()].mean(axis=0)
        e = np.sqrt(((z[g.index.to_numpy()] - old_cent[None, :]) ** 2).sum(axis=1))
        g = g.assign(escape=e)
        rec = {"ct": ct}
        for cond in CONDS:
            gg = g[g["condition"] == cond]
            rec[f"n_{cond}"] = len(gg)
            rec[f"med_M_{cond}"] = round(float(gg["M_coord"].median()), 4)
            rec[f"med_d5_{cond}"] = round(float(gg["d5"].median()), 4)
            rec[f"med_escape_{cond}"] = round(float(gg["escape"].median()), 4)
        rec["dM_reprog_old"] = round(rec["med_M_old_reprogrammed"] - rec["med_M_old_control"], 4)
        rec["dd5_reprog_old"] = round(rec["med_d5_old_reprogrammed"] - rec["med_d5_old_control"], 4)
        rec["dE_reprog_old"] = round(rec["med_escape_old_reprogrammed"] - rec["med_escape_old_control"], 4)
        rec["dE_young_old"] = round(rec["med_escape_young_control"] - rec["med_escape_old_control"], 4)
        if len(g[g["condition"] == "old_control"]) >= MIN_N and \
                len(g[g["condition"] == "old_reprogrammed"]) >= MIN_N:
            u, p = mannwhitneyu(
                g[g["condition"] == "old_reprogrammed"]["escape"],
                g[g["condition"] == "old_control"]["escape"],
                alternative="two-sided")
            rec["p_escape_reprog_vs_old"] = float(p)
            u2, p2 = mannwhitneyu(
                g[g["condition"] == "old_reprogrammed"]["M_coord"],
                g[g["condition"] == "old_control"]["M_coord"],
                alternative="two-sided")
            rec["p_M_reprog_vs_old"] = float(p2)
        rows.append(rec)
    svz = pd.DataFrame(rows)

    # 与 A1 冻结逐类型中位核对
    a1 = pd.read_csv(A1_CSV)
    a1s = a1[["ct", "med_M_old", "med_M_reprog", "med_d5_old"]].rename(
        columns={"med_M_old": "med_M_old_a1", "med_M_reprog": "med_M_reprog_a1",
                 "med_d5_old": "med_d5_old_a1"})
    chk = svz.merge(a1s, on="ct", how="inner")
    dif_m = float((chk["med_M_old_control"] - chk["med_M_old_a1"]).abs().max())
    dif_d = float((chk["med_d5_old_control"] - chk["med_d5_old_a1"]).abs().max())
    print(f"[check] SVZ 重投影 vs A1 冻结中位最大差: M {dif_m:.4g}, d5 {dif_d:.4g}", flush=True)

    # 合并冻结 A 复位/identity cost
    sc = pd.read_csv(SCORE_CSV)
    sc = sc[["ct", "shift_to_young", "reprog_vs_old_p", "A_reset_ok",
             "identity_cost", "identity_cost_lineage", "safe_window"]]
    svz = svz.merge(sc, on="ct", how="left")
    svz["R_SM"] = svz["shift_to_young"]

    # ---------- 2. 全重编程统一尺度边界 ----------
    zg, mg = project_gse106340()
    mg["escape"] = np.nan
    for (t, r), g in mg.groupby(["tp", "route"]):
        if t == "D0" and r == "serum":
            d0_cent = zg[g.index.to_numpy()].mean(axis=0)
    esc = np.sqrt(((zg - d0_cent[None, :]) ** 2).sum(axis=1))
    mg["escape"] = esc
    brow = (mg.groupby(["tp", "route"])
            .agg(n=("escape", "size"), med_escape=("escape", "median"),
                 iqr_lo=("escape", lambda x: np.percentile(x, 25)),
                 iqr_hi=("escape", lambda x: np.percentile(x, 75)))
            .reset_index())
    brow["med_escape"] = brow["med_escape"].round(4)
    brow["iqr_lo"] = brow["iqr_lo"].round(4)
    brow["iqr_hi"] = brow["iqr_hi"].round(4)
    ipsc = float(brow[(brow["tp"] == "iPSC") & (brow["route"] == "serum")]["med_escape"].iloc[0])
    d0 = float(brow[(brow["tp"] == "D0") & (brow["route"] == "serum")]["med_escape"].iloc[0])
    boundary = 0.2 * ipsc
    brow.to_csv(rf"{RES}\unified_m_escape_boundary.csv", index=False)
    print(f"[boundary] 肾参照 z: D0={d0:.3f}, iPSC={ipsc:.3f}, 20% 边界={boundary:.3f}",
          flush=True)

    svz["boundary_ratio_absdM"] = (svz["dM_reprog_old"].abs() / boundary).round(3)
    svz["boundary_ratio_absdE"] = (svz["dE_reprog_old"].abs() / boundary).round(3)
    svz.to_csv(rf"{RES}\svz_corridor.csv", index=False)

    # ---------- 3. 统计与汇总 ----------
    ev = svz.dropna(subset=["identity_cost", "dM_reprog_old"])
    rho_cost_m = spearmanr(ev["identity_cost"], ev["dM_reprog_old"])
    rho_cost_e = spearmanr(ev["identity_cost"], ev["dE_reprog_old"])
    rho_r_m = spearmanr(ev["R_SM"], ev["dM_reprog_old"])
    rho_r_e = spearmanr(ev["R_SM"], ev["dE_reprog_old"])
    n = len(svz)
    n_m_small = int((svz["dM_reprog_old"].abs() < 0.1).sum())
    n_e_within = int((svz["dE_reprog_old"].abs() < boundary).sum())
    n_m_within = int((svz["dM_reprog_old"].abs() < boundary).sum())
    n_reset = int(((svz["R_SM"] > 0) & (svz["reprog_vs_old_p"] < 0.05)).sum())

    lines = []
    lines.append("P23 走廊分析 (ii)：SVZ 统一度量走廊 + 全重编程边界（task107）")
    lines.append("SVZ 投影：真实 counts 层 → m_axis_kidney_v2 → 肾参照 z（A1 冻结 mu/sd）")
    lines.append(f"重投影与 A1 冻结中位最大差：M {dif_m:.4g}, d5 {dif_d:.4g}")
    lines.append(f"全重编程（GSE106340，肾参照 z）：D0 中位 escape={d0:.3f}，"
                 f"iPSC={ipsc:.3f}；20% 边界={boundary:.3f} z")
    lines.append("（与 16 脚本原值 1.41/3.35/0.67 的差异来自 z 参照不同：本表用肾参照 z，原值用查询集内 z）")
    lines.append("")
    lines.append("== SVZ 逐类型走廊 ==")
    lines.append(f"可评估类型：{n} 类")
    lines.append(f"A 复位显著（R_SM>0 且 p<0.05）：{n_reset}/{n} 类")
    lines.append(f"|ΔM_coord| < 0.1 z：{n_m_small}/{n} 类；|ΔM_coord| < 边界({boundary:.2f} z)：{n_m_within}/{n} 类")
    lines.append(f"|Δescape| < 边界：{n_e_within}/{n} 类")
    lines.append(f"ΔM_coord 中位={svz['dM_reprog_old'].median():+.4f} z；"
                 f"Δescape 中位={svz['dE_reprog_old'].median():+.4f} z；"
                 f"R_SM 中位={svz['R_SM'].median():+.3f}")
    lines.append("")
    lines.append("相关（Spearman，可评估类型）：")
    lines.append(f"  identity_cost vs ΔM_coord: rho={rho_cost_m.statistic:+.3f} (p={rho_cost_m.pvalue:.3g})")
    lines.append(f"  identity_cost vs Δescape:  rho={rho_cost_e.statistic:+.3f} (p={rho_cost_e.pvalue:.3g})")
    lines.append(f"  R_SM vs ΔM_coord:          rho={rho_r_m.statistic:+.3f} (p={rho_r_m.pvalue:.3g})")
    lines.append(f"  R_SM vs Δescape:           rho={rho_r_e.statistic:+.3f} (p={rho_r_e.pvalue:.3g})")
    lines.append("")
    lines.append("逐类型表：")
    cols = ["ct", "n_young_control", "n_old_control", "n_old_reprogrammed",
            "med_M_young_control", "med_M_old_control", "med_M_old_reprogrammed",
            "dM_reprog_old", "dE_reprog_old", "dE_young_old",
            "p_escape_reprog_vs_old", "R_SM", "identity_cost",
            "safe_window", "boundary_ratio_absdM", "boundary_ratio_absdE"]
    lines.append(svz[cols].to_string(index=False))
    lines.append("")
    lines.append("全重编程统一尺度 escape（GSE106340，肾参照 z）：")
    lines.append(brow.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- SVZ 脉冲在统一肾参照 z 尺度下的 Δescape 与 ΔM 幅度与 20% 全重编程边界的关系见上；")
    lines.append("- identity_cost 与 ΔM/Δescape 的相关方向与显著性见上（不预设结论）；")
    lines.append("- 局限：SVZ→肾为跨器官投影（A1：15 维 latent AUC 0.995），绝对 escape 受器官域偏移影响；")
    lines.append("  R_SM 沿用冻结 score_system_v1 的 shift_to_young（young=3 月龄）；")
    lines.append("  GSE106340 肾参照 z 的边界与查询集内 z 边界尺度不同，不可混用数值。")
    with open(rf"{RES}\svz_corridor_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("saved svz_corridor_summary.txt", flush=True)


if __name__ == "__main__":
    main()
