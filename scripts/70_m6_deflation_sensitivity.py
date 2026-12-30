# -*- coding: utf-8 -*-
"""模块 5-⑦d：M6 审稿意见——Perturb-seq 盲测「去 IFN/MHC-II/target 轴重叠基因」敏感性分析。

审稿关切：框架提名的 target 轴（LGALS3/GCH1/RGS1/TSPAN33/TAP1/LTB）与
干扰素/MHC-II 轴均源自 A 签名存活基因，STAT3 是干扰素中枢——"4/4 blind
concordance" 的价值取决于把三轴基因从 A 签名中剔除后结论是否仍成立。

本脚本只改「签名基因集」这一个自由度，其余全部沿用冻结口径：
  1. 冻结签名 = results/imr90_aging_signature.csv（37 脚本输出，IMR90 GFP
     时程 D20-125 基因-时间 Spearman top200 up/dn；md5 由 git 冻结，
     最后一次改动 commit 98f5bbf 2026-12-02 11:55 +0800）。
     三轴清单与 42 脚本逐字一致（IFN 12 / MHC-II 13 / target 6，TAP1 双轴
     计一次，并集 30 基因）。剔除后报告 up/dn 各剔除几个、余多少。
  2. 前提量化：按 37 脚本同一公式重建 IMR90 全排名，报告 30 个轴基因在
     冻结排名中的位置（验证「三轴源自 A 签名 top200」这一前提在盲测
     签名中实际成立到什么程度——如实报告，不粉饰）。
  3. 流式重扫 perturbseq h5ad（同 37 脚本：QC、guide argmax、log1p-CPM、
     per-cell A_sig = mean(up)−mean(dn)），同一遍同时重算「原口径 A_sig」
     与「去重叠 A_sig」——原口径逐细胞复现结果与 37 脚本 cellmeta 对表，
     作为机械正确性校验（QC/guide 分配/own/prog 也逐一核对）。
  4. 371 个扰动逐个（n≥20，同 38 脚本）：A_shift_defl、MWU p、置换 p
     （1000 次、seed 20261202、随机数消费顺序与 38 脚本逐位一致——
     同一 null 抽样下新旧 p 值配对可比）、bootstrap 95% CI、BH-FDR、
     safe 窗判定（名义 MWU 口径 + FDR 口径双轨）。identity_cost 输入
     （own/prog）不依赖签名，预期逐扰动不变——如实验证。
  5. 组级结论复核：safe vs no_reset 的 IFN/MHC2/target 轴位移
     （results/perturbseq_axis_response.csv，42 脚本输出；轴位移直接测
     轴基因表达、与 A 签名无关，去重叠只改「谁算 safe」的分组），
     新旧分组下各做 MWU。

时间戳披露（M6-1，git log 取证）：
  - 37 脚本（IMR90 签名构建 + Perturb-seq 盲打分）+ 签名结果文件：
    commit 98f5bbf，2026-12-02 11:55:25 +0800
  - 38 脚本（置换检验/FDR/安全窗网格）：commit b764c04，2026-12-02 12:23:34
  - 42 脚本（IFN/MHC2/target 轴响应）：commit c36bd75，2026-12-02 16:27:41
  - Sengstack et al., PNAS 123(2) e2515183123：received 2025-06-11、
    accepted 2025-12-11、published 2026-01-09
  → 盲打分管线冻结晚于 PNAS 正刊发表约 11 个月；"blind" 的准确含义是
    打分只用独立数据源签名（GSE201710 IMR90 时程，Sahu et al. 2024），
    原文 validated TF 名单仅用作评测标签、不进入打分与判定规则。

数据：data/raw/perturbseq_rejuvenation.h5ad（figshare 30898748，
exp3_merged_not_normalized.h5ad；本地 1,426,871,504 字节，
md5 BFCCAA94A916C22E4B0793913A04128B）。

输出: results/m6_deflation_per_perturbation.csv
      results/m6_deflation_summary.md
"""
from __future__ import annotations

import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
H5AD = rf"{DIR}\data\raw\perturbseq_rejuvenation.h5ad"
IMR90_XLSX = rf"{DIR}\data\raw\GSE201710\GSE201710_IMR90_OSK_TPM_merge.xlsx"

# ---- 冻结口径常量（与 37/38 脚本逐字一致）----
QC_MIN_GENES, QC_MAX_GENES, QC_MAX_MT = 200, 6000, 15.0
MIN_CELLS = 20
ID_COST_THRESH = 0.5
N_PERM = 1000
N_BOOT = 1000
SEED = 20261202
BLOCK = 5000
MIN_MEAN_LOGTPM = 1.0
PAPER_VALIDATED = {"CRI_STAT3", "CRI_ZFX", "CRA_E2F3", "CRA_EZH2"}

FIBRO_OWN = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "VIM", "THBS1", "FN1",
             "BGN", "IGFBP5", "POSTN", "TAGLN", "COL6A1", "COL6A2", "TIMP1"]
PLURI = ["POU5F1", "SOX2", "NANOG", "DPPA4", "LIN28A", "ALPL", "SALL4", "KLF17"]
PROG_EXTRA = ["SNAI1", "SNAI2", "ZEB1", "CDH2", "ETV4", "ETV5"]

# ---- 三轴清单（与 42 脚本逐字一致；M6 指定的 12/13/6）----
IFN_AXIS = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1",
            "OASL", "IFI6", "IFI44", "RSAD2", "XAF1"]
MHC2_AXIS = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
             "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "B2M", "TAP1", "TAP2",
             "CD74", "CIITA"]
TARGET_AXIS = ["LGALS3", "GCH1", "RGS1", "TSPAN33", "TAP1", "LTB"]


def assign_perturbation(obs: pd.DataFrame) -> pd.Series:
    """guide UMI 最大者定扰动；NT_x → NT；WT = 无 guide；库别 CRA/CRI 拼前缀（37 脚本原函数）。"""
    guide_cols = [c for c in obs.columns
                  if re.match(r"^[A-Za-z0-9][A-Za-z0-9().-]*_(CRA|CRI)[12]$", c)
                  or c.startswith("NT_")]
    guide_arr = obs[guide_cols].to_numpy()
    has = guide_arr > 0
    any_g = has.any(axis=1)
    max_idx = np.argmax(np.where(has, guide_arr, -1), axis=1)
    lib = np.where(obs["CRA"].to_numpy() > 0, "CRA",
                   np.where(obs["CRI"].to_numpy() > 0, "CRI", "?"))
    pert = np.full(len(obs), "WT", dtype=object)
    for i in np.where(any_g)[0]:
        col = guide_cols[max_idx[i]]
        if col.startswith("NT_"):
            pert[i] = f"{lib[i]}_NT"
        else:
            pert[i] = f"{lib[i]}_{col.rsplit('_', 1)[0]}"
    return pd.Series(pert, index=obs.index, name="pert")


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """BH-FDR（38 脚本原函数）。"""
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def axis_gene_ranks(rhos_sorted: pd.Index, top_up: list, top_dn: list) -> pd.DataFrame:
    """30 个轴基因在冻结 IMR90 全排名中的位置（前提量化）。

    rhos_sorted：全基因 Spearman rho 升序（最负在前）的基因索引。
    pos_from_dn = 1 为最强 dn 端，pos_from_up = 1 为最强 up 端；入 top200
    当且仅当对应侧位置 ≤ 200。
    """
    n = len(rhos_sorted)
    rows = []
    for axis, genes in [("IFN", IFN_AXIS), ("MHC2", MHC2_AXIS),
                        ("TARGET", TARGET_AXIS)]:
        for g in genes:
            if g not in rhos_sorted:
                rows.append({"axis": axis, "gene": g, "pos_from_dn": None,
                             "pos_from_up": None, "in_top200_up": False,
                             "in_top200_dn": False})
                continue
            i = int(rhos_sorted.get_loc(g))
            rows.append({"axis": axis, "gene": g,
                         "pos_from_dn": i + 1, "pos_from_up": n - i,
                         "in_top200_up": g in top_up,
                         "in_top200_dn": g in top_dn})
    return pd.DataFrame(rows)


def main():
    # ============ 1. 冻结签名 + 三轴去重叠 ============
    sig = pd.read_csv(rf"{RES}\imr90_aging_signature.csv")
    up_all = sig[sig["direction"] == "up"]["gene"].tolist()
    dn_all = sig[sig["direction"] == "dn"]["gene"].tolist()
    assert len(up_all) == 200 and len(dn_all) == 200, "冻结签名应为 top200/dn200"

    axis_union = sorted(set(IFN_AXIS) | set(MHC2_AXIS) | set(TARGET_AXIS))
    removed_up = [g for g in up_all if g in set(axis_union)]
    removed_dn = [g for g in dn_all if g in set(axis_union)]
    up_defl = [g for g in up_all if g not in set(axis_union)]
    dn_defl = [g for g in dn_all if g not in set(axis_union)]
    print(f"三轴并集 {len(axis_union)} 基因；签名 up 剔除 {len(removed_up)} "
          f"({','.join(removed_up)}) 余 {len(up_defl)}；"
          f"dn 剔除 {len(removed_dn)} 余 {len(dn_defl)}")

    # ============ 2. 前提量化：轴基因在冻结全排名中的位置 ============
    df_tpm = pd.read_excel(IMR90_XLSX, sheet_name="TPM.ALL", index_col=0)
    gfp_cols = [c for c in df_tpm.columns if "_GFP_" in c]
    times = {c: float(re.match(r"D(\d+)_", c).group(1)) for c in gfp_cols}
    X = np.log2(df_tpm[gfp_cols] + 1)
    X = X[X.mean(axis=1) > MIN_MEAN_LOGTPM]
    ages = pd.Series([times[c] for c in gfp_cols], index=gfp_cols)
    rhos = X.apply(lambda r: stats.spearmanr(r.values, ages.loc[gfp_cols]).statistic,
                   axis=1).dropna().sort_values()
    ranks_df = axis_gene_ranks(rhos.index, up_all, dn_all)
    print("\n轴基因冻结排名位置（pos_from_dn/up：1 = 对应侧最强）：")
    print(ranks_df.sort_values(["axis", "pos_from_dn"],
                               na_position="last").to_string(index=False))

    # ============ 3. 流式重扫 h5ad（同 37 脚本策略） ============
    a = ad.read_h5ad(H5AD, backed="r")
    genes = list(a.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    obs = a.obs.copy()
    obs["pert"] = assign_perturbation(obs)
    pert_arr = obs["pert"].to_numpy()

    def to_idx(glist: list) -> np.ndarray:
        idx = np.array([gene_pos[g] for g in glist if g in gene_pos],
                       dtype=np.int32)
        idx.sort()
        return idx

    up_all_i, dn_all_i = to_idx(up_all), to_idx(dn_all)
    up_defl_i, dn_defl_i = to_idx(up_defl), to_idx(dn_defl)
    own_i = to_idx(FIBRO_OWN)
    prog_i = to_idx(PLURI + PROG_EXTRA)
    print(f"\n签名命中 var_names：原口径 up {len(up_all_i)} dn {len(dn_all_i)}；"
          f"去重叠 up {len(up_defl_i)} dn {len(dn_defl_i)}；"
          f"own {len(own_i)} prog {len(prog_i)}")

    mt_mask = np.array([g.startswith("MT-") for g in genes])
    n, ng = a.shape
    ngene = np.zeros(n, dtype=np.int64)
    mt_pct = np.zeros(n)
    a_orig = np.zeros(n)      # 原口径（复现校验）
    a_defl = np.zeros(n)      # 去重叠口径
    own_s = np.zeros(n)
    prog_s = np.zeros(n)

    for s in range(0, n, BLOCK):
        e = min(s + BLOCK, n)
        Xb = a.X[s:e].tocsr().astype(np.float32)
        nb = e - s
        rows_nz = Xb.indptr[1:] > Xb.indptr[:-1]
        lib = np.zeros(nb)
        lib[rows_nz] = np.add.reduceat(Xb.data, Xb.indptr[:-1])[rows_nz].astype(np.float64)
        ngene[s:e] = np.diff(Xb.indptr)

        mt_entries = np.where(mt_mask[Xb.indices], Xb.data.astype(np.float64), 0.0)
        mt_sum = np.zeros(nb)
        if len(mt_entries):
            r = np.add.reduceat(mt_entries, Xb.indptr[:-1])
            mt_sum[rows_nz] = r[rows_nz]
        mt_pct[s:e] = np.where(lib > 0, 100.0 * mt_sum / np.maximum(lib, 1), 100.0)

        cell_of_entry = np.repeat(np.arange(nb), np.diff(Xb.indptr))
        lcpm = np.log1p(Xb.data.astype(np.float64) * 1e6
                        / np.maximum(lib, 1)[cell_of_entry])

        def set_sum(idx_sorted: np.ndarray) -> np.ndarray:
            mask = np.isin(Xb.indices, idx_sorted)
            vals = np.where(mask, lcpm, 0.0)
            out = np.zeros(nb)
            if len(vals):
                r = np.add.reduceat(vals, Xb.indptr[:-1])
                out[rows_nz] = r[rows_nz]
            return out

        a_orig[s:e] = set_sum(up_all_i) / len(up_all_i) \
            - set_sum(dn_all_i) / len(dn_all_i)
        a_defl[s:e] = set_sum(up_defl_i) / len(up_defl_i) \
            - set_sum(dn_defl_i) / len(dn_defl_i)
        own_s[s:e] = set_sum(own_i) / max(len(own_i), 1)
        prog_s[s:e] = set_sum(prog_i) / max(len(prog_i), 1)
        print(f"  block {s}-{e} done", flush=True)

    # ---- 机械正确性校验：与 37 脚本 cellmeta 对表 ----
    meta = pd.read_csv(rf"{RES}\perturbseq_cellmeta.csv.gz", low_memory=False)
    # 37 脚本以 index=False 落盘，cellmeta 行序 = h5ad obs 行序，按位置对齐
    assert len(meta) == n, "cellmeta 行数应与 h5ad 细胞数一致"
    keep = ((ngene >= QC_MIN_GENES) & (ngene <= QC_MAX_GENES)
            & (mt_pct <= QC_MAX_MT) & (ngene > 0))
    keep_meta = meta["A_sig"].notna().to_numpy()
    qc_match = bool((keep == keep_meta).all())
    pert_match = bool((pert_arr == meta["pert"].to_numpy()).all())
    ok = keep_meta
    d_a = float(np.max(np.abs(a_orig[ok] - meta["A_sig"].to_numpy()[ok])))
    d_own = float(np.max(np.abs(own_s[ok] - meta["own"].to_numpy()[ok])))
    d_prog = float(np.max(np.abs(prog_s[ok] - meta["prog"].to_numpy()[ok])))
    print(f"\n复现校验：QC 一致 {qc_match}；guide 分配一致 {pert_match}；"
          f"max|ΔA_sig|={d_a:.2e} max|Δown|={d_own:.2e} max|Δprog|={d_prog:.2e}")
    assert qc_match and pert_match and d_a < 1e-6 and d_own < 1e-6 and d_prog < 1e-6

    a_defl[~keep] = np.nan
    a_defl_s = pd.Series(a_defl, index=obs.index)

    # ============ 4. 逐扰动复算（镜像 38 脚本，含随机数消费顺序） ============
    old_stats = pd.read_csv(rf"{RES}\perturbseq_tf_framework_stats.csv").set_index("pert")
    old_map = pd.read_csv(rf"{RES}\perturbseq_tf_framework_map.csv").set_index("pert")
    keep_pert = pd.Series(pert_arr[keep]).value_counts()
    perts = sorted(p for p, c in keep_pert.items()
                   if c >= MIN_CELLS and not p.endswith("_NT") and p != "WT")
    print(f"\n扰动数：{len(perts)}（QC 后细胞 {int(keep.sum())}/{n}）")

    rng = np.random.default_rng(SEED)
    rows = []
    for pert in perts:
        mode, tf = pert.split("_", 1)
        gmask = keep & (pert_arr == pert)
        ntmask = keep & (pert_arr == f"{mode}_NT")
        a_p = a_defl[gmask]
        a_nt = a_defl[ntmask]
        shift = float(a_p.mean() - a_nt.mean())
        _, p_mwu = stats.mannwhitneyu(a_p, a_nt)

        # 置换（同 38 脚本：同库池内保组大小打乱 1000 次，单侧年轻方向）
        pool = np.concatenate([a_p, a_nt])
        n_p = len(a_p)
        null = np.empty(N_PERM)
        for b in range(N_PERM):
            s = rng.permutation(pool)
            null[b] = s[:n_p].mean() - s[n_p:].mean()
        p_perm = float((np.sum(null <= shift) + 1) / (N_PERM + 1))

        # bootstrap 95% CI（同 38 脚本随机数消费顺序）
        bs = np.empty(N_BOOT)
        for b in range(N_BOOT):
            bs[b] = (rng.choice(a_p, n_p, replace=True).mean()
                     - rng.choice(a_nt, len(a_nt), replace=True).mean())
        lo, hi = np.percentile(bs, [2.5, 97.5])

        # identity_cost：own/prog 不依赖签名——口径照 38 脚本（同库 NT 参照，
        # std 为 pandas ddof=1，与 38 脚本逐位一致）
        om = own_s[ntmask].mean()
        osd = own_s[ntmask].std(ddof=1)
        pm = prog_s[ntmask].mean()
        psd = prog_s[ntmask].std(ddof=1)
        own_loss = max(0.0, (om - own_s[gmask].mean()) / max(osd, 1e-6))
        prog_gain = max(0.0, (prog_s[gmask].mean() - pm) / max(psd, 1e-6))
        id_cost = max(own_loss, prog_gain)

        nt_sd_defl = float(a_nt.std())
        o = old_stats.loc[pert]
        rows.append({
            "pert": pert, "mode": mode, "tf": tf,
            "n_cells": int(gmask.sum()), "paper_validated": pert in PAPER_VALIDATED,
            # 旧（冻结 stats/map 口径）
            "A_shift_old": float(o["A_shift"]),
            "A_mwu_p_old": float(o["A_mwu_p"]),
            "A_perm_p_old": float(o["A_perm_p"]),
            "q_perm_old": float(o["q_perm"]),
            "identity_cost": float(o["identity_cost"]),
            "call_nominal_old": str(old_map.loc[pert, "safety_call"]),
            "call_fdr_old": str(o["safety_call_fdr"]),
            # 新（去重叠口径）
            "A_shift_defl": round(shift, 4),
            "A_shift_defl_SD": round(shift / max(nt_sd_defl, 1e-6), 4),
            "boot_lo_defl": round(float(lo), 4),
            "boot_hi_defl": round(float(hi), 4),
            "A_mwu_p_defl": float(p_mwu),
            "A_perm_p_defl": p_perm,
            "identity_cost_defl": round(id_cost, 3),
        })

    df = pd.DataFrame(rows)
    df["q_perm_defl"] = bh_fdr(df["A_perm_p_defl"].to_numpy())
    df["q_mwu_defl"] = bh_fdr(df["A_mwu_p_defl"].to_numpy())
    df["call_nominal_defl"] = np.where(
        (df["A_shift_defl"] < 0) & (df["A_mwu_p_defl"] < 0.05)
        & (df["identity_cost_defl"] < ID_COST_THRESH), "safe",
        np.where(df["identity_cost_defl"] >= ID_COST_THRESH,
                 "identity_break", "no_reset"))
    df["call_fdr_defl"] = np.where(
        (df["A_shift_defl"] < 0) & (df["q_perm_defl"] < 0.05)
        & (df["identity_cost_defl"] < ID_COST_THRESH), "safe",
        np.where(df["identity_cost_defl"] >= ID_COST_THRESH,
                 "identity_break", "no_reset"))
    df["call_changed_nominal"] = df["call_nominal_old"] != df["call_nominal_defl"]
    df["call_changed_fdr"] = df["call_fdr_old"] != df["call_fdr_defl"]
    df["A_shift_delta"] = (df["A_shift_defl"] - df["A_shift_old"]).round(4)
    df = df.sort_values("A_shift_defl")
    df.to_csv(rf"{RES}\m6_deflation_per_perturbation.csv", index=False)

    # ---- identity_cost 不变性验证 ----
    id_changed = df[df["identity_cost"] != df["identity_cost_defl"]]
    print(f"identity_cost 新旧不一致的扰动数：{len(id_changed)}（预期 0）")

    # ============ 5. 判定汇总 ============
    pv = df[df["paper_validated"]]
    print("\n--- 4 个原文验证阳性（去重叠口径） ---")
    print(pv[["pert", "n_cells", "A_shift_old", "A_shift_defl", "A_shift_delta",
              "boot_lo_defl", "boot_hi_defl", "A_mwu_p_defl", "A_perm_p_defl",
              "q_perm_defl", "identity_cost", "call_nominal_old",
              "call_nominal_defl", "call_fdr_old", "call_fdr_defl"]]
          .to_string(index=False))

    cnt_old_nom = old_map.loc[df["pert"], "safety_call"].value_counts().to_dict()
    cnt_new_nom = df["call_nominal_defl"].value_counts().to_dict()
    cnt_old_fdr = old_stats.loc[df["pert"], "safety_call_fdr"].value_counts().to_dict()
    cnt_new_fdr = df["call_fdr_defl"].value_counts().to_dict()
    print(f"\n判定分布 名义口径 旧 {cnt_old_nom} → 新 {cnt_new_nom}")
    print(f"判定分布 FDR 口径  旧 {cnt_old_fdr} → 新 {cnt_new_fdr}")

    # ============ 6. 组级结论复核（safe vs no_reset 轴位移） ============
    axdf = pd.read_csv(rf"{RES}\perturbseq_axis_response.csv")
    piv = axdf.pivot_table(index="pert", columns="axis", values="axis_shift")
    call_maps = {
        ("FDR", "old"): dict(zip(df["pert"], df["call_fdr_old"])),
        ("FDR", "defl"): dict(zip(df["pert"], df["call_fdr_defl"])),
        ("nominal", "old"): dict(zip(df["pert"], df["call_nominal_old"])),
        ("nominal", "defl"): dict(zip(df["pert"], df["call_nominal_defl"])),
    }
    group_rows = []
    for (crit, ver), cm in call_maps.items():
        for axis in ["IFN", "MHC2", "TARGET"]:
            safe_v = piv[[cm.get(p) == "safe" for p in piv.index]][axis].dropna()
            norest_v = piv[[cm.get(p) == "no_reset" for p in piv.index]][axis].dropna()
            u, p = stats.mannwhitneyu(safe_v, norest_v)
            group_rows.append({
                "criterion": crit, "signature": ver, "axis": axis,
                "n_safe": len(safe_v), "n_no_reset": len(norest_v),
                "safe_mean_shift": round(float(safe_v.mean()), 4),
                "noreset_mean_shift": round(float(norest_v.mean()), 4),
                "mwu_p": float(p),
            })
    gdf = pd.DataFrame(group_rows)
    print("\n--- 组级：safe vs no_reset 轴位移（负=safe 组轴更低） ---")
    print(gdf.to_string(index=False))

    return df, pv, gdf, ranks_df, dict(
        removed_up=removed_up, removed_dn=removed_dn,
        up_defl=len(up_defl), dn_defl=len(dn_defl),
        cnt_old_nom=cnt_old_nom, cnt_new_nom=cnt_new_nom,
        cnt_old_fdr=cnt_old_fdr, cnt_new_fdr=cnt_new_fdr,
        n_cells_qc=int(keep.sum()), n_total=n)


if __name__ == "__main__":
    main()
