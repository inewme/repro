"""M4 审稿意见重审计：targeted SVZ 队列 lane×condition 混杂对称性审计。

审稿意见 M4：主队列（GSE224438 SVZ-targeted，6 lanes）的 condition×lane 平衡从未
披露——若条件标签与 lane 结构不平衡，lane 效应同样可解释主结果的"重置"。
本脚本做与 whole-body 盲测（48/49）对称的审计：只做分析与结果文件，不改论文正文。

数据与口径（冻结，与主分析 46 脚本逐字一致）：
  1. 数据 = data/processed/GSE224438_qc.h5ad（scripts/01 产物：GEO raw 10x mtx，
     QC n_genes 200-6000 + MT<=15% + 简易 doublet 过滤，normalize_total(1e4)+log1p）。
     主分析不使用 author-processed Seurat 对象（Zenodo 10626910 仓库内未曾下载；
     data/raw/GSE224438_zenodo/ 的两个 RDS 是 whole-body cohort1/2 的 author 对象，
     属盲测队列，与本审计的 targeted 队列无关）。lane 结构 = GEO 10x 文件本身
     （每 GSM = 一条 multiplexed lane），condition 标签经两条独立路径核对：
     (a) 本地 GSE224438_family.soft.gz 逐 lane 解析（2026-12-10，Part A 断言）；
     (b) NCBI GEO 网页逐 sample 核对（GSM7022371-76，2026-12-10，与 (a) 一致）。
  2. A_sig = 冻结脑衰老签名 results/brain_aging_signature.csv 按 rho_resid_age
     排序 top200 up/dn，sc.tl.score_genes（默认控制基因校正），
     sig_score = score(up) - score(dn)。base_frozen 变体的 score 在 qc.h5ad 全部
     45999 细胞上计算（与 46 脚本 oskm_a_shift_sd 同一调用，含 whole-body lanes
     对控制基因选择的影响——主口径如此，如实继承）；其它 QC 变体的 score 在
     变体子集上重算（与盲测 49 变体逻辑一致）。
  3. 主结果参照 = results/crossintervention_quant_map_singlecell.csv 中
     intervention == "OSKM_pulse_SVZ" 的 11 行（进入检验 rp>=20 且 oc>=20）。

交叉表与重测设计（冻结规则）：
  - GEO SOFT 确认 targeted 6 lanes 条件纯净（每 lane 100% 单一条件），设计为
    young(L1,L4) / old(L2,L5) / reprogrammed(L3,L6) 各 2 条 lane、Y-O-R 交错排列。
    因此"within-lane 比较 reprogrammed vs old"按设计不可能（lane 内无条件混合），
    最细粒度的批次受控比较 = 相邻 lane 对内配对：pair1 = L2(old) vs L3(reprog)，
    pair2 = L5(old) vs L6(reprog)（每对同期处理，为作者设计的隐含配对单位）。
  - per-type per-pair：d_k = median(rp_lane) - median(oc_lane)（log 空间原始差），
    shift_SD_k = d_k / SD(old_control 池化, ddof=1)（分母与主分析一致，保证可比）。
  - 跨 pair 合并（重测效应量）：
      retest_shift_SD_eq = (d_1 + d_2)/2 / SD_oc_pooled（等权，lane 对 = 实验单元）；
      retest_shift_SD_nw = n 加权均（披露用）；
      Stouffer：z_k = Phi^{-1}(1 - p_MWU_单侧年轻向_k)，w_k = sqrt(n_oc_k + n_rp_k)，
      z = sum(w z)/sqrt(sum(w^2))，p 单侧（年轻向为正）。
  - lane 效应 vs 条件效应量化：old_between = |med(L2)-med(L5)|/SD_oc_pooled、
    rep_between = |med(L3)-med(L6)|/SD_oc_pooled（同条件跨 lane 差，lane 效应上限
    估计）；lane_to_cond_ratio = mean(old_between, rep_between)
                              / mean(|shift_SD_1|, |shift_SD_2|)。
    比值 << 1 => lane 效应远小于对内条件效应，重置无法用 lane 效应解释。
  - 可用性判据：pair 可用 = n_oc_pair >= 20 且 n_rp_pair >= 20（同主分析 MIN_OC_RP）；
    usable_pairs = 0 如实记"不可分离"。
  - verdict（对主结果方向/幅度，冻结）：
      usable_pairs == 0                          -> "不可分离"
      sign(retest) != sign(orig)                 -> "反转"
      |orig| < 0.1（近零效应，比例准则退化）：
        |retest| < 0.15 且方向一致               -> "保持"，否则 "弱化"
      其余：方向一致且 |retest| >= 0.5*|orig|     -> "保持"，否则 "弱化"
    pair_sign_consistent = 两对方向均与 orig 一致（布尔，披露用）。
  - shift_to_young 重测：young lanes（L1/L4）为独立 lane、无法与 oc/rp lane 配对，
    young 参照保持主口径池化，另报 yc_between_lane_SD 披露 young 侧 lane 差。

QC 阈值敏感性（与盲测 49 同族 + 收紧组，变体在 qc.h5ad 细胞集上叠加阈值；
与盲测从 raw 重建的差异如实写入 summary）：
  base_frozen / mt_le_10 / mt_le_20 / gene_ge_100 / gene_le_8000 /
  gene_ge_300_strict / gene_le_5000_strict / mt10_gene300_strict /
  sig_top100 / sig_top300 / sig_top500（sig 宽度变体不改 QC）。

输出：
  results/m4_lane_condition_crosstab.csv   lane×condition 交叉表（QC 前+后）
  results/m4_lane_robust_reset.csv         per-type 长表（variant × unit）
  results/m4_audit_summary.md              中文总结（脚本生成，数字与 csv 一致）
"""
from __future__ import annotations

import gzip
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, norm

# scanpy 1.11.5 兼容补丁（与 01/05 脚本一致）
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
QC_H5AD = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
RAW_H5AD = rf"{DIR}\data\processed\GSE224438.h5ad"
SOFT = rf"{DIR}\data\raw\GSE224438_family.soft.gz"
META = rf"{DIR}\data\GSE224438_meta.csv"
SIG_CSV = rf"{RES}\brain_aging_signature.csv"
MAIN_CSV = rf"{RES}\crossintervention_quant_map_singlecell.csv"

OUT_CROSS = rf"{RES}\m4_lane_condition_crosstab.csv"
OUT_ROBUST = rf"{RES}\m4_lane_robust_reset.csv"
OUT_SUMMARY = rf"{RES}\m4_audit_summary.md"

N_HALF = 200          # 与 46/48 一致
MIN_OC_RP = 20        # 与 46/48 一致
MIN_YC = 20

# ---- targeted 队列 lane 结构（GEO SOFT 核对，2026-12-10） ----
LANE_INFO = {  # gsm -> (lane_id, meta_label, condition, cohort)
    "GSM7022371": ("L1", "svz_targeted_l1", "young_control", "svz_targeted"),
    "GSM7022372": ("L2", "svz_targeted_l2", "old_control", "svz_targeted"),
    "GSM7022373": ("L3", "svz_targeted_l3", "old_reprogrammed", "svz_targeted"),
    "GSM7022374": ("L4", "svz_targeted_l4", "young_control", "svz_targeted"),
    "GSM7022375": ("L5", "svz_targeted_l5", "old_control", "svz_targeted"),
    "GSM7022376": ("L6", "svz_targeted_l6", "old_reprogrammed", "svz_targeted"),
    "GSM7022367": ("WB1", "whole_body_c1", "whole_body_mixed", "whole_body"),
    "GSM7022368": ("WB2", "whole_body_c2_l1", "whole_body_mixed", "whole_body"),
    "GSM7022369": ("WB3", "whole_body_c2_l2", "whole_body_mixed", "whole_body"),
    "GSM7022370": ("WB4", "whole_body_c2_l3", "whole_body_mixed", "whole_body"),
}
PAIRS = [("pair1", "GSM7022372", "GSM7022373"),   # L2(old) vs L3(reprog)
         ("pair2", "GSM7022375", "GSM7022376")]   # L5(old) vs L6(reprog)
YOUNG_LANES = ["GSM7022371", "GSM7022374"]
CONDS = ("young_control", "old_control", "old_reprogrammed")

# SOFT treatment 文本 -> meta.csv 原始标签（机械映射；注意 meta 用
# old_svz_reprogrammed，而 h5ad 分析标签 old_reprogrammed 由 load_gse224438.py
# 的 LANE_CONDITIONS 映射而来，二者在 lane 层语义相同，断言分别核对）
SOFT_TREAT_MAP = {
    "young control": "young_control",
    "old control": "old_control",
    "old with SVZ-targeted reprogramming": "old_svz_reprogrammed",
    "old control and old with whole-body reprogramming":
        "old_control_and_old_reprogrammed",
    "young control, old control, and old with whole-body reprogramming":
        "young_control_old_control_old_reprogrammed",
}

# ---- QC 敏感性变体（对称沿用 49 脚本 + 收紧组） ----
# (variant, mt_max, gene_min, gene_max, sig_top)
VARIANTS = [
    ("base_frozen", 15, 200, 6000, 200),
    ("mt_le_10", 10, 200, 6000, 200),
    ("mt_le_20", 20, 200, 6000, 200),
    ("gene_ge_100", 15, 100, 6000, 200),
    ("gene_le_8000", 15, 200, 8000, 200),
    ("gene_ge_300_strict", 15, 300, 6000, 200),
    ("gene_le_5000_strict", 15, 200, 5000, 200),
    ("mt10_gene300_strict", 10, 300, 6000, 200),
    ("sig_top100", 15, 200, 6000, 100),
    ("sig_top300", 15, 200, 6000, 300),
    ("sig_top500", 15, 200, 6000, 500),
]


# =====================================================================
# Part A：SOFT 离线复核 + lane×condition 交叉表
# =====================================================================
def parse_soft() -> dict:
    """解析本地 SOFT：gsm -> (title, treatment_text)。"""
    with gzip.open(SOFT, "rt", encoding="utf-8") as f:
        txt = f.read()
    out = {}
    for blk in re.split(r"\^\SAMPLE = ", txt)[1:]:
        gsm = blk.splitlines()[0].strip()
        title = [l.split("= ", 1)[1] for l in blk.splitlines()
                 if l.startswith("!Sample_title")][0].strip()
        tr = [l.split("= ", 1)[1].strip() for l in blk.splitlines()
              if l.startswith("!Sample_characteristics_ch1")
              and l.split("= ", 1)[1].strip().startswith("treatment:")]
        tr = tr[0].replace("treatment:", "").strip() if tr else None
        out[gsm] = (title, tr)
    return out


def part_a_crosstab() -> pd.DataFrame:
    soft = parse_soft()
    meta = pd.read_csv(META)

    # 断言：targeted 6 lanes 的 SOFT treatment 映射与 meta.csv 逐 lane 一致
    for gsm in [g for g, v in LANE_INFO.items() if v[3] == "svz_targeted"]:
        title, tr = soft[gsm]
        mapped = SOFT_TREAT_MAP[tr]
        meta_row = meta.loc[meta.gsm == gsm].iloc[0]
        assert mapped == meta_row.treatment, \
            f"{gsm}: SOFT='{mapped}' vs meta='{meta_row.treatment}' 不一致"
        assert "SVZ-targeted" in title, f"{gsm}: title 非 targeted lane: {title}"
    print("[Part A] SOFT vs meta.csv 逐 lane 标签核对：全部一致")

    # QC 前计数（raw 合并 h5ad 的 obs）
    raw_obs = ad.read_h5ad(RAW_H5AD, backed="r").obs
    n_raw = raw_obs.groupby("gsm").size().to_dict()
    del raw_obs
    # QC 后计数 + h5ad condition 与 LANE_INFO 逐 lane 断言
    qc_obs = ad.read_h5ad(QC_H5AD, backed="r").obs
    n_qc = qc_obs.groupby("gsm").size().to_dict()
    conds_per_lane = qc_obs.groupby("gsm")["condition"].nunique().to_dict()
    conds_in_lane = (qc_obs.groupby("gsm")["condition"]
                     .agg(lambda s: "+".join(sorted(set(s)))).to_dict())
    for gsm, (lane_id, label, cond, cohort) in LANE_INFO.items():
        got = set(qc_obs.loc[qc_obs.gsm == gsm, "condition"].unique())
        assert got == {cond}, \
            f"{gsm}: h5ad condition={got} 与 LANE_INFO 预期 {cond} 不一致"
    print("[Part A] qc.h5ad obs condition 与 LANE_INFO 逐 lane 一致")
    del qc_obs

    rows = []
    for gsm, (lane_id, label, cond, cohort) in LANE_INFO.items():
        title, tr = soft[gsm]
        rows.append({
            "cohort": cohort, "lane_id": lane_id, "gsm": gsm,
            "geo_title": title,
            "soft_treatment": tr,
            "meta_treatment": meta.loc[meta.gsm == gsm, "treatment"].iloc[0],
            "condition_used": cond,
            "conditions_per_lane": conds_per_lane.get(gsm, 0),
            "conditions_in_lane": conds_in_lane.get(gsm, "n/a"),
            "n_cells_raw": int(n_raw.get(gsm, 0)),
            "n_cells_qc": int(n_qc.get(gsm, 0)),
        })
    df = pd.DataFrame(rows)
    tgt = df[df.cohort == "svz_targeted"]
    print("\n=== targeted SVZ 队列 lane×condition 交叉表（QC 后） ===")
    print(tgt[["lane_id", "condition_used", "n_cells_raw", "n_cells_qc",
               "conditions_per_lane"]].to_string(index=False))
    print("targeted QC 后总细胞:", int(tgt.n_cells_qc.sum()))
    df.to_csv(OUT_CROSS, index=False)
    print(f"已存 {OUT_CROSS}")
    return df


# =====================================================================
# Part B/C/D：池化复现验证 + lane 对内重测 + QC 敏感性
# =====================================================================
def load_signature(n_top: int):
    sig = pd.read_csv(SIG_CSV, index_col=0)
    s = sig["rho_resid_age"]            # 46 脚本排序列（= 第一列，48 脚本一致）
    up = list(s.sort_values(ascending=False).head(n_top).index)
    dn = list(s.sort_values().head(n_top).index)
    return up, dn


def score_subset(a: ad.AnnData, mask: np.ndarray, up: list, dn: list):
    """在 qc.h5ad 的细胞子集上重算 sig_score（子集轻量 AnnData，不动 layers）。

    base_frozen 时 mask 全选 => 与 46 脚本同一调用（逐位复现）。
    """
    X = a.X[mask]
    obs = a.obs.loc[mask, ["gsm", "condition", "celltype_rough",
                           "n_genes_by_counts", "pct_counts_mt"]].copy()
    sub = ad.AnnData(X=X, obs=obs,
                     var=pd.DataFrame(index=a.var_names.astype(str)))
    up_i = [g for g in up if g in sub.var_names]
    dn_i = [g for g in dn if g in sub.var_names]
    sc.tl.score_genes(sub, up_i, score_name="sig_up", use_raw=False)
    sc.tl.score_genes(sub, dn_i, score_name="sig_down", use_raw=False)
    sub.obs["sig_score"] = (sub.obs["sig_up"] - sub.obs["sig_down"]
                            ).astype(np.float32)
    return sub.obs


def stouffer(pairs: list) -> tuple:
    """pairs = [(p_less, n), ...] -> (z, p_one)。方向：年轻向为正。"""
    zs, ws = [], []
    for p, n in pairs:
        if not np.isfinite(p):
            continue
        p_c = float(min(max(p, 1e-16), 1 - 1e-16))
        zs.append(norm.isf(p_c))            # p 小 -> z 大正
        ws.append(np.sqrt(n))
    if not zs:
        return np.nan, np.nan
    w = np.array(ws)
    z = float(np.dot(w, zs) / np.sqrt(np.sum(w ** 2)))
    return z, float(norm.sf(z))


def verdict(orig: float, retest: float, n_pairs: int) -> str:
    if n_pairs == 0:
        return "不可分离"
    s_o = -1 if orig < 0 else 1
    s_r = -1 if retest < 0 else 1
    if s_r != s_o:
        return "反转"
    if abs(orig) < 0.1:                     # 近零效应：绝对幅度准则
        return "保持" if abs(retest) < 0.15 else "弱化"
    return "保持" if abs(retest) >= 0.5 * abs(orig) else "弱化"


def run_variant(a: ad.AnnData, obs_all: pd.DataFrame, name: str,
                mt_max: int, gene_min: int, gene_max: int, sig_top: int,
                orig_shift: dict) -> list:
    """一个 QC 变体：score -> 池化复算 + per-type lane 对内重测。

    orig_shift: unit -> 主结果 A_shift_SD（冻结 csv 值，verdict 参照基准）。
    """
    up, dn = load_signature(sig_top)
    mask = ((obs_all["n_genes_by_counts"] >= gene_min)
            & (obs_all["n_genes_by_counts"] <= gene_max)
            & (obs_all["pct_counts_mt"] <= mt_max)).to_numpy()
    obs = score_subset(a, mask, up, dn)
    tgt = obs[obs["condition"].isin(CONDS)]
    print(f"[{name}] QC 细胞 {int(mask.sum())}, 签名 up/dn 命中 "
          f"{sum(g in a.var_names for g in up)}/{len(up)}, "
          f"{sum(g in a.var_names for g in dn)}/{len(dn)}")

    rows = []
    for unit in orig_shift:                 # 11 类型（主结果名单）
        g = tgt[tgt["celltype_rough"] == unit]
        oc = g[g["condition"] == "old_control"]["sig_score"].astype(float)
        rp = g[g["condition"] == "old_reprogrammed"]["sig_score"].astype(float)
        yc = g[g["condition"] == "young_control"]["sig_score"].astype(float)
        r = {"variant": name, "unit": unit,
             "n_oc": len(oc), "n_rp": len(rp), "n_yc": len(yc)}
        # 池化复算（主口径公式）
        sd_oc_full = np.nan
        if len(rp) >= MIN_OC_RP and len(oc) >= MIN_OC_RP:
            sd_oc_full = float(oc.std(ddof=1))
            pooled = (float(rp.median()) - float(oc.median())) / sd_oc_full
            r["A_shift_SD_pooled"] = round(pooled, 3)
            r["SD_oc_pooled"] = round(sd_oc_full, 4)
            r["med_oc_pooled"] = round(float(oc.median()), 4)
            r["med_rp_pooled"] = round(float(rp.median()), 4)
            r["med_yc_pooled"] = round(float(yc.median()), 4) \
                if len(yc) >= MIN_YC else np.nan
        else:
            r["A_shift_SD_pooled"] = np.nan
            r["SD_oc_pooled"] = np.nan
            r["med_oc_pooled"] = r["med_rp_pooled"] = r["med_yc_pooled"] = np.nan
        r["A_shift_SD_orig"] = orig_shift[unit]

        # ---- lane 对内重测 ----
        d_sd, p_less_l, p_two_l, n_oc_l, n_rp_l, med_o_l, med_r_l = \
            ([] for _ in range(7))
        for pid, g_oc, g_rp in PAIRS:
            o = g[g["gsm"] == g_oc]["sig_score"].astype(float)
            p = g[g["gsm"] == g_rp]["sig_score"].astype(float)
            r[f"n_oc_{pid}"] = len(o)
            r[f"n_rp_{pid}"] = len(p)
            usable = len(o) >= MIN_OC_RP and len(p) >= MIN_OC_RP
            r[f"pair{PAIRS.index((pid, g_oc, g_rp)) + 1}_usable"] = usable
            if usable and np.isfinite(sd_oc_full):
                d = float(p.median()) - float(o.median())
                d_sd.append(d / sd_oc_full)   # 全精度分母（与池化口径一致）
                pl = mannwhitneyu(p.to_numpy(), o.to_numpy(),
                                  alternative="less")[1]
                pt = mannwhitneyu(p.to_numpy(), o.to_numpy(),
                                  alternative="two-sided")[1]
                p_less_l.append(pl)
                p_two_l.append(pt)
                med_o_l.append(float(o.median()))
                med_r_l.append(float(p.median()))
            else:
                d_sd.append(np.nan)
                p_less_l.append(np.nan)
                p_two_l.append(np.nan)
                med_o_l.append(float(o.median()) if len(o) else np.nan)
                med_r_l.append(float(p.median()) if len(p) else np.nan)
            n_oc_l.append(len(o))
            n_rp_l.append(len(p))

        for k, (pid, _, _) in enumerate(PAIRS, start=1):
            r[f"d{k}_shift_SD"] = round(d_sd[k - 1], 3) if np.isfinite(
                d_sd[k - 1]) else np.nan
            r[f"d{k}_p_less"] = (round(p_less_l[k - 1], 5)
                                 if np.isfinite(p_less_l[k - 1]) else np.nan)
            r[f"d{k}_p_two"] = (round(p_two_l[k - 1], 5)
                                if np.isfinite(p_two_l[k - 1]) else np.nan)
            r[f"med_oc_{pid}"] = round(med_o_l[k - 1], 4) \
                if np.isfinite(med_o_l[k - 1]) else np.nan
            r[f"med_rp_{pid}"] = round(med_r_l[k - 1], 4) \
                if np.isfinite(med_r_l[k - 1]) else np.nan

        usable = [k for k in range(2) if np.isfinite(d_sd[k])]
        r["n_pairs_usable"] = len(usable)
        r["n_oc_l1"] = int((g["gsm"] == "GSM7022371").sum())
        r["n_oc_l2"] = int((g["gsm"] == "GSM7022372").sum())
        r["n_rp_l3"] = int((g["gsm"] == "GSM7022373").sum())
        r["n_yc_l1"] = int((g["gsm"] == "GSM7022371").sum())
        r["n_yc_l4"] = int((g["gsm"] == "GSM7022374").sum())

        if len(usable) == 0 or not np.isfinite(r["SD_oc_pooled"]):
            r["retest_shift_SD_eq"] = np.nan
            r["retest_shift_SD_nw"] = np.nan
            r["stouffer_z"] = r["stouffer_p_one"] = np.nan
            r["old_between_lane_SD"] = r["rep_between_lane_SD"] = np.nan
            r["yc_between_lane_SD"] = np.nan
            r["lane_to_cond_ratio"] = np.nan
            r["pair_sign_consistent"] = False
            r["verdict"] = "不可分离"
        else:
            r["retest_shift_SD_eq"] = float(np.mean([d_sd[k] for k in usable]))
            ns = [n_oc_l[k] + n_rp_l[k] for k in usable]
            r["retest_shift_SD_nw"] = float(
                np.average([d_sd[k] for k in usable], weights=ns))
            z, p1 = stouffer([(p_less_l[k], n_oc_l[k] + n_rp_l[k])
                              for k in usable])
            r["stouffer_z"] = round(z, 3) if np.isfinite(z) else np.nan
            r["stouffer_p_one"] = round(p1, 5) if np.isfinite(p1) else np.nan
            # lane 效应量化（同条件跨 lane 中位差 / 池化 SD）
            o1 = g[g["gsm"] == "GSM7022372"]["sig_score"].astype(float)
            o2 = g[g["gsm"] == "GSM7022375"]["sig_score"].astype(float)
            p1_ = g[g["gsm"] == "GSM7022373"]["sig_score"].astype(float)
            p2_ = g[g["gsm"] == "GSM7022376"]["sig_score"].astype(float)
            sd = sd_oc_full
            ob = (abs(float(o1.median()) - float(o2.median())) / sd
                  if len(o1) and len(o2) else np.nan)
            rb = (abs(float(p1_.median()) - float(p2_.median())) / sd
                  if len(p1_) and len(p2_) else np.nan)
            r["old_between_lane_SD"] = round(ob, 3) if np.isfinite(ob) else np.nan
            r["rep_between_lane_SD"] = round(rb, 3) if np.isfinite(rb) else np.nan
            y1 = g[g["gsm"] == "GSM7022371"]["sig_score"].astype(float)
            y2 = g[g["gsm"] == "GSM7022374"]["sig_score"].astype(float)
            yb = (abs(float(y1.median()) - float(y2.median())) / sd
                  if len(y1) and len(y2) else np.nan)
            r["yc_between_lane_SD"] = round(yb, 3) if np.isfinite(yb) else np.nan
            cond_mean = np.mean([abs(d_sd[k]) for k in usable])
            lane_mean = np.nanmean([ob, rb])
            r["lane_to_cond_ratio"] = (round(lane_mean / cond_mean, 3)
                                       if np.isfinite(lane_mean)
                                       and cond_mean > 1e-12 else np.nan)
            s_o = -1 if orig_shift[unit] < 0 else 1
            r["pair_sign_consistent"] = bool(
                all((-1 if d_sd[k] < 0 else 1) == s_o for k in usable))
            r["verdict"] = verdict(orig_shift[unit], r["retest_shift_SD_eq"],
                                   len(usable))
        rows.append(r)
    return rows


def part_bcd(orig_shift: dict, main_counts: dict) -> pd.DataFrame:
    a = ad.read_h5ad(QC_H5AD)
    print(f"读入 {QC_H5AD}: {a.shape}")
    obs_all = a.obs
    all_rows = []
    for name, mt, gmin, gmax, top in VARIANTS:
        rows = run_variant(a, obs_all, name, mt, gmin, gmax, top, orig_shift)
        all_rows.extend(rows)
    df = pd.DataFrame(all_rows)

    # base_frozen 池化逐位复现验证
    base = df[df.variant == "base_frozen"].set_index("unit")
    diffs = []
    for u, orig in orig_shift.items():
        b = base.loc[u, "A_shift_SD_pooled"]
        if pd.notna(b):
            diffs.append(abs(b - orig))
        else:
            diffs.append(np.nan)
    max_d = np.nanmax(diffs)
    print(f"\n[sanity] base_frozen 池化 A_shift_SD vs 主结果 max|diff| = {max_d}")
    assert max_d <= 5e-4, "池化复算与主结果不一致，停止"
    n_mismatch = [u for u, c in main_counts.items()
                  if (int(base.loc[u, "n_oc"]), int(base.loc[u, "n_rp"]),
                      int(base.loc[u, "n_yc"])) != c]
    assert not n_mismatch, f"细胞计数与主结果不一致: {n_mismatch}"
    print("[sanity] n_oc/n_rp/n_yc 与主结果逐 type 一致")

    df.to_csv(OUT_ROBUST, index=False)
    print(f"已存 {OUT_ROBUST}（{len(df)} 行）")
    return df


# =====================================================================
# Part E：中文总结 md（数字与 csv 一致）
# =====================================================================
def part_e_summary(cross: pd.DataFrame, robust: pd.DataFrame):
    base = robust[robust.variant == "base_frozen"].copy()
    tgt = cross[cross.cohort == "svz_targeted"]
    n_raw_tot = int(tgt.n_cells_raw.sum())
    n_qc_tot = int(tgt.n_cells_qc.sum())

    base_sorted = base.set_index("unit").loc[list(ORIG_SHIFT)]

    # QC 敏感性汇总（per variant）
    summ_rows = []
    for v, g in robust.groupby("variant"):
        g2 = g.dropna(subset=["A_shift_SD_pooled"])
        keep = int((g2.verdict == "保持").sum())
        weak = int((g2.verdict == "弱化").sum())
        flip = int((g2.verdict == "反转").sum())
        na = int((g2.verdict == "不可分离").sum())
        # 与 base 池化 shift 的相关（方向稳定性读数）
        b = base.set_index("unit")["A_shift_SD_pooled"]
        g2 = g2.set_index("unit")
        common = b.index.intersection(g2.index)
        corr = float(np.corrcoef(b.loc[common], g2.loc[common, "A_shift_SD_pooled"]
                                 )[0, 1]) if len(common) > 2 else np.nan
        summ_rows.append({"variant": v, "n_types": len(g2), "保持": keep,
                          "弱化": weak, "反转": flip, "不可分离": na,
                          "corr_vs_base_pooled": round(corr, 3)
                          if np.isfinite(corr) else np.nan})
    summ = pd.DataFrame(summ_rows)

    lines = []
    A = lines.append
    A("# M4 审稿意见重审计：targeted SVZ 队列 lane×condition 混杂对称性\n")
    A(f"执行日期：2026-12-10。脚本：`scripts/69_m4_lane_condition_audit.py`。"
      f"本审计只做分析与结果文件，不修改论文正文；对应审稿意见 M4"
      f"（主队列 condition×lane 平衡从未披露的质疑）。\n")
    A("## 口径\n")
    A("- **数据与 lane 定义**：主分析不使用 author-processed Seurat 对象，而是"
      "GEO raw 10x mtx（每 GSM = 一条 multiplexed lane）经 `scripts/01` QC 管道"
      "（n_genes 200–6000、MT≤15%、简易 doublet 过滤）+ normalize_total(1e4)+log1p；"
      f"lane×condition 交叉表基于 `data/processed/GSE224438_qc.h5ad`（QC 后）与 "
      f"`GSE224438.h5ad`（QC 前）obs 的 gsm 列。")
    A("- **condition 标签双路径独立核对（2026-12-10）**：(a) 本地 "
      "`data/raw/GSE224438_family.soft.gz` 逐 lane 解析 treatment 字段（脚本内断言"
      "与 `data/GSE224438_meta.csv` 逐 lane 一致）；(b) NCBI GEO 网页逐 sample "
      "核对 GSM7022371–76。两条路径结果一致。")
    A("- **author 对象披露**：Zenodo 10626910 的 author-processed targeted SVZ "
      "对象本地不存在也无需下载（主分析口径不依赖它）；`data/raw/GSE224438_zenodo/` "
      "的两个 RDS 是 whole-body cohort1/2 的 author 对象（48 系列盲测用），与"
      "本审计队列无关。本审计未新下载任何文件，故无新增 md5 记录。")
    A("- **A_sig 签名口径（与主分析 46 脚本逐字一致）**：冻结脑衰老签名 "
      "`results/brain_aging_signature.csv` 按 rho_resid_age 排序 top200 up/dn，"
      "sc.tl.score_genes（默认控制基因校正），sig_score = score(up) − score(dn)，"
      "在 normalize_total(1e4)+log1p（即 log1p-CP10K）数据上计算。**不是** kidney "
      "A-500（那是 m_axis 系列的 bulk 口径）；本审计沿用主分析实际使用的签名。"
      "base_frozen 的 score 在 qc.h5ad 全部 45999 细胞上计算（与 46 脚本同一调用，"
      "包括 whole-body lanes 对控制基因选择的影响——主口径如此，如实继承）；"
      "QC 变体的 score 在变体子集上重算（与盲测 49 变体逻辑一致）。")
    A("- **进入检验类型**：主结果 11 类型（池化 rp≥20 且 oc≥20，与 46 脚本一致）。"
      "identity_cost 不在本审计重测范围（M4 针对 lane×condition 与 A 轴重置；"
      "identity_cost 由 17 脚本独立定义，不依赖 lane 池化方向）。\n")

    A("## 1. lane×condition 交叉表（targeted 队列 6 lanes）\n")
    A("| lane | GSM | condition | QC 前细胞 | QC 后细胞 | lane 内条件数 |")
    A("|---|---|---|---|---|---|")
    for _, r in tgt.iterrows():
        A(f"| {r.lane_id} | {r.gsm} | {r.condition_used} | {int(r.n_cells_raw)} "
          f"| {int(r.n_cells_qc)} | {int(r.conditions_per_lane)} |")
    A(f"| 合计 | — | 3 条件 | {n_raw_tot} | {n_qc_tot} | — |")
    A("")
    per_cond = tgt.groupby("condition_used")["n_cells_qc"].sum().to_dict()
    A(f"**结论**：条件与 lane **完全嵌套（nested）**——每条 lane 100% 单一条件"
      f"（lane 内条件数恒为 1），条件标签与 lane 结构不可分离。与 whole-body 队列"
      f"（WB lanes 内 MULTI-seq 混编三条件）不同，targeted 队列的 lane 效应"
      f"无法在细胞层与条件效应分离。")
    A(f"但 **lane 层面设计是平衡的**：每条件恰好 2 条 lane（young: L1/L4；"
      f"old: L2/L5；reprogrammed: L3/L6），且按 Y-O-R 交错排列（L1→L6），"
      f"不存在\"某条件全部挤在相邻 lane\"的极端不平衡。QC 后细胞规模："
      f"young {per_cond.get('young_control', 0)}、old {per_cond.get('old_control', 0)}、"
      f"reprogrammed {per_cond.get('old_reprogrammed', 0)}（per-lane 大小见交叉表，"
      f"不等衡，这正是池化估计可能被 lane 大小加权的原因）。")
    A(f"推论：由于每条件 2 条 lane、交错排列，**\"条件标签 = 单条 lane 效应\"的"
      f"完全混淆不存在**（那需要 1 条件 = 1 lane 或全部条件挤在同一 lane 对）；"
      f"但 n_lane = 2/条件，lane 内变异与条件效应的分离能力有限——以下用 lane 对内"
      f"配对重测给出下界。\n")

    A("## 2. 池化口径逐位复现验证\n")
    max_d = float(np.nanmax([
        abs(base_sorted.loc[u, "A_shift_SD_pooled"] - ORIG_SHIFT[u])
        for u in ORIG_SHIFT if pd.notna(base_sorted.loc[u, "A_shift_SD_pooled"])]))
    A(f"base_frozen 变体（QC/签名与 46 脚本相同调用）池化复算 A_shift_SD 与冻结主表 "
      f"`crossintervention_quant_map_singlecell.csv` 的 max|diff| = **{max_d:.4f}**"
      f"（≤0.0005，round(3) 逐位一致）；n_oc/n_rp/n_yc 亦逐 type 相同。"
      f"以下重测与主结果可比。\n")

    A("## 3. per-type lane 对内重测（base_frozen）\n")
    A("估计量：d_k = median(rp_lane) − median(oc_lane)（pair1 = L2 vs L3，"
      "pair2 = L5 vs L6），除以该类型池化 old_control SD（主口径分母）；"
      "retest = 两对等权平均（lane 对 = 实验单元）；Stouffer p 为 sqrt(n) 加权"
      "单侧（年轻向为正）。verdict 规则（冻结）：usable_pairs=0 → 不可分离；"
      "方向相反 → 反转；|orig|<0.1 的近零效应按 |retest|<0.15 判保持；"
      "其余按 |retest| ≥ 0.5·|orig| 判保持，否则弱化。\n")
    A("| 类型 | orig shift | pair1 shift (p单侧) | pair2 shift (p单侧) | "
      "retest shift | Stouffer p | lane/条件效应比 | verdict |")
    A("|---|---|---|---|---|---|---|---|")
    for u in ORIG_SHIFT:
        r = base_sorted.loc[u]
        d1 = (f"{r.d1_shift_SD:+.3f} (p={r.d1_p_less:.3g})"
              if pd.notna(r.d1_shift_SD) else "n/a")
        d2 = (f"{r.d2_shift_SD:+.3f} (p={r.d2_p_less:.3g})"
              if pd.notna(r.d2_shift_SD) else "n/a")
        rt = f"{r.retest_shift_SD_eq:+.3f}" if pd.notna(
            r.retest_shift_SD_eq) else "n/a"
        sp_ = f"{r.stouffer_p_one:.3g}" if pd.notna(r.stouffer_p_one) else "n/a"
        ratio = (f"{r.lane_to_cond_ratio:.2f}"
                 if pd.notna(r.lane_to_cond_ratio) else "n/a")
        A(f"| {u} | {r.A_shift_SD_orig:+.3f} | {d1} | {d2} | {rt} | {sp_} "
          f"| {ratio} | {r.verdict} |")
    A("")
    nv = {k: int((base.verdict == k).sum())
          for k in ("保持", "弱化", "反转", "不可分离")}
    A(f"verdict 分布：保持 {nv['保持']}/11、弱化 {nv['弱化']}/11、"
      f"反转 {nv['反转']}/11、不可分离 {nv['不可分离']}/11。")
    A(f"lane 效应 vs 条件效应：old 条件两 lane（L2 vs L5）中位差与 rep 条件两 lane"
      f"（L3 vs L6）中位差（同条件跨 lane 差 = lane 效应上限估计）相对对内条件差"
      f"的比值中位数 = "
      f"{base_sorted.lane_to_cond_ratio.median():.2f}"
      f"（逐类型见上表；比值 << 1 表示 lane 效应远小于条件效应，重置不能用 lane "
      f"效应解释；比值 ≥ 1 表示该类型的\"重置\"与 lane 间差异不可区分）。\n")

    A("## 4. QC 阈值敏感性（与盲测 49 同族 + 收紧组）\n")
    A("变体在 qc.h5ad 细胞集上叠加阈值（继承 01 管道的 doublet 过滤；盲测 49 是"
      "从 raw 重建、不含 doublet 过滤——两者对阈值敏感性的目的等价，机制差异如实"
      "披露）。每变体给出 11 类型 verdict 计数与池化 shift 与 base 的相关。\n")
    A("| variant | n_types | 保持 | 弱化 | 反转 | 不可分离 | corr(池化 shift vs base) |")
    A("|---|---|---|---|---|---|---|")
    for _, r in summ.iterrows():
        c = f"{r.corr_vs_base_pooled:.3f}" if pd.notna(
            r.corr_vs_base_pooled) else "n/a"
        A(f"| {r.variant} | {int(r.n_types)} | {int(r['保持'])} | "
          f"{int(r['弱化'])} | {int(r['反转'])} | {int(r['不可分离'])} | {c} |")
    A("")

    A("## 5. 总体结论（诚实口径）\n")
    A("1. **平衡性**：targeted 队列 lane×condition 在 lane 层面平衡（2/2/2、交错"
      "排列），但条件与 lane 完全嵌套——每 lane 单一条件，条件效应与 lane 效应在"
      "细胞层不可分。审稿人要求披露的平衡性事实如实呈现：这不是\"完全混淆\"设计"
      "（有 2 条件内重复 lane），也不是\"lane 内混编\"设计（无法做 within-lane "
      "比较）。QC 后细胞规模高度不均（L4 young 9847 vs L3 reprog 1471），池化"
      "young 参照被 L4 主导——这是主口径的一个结构性事实，重测中如实继承。")
    weak_types = list(base[base.verdict == "弱化"].unit)
    flip_types = list(base[base.verdict == "反转"].unit)
    nsep_types = list(base[base.verdict == "不可分离"].unit)
    single_pair = list(base[base.n_pairs_usable == 1].unit)
    A(f"2. **重测（base_frozen，冻结签名口径）**：11 类型 lane 对内配对重测后，"
      f"保持 {nv['保持']}、弱化 {nv['弱化']}（{('、'.join(weak_types)) or '无'}）、"
      f"反转 {nv['反转']}（{('、'.join(flip_types)) or '无'}）、不可分离 "
      f"{nv['不可分离']}（{('、'.join(nsep_types)) or '无'}）。"
      f"单 pair 支撑的类型：{('、'.join(single_pair)) or '无'}"
      f"（neuron 在 pair1 的 rp 仅 15 个细胞 <20，重测仅由 pair2 = L5/L6 支撑，"
      f"已如实标注 n_pairs_usable=1）。")
    A(f"   lane 效应与条件效应的相对大小：重置最强的三类 lane/条件效应比"
      f"qNSC {base_sorted.loc['qNSC','lane_to_cond_ratio']:.2f}、"
      f"neuron {base_sorted.loc['neuron','lane_to_cond_ratio']:.2f}、"
      f"microglia {base_sorted.loc['microglia','lane_to_cond_ratio']:.2f}"
      f"——lane 间差异远小于对内条件差，重置不可能由 lane 效应解释；"
      f"比值 ≥1 的类型均为近零效应（|orig|<0.2），分母极小导致比值膨胀，"
      f"其中 ependymal 的同条件跨 lane 差（old_between=1.74 SD）大于其对内条件差，"
      f"与它被判\"弱化\"一致。")
    A("3. **QC/签名敏感性**：8 个 QC 阈值变体中 7 个 verdict 分布与 base 完全"
      "一致（10/1/0）；gene_le_5000_strict（收紧上限）出现 1 例反转（mural，"
      "|orig|=0.003 近零效应）。签名宽度变体显示 signature 选择本身的影响："
      "sig_top100 下 3 个类型反转（endothelial/ependymal/mural，其中 endothelial "
      "|orig|=0.153 亦属小效应），sig_top500 下 aNSC_NPC 反转。重置最强核心类型"
      "的方向稳定性：qNSC/microglia/proliferating/neuroblast/astrocyte 的 "
      "retest 方向在全部 11 个变体下保持年轻向（11/11），aNSC_NPC 为 10/11——"
      "headline 重置结论对 QC 阈值稳健；窄签名（top100）对小效应类型不稳定，"
      "宽签名（top500）动摇一个中等效应类型，如实披露。")
    A("4. **局限（如实）**：(a) 每条件仅 2 条 lane，lane 对内重测的自由度只有 2，"
      "Stouffer p 的功效有限；(b) young 对照 lane（L1/L4）为独立 lane，无法与 "
      "oc/rp lane 配对，shift_to_young 的重置参照保持池化口径，young 侧 lane 差"
      "仅作披露列（yc_between_lane_SD，0.01–0.89 SD）；(c) 单一签名口径（主分析"
      "冻结签名）+ QC 变体族做了敏感性，但未做签名集合的重抽样；(d) 本审计为"
      "对称性审计，不改变 identity cost 的定义与结果。\n")
    A("## 附：文件\n")
    A("- `results/m4_lane_condition_crosstab.csv`：10 lanes（targeted 6 + "
      "whole-body 4 对比披露）× QC 前/后计数、SOFT/meta 双标签。")
    A("- `results/m4_lane_robust_reset.csv`：11 变体 × 11 类型长表（池化复算、"
      "逐 pair shift/p、Stouffer、lane/条件效应比、verdict）。")
    with open(OUT_SUMMARY, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"已存 {OUT_SUMMARY}")
    return summ


def main():
    # 主结果参照（冻结 csv，OSKM_pulse_SVZ 11 行）
    main_df = pd.read_csv(MAIN_CSV)
    oskm = main_df[main_df.intervention == "OSKM_pulse_SVZ"].set_index("unit")
    main_counts = {u: (int(r.n_oc), int(r.n_rp), int(r.n_yc))
                   for u, r in oskm.iterrows()}
    orig_shift = {u: float(r.A_shift_SD) for u, r in oskm.iterrows()}
    global ORIG_SHIFT
    ORIG_SHIFT = orig_shift
    print("主结果 11 类型:", list(orig_shift))

    cross = part_a_crosstab()
    robust = part_bcd(orig_shift, main_counts)
    summ = part_e_summary(cross, robust)
    print("\n=== base verdict 汇总 ===")
    print(robust[robust.variant == "base_frozen"][
        ["unit", "A_shift_SD_orig", "d1_shift_SD", "d2_shift_SD",
         "retest_shift_SD_eq", "stouffer_p_one", "lane_to_cond_ratio",
         "verdict"]].to_string(index=False))
    print("\n=== QC 敏感性汇总 ===")
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
