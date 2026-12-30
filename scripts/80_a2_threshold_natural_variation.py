# -*- coding: utf-8 -*-
"""A2：0.5 SD identity-cost 阈值的自然变异锚定（审稿意见）。

背景：主稿 identity cost 的 0.5 SD 阈值（scripts/17_score_system.py）是操作性
约定，审稿人反复批评其缺少外部参照。本脚本只用现有冻结数据，把 0.5 SD 换算到
三类自然变异尺度（均以 old_control 细胞级 SD 为单位，与冻结分母逐字一致）：

  (a) 鼠间（个体间）变异：
      SVZ targeted（17 鼠：young 5 / old 6 / OSKM 6；鼠映射 = 作者 Zenodo
      per-cell meta 的 MULTI-seq 去多路分解，(lane, 16bp BC) 双键，同
      scripts/76 / 78）与 TMS 肾（16 鼠，6 个年龄组）。
      每（鼠 × 类型）取 own-marker 得分中位数（>=10 细胞/鼠×类型），除以
      该类型 old_control（SVZ）或 old 组（TMS 肾，>=18m）细胞级 SD（ddof=1），
      报同 condition/同年龄组内跨鼠 SD 与跨全部 old 鼠 SD。
      含义：0.5 SD 阈值相当于多少个「鼠间自然波动」。
  (b) 自然衰老漂移：
      young vs old 的 own-marker 得分差（细胞级 mean 差，与冻结 identity_cost
      的分子口径一致；另给 median 差作敏感性），old 细胞级 SD 单位；
      0.5 SD 相当于自然衰老漂移的几倍/百分之几。
  (c) 「自然身份代价」：
      把 young 当作「干预」，用 scripts/17 同一 identity_cost 公式算
      young vs old 的 max(own_loss, prog_gain)（SD 单位）。
      自然老化本身的 identity cost 是多少，0.5 SD 是其几倍。

数据与口径（只读冻结文件，不下载、不改冻结结果）：
  - SVZ：data/processed/GSE224438_qc.h5ad（obs 已有 01 脚本冻结的
    SVZ_MARKERS 打分列 score_*）；细胞类型 = results/score_system_v1.csv
    的 11 个 identity-assessed 类型；old_control 细胞级 SD = 冻结分母。
  - TMS 肾：data/processed/TMS_kidney.h5ad（X 为 raw counts，无 score_* 列）。
    本脚本按 scripts/01_qc_gse224438.py 的 SVZ_MARKERS 同一基因集与同一调用
    （normalize_total(1e4) + log1p + sc.tl.score_genes，控制基因校正）打分。
    肾 cell_type 仅映射到冻结 SVZ 面板中有同类谱系的类型：
      macrophage -> microglia (score_microglia)
      kidney capillary endothelial cell / fenestrated cell /
        kidney cortex artery cell -> endothelial (score_endothelial)
      kidney mesangial cell -> mural (score_mural)
    其余肾类型（足细胞、各类肾小管上皮、B/T/NK/淋巴/浆细胞、成纤维等）
    在冻结 SVZ 面板中无同类谱系，跳过（见 summary 说明）。
    注：TMS 肾没有 qNSC/aNSC 等神经祖细胞谱系，prog_gain 仍按同一公式用
    {score_qNSC, score_aNSC_NPC, score_tac1_tap} 计算，但 qNSC/aNSC 为神经
    标记、在肾中非特异，仅作补充；TMS 的 own_loss 为主口径，prog_gain 需谨慎。

输出：
  results/a2_threshold_natural_variation.csv          tidy 长表（数字）
  results/a2_threshold_natural_variation_summary.txt  数字 + 解读 + 局限 + Methods 2 句
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
SVZ_QC = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SVZ_META = rf"{DIR}\data\processed\cioskkm_meta.csv"
TMS_H5AD = rf"{DIR}\data\processed\TMS_kidney.h5ad"
FROZEN_CSV = rf"{RES}\score_system_v1.csv"
OUT_CSV = rf"{RES}\a2_threshold_natural_variation.csv"
OUT_SUM = rf"{RES}\a2_threshold_natural_variation_summary.txt"

# ---- 冻结口径常量（scripts/17 / 01 逐字）----
ID_COST_MAX = 0.5
CONDS = ("young_control", "old_control", "old_reprogrammed")
SKIP_SCORES = {"score_neuron_exc", "score_neuron_inh"}
PRIMARY_SCORE = {
    "microglia": "score_microglia", "oligodendrocyte": "score_oligodendrocyte",
    "endothelial": "score_endothelial", "mural": "score_mural",
    "neuron": "score_neuron", "neuroblast": "score_neuroblast",
    "astrocyte": "score_astrocyte", "opc": "score_opc",
    "ependymal": "score_ependymal", "qNSC": "score_qNSC",
    "aNSC_NPC": "score_aNSC_NPC", "proliferating": "score_tac1_tap",
}
PROGENITOR_SCORES = ["score_qNSC", "score_aNSC_NPC", "score_tac1_tap"]
PROGENITOR_CTS = {"qNSC", "aNSC_NPC", "proliferating"}

SVZ_MARKERS = {  # scripts/01_qc_gse224438.py 逐字
    "qNSC": ["Hes5", "Gfap", "Aldh1l1", "Id3", "Ptn"],
    "aNSC_NPC": ["Ascl1", "Tubb3", "Fxyd6", "Hes1", "Eomes"],
    "neuroblast": ["Dcx", "Tbr1", "Rmssa", "Stmn2", "Elavl3", "Insm1"],
    "neuron": ["Slc17a7", "Rbfox3", "Camk2a"],
    "astrocyte": ["Aqp4", "S100b", "Gfap", "Aldoc"],
    "oligodendrocyte": ["Mbp", "Plp1", "Mog", "Mag"],
    "opc": ["Pdgfra", "Cspg4", "Sox10"],
    "microglia": ["C1qa", "C1qb", "Ptpre", "Tmem119", "Sall1", "Hexb"],
    "endothelial": ["Cldn5", "Cdh5", "Kdr", "Apln"],
    "mural": ["Acta2", "Rgs5", "Pdgfrb"],
    "ependymal": ["Foxj1", "Tekt1", "Rfx2"],
    "tac1_tap": ["Mki67", "Top2a", "Ccnd1"],
}

GSM_TARGETED = ["GSM7022371", "GSM7022372", "GSM7022373", "GSM7022374",
                "GSM7022375", "GSM7022376"]
MIN_CELLS = 10
COND_OF_AGE_TREAT = {
    "young_untr": "young_control",
    "old_untr": "old_control",
    "old_Dox": "old_reprogrammed",
}

# ---- TMS 肾映射（仅共享谱系；基于 SVZ_MARKERS 打分与肾注释的谱系对应）----
TMS_CELLTYPE_MAP = {
    "macrophage": "microglia",
    "kidney capillary endothelial cell": "endothelial",
    "fenestrated cell": "endothelial",
    "kidney cortex artery cell": "endothelial",
    "kidney mesangial cell": "mural",
}
TMS_YOUNG_AGES = ("1m", "3m")
TMS_OLD_AGES = ("18m", "21m", "24m", "30m")
TMS_AGES = ("1m", "3m", "18m", "21m", "24m", "30m")


def add_row(rows: list, **kw):
    """统一长表 schema；threshold_ratio = 0.5 / |value_sd|。"""
    v = kw.get("value_sd", np.nan)
    kw["threshold_ratio"] = (ID_COST_MAX / abs(v)
                             if pd.notna(v) and abs(v) > 1e-12 else np.nan)
    rows.append(kw)


# =====================================================================
# SVZ targeted
# =====================================================================
def map_svz_mouse(obs3: pd.DataFrame) -> pd.DataFrame:
    """作者 meta 的 barcode->mouse 映射（照抄 scripts/78 map_mouse）。"""
    meta = pd.read_csv(SVZ_META)
    need = ["cell_barcode", "MULTI_classification_rescued", "age_treatment",
            "orig.ident"]
    missing = [c for c in need if c not in meta.columns]
    assert not missing, f"作者 meta 缺列: {missing}"
    tgt = obs3.copy()
    tgt["lane_sample"] = [i.split("_", 1)[0] for i in tgt.index]
    tgt["bc"] = [i.split("_", 1)[1] for i in tgt.index]
    tgt["bc"] = tgt["bc"].str.replace(r"-\d+$", "", regex=True)
    tgt["lane_num"] = tgt["lane_sample"].str.replace(r"^3-", "", regex=True)

    lane_pre = meta["cell_barcode"].str.extract(r"^(l\d+)_", expand=False)
    bc_core = meta["cell_barcode"].str.extract(r"^l\d+_(.+)$", expand=False)
    assert bool((lane_pre == meta["orig.ident"].str.replace(
        "^Lane", "l", regex=True)).all()), "作者 barcode lane 前缀与 orig.ident 不一致"
    assert bool(bc_core.str.len().eq(16).all()), "作者 bc_core 非 16bp"
    mkey = lane_pre.str.replace("^l", "", regex=True) + "|" + bc_core
    assert bool(mkey.is_unique), "作者（lane,BC）键重复"
    tkey = tgt["lane_num"] + "|" + tgt["bc"]
    hit = meta.set_index(mkey).reindex(tkey.tolist())
    matched = hit["MULTI_classification_rescued"].notna().to_numpy()
    print(f"[SVZ map] targeted 细胞 {len(tgt)}，匹配作者 singlet "
          f"{int(matched.sum())}（{matched.mean():.1%}）")

    mid = np.full(len(tgt), np.nan, dtype=object)
    mid[matched] = [str(x) for x in
                    hit.loc[matched, "MULTI_classification_rescued"]]
    tgt["mouse_id"] = mid
    atv = np.full(len(tgt), np.nan, dtype=object)
    atv[matched] = [str(x) for x in hit.loc[matched, "age_treatment"]]
    tgt["author_age_treat"] = atv
    mm = tgt[tgt["mouse_id"].notna()].assign(
        cond_author=tgt.loc[tgt["mouse_id"].notna(), "author_age_treat"]
        .map(COND_OF_AGE_TREAT))
    disagree = mm[mm["cond_author"] != mm["condition"]]
    assert len(disagree) == 0, \
        f"作者 age_treatment 与冻结 lane 条件冲突 {len(disagree)} 例"
    n_mouse = tgt.loc[tgt["mouse_id"].notna()].groupby(
        "condition", observed=True)["mouse_id"].nunique()
    print(f"[SVZ map] 每条件匹配鼠数: {dict(n_mouse)}")
    return tgt


def svz_rows(rows: list, frozen: pd.DataFrame) -> dict:
    """SVZ targeted：鼠间变异 / 自然衰老漂移 / 自然身份代价。"""
    a = ad.read_h5ad(SVZ_QC, backed="r")
    obs = a.obs.copy()
    del a
    obs3 = obs[obs["condition"].isin(CONDS)].copy()
    assert set(obs3["gsm"].unique()) <= set(GSM_TARGETED), \
        "3 条件细胞应全部来自 6 条 targeted lanes"
    print(f"[SVZ] targeted 细胞 {len(obs3)}")
    tgt = map_svz_mouse(obs3)

    frozen = frozen.set_index("ct")
    svz_types = list(frozen.index)
    diag = {"types": svz_types, "sd_check": {}, "between": {},
            "drift": {}, "cost": {}}

    for ct in svz_types:
        g = tgt[tgt["celltype_rough"] == ct]
        prim = PRIMARY_SCORE[ct]
        sc_own = g[prim].astype(float)
        old = g[g["condition"] == "old_control"]
        yng = g[g["condition"] == "young_control"]
        rp = g[g["condition"] == "old_reprogrammed"]
        assert len(old) and len(yng), f"{ct}: 缺 old/young 细胞"

        sd_old = float(old[prim].astype(float).std(ddof=1))
        # 冻结分母 sanity（与 m9b sd_own_cell_frozen 同口径）
        diag["sd_check"][ct] = sd_old

        # ---------- (a) 鼠间变异：每鼠×类型 median（>=10 细胞）----------
        gg = g[g["mouse_id"].notna()][["mouse_id", "condition", prim]].copy()
        gg[prim] = gg[prim].astype(float)
        agg = (gg.groupby(["mouse_id", "condition"], observed=True)
                 .agg(n_cells=(prim, "size"), med=(prim, "median"))
                 .reset_index())
        agg = agg[agg["n_cells"] >= MIN_CELLS]
        # 断言每鼠仅一个 condition
        assert (agg.groupby("mouse_id")["condition"].nunique() <= 1).all()
        agg["med_sd"] = agg["med"] / sd_old

        groups = {
            "young_control": agg[agg["condition"] == "young_control"],
            "old_control": agg[agg["condition"] == "old_control"],
            "old_reprogrammed": agg[agg["condition"] == "old_reprogrammed"],
            "all_old": agg[agg["condition"].isin(
                ["old_control", "old_reprogrammed"])],
        }
        diag["between"][ct] = {}
        for gname, sub in groups.items():
            n_m = len(sub)
            sd_m = (float(sub["med_sd"].std(ddof=1)) if n_m >= 2 else np.nan)
            diag["between"][ct][gname] = sd_m
            add_row(
                rows, dataset="SVZ_targeted", analysis="between_mouse_variation",
                metric="mouse_level_sd_within_group", cell_type=ct,
                mapped_lineage=ct, score_name=prim, group=gname,
                n_mice=n_m, n_cells=int(sub["n_cells"].sum()),
                value_sd=(round(sd_m, 4) if pd.notna(sd_m) else np.nan),
                notes=("mouse-level median of own-marker score (>=10 cells/"
                       "mouse x type), divided by old_control cell-level SD "
                       "(ddof=1); SD across mice"
                       + ("; n_mice<2, SD not computable" if n_m < 2 else "")))

        # ---------- (b) 自然衰老漂移：young vs old own-marker ----------
        mean_old = float(old[prim].astype(float).mean())
        mean_yng = float(yng[prim].astype(float).mean())
        med_old = float(old[prim].astype(float).median())
        med_yng = float(yng[prim].astype(float).median())
        drift = (mean_old - mean_yng) / sd_old
        drift_med = (med_old - med_yng) / sd_old
        diag["drift"][ct] = drift
        add_row(
            rows, dataset="SVZ_targeted", analysis="natural_aging_drift",
            metric="own_drift_young_vs_old_mean", cell_type=ct,
            mapped_lineage=ct, score_name=prim, group="old_vs_young",
            n_mice=int(agg["mouse_id"].nunique()),
            n_cells=len(old) + len(yng), value_sd=round(drift, 4),
            notes=("(mean_old - mean_young)/SD_old_cell; positive = old higher "
                   "than young; negative = old lower than young (loss)"))
        add_row(
            rows, dataset="SVZ_targeted", analysis="natural_aging_drift",
            metric="own_drift_young_vs_old_median", cell_type=ct,
            mapped_lineage=ct, score_name=prim, group="old_vs_young",
            n_mice=int(agg["mouse_id"].nunique()),
            n_cells=len(old) + len(yng), value_sd=round(drift_med, 4),
            notes=("sensitivity: (median_old - median_young)/SD_old_cell"))

        # ---------- (c) 自然身份代价：young 当作干预 ----------
        comps = {}
        own_key = f"own_loss({prim})"
        comps[own_key] = drift  # (mean_old - mean_young)/SD_old
        if ct not in PROGENITOR_CTS:
            for c in PROGENITOR_SCORES:
                if c not in g.columns:
                    continue
                s = float(old[c].astype(float).std(ddof=1))
                if s <= 1e-6:
                    continue
                comps[f"prog_gain({c})"] = (
                    (float(yng[c].astype(float).mean())
                     - float(old[c].astype(float).mean())) / s)
        cost = max(comps.values())
        lineage = max(comps, key=comps.get)
        own_loss = comps[own_key]
        prog_vals = [v for k, v in comps.items() if k.startswith("prog_gain")]
        prog_max = max(prog_vals) if prog_vals else np.nan
        diag["cost"][ct] = {"cost": cost, "lineage": lineage,
                            "own_loss": own_loss, "prog_max": prog_max}
        add_row(
            rows, dataset="SVZ_targeted", analysis="natural_identity_cost",
            metric="own_loss_young_as_intervention", cell_type=ct,
            mapped_lineage=ct, score_name=prim, group="young_as_intervention",
            n_mice=int(agg["mouse_id"].nunique()),
            n_cells=len(old) + len(yng), value_sd=round(own_loss, 4),
            notes="(mean_old - mean_young)/SD_old_cell; same formula as scripts/17 own_loss")
        if pd.notna(prog_max):
            add_row(
                rows, dataset="SVZ_targeted", analysis="natural_identity_cost",
                metric="prog_gain_max_young_as_intervention", cell_type=ct,
                mapped_lineage=ct, score_name=prim,
                group="young_as_intervention",
                n_mice=int(agg["mouse_id"].nunique()),
                n_cells=len(old) + len(yng), value_sd=round(prog_max, 4),
                notes=("max over {score_qNSC, score_aNSC_NPC, score_tac1_tap} "
                       "of (mean_young - mean_old)/SD_old_cell"))
        add_row(
            rows, dataset="SVZ_targeted", analysis="natural_identity_cost",
            metric="natural_identity_cost", cell_type=ct,
            mapped_lineage=ct, score_name=prim, group="young_as_intervention",
            n_mice=int(agg["mouse_id"].nunique()),
            n_cells=len(old) + len(yng), value_sd=round(cost, 4),
            notes=f"max(own_loss, prog_gain); dominant={lineage}")
        # 冻结 OSKM 参照
        fr_cost = float(frozen.loc[ct, "identity_cost"])
        fr_line = str(frozen.loc[ct, "identity_cost_lineage"])
        add_row(
            rows, dataset="SVZ_targeted", analysis="natural_identity_cost",
            metric="frozen_OSKM_identity_cost_reference", cell_type=ct,
            mapped_lineage=ct, score_name=prim, group="OSKM_vs_old",
            n_mice=np.nan, n_cells=np.nan, value_sd=round(fr_cost, 4),
            notes=f"frozen results/score_system_v1.csv; dominant={fr_line}")
    return diag


# =====================================================================
# TMS kidney
# =====================================================================
def tms_score_and_rows(rows: list) -> dict:
    """TMS 肾：按 01 脚本 SVZ_MARKERS 打分，映射共享谱系后做三类锚定。"""
    a = ad.read_h5ad(TMS_H5AD)
    print(f"[TMS] 读入 {a.shape}；X 为 raw counts，normalize_total(1e4)+log1p")
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for ct, genes in SVZ_MARKERS.items():
        valid = [g for g in genes if g in a.var_names]
        assert valid, f"TMS 肾缺少 marker: {ct}"
        sc.tl.score_genes(a, valid, score_name=f"score_{ct}", use_raw=False)
    obs = a.obs.copy()
    del a
    score_cols = [f"score_{ct}" for ct in SVZ_MARKERS]
    print(f"[TMS] 打分列: {len(score_cols)}；细胞 {len(obs)}，鼠 "
          f"{obs['mouse_id'].nunique()}，年龄 {sorted(obs['age'].unique())}")

    diag = {"mapped": TMS_CELLTYPE_MAP, "sd_check": {}, "between": {},
            "drift": {}, "cost": {}}
    for cell_type, lineage in TMS_CELLTYPE_MAP.items():
        g = obs[obs["cell_type"] == cell_type]
        prim = PRIMARY_SCORE[lineage]
        sc_own = g[prim].astype(float)
        old = g[g["age"].isin(TMS_OLD_AGES)]
        yng = g[g["age"].isin(TMS_YOUNG_AGES)]
        assert len(old) and len(yng), f"{cell_type}: 缺 old/young 细胞"
        sd_old = float(old[prim].astype(float).std(ddof=1))
        diag["sd_check"][cell_type] = sd_old

        # ---------- (a) 鼠间变异 ----------
        gg = g[g["mouse_id"].notna()][["mouse_id", "age", prim]].copy()
        gg[prim] = gg[prim].astype(float)
        agg = (gg.groupby(["mouse_id", "age"], observed=True)
                 .agg(n_cells=(prim, "size"), med=(prim, "median"))
                 .reset_index())
        agg = agg[agg["n_cells"] >= MIN_CELLS]
        agg["med_sd"] = agg["med"] / sd_old
        assert (agg.groupby("mouse_id", observed=True)["age"].nunique()
                <= 1).all()

        groups = {}
        for age in TMS_AGES:
            groups[age] = agg[agg["age"] == age]
        groups["young_all(1m+3m)"] = agg[agg["age"].isin(TMS_YOUNG_AGES)]
        groups["old_all(>=18m)"] = agg[agg["age"].isin(TMS_OLD_AGES)]
        diag["between"][cell_type] = {}
        for gname, sub in groups.items():
            n_m = len(sub)
            if n_m < 1:
                continue  # 该年龄无 >=10 细胞的鼠（如 24m 非免疫类型）
            sd_m = (float(sub["med_sd"].std(ddof=1)) if n_m >= 2 else np.nan)
            diag["between"][cell_type][gname] = sd_m
            add_row(
                rows, dataset="TMS_kidney", analysis="between_mouse_variation",
                metric="mouse_level_sd_within_group", cell_type=cell_type,
                mapped_lineage=lineage, score_name=prim, group=gname,
                n_mice=n_m, n_cells=int(sub["n_cells"].sum()),
                value_sd=(round(sd_m, 4) if pd.notna(sd_m) else np.nan),
                notes=("SVZ marker score on kidney cell type; mouse-level "
                       "median (>=10 cells/mouse x type) divided by old "
                       "(>=18m) cell-level SD (ddof=1); SD across mice"
                       + ("; n_mice<2, SD not computable" if n_m < 2 else "")))

        # ---------- (b) 自然衰老漂移 ----------
        mean_old = float(old[prim].astype(float).mean())
        mean_yng = float(yng[prim].astype(float).mean())
        med_old = float(old[prim].astype(float).median())
        med_yng = float(yng[prim].astype(float).median())
        drift = (mean_old - mean_yng) / sd_old
        drift_med = (med_old - med_yng) / sd_old
        diag["drift"][cell_type] = drift
        n_old_mice = int(agg.loc[agg["age"].isin(TMS_OLD_AGES),
                                 "mouse_id"].nunique())
        n_yng_mice = int(agg.loc[agg["age"].isin(TMS_YOUNG_AGES),
                                 "mouse_id"].nunique())
        add_row(
            rows, dataset="TMS_kidney", analysis="natural_aging_drift",
            metric="own_drift_young_vs_old_mean", cell_type=cell_type,
            mapped_lineage=lineage, score_name=prim, group="old_vs_young",
            n_mice=n_old_mice + n_yng_mice, n_cells=len(old) + len(yng),
            value_sd=round(drift, 4),
            notes=("(mean_old - mean_young)/SD_old_cell; old=18m/21m/24m/30m, "
                   "young=1m/3m; positive = old higher than young"))
        add_row(
            rows, dataset="TMS_kidney", analysis="natural_aging_drift",
            metric="own_drift_young_vs_old_median", cell_type=cell_type,
            mapped_lineage=lineage, score_name=prim, group="old_vs_young",
            n_mice=n_old_mice + n_yng_mice, n_cells=len(old) + len(yng),
            value_sd=round(drift_med, 4),
            notes="sensitivity: (median_old - median_young)/SD_old_cell")

        # ---------- (c) 自然身份代价 ----------
        comps = {f"own_loss({prim})": drift}
        if lineage not in PROGENITOR_CTS:
            for c in PROGENITOR_SCORES:
                s = float(old[c].astype(float).std(ddof=1))
                if s <= 1e-6:
                    continue
                comps[f"prog_gain({c})"] = (
                    (float(yng[c].astype(float).mean())
                     - float(old[c].astype(float).mean())) / s)
        cost = max(comps.values())
        dom = max(comps, key=comps.get)
        prog_vals = [v for k, v in comps.items() if k.startswith("prog_gain")]
        prog_max = max(prog_vals) if prog_vals else np.nan
        diag["cost"][cell_type] = {"cost": cost, "lineage": dom,
                                   "own_loss": drift, "prog_max": prog_max}
        add_row(
            rows, dataset="TMS_kidney", analysis="natural_identity_cost",
            metric="own_loss_young_as_intervention", cell_type=cell_type,
            mapped_lineage=lineage, score_name=prim,
            group="young_as_intervention",
            n_mice=n_old_mice + n_yng_mice, n_cells=len(old) + len(yng),
            value_sd=round(drift, 4),
            notes=("(mean_old - mean_young)/SD_old_cell; kidney own-marker "
                   "drift; primary TMS natural-cost component"))
        if pd.notna(prog_max):
            add_row(
                rows, dataset="TMS_kidney", analysis="natural_identity_cost",
                metric="prog_gain_max_young_as_intervention",
                cell_type=cell_type, mapped_lineage=lineage, score_name=prim,
                group="young_as_intervention",
                n_mice=n_old_mice + n_yng_mice, n_cells=len(old) + len(yng),
                value_sd=round(prog_max, 4),
                notes=("SVZ progenitor scores {qNSC, aNSC_NPC, tac1_tap} on "
                       "kidney; qNSC/aNSC markers are neural and off-target "
                       "in kidney—interpret cautiously"))
        add_row(
            rows, dataset="TMS_kidney", analysis="natural_identity_cost",
            metric="natural_identity_cost", cell_type=cell_type,
            mapped_lineage=lineage, score_name=prim,
            group="young_as_intervention",
            n_mice=n_old_mice + n_yng_mice, n_cells=len(old) + len(yng),
            value_sd=round(cost, 4),
            notes=(f"max(own_loss, prog_gain); dominant={dom}; "
                   "SVZ analogue on kidney, own_loss is primary"))
    return diag


# =====================================================================
# summary
# =====================================================================
def fmt_range(vals: pd.Series, nd=3) -> str:
    v = vals.dropna().astype(float)
    if not len(v):
        return "n/a"
    return (f"median {v.median():.{nd}f} (range {v.min():.{nd}f} to "
            f"{v.max():.{nd}f}; n={len(v)})")


def summarize(rows: list, svz_diag: dict, tms_diag: dict,
              frozen: pd.DataFrame) -> str:
    df = pd.DataFrame(rows)
    frozen = frozen.set_index("ct")

    def sub(ds, an, met, group=None):
        d = df[(df.dataset == ds) & (df.analysis == an) & (df.metric == met)]
        if group is not None:
            d = d[d.group == group]
        return d

    L: list[str] = []
    A = L.append
    A("A2：0.5 SD identity-cost 阈值的自然变异锚定（SVZ targeted + TMS 肾）")
    A("执行日期：2026-12-19。脚本：scripts/80_a2_threshold_natural_variation.py。")
    A("口径：所有数值均以 old_control（SVZ）或 old（TMS 肾，>=18m）细胞级 SD "
      "（ddof=1）为单位；identity cost 公式逐字复用 scripts/17_score_system.py"
      "（own_loss + prog_gain 取 max，阈值 0.5 SD）。冻结结果未改动。"
      "CSV 中 threshold_ratio = 0.5/|value_sd|（0.5 SD 相当于该尺度的多少倍）。")
    A("")

    # ---------- SVZ ----------
    A("=" * 72)
    A("一、SVZ targeted（GSE224438；11 个 identity-assessed 类型；17 鼠："
      "young 5 / old 6 / OSKM 6）")
    A("=" * 72)
    A("")
    A("-- (a) 鼠间（个体间）变异：每鼠×类型 own-marker 得分 median（>=10 细胞/"
      "鼠×类型）换算成 old_control 细胞级 SD 单位 --")
    for gname, label in (("young_control", "young_control 同组内跨鼠 SD"),
                         ("old_control", "old_control 同组内跨鼠 SD"),
                         ("old_reprogrammed", "old_reprogrammed(OSKM) 同组内跨鼠 SD"),
                         ("all_old", "跨全部 old 鼠（old_control+old_reprogrammed）SD")):
        d = sub("SVZ_targeted", "between_mouse_variation",
                "mouse_level_sd_within_group", gname)
        v = d.set_index("cell_type")["value_sd"]
        med = v.dropna().median()
        A(f"- {label}: {fmt_range(v)} SD 单位；"
          + (f"0.5 SD ≈ {0.5/med:.2f} 个鼠间 SD" if med and med > 0 else "n/a"))
    A("  注：old_control 中 aNSC_NPC、ependymal 仅 1 只鼠可用，neuron 0 只；"
      "这些类型同组 SD 不可计算（已如实列为 NaN），但 all_old 可计算。")
    A("")
    A("-- (b) 自然衰老漂移：young vs old own-marker 差（细胞级 mean，"
      "old_control 细胞级 SD 单位；正=old 高于 young，负=old 低于 young） --")
    d = sub("SVZ_targeted", "natural_aging_drift",
            "own_drift_young_vs_old_mean").set_index("cell_type")
    dv = d["value_sd"].astype(float)
    ad_ = dv.abs()
    A(f"- 11 类型 signed drift: {fmt_range(dv)} SD")
    A(f"- |drift|: {fmt_range(ad_)} SD；0.5 SD ≈ {0.5/ad_.median():.2f} 倍中位"
      f"自然衰老漂移（0.5 SD 是中位 |drift| 的 {0.5/ad_.median():.2f} 倍；"
      f"中位 |drift| 是 0.5 SD 的 {ad_.median()/0.5*100:.1f}%）")
    A(f"- |drift| > 0.5 SD 的类型数: {int((ad_ > 0.5).sum())}/{len(ad_)}")
    A("- 各类型 drift (mean/median 敏感性):")
    dm = sub("SVZ_targeted", "natural_aging_drift",
             "own_drift_young_vs_old_median").set_index("cell_type")["value_sd"]
    for ct in svz_diag["types"]:
        A(f"    {ct:16s} mean-based {dv.loc[ct]:+.3f} SD | "
          f"median-based {float(dm.loc[ct]):+.3f} SD")
    A("")
    A("-- (c) 自然身份代价：把 young 当作「干预」，同一 identity_cost 公式 --")
    d = sub("SVZ_targeted", "natural_identity_cost",
            "natural_identity_cost").set_index("cell_type")
    cv = d["value_sd"].astype(float)
    A(f"- 11 类型自然身份代价: {fmt_range(cv)} SD")
    A(f"- |natural cost|: {fmt_range(cv.abs())} SD；0.5 SD ≈ "
      f"{0.5/cv.abs().median():.2f} 倍中位自然身份代价")
    A(f"- natural identity cost >= 0.5 SD 的类型数: {int((cv >= 0.5).sum())}/"
      f"{len(cv)}")
    A("- 与冻结 OSKM 干预 identity cost 对照：")
    fr = frozen.loc[svz_diag["types"], "identity_cost"].astype(float)
    A(f"    冻结 OSKM identity_cost: {fmt_range(fr)} SD；"
      f">=0.5 SD: {int((fr >= 0.5).sum())}/{len(fr)} 类型")
    A(f"    自然代价中位 |{cv.abs().median():.3f}| vs 冻结 OSKM 中位 "
      f"|{fr.abs().median():.3f}| SD")
    A("")
    A("  类型明细（SVZ，SD 单位）：")
    A("  | 类型 | 鼠间SD(oc) | 鼠间SD(all old) | 自然漂移(mean) | 自然漂移(med) | "
      "自然代价(own_loss) | 自然代价(prog_gain max) | 自然代价(max) | 冻结OSKM代价 |")
    A("  |---|---|---|---|---|---|---|---|---|")
    def _f(x, sign=False):
        if pd.isna(x):
            return "n/a"
        return f"{x:+.3f}" if sign else f"{x:.3f}"

    for ct in svz_diag["types"]:
        b_oc = svz_diag["between"][ct].get("old_control", np.nan)
        b_all = svz_diag["between"][ct].get("all_old", np.nan)
        c = svz_diag["cost"][ct]
        A(f"  | {ct} | {_f(b_oc)} | {_f(b_all)} | {_f(dv.loc[ct], True)} | "
          f"{_f(float(dm.loc[ct]), True)} | {_f(c['own_loss'], True)} | "
          f"{_f(c['prog_max'], True)} | {_f(c['cost'], True)} | "
          f"{_f(float(frozen.loc[ct, 'identity_cost']), True)} |")
    A("")

    # ---------- TMS ----------
    A("=" * 72)
    A("二、TMS 肾（16 鼠；6 年龄组；仅共享谱系映射到冻结 SVZ marker 面板）")
    A("=" * 72)
    A("")
    A("映射（SVZ_MARKERS 逐字打分；TMS 肾无 score_* 列，本脚本 normalize_total"
      "(1e4)+log1p+score_genes 现场计算）：")
    for k, v in TMS_CELLTYPE_MAP.items():
        A(f"  - {k} -> {v} ({PRIMARY_SCORE[v]})")
    A("未映射（冻结 SVZ 面板无同类谱系，跳过）：podocyte、各类肾小管/集合管"
      "上皮、B/T/NK/淋巴/浆/白细胞、brush cell、fibroblast、kidney cell 等。")
    A("")
    A("-- (a) 鼠间变异（每鼠×类型 median，>=10 细胞；old 细胞级 SD 单位） --")
    for gname in ("1m", "3m", "18m", "21m", "24m", "30m",
                  "young_all(1m+3m)", "old_all(>=18m)"):
        d = sub("TMS_kidney", "between_mouse_variation",
                "mouse_level_sd_within_group", gname)
        if not len(d):
            continue
        v = d.set_index("cell_type")["value_sd"].astype(float)
        med = v.dropna().median()
        A(f"- {gname}: {fmt_range(v)} SD"
          + (f"；0.5 SD ≈ {0.5/med:.2f} 倍中位鼠间 SD" if med and med > 0 else ""))
    A("  注：24m 样本仅含免疫细胞（无 fenestrated/endothelial/mesangial）；"
      "kidney capillary endothelial cell 在 old 组仅 2 只鼠有 >=10 细胞，"
      "kidney mesangial cell 在 30m 无 >=10 细胞鼠，估计很不稳定。")
    A("")
    A("-- (b) 自然衰老漂移（old>=18m vs young 1m/3m；own-marker 细胞级 mean 差） --")
    d = sub("TMS_kidney", "natural_aging_drift",
            "own_drift_young_vs_old_mean").set_index("cell_type")
    dv_t = d["value_sd"].astype(float)
    A(f"- 映射类型 signed drift: {fmt_range(dv_t)} SD")
    A(f"- |drift|: {fmt_range(dv_t.abs())} SD；0.5 SD ≈ "
      f"{0.5/dv_t.abs().median():.2f} 倍中位自然衰老漂移"
      if dv_t.abs().median() > 0 else "- |drift| median = 0")
    A("")
    A("-- (c) 自然身份代价（young 当作干预，同一 identity_cost 公式） --")
    d = sub("TMS_kidney", "natural_identity_cost",
            "natural_identity_cost").set_index("cell_type")
    cv_t = d["value_sd"].astype(float)
    A(f"- 映射类型 own_loss（主口径）: {fmt_range(dv_t)} SD；0.5 SD ≈ "
      f"{0.5/dv_t.abs().median():.2f} 倍中位 own_loss"
      if dv_t.abs().median() > 0 else "- 中位 own_loss 为 0")
    A(f"- 映射类型自然身份代价（max(own_loss, prog_gain)，含非特异神经祖"
      f"分数）: {fmt_range(cv_t)} SD；0.5 SD ≈ "
      f"{0.5/cv_t.abs().median():.2f} 倍中位自然代价"
      if cv_t.abs().median() > 0 else "- 中位自然代价为 0")
    A("  注意：TMS 肾无 qNSC/aNSC 神经祖细胞谱系，prog_gain 用冻结 SVZ 祖细胞"
      "打分计算仅为公式类比，qNSC/aNSC 标记在肾中非特异，4/5 类型的 max 由 "
      "prog_gain 主导；own_loss 为更可信口径（见下表）。")
    A("")
    A("  类型明细（TMS 肾，SD 单位）：")
    A("  | 肾 cell_type | 映射谱系 | 鼠间SD(old_all) | 鼠间SD(young_all) | "
      "自然漂移(mean) | 自然代价(own_loss) | 自然代价(prog_gain max) | 自然代价(max) |")
    A("  |---|---|---|---|---|---|---|---|")
    for cell_type in TMS_CELLTYPE_MAP:
        b_old = tms_diag["between"][cell_type].get("old_all(>=18m)", np.nan)
        b_yng = tms_diag["between"][cell_type].get("young_all(1m+3m)", np.nan)
        c = tms_diag["cost"][cell_type]
        A(f"  | {cell_type} | {TMS_CELLTYPE_MAP[cell_type]} | "
          f"{b_old:.3f} | {b_yng:.3f} | {tms_diag['drift'][cell_type]:+.3f} | "
          f"{c['own_loss']:+.3f} | {c['prog_max']:+.3f} | {c['cost']:+.3f} |")
    A("")

    # ---------- 综合解读 + Methods ----------
    svz_bo = sub("SVZ_targeted", "between_mouse_variation",
                 "mouse_level_sd_within_group", "old_control")["value_sd"].dropna()
    svz_ba = sub("SVZ_targeted", "between_mouse_variation",
                 "mouse_level_sd_within_group", "all_old")["value_sd"].dropna()
    svz_dr = dv.abs()
    svz_co = cv.abs()
    tms_bo = sub("TMS_kidney", "between_mouse_variation",
                 "mouse_level_sd_within_group", "old_all(>=18m)")["value_sd"].dropna()
    tms_dr = dv_t.abs()
    tms_co = cv_t.abs()

    A("=" * 72)
    A("三、关键结论（数字）")
    A("=" * 72)
    A(f"- SVZ：同 old_control 组内跨鼠 SD 中位 {svz_bo.median():.3f} SD 单位"
      f"（范围 {svz_bo.min():.3f}–{svz_bo.max():.3f}，{len(svz_bo)} 类型）；"
      f"跨全部 old 鼠 SD 中位 {svz_ba.median():.3f}（{svz_ba.min():.3f}–"
      f"{svz_ba.max():.3f}，{len(svz_ba)} 类型）。因此 0.5 SD ≈ "
      f"{0.5/svz_bo.median():.1f} 倍同组鼠间 SD（all-old: "
      f"{0.5/svz_ba.median():.1f} 倍）。")
    A(f"- SVZ 自然衰老漂移 |drift| 中位 {svz_dr.median():.3f} SD（范围 "
      f"{svz_dr.min():.3f}–{svz_dr.max():.3f}）：0.5 SD 是中位自然衰老漂移的 "
      f"{0.5/svz_dr.median():.1f} 倍（中位漂移仅占 0.5 SD 的 "
      f"{svz_dr.median()/0.5*100:.1f}%）；{int((svz_dr>0.5).sum())}/{len(svz_dr)} "
      f"类型自然漂移超过 0.5 SD。")
    A(f"- SVZ 自然身份代价（young 当干预）|cost| 中位 {svz_co.median():.3f} SD"
      f"（范围 {svz_co.min():.3f}–{svz_co.max():.3f}）：0.5 SD 是其 "
      f"{0.5/svz_co.median():.1f} 倍；{int((cv>=0.5).sum())}/{len(cv)} 类型达到 "
      f"0.5 SD（冻结 OSKM 干预为 {int((fr>=0.5).sum())}/{len(fr)} 类型，中位 "
      f"|cost| {fr.abs().median():.3f} SD）。")
    svz_nat_hi = [ct for ct in svz_diag["types"]
                  if svz_diag["cost"][ct]["cost"] >= ID_COST_MAX]
    svz_drift_hi = [ct for ct in svz_diag["types"]
                    if abs(svz_diag["drift"][ct]) > ID_COST_MAX]
    tms_full_hi = [ct for ct in TMS_CELLTYPE_MAP
                   if tms_diag["cost"][ct]["cost"] >= ID_COST_MAX]
    A(f"- TMS 肾（3 条共享谱系、5 个肾 cell_type）：old_all 跨鼠 SD 中位 "
      f"{tms_bo.median():.3f} SD（{tms_bo.min():.3f}–{tms_bo.max():.3f}）；"
      f"自然漂移/own_loss |drift| 中位 {tms_dr.median():.3f} SD（0.5 SD ≈ "
      f"{0.5/tms_dr.median():.1f} 倍）；含非特异 prog_gain 的 max 自然代价 "
      f"|cost| 中位 {tms_co.median():.3f} SD（0.5 SD ≈ "
      f"{0.5/tms_co.median():.1f} 倍）；0.5 SD ≈ {0.5/tms_bo.median():.1f} 倍"
      "鼠间 SD。")
    A("")

    A("=" * 72)
    A("四、解读")
    A("=" * 72)
    A("- 0.5 SD 阈值在 SVZ 中约为同组鼠间自然波动的 "
      f"{0.5/svz_bo.median():.1f} 倍、中位自然衰老漂移的 "
      f"{0.5/svz_dr.median():.1f} 倍、中位自然老化 identity cost 的 "
      f"{0.5/svz_co.median():.1f} 倍：即阈值约为典型自然个体间波动/典型自然"
      "衰老漂移的 2 倍量级，不是「噪声水平」的截断。")
    A(f"- 但自然老化并非全部低于 0.5 SD：自然衰老漂移超过 0.5 SD 的类型 "
      f"{len(svz_drift_hi)}/11（{', '.join(svz_drift_hi) or '无'}）；把 young "
      f"当干预的自然 identity cost >=0.5 SD 的类型 {len(svz_nat_hi)}/11"
      f"（{', '.join(svz_nat_hi) or '无'}）——其中 ependymal/microglia 由 "
      "own_loss 主导（old 高于 young），oligodendrocyte 由 prog_gain"
      "(score_aNSC_NPC) 主导。因此 0.5 SD 与部分类型的自然衰老漂移同量级，"
      "不能宣称「远大于一切自然衰老漂移」；它是典型自然变异的约 1.4–2.2 倍，"
      "并且冻结 OSKM 干预同样有 3/11 类型（astrocyte/ependymal/qNSC）>=0.5 SD。")
    A("- 冻结 OSKM 与自然老化都出现 >=0.5 SD 的类型（如 ependymal），说明 0.5 SD "
      "是「与自然变异同量级」的经验阈值；其区分力主要来自安全窗联合判据"
      "（A 轴 reset 且 identity cost <0.5 SD），而非阈值本身远高于自然漂移。")
    A("- TMS 肾的 3 条共享谱系给出同量级的外部参照（0.5 SD 约为 old_all 鼠间 SD 的 "
      f"{0.5/tms_bo.median():.1f} 倍、own_loss 自然漂移的 "
      f"{0.5/tms_dr.median():.1f} 倍、含非特异 prog_gain 的 max 自然代价的 "
      f"{0.5/tms_co.median():.1f} 倍）；own_loss 方向以 old 低于 young（负漂移）"
      "为主（macrophage -0.615 SD），与 SVZ 中 ependymal/microglia 的正漂移方向"
      "相反，提示自然衰老漂移具细胞类型特异性；TMS 映射类型少、老年组鼠数少，"
      "仅作支持性外部锚定。")
    A("")

    A("=" * 72)
    A("五、局限（如实）")
    A("=" * 72)
    A("- SVZ targeted 每条件仅 5–6 只鼠（old_control 中部分类型仅 0–1 只鼠满足"
      ">=10 细胞/鼠×类型），鼠间 SD 由 2–6 个点估计，极不稳定；本分析只作"
      "描述性量级锚定，不做显著性推断。")
    A("- SVZ 鼠身份来自作者 MULTI-seq 去多路分解的 per-cell 标注（Zenodo "
      "12613762 v2），冻结 targeted 细胞中 71.7% 匹配到 singlet 鼠 ID；未匹配"
      "细胞不进入鼠间分析，可能引入选择偏差。")
    A("- TMS 肾：16 只鼠分 6 个年龄组，每组 2–4 只鼠；24m 仅含免疫细胞；"
      "kidney capillary endothelial cell 老年可用鼠仅 2 只、mesangial 在 30m "
      "无 >=10 细胞鼠——TMS 鼠间 SD 尤其不稳定。")
    A("- TMS 肾的 marker 打分是现场按 SVZ_MARKERS 同一基因集与同一调用计算的"
      "（TMS 肾原文件无 score_* 列）；仅 macrophage/内皮/系膜 3 条谱系可映射，"
      "其余肾类型（足细胞、肾小管上皮、淋巴细胞、成纤维等）因冻结 SVZ 面板无"
      "同类谱系而跳过；microglia 标记含 Tmem119/Sall1 等脑小胶质特异基因，"
      "在肾巨噬细胞中可能非特异。")
    A("- TMS 肾自然身份代价的 prog_gain 用冻结 SVZ 祖细胞打分（qNSC/aNSC_NPC/"
      "tac1_tap）计算，qNSC/aNSC 为神经标记、在肾中非特异；TMS 以 own_loss "
      "为主口径，prog_gain 仅作公式类比，解读需谨慎。")
    A("- SVZ 的 young vs old 差用细胞级 mean（与冻结 identity_cost 分子口径"
      "一致），未按鼠加权；鼠级 median 的敏感性结果见 CSV。")
    A("- 本分析只新增脚本与结果文件，不改 docs/、不改冻结 results、不下载数据。")
    A("")

    # Methods 英文 2 句（动态填数字）
    A("=" * 72)
    A("六、建议 Methods 英文（2 句，含数字与口径）")
    A("=" * 72)
    s1 = (
        "To anchor the 0.5-SD identity-cost threshold against natural "
        "variation, we expressed mouse-level marker-score medians (>=10 cells "
        "per mouse x cell type) and young-versus-old marker-score differences "
        "in old-control cell-level SD units (ddof=1): across the 11 SVZ "
        "identity-assessed cell types, the median between-mouse SD was "
        f"{svz_bo.median():.2f} SD units within old controls "
        f"({svz_ba.median():.2f} SD units across all old mice), the median "
        f"absolute young-versus-old own-marker drift was {svz_dr.median():.2f} "
        "SD units, and the median natural ageing identity cost (treating young "
        f"as the intervention in the same max(own_loss, prog_gain) formula) was "
        f"{svz_co.median():.2f} SD units, so the 0.5-SD threshold corresponded "
        f"to approximately {0.5/svz_bo.median():.1f}x the between-mouse SD, "
        f"{0.5/svz_dr.median():.1f}x the median natural ageing drift, and "
        f"{0.5/svz_co.median():.1f}x the median natural ageing identity cost, "
        "although natural ageing itself reached >=0.5 SD in "
        f"{len(svz_nat_hi)} of 11 cell types "
        f"({', '.join(svz_nat_hi) if svz_nat_hi else 'none'})."
    )
    s2 = (
        "In an independent TMS kidney dataset (16 mice, 6 age groups; three "
        "shared lineages mapped onto the same marker panel: macrophage to "
        "microglia, endothelial cells to endothelial, and mesangial cells to "
        "mural), the median between-mouse SD was "
        f"{tms_bo.median():.2f} SD units and the median young-versus-old "
        f"own-marker drift (the own-loss component when young is treated as "
        f"the intervention) was {tms_dr.median():.2f} SD units, corresponding "
        f"to approximately {0.5/tms_bo.median():.1f}x and "
        f"{0.5/tms_dr.median():.1f}x the 0.5-SD threshold; these anchors are "
        "descriptive and rest on only 5-6 (SVZ) or 2-4 (TMS kidney) mice per "
        "group, so the variance estimates are imprecise."
    )
    A("Sentence 1: " + s1)
    A("")
    A("Sentence 2: " + s2)
    A("")
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print(f"已存 {OUT_SUM}")
    return "\n".join(L)


def main():
    frozen = pd.read_csv(FROZEN_CSV)
    rows: list[dict] = []

    svz_diag = svz_rows(rows, frozen)
    # 冻结分母 sanity：与 m9b sd_own_cell_frozen 对表（若文件存在）
    m9b_path = rf"{RES}\m9b_identity_cost_per_mouse.csv"
    try:
        m9b = pd.read_csv(m9b_path)
        m9b = m9b[m9b["min_cells_per_animal_ct"] == MIN_CELLS].set_index("unit")
        for ct, sd in svz_diag["sd_check"].items():
            if ct in m9b.index and pd.notna(m9b.loc[ct, "sd_own_cell_frozen"]):
                assert abs(sd - float(m9b.loc[ct, "sd_own_cell_frozen"])) < 1e-3, \
                    f"{ct}: sd_old {sd} vs m9b {m9b.loc[ct, 'sd_own_cell_frozen']}"
        print("[sanity] SVZ old_control cell-level SD 与 m9b 冻结分母一致")
    except FileNotFoundError:
        print("[warn] 未找到 m9b csv，跳过 SD 对表")

    tms_diag = tms_score_and_rows(rows)

    df = pd.DataFrame(rows)
    # 统一列顺序
    cols = ["dataset", "analysis", "metric", "cell_type", "mapped_lineage",
            "score_name", "group", "n_mice", "n_cells", "value_sd",
            "threshold_ratio", "notes"]
    df = df[cols]
    df.to_csv(OUT_CSV, index=False)
    print(f"已存 {OUT_CSV}（{len(df)} 行）")

    summarize(rows, svz_diag, tms_diag, frozen)

    print("\n=== 关键数值（value_sd 单位 = old_control/old 细胞级 SD）===")
    show = df[df["metric"].isin(
        ["natural_identity_cost", "own_drift_young_vs_old_mean"])]
    print(show[["dataset", "cell_type", "mapped_lineage", "metric",
                "value_sd", "threshold_ratio"]].to_string(index=False))


if __name__ == "__main__":
    main()
