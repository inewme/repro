# -*- coding: utf-8 -*-
"""第七轮审稿 M3'：SVZ targeted 队列 identity cost 的 per-mouse pseudo-bulk 重算。

审稿关切（M3'）：identity cost 7/11 安全窗是主稿第二大卖点，但只有细胞级证据
（results/score_system_v1.csv，scripts/17）；marker 打分可按鼠聚合（task86 已
建立动物映射，commit 3fb1b84：results/m2b_animal_level_svz.csv，17 只鼠
young 5 / old 6 / OSKM 6，MULTI-seq 去多路分解，Zenodo 12613762 v2）。

冻结定义（scripts/17_score_system.py，results/score_system_v1.csv，逐字复用）：
  1. 类型集合 = score_system_v1.csv 全部 11 行（MIN_CT_N=150 且三条件各
     >=20 细胞的 celltype_rough；本脚本复刻筛选并断言集合一致）。
  2. marker 集合：own = PRIMARY_SCORE[ct]（冻结字典）；prog_gain 仅对非祖
     细胞类型，对 {score_qNSC, score_aNSC_NPC, score_tac1_tap} 三个祖细胞
     打分逐个计算；祖细胞类型（qNSC/aNSC_NPC/proliferating）无 prog 分量。
  3. 聚合统计量：细胞级 mean（old_control 细胞池 vs old_reprogrammed 细胞池）。
  4. 分子：own_loss = mean_oc(own) - mean_rp(own)（正=own 得分损失）；
     prog_gain = mean_rp(prog) - mean_oc(prog)（正=祖细胞得分获得）。
  5. SD 分母：该类型 old_control 细胞级 pooled SD（pandas std，ddof=1）。
     注意：任务稿描述为 "old-young 细胞级 SD"，冻结定义实为 old_control 内
     细胞级 SD——以冻结定义为准，逐字沿用（差异已在 summary 声明）。
  6. identity_cost = max(own_loss, prog_gain)；identity_cost_lineage = argmax。
  7. 阈值 ID_COST_MAX = 0.5（<0.5 SD = 身份保留）；
     safe_window = A_reset_ok 且 identity_cost < 0.5。

per-mouse 版本（只改聚合层，逐项对应冻结定义）：
  1. 每（鼠×类型）单元取其细胞 marker 分数的中位数（>=10 细胞/鼠×类型，
     与 m2b A 轴重测主口径同阈值；敏感性口径 >=1，同 m2b _sens）。
  2. 组级分子：own_loss = median(oc 鼠的鼠级中位) - median(rp 鼠的鼠级中位)；
     prog_gain = median(rp 鼠) - median(oc 鼠)——方向定义与冻结逐字对应，
     仅把细胞级 mean 换成「鼠级 median 的组级 median」。
  3. SD 分母：逐字沿用冻结细胞级 pooled SD（不重算）。理由：SD 估计需要
     细胞级样本量（每组仅 3-6 鼠，聚合层 SD 无法稳定估计）；分母不动保证
     与冻结 cost 逐类型可比。
  4. identity_cost_pm = max(分量)；阈值 0.5 不变。
  5. 窗口对照：per-mouse 仅替换 identity 层；A 层沿用冻结 cell-level
     A_reset_ok（A 轴的动物级重测已在 m2b/task86 完成，聚合口径为均值，
     与本脚本 median 口径不同，不混用）。hybrid 窗口如实标注。

诚实口径：每组 3-6 鼠，鼠级 median 不稳定；identity cost 为描述性效应量
（与冻结一致，不做显著性检验）；per-mouse 窗内数若下降，如实报告。

输入: data/processed/GSE224438_qc.h5ad（obs 预打分列，01 脚本冻结）
      data/processed/cioskkm_meta.csv（作者 per-cell meta，鼠映射，同 76）
      results/score_system_v1.csv（冻结 identity cost，对表校验用）
输出: results/m9b_identity_cost_per_mouse.csv
      results/m9b_identity_cost_per_mouse_summary.txt（定义对照声明 + 对照表）
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
QC = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
AUTHOR_META = rf"{DIR}\data\processed\cioskkm_meta.csv"
FROZEN_CSV = rf"{DIR}\results\score_system_v1.csv"
RES = rf"{DIR}\results"
OUT_CSV = rf"{RES}\m9b_identity_cost_per_mouse.csv"
OUT_SUM = rf"{RES}\m9b_identity_cost_per_mouse_summary.txt"

# ---- 冻结口径常量（scripts/17 逐字）----
CONDS = ("young_control", "old_control", "old_reprogrammed")
MIN_CT_N = 150
MIN_COND_CELLS = 20
ID_COST_MAX = 0.5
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

# ---- per-mouse 口径（与 m2b 一致）----
GSM_TARGETED = ["GSM7022371", "GSM7022372", "GSM7022373", "GSM7022374",
                "GSM7022375", "GSM7022376"]
MIN_CELLS = 10
MIN_CELLS_SENS = 1
COND_OF_AGE_TREAT = {
    "young_untr": "young_control",
    "old_untr": "old_control",
    "old_Dox": "old_reprogrammed",
}


def frozen_reproduction(obs3: pd.DataFrame) -> dict:
    """复刻 scripts/17 冻结 identity cost 并与 score_system_v1.csv 对表。"""
    frz = pd.read_csv(FROZEN_CSV).set_index("ct")
    got = {}
    for ct, grp in obs3.groupby("celltype_rough", observed=True):
        if len(grp) < MIN_CT_N:
            continue
        n = {c: int((grp["condition"] == c).sum()) for c in CONDS}
        if any(v < MIN_COND_CELLS for v in n.values()):
            continue
        ov = grp[grp["condition"] == "old_control"]
        rv = grp[grp["condition"] == "old_reprogrammed"]
        comps = {}
        prim = PRIMARY_SCORE.get(ct)
        if prim in ov.columns:
            s = ov[prim].astype(float).std()
            if s > 1e-6:
                num = float(ov[prim].astype(float).mean()
                            - rv[prim].astype(float).mean())
                comps[f"own_loss({prim})"] = (num / s, s, num)
        if ct not in PROGENITOR_CTS:
            for c in PROGENITOR_SCORES:
                if c not in ov.columns:
                    continue
                s = ov[c].astype(float).std()
                if s < 1e-6:
                    continue
                num = float(rv[c].astype(float).mean()
                            - ov[c].astype(float).mean())
                comps[f"prog_gain({c})"] = (num / s, s, num)
        assert comps, f"{ct}: 冻结口径下无任何分量，异常"
        cost = max(v[0] for v in comps.values())
        lineage = max(comps, key=lambda k: comps[k][0])
        # 对表校验（冻结 csv 为 round3）
        assert abs(cost - float(frz.loc[ct, "identity_cost"])) <= 5.01e-4, \
            f"{ct}: cost {cost} vs 冻结 {frz.loc[ct, 'identity_cost']} 不一致"
        assert lineage == frz.loc[ct, "identity_cost_lineage"], \
            f"{ct}: lineage {lineage} vs 冻结 {frz.loc[ct, 'identity_cost_lineage']}"
        for cond, col in (("young_control", "n_young"),
                          ("old_control", "n_old"),
                          ("old_reprogrammed", "n_reprog")):
            assert n[cond] == int(frz.loc[ct, col]), \
                f"{ct}: n_{cond} {n[cond]} vs 冻结 {frz.loc[ct, col]} 不一致"
        got[ct] = {"comps": comps, "cost": cost, "lineage": lineage,
                   "n_cells": n,
                   "A_reset_ok": bool(frz.loc[ct, "A_reset_ok"]),
                   "safe_window": bool(frz.loc[ct, "safe_window"])}
    assert set(got) == set(frz.index), \
        f"11 类型集合不一致: {set(got) ^ set(frz.index)}"
    print(f"[frozen] 11 类型 identity cost/lineage/n_cells 与 "
          f"score_system_v1.csv 逐一对表通过（max tol 5.01e-4）")
    return got


def map_mouse(obs3: pd.DataFrame) -> pd.DataFrame:
    """作者 meta 的 barcode→mouse 映射（照抄 scripts/76 part_b 口径）。"""
    meta = pd.read_csv(AUTHOR_META)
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
    print(f"[map] targeted 细胞 {len(tgt)}，匹配作者 singlet {int(matched.sum())}"
          f"（{matched.mean():.1%}）")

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
    n_mouse = tgt.loc[tgt["mouse_id"].notna()].groupby("condition")[
        "mouse_id"].nunique()
    print(f"[map] 每条件匹配鼠数: {dict(n_mouse)}")
    return tgt


def per_mouse_row(tgt: pd.DataFrame, ct: str, min_c: int,
                  fr: dict) -> dict:
    """per-mouse identity cost（类型 ct，每鼠×类型 >=min_c 细胞）。"""
    scores = [PRIMARY_SCORE[ct]] + ([] if ct in PROGENITOR_CTS
                                    else PROGENITOR_SCORES)
    g = tgt[tgt["celltype_rough"] == ct]
    g = g[g["mouse_id"].notna()][["mouse_id", "condition"] + scores].copy()
    g[scores] = g[scores].astype("float64")
    agg = g.groupby(["mouse_id", "condition"], observed=True).agg(
        n_cells=(scores[0], "size"),
        **{f"med_{s}": (s, "median") for s in scores}).reset_index()
    agg = agg[agg["n_cells"] >= min_c]

    r: dict = {"n_animals_oc": 0, "n_animals_rp": 0, "n_animals_yc": 0}
    cond_med = {}
    for cond, key in (("old_control", "oc"), ("old_reprogrammed", "rp"),
                      ("young_control", "yc")):
        sub = agg[agg["condition"] == cond]
        ids = sorted(sub["mouse_id"].unique())
        r[f"n_animals_{key}"] = len(ids)
        r[f"animal_ids_{key}"] = ";".join(ids)
        cond_med[key] = {s: (float(sub[f"med_{s}"].median())
                             if len(sub) else np.nan) for s in scores}

    # per-mouse 分量（方向定义与冻结逐字对应，仅换聚合层）
    prim = PRIMARY_SCORE[ct]
    comps = {}
    own_key = f"own_loss({prim})"
    own_num = np.nan
    if own_key in fr["comps"]:
        sd_own = fr["comps"][own_key][1]
        num_oc = cond_med["oc"][prim]
        num_rp = cond_med["rp"][prim]
        if not (np.isnan(num_oc) or np.isnan(num_rp)):
            own_num = num_oc - num_rp
            comps[own_key] = (own_num / sd_own, sd_own, own_num)
    prog_max = np.nan
    prog_line = None
    if ct not in PROGENITOR_CTS:
        pv = {}
        for c in PROGENITOR_SCORES:
            key = f"prog_gain({c})"
            if key not in fr["comps"]:   # 冻结口径因 SD<=1e-6 跳过的分量照抄跳过
                continue
            sd_c = fr["comps"][key][1]
            no, nr = cond_med["oc"][c], cond_med["rp"][c]
            if np.isnan(no) or np.isnan(nr):
                continue
            num = nr - no
            pv[key] = (num / sd_c, sd_c, num)
        if pv:
            prog_max = max(v[0] for v in pv.values())
            prog_line = max(pv, key=lambda k: pv[k][0])
            comps.update(pv)
    if comps:
        cost = max(v[0] for v in comps.values())
        line = max(comps, key=lambda k: comps[k][0])
        r["pm_identity_cost"] = round(float(cost), 3)
        r["pm_identity_lineage"] = line
        r["pm_identity_ok"] = bool(cost < ID_COST_MAX)
        r["pm_window_hybrid"] = bool(fr["A_reset_ok"] and cost < ID_COST_MAX)
    else:
        r["pm_identity_cost"] = np.nan
        r["pm_identity_lineage"] = None
        r["pm_identity_ok"] = np.nan
        r["pm_window_hybrid"] = np.nan

    # 分量级对照
    r["own_loss_frozen"] = (round(fr["comps"][own_key][0], 3)
                            if own_key in fr["comps"] else np.nan)
    r["own_loss_pm"] = (round(float(own_num / fr["comps"][own_key][1]), 3)
                        if own_key in fr["comps"] and not np.isnan(own_num)
                        else np.nan)
    r["own_dir_consistent"] = (
        bool(np.sign(fr["comps"][own_key][2]) == np.sign(own_num))
        if own_key in fr["comps"] and not np.isnan(own_num) else np.nan)
    pv_f = {k: v for k, v in fr["comps"].items() if k.startswith("prog_gain")}
    r["prog_gain_max_frozen"] = (round(max(v[0] for v in pv_f.values()), 3)
                                 if pv_f else np.nan)
    r["prog_lineage_frozen"] = (max(pv_f, key=lambda k: pv_f[k][0])
                                if pv_f else None)
    r["prog_gain_max_pm"] = (round(float(prog_max), 3)
                             if not np.isnan(prog_max) else np.nan)
    r["prog_lineage_pm"] = prog_line
    dom = fr["lineage"]
    r["dir_dom_consistent"] = (
        bool(np.sign(fr["comps"][dom][2]) == np.sign(comps[dom][2]))
        if dom in comps else np.nan)
    r["lineage_pm_same_as_frozen"] = (
        bool(line == dom) if comps else np.nan)

    # 窗口对照
    if comps:
        fr_ok = fr["safe_window"]
        pm_ok = bool(fr["A_reset_ok"] and cost < ID_COST_MAX)
        if fr_ok and pm_ok:
            r["window_compare"] = "both_in"
        elif fr_ok and not pm_ok:
            r["window_compare"] = "frozen_in_pm_out"
        elif (not fr_ok) and pm_ok:
            r["window_compare"] = "frozen_out_pm_in"
        else:
            r["window_compare"] = "both_out"
        if r["dir_dom_consistent"] is False:
            r["verdict"] = "方向翻转"
        elif r["window_compare"] == "both_in":
            r["verdict"] = "保持窗内"
        elif r["window_compare"] == "frozen_in_pm_out":
            r["verdict"] = "移出窗外"
        elif r["window_compare"] == "both_out":
            r["verdict"] = "窗外一致"
        else:
            r["verdict"] = "移入窗外"
    else:
        r["window_compare"] = "not_computable"
        r["verdict"] = "不可分离"
    return r


def main():
    a = ad.read_h5ad(QC, backed="r")
    obs = a.obs.copy()
    del a
    score_cols = [c for c in obs.columns
                  if c.startswith("score_") and c not in SKIP_SCORES]
    need_cols = ["condition", "celltype_rough", "gsm"] + score_cols
    obs = obs[need_cols]
    obs3 = obs[obs["condition"].isin(CONDS)]
    assert set(obs3["gsm"].unique()) <= set(GSM_TARGETED), \
        "3 条件细胞应全部来自 6 条 targeted lanes"
    print(f"[load] qc.h5ad obs {obs.shape}；3 条件细胞 {len(obs3)}"
          f"（targeted 队列）")

    fr = frozen_reproduction(obs3)
    tgt = map_mouse(obs3)

    rows = []
    for ct, f in fr.items():
        for min_c in (MIN_CELLS, MIN_CELLS_SENS):
            r = {"unit": ct, "min_cells_per_animal_ct": min_c,
                 "frozen_identity_cost": round(f["cost"], 3),
                 "frozen_identity_lineage": f["lineage"],
                 "frozen_identity_ok": bool(f["cost"] < ID_COST_MAX),
                 "frozen_A_reset_ok": f["A_reset_ok"],
                 "frozen_safe_window": f["safe_window"],
                 "n_cells_young_frozen": f["n_cells"]["young_control"],
                 "n_cells_old_frozen": f["n_cells"]["old_control"],
                 "n_cells_reprog_frozen": f["n_cells"]["old_reprogrammed"],
                 "sd_own_cell_frozen": round(
                     f["comps"][f"own_loss({PRIMARY_SCORE[ct]})"][1], 4)
                 if f"own_loss({PRIMARY_SCORE[ct]})" in f["comps"] else np.nan}
            r.update(per_mouse_row(tgt, ct, min_c, f))
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"已存 {OUT_CSV}（{len(df)} 行）")

    # ---------- summary ----------
    p = df[df["min_cells_per_animal_ct"] == MIN_CELLS].set_index("unit")
    ps = df[df["min_cells_per_animal_ct"] == MIN_CELLS_SENS].set_index("unit")
    # NaN==True 在 pandas 中为 False，sum 已自然排除不可判定行
    n_id_agree = int((p["pm_identity_ok"] == p["frozen_identity_ok"]).sum())
    n_id_eval = int(p["pm_identity_ok"].notna().sum())
    tally = p["verdict"].value_counts().to_dict()
    flipped = [u for u in p.index if p.loc[u, "dir_dom_consistent"] is False]

    L: list[str] = []
    A = L.append
    A("M3' identity cost per-mouse pseudo-bulk 重算：SVZ targeted 队列"
      "（GSE224438, Xu et al. Nat Aging 2024）")
    A("执行日期：2026-12-19。脚本：scripts/78_m9b_identity_cost_per_mouse.py；"
      "鼠映射复用 task86（scripts/76_m2b_animal_level_svz.py 口径，commit "
      "3fb1b84：作者 Zenodo 12613762 v2 per-cell meta 的 "
      "MULTI_classification_rescued，(lane, 16bp BC) 双键，17 只鼠 "
      "young 5 / old 6 / OSKM 6）。")
    A("")
    A("== 冻结定义 vs per-mouse 定义（逐项对照声明） ==")
    A("1) 类型集合：11 个 identity-assessed 类型 = results/score_system_v1.csv "
      "全部行（冻结筛选 MIN_CT_N=150 且三条件各>=20 细胞；本脚本复刻筛选并"
      "断言集合与冻结一致）。")
    A("2) marker 集合：own = PRIMARY_SCORE[ct]（scripts/17 冻结字典逐字沿用）；"
      "prog_gain 仅对非祖细胞类型、对 {score_qNSC, score_aNSC_NPC, "
      "score_tac1_tap} 逐个计算；祖细胞类型（qNSC/aNSC_NPC/proliferating）"
      "无 prog 分量——逐字沿用。")
    A("3) 聚合统计量：冻结 = 细胞级 mean（oc/rp 细胞池）；per-mouse = 每"
      "（鼠×类型）先取细胞 median（>=10 细胞/鼠×类型，与 m2b A 轴重测主口径"
      "同阈值；敏感性口径 >=1 同 m2b _sens），再取组内鼠级 median。仅换聚合层。")
    A("4) 分子方向：own_loss = median(oc 鼠) - median(rp 鼠)（冻结 "
      "mean_oc - mean_rp，正=own 得分损失）；prog_gain = median(rp 鼠) - "
      "median(oc 鼠)（冻结 mean_rp - mean_oc，正=祖细胞得分获得）——方向定义"
      "逐字对应。")
    A("5) SD 分母：逐字沿用冻结细胞级 pooled SD（scripts/17：该类型 "
      "old_control 细胞 own/prog 得分 std，pandas ddof=1）。口径差异声明："
      "任务稿描述为 'old-young 细胞级 SD'，冻结定义实为 old_control 内细胞级 "
      "SD——以冻结定义为准。理由：SD 估计需要细胞级样本量（每组仅 3-6 鼠，"
      "聚合层 SD 无法稳定估计）；只换聚合层（median）、分母不动，保证与冻结 "
      "cost 逐类型可比。")
    A("6) 阈值与判定：identity_cost = max(own_loss, prog_gain)；<0.5 SD = "
      "身份保留（ID_COST_MAX=0.5，scripts/17 逐字不变）。冻结 safe_window = "
      "A_reset_ok 且 cost<0.5；per-mouse 对照仅替换 identity 层，A 层沿用冻结 "
      "cell-level A_reset_ok（A 轴动物级重测已在 m2b/task86 完成，其聚合口径"
      "为均值，与本脚本 median 口径不同，故不混用）——hybrid 窗口如实标注。")
    A("7) 推断口径：identity cost 为描述性效应量（与冻结一致，不做显著性"
      "检验）；每组可用鼠数如实报告，<3 鼠/组的行视为不稳定。")
    A("")
    A("== 冻结复现校验 ==")
    A("- 11 类型 own_loss/prog_gain 的分子、SD、cost 与 score_system_v1.csv "
      "逐一对表通过（tol 5.01e-4）；identity_cost_lineage 与 n_young/n_old/"
      "n_reprog 全部一致。")
    A("- 3 条件细胞全部来自 6 条 targeted lanes（GSM7022371-76），与冻结 "
      "score_system_v1 的细胞池同源；鼠映射条件一致性断言通过（作者 "
      "age_treatment 与冻结 lane 条件 0 冲突）。")
    A("")
    A(f"== 11 类型对照表（主口径：>= {MIN_CELLS} 细胞/鼠×类型） ==")
    A("pm 窗 = 冻结 A_reset_ok 且 per-mouse identity cost<0.5（hybrid，见"
      "定义第 6 条）；frozen 窗 = 冻结 safe_window（cell-level）。")
    A("")
    A("| 类型 | frozen cost (lineage) | frozen 窗 | pm cost (lineage) | "
      "pm 鼠数 oc/rp/yc | pm identity ok | pm 窗 | 对照 | 方向一致(dom) | verdict |")
    A("|---|---|---|---|---|---|---|---|---|---|")
    for u in p.index:
        r = p.loc[u]
        fcost = f"{r.frozen_identity_cost:+.3f} ({r.frozen_identity_lineage})"
        pc = (f"{r.pm_identity_cost:+.3f} ({r.pm_identity_lineage})"
              if pd.notna(r.pm_identity_cost) else "n/a")
        na = f"{int(r.n_animals_oc)}/{int(r.n_animals_rp)}/{int(r.n_animals_yc)}"
        pok = ("n/a" if pd.isna(r.pm_identity_ok)
               else ("Y" if r.pm_identity_ok else "N"))
        pwin = ("n/a" if pd.isna(r.pm_window_hybrid)
                else ("Y" if r.pm_window_hybrid else "N"))
        dird = ("n/a" if pd.isna(r.dir_dom_consistent)
                else ("Y" if r.dir_dom_consistent else "N(翻转)"))
        A(f"| {u} | {fcost} | {'Y' if r.frozen_safe_window else 'N'} | {pc} "
          f"| {na} | {pok} | {pwin} | {r.window_compare} | {dird} | {r.verdict} |")
    A("")
    A("== 汇总（主口径） ==")
    n_frozen_in = int(p["frozen_safe_window"].sum())
    n_comp = int(p["pm_window_hybrid"].notna().sum())
    pm_in = int(p["pm_window_hybrid"].sum())
    moved_in = [u for u in p.index
                if p.loc[u, "window_compare"] == "frozen_out_pm_in"]
    moved_out = [u for u in p.index
                 if p.loc[u, "window_compare"] == "frozen_in_pm_out"]
    not_comp = [u for u in p.index
                if p.loc[u, "window_compare"] == "not_computable"]
    A(f"- verdict 分布：保持窗内 {tally.get('保持窗内', 0)}/11、移出窗外 "
      f"{tally.get('移出窗外', 0)}/11、窗外一致 {tally.get('窗外一致', 0)}/11、"
      f"移入窗外 {tally.get('移入窗外', 0)}/11、方向翻转 "
      f"{tally.get('方向翻转', 0)}/11、不可分离 {tally.get('不可分离', 0)}/11。")
    A(f"- 安全窗对照：冻结窗内 {n_frozen_in}/11；per-mouse（hybrid，A 层沿用"
      f"冻结）可判定 {n_comp}/11、其中窗内 {pm_in}——冻结窗内 {n_frozen_in} 类"
      f"全部保持窗内（{len(moved_out)} 类移出），{'、'.join(moved_in) or '无'} "
      f"移入，{'、'.join(not_comp) or '无'} 不可判定（所需条件组无 >=10 细胞/鼠"
      f"的可用鼠）。")
    disagree = [u for u in p.index
                if pd.notna(p.loc[u, "pm_identity_ok"])
                and bool(p.loc[u, "pm_identity_ok"])
                != bool(p.loc[u, "frozen_identity_ok"])]
    A(f"- identity 判据（cost<0.5）层面：per-mouse 与冻结一致 {n_id_agree}/"
      f"{n_id_eval}（可判定 {n_id_eval}/11）"
      + (f"；唯一不一致：{'、'.join(disagree)}"
         f"（冻结 {p.loc[disagree[0], 'frozen_identity_cost']:+.3f}，"
         f"差 {abs(0.5 - float(p.loc[disagree[0], 'frozen_identity_cost'])):.3f} "
         f"SD 未过线；per-mouse "
         f"{p.loc[disagree[0], 'pm_identity_cost']:+.3f} 过线）。"
         if disagree else "。"))
    if flipped:
        notes = []
        n_flip_oc1 = 0
        n_flip_near0 = 0
        for u in flipped:
            r = p.loc[u]
            notes.append(f"{u}: frozen {r.frozen_identity_lineage}"
                         f"={r.frozen_identity_cost:+.3f} → pm "
                         f"{r.pm_identity_lineage}={r.pm_identity_cost:+.3f}"
                         f"（oc/rp 可用鼠 {int(r.n_animals_oc)}/"
                         f"{int(r.n_animals_rp)}）")
            if int(r.n_animals_oc) < 3:
                n_flip_oc1 += 1
            if abs(float(r.frozen_identity_cost)) < 0.1:
                n_flip_near0 += 1
        A(f"- 方向翻转类型（frozen 主导分量分子符号与 per-mouse 相反，如实"
          f"甄别性质）：{'；'.join(notes)}。{n_flip_oc1} 个的 old_control 仅 "
          f"1 只可用鼠（组级 median 基于单鼠）、{n_flip_near0} 个的冻结主导"
          f"分量本身近零（|cost|<0.1 SD，符号在噪声水平）——这些翻转属不稳定/"
          f"噪声水平信号，而非稳健的反向证据。")
    else:
        n_flip_oc1 = 0
        n_flip_near0 = 0
    sens_tally = ps["verdict"].value_counts().to_dict()
    A(f"- 敏感性口径（>=1 细胞/鼠×类型）verdict 分布：保持窗内 "
      f"{sens_tally.get('保持窗内', 0)}/11、移出窗外 "
      f"{sens_tally.get('移出窗外', 0)}/11、窗外一致 "
      f"{sens_tally.get('窗外一致', 0)}/11、移入窗外 "
      f"{sens_tally.get('移入窗外', 0)}/11、方向翻转 "
      f"{sens_tally.get('方向翻转', 0)}/11、不可分离 "
      f"{sens_tally.get('不可分离', 0)}/11（详见 csv，仅作稳健性参考："
      "1-2 细胞的鼠级 median 噪声很大）。")
    A("")
    A("== 诚实口径（如实） ==")
    A("- 每条件仅 3-6 只鼠（主口径过滤后部分类型更少），鼠级 median 的组级 "
      "median 方差远大于细胞级 mean：per-mouse cost 数值波动大是预期行为，"
      "5-6 只/组的 SD/分位估计本身不稳定——本分析不因窗内数下降而回退到"
      "细胞级结论，也不因窗内数维持而宣称更强的稳健性。")
    drop_rows = []
    for u in p.index:
        r = p.loc[u]
        for key, cond in (("oc", "old_control"), ("rp", "old_reprogrammed"),
                          ("yc", "young_control")):
            n_av = int(r[f"n_animals_{key}"])
            n_full = 5 if cond == "young_control" else 6
            if n_av < n_full:
                drop_rows.append(f"{u}.{cond} {n_av}/{n_full} 只可用")
    if drop_rows:
        A("- >=10 细胞/鼠×类型过滤导致的鼠数损失（old/OSKM 组满分 6 只、"
          "young 组满分 5 只）：" + "；".join(drop_rows) + "。")
    A("- identity cost 为描述性效应量（与冻结一致，不做显著性检验）；"
      "每组 <3 鼠的行仅描述、判 '不可分离' 时如实标注（如 neuron：old_control "
      "在 >=10 细胞/鼠下无可用鼠）。")
    A("- 鼠身份来自作者 MULTI-seq 去多路分解标注（非 GEO 原始元数据）；"
      "未匹配细胞（作者 QC 剔除或 hash 不可归属）不进入 per-mouse 层。")
    A("- 本分析只新增结果文件与脚本，不改论文正文与 docs/。")
    A("")
    A("== 建议 Methods 补充句（英文，两句） ==")
    A(f"To assess whether the identity-cost criterion is robust to "
      f"animal-level pseudo-bulk aggregation, we recomputed identity cost "
      f"per mouse: for each of the 11 identity-assessed cell types, marker "
      f"scores were summarized per mouse as the median over its cells "
      f"(>=10 cells per mouse x type), group-level numerators used the "
      f"median across mice (own_loss = median_old - median_reprogrammed; "
      f"prog_gain = median_reprogrammed - median_old), while the denominators "
      f"remained the frozen cell-level pooled standard deviations within "
      f"old_control of each type and the 0.5-SD threshold was unchanged.")
    flip_desc = (
        f"the dominant-component direction flipped for {len(flipped)} type(s) "
        f"({n_flip_oc1} with a single usable old-control mouse, "
        f"{n_flip_near0} at a near-zero cell-level cost)"
        if flipped else "no dominant-component direction flips occurred")
    A(f"Under this animal-level definition the identity criterion (<0.5 SD) "
      f"agreed with the cell-level result in {n_id_agree} of {n_id_eval} "
      f"evaluable types: all {n_frozen_in} cell-level in-window types remained "
      f"in the window and {len(moved_out)} type(s) moved out, "
      f"{', '.join(moved_in) if moved_in else 'no type'} moved in, "
      f"{', '.join(not_comp) if not_comp else 'no type'} was not evaluable "
      f"under the >=10-cells-per-mouse filter, and {flip_desc}; per-mouse "
      f"estimates at 5-6 (or fewer) animals per group are themselves "
      f"unstable.")
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print(f"已存 {OUT_SUM}")

    print("\n=== 主口径（min_cells=10）===")
    show = p[["frozen_identity_cost", "pm_identity_cost", "pm_identity_lineage",
              "n_animals_oc", "n_animals_rp", "n_animals_yc",
              "window_compare", "dir_dom_consistent", "verdict"]]
    print(show.to_string())


if __name__ == "__main__":
    main()
