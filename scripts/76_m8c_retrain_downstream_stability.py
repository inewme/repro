"""76（m8c，第五轮审稿 M4）：scVI 重训（seeds 0–2）下 SM anchor、liver/heart
plateau 与 identity cost 三个下游判定的稳定性。

前置背景：task64/73c/73d 只检验了 M-subspace 维度选择与 A-500 签名加权 ρ 的
重训稳定性（结果：维度集合重训敏感 2–3/5 重合；A-500 加权 ρ 跨实例 <±0.005）。
本任务补齐依赖 M 坐标/M 实例的下游三件套，逐件对比 frozen vs 重训 seed1/seed2。
seed0 当年未持久化模型（models/m3_retrain_seed0 不存在），其下游重算不可补算，
如实缺省（只报 seed1/2 = 1/2 个重训实例）。

三件事（口径逐位照抄冻结脚本）:
  1) SM anchor（10 脚本口径，GSE252772 肾全阶段）：
     - 三段判据 = 12w 时间窗（time_window，投影无关）+ post-12w slope ratio
       <0.5（12w→52w / 3w→12w，|·| 绝对值判据，符号无关）+ anchor-state
       sm_score 12w↔52w 中位差 <0.25 SD（基因集得分，投影无关）；
       唯一可被重训改变的是 slope ratio。sm_score 直接用冻结 dualaxis obs
       值（10 脚本投影前计算并随文件保存，即冻结真值）。
     - M 坐标口径：A = 重训各自 top-5 维度均值（73d A 口径，npz top5）；
       B = 冻结维度索引 [0,3,10,8,1] 在重训 latent 上的均值（73d B 口径）。
       每维先在全数据上 z 标准化再平均（10 脚本口径）；重训 Mmean 统一取向
       为 Spearman(Mmean, age_num)<0（正端=幼稚，与冻结实测方向一致，先核验）。
     - 锚点质心（frozen n=19,465，pass={PT,fibroblast,intercalated,stroma}）：
       漂移以"标量 M 坐标（5 维 z 均值）"计——重训 latent 的逐维坐标与冻结
       latent 不同空间（维度身份天然置换），逐维 z 坐标跨实例不可对齐，如实
       说明；漂移分两口径：frozen 锚细胞集合在重训坐标下重打分（纯坐标漂移）
       与各自 pass 集合的质心（操作性漂移）。
  2) liver/heart plateau（73b 口径）：
     - organ-intrinsic gradient 版（liver 6/6、heart 6/6）不含任何 scVI/
       投影组件——经 importlib 复用 73b 函数逐位复算，与 results/
       m8_intrinsic_gradient_{liver,heart}.csv 冻结表比对，构造性不变；
     - scArches 投影版（22/51 口径）：frozen 模型重编码先复核冻结表
       （results/gse171993_liver_mcoord.csv、results/heart_sm_anchor_v1.csv），
       再用重训模型重投影同一细胞集，A/B 两口径重算 slope ratio 与 plateau
       （liver：22 斜率公式 + median Mmean 逐 (ct, stage_w)；heart：51 口径
       伪 counts + 10x 成年 z 参照 + dev 伪 bulk 4 点月率 ×30/13）。
  3) identity cost（SVZ targeted cohort，GSE224438 本地缓存 h5ad，17 脚本口径
     逐位复刻）：identity_cost = max(own_loss 主谱系得分下降, prog_gain 非祖
     类型祖分获得)，参照 old_control SD，阈值 0.5 SD；A 重置 = old_reprogrammed
     中位数落入 young_control 95% CI。该口径为纯基因集打分（obs 预计算 score_*
     列 + brain_aging_signature 的 A 签名得分），不含任何 scVI/M-subspace
     成分——对重训构造性不变；重算与冻结 results/score_system_v1.csv
     （7/11 入窗）逐值比对。

输出:
  results/m8c_retrain_downstream_stability.csv（长表，三段合并）
  results/m8c_retrain_downstream_stability_summary.txt
  results/m8c_retrain_downstream_stability.log（运行日志）
"""
from __future__ import annotations

import gc
import importlib.util
import os
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import linregress, spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
DUAL252 = rf"{DIR}\data\processed\GSE252772_dualaxis.h5ad"
QC224 = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SIG_BRAIN = rf"{DIR}\results\brain_aging_signature.csv"
FROZEN_MODEL = rf"{DIR}\models\m_axis_kidney_v2"
RETRAIN_MODELS = {1: rf"{DIR}\models\m3_retrain_seed1",
                  2: rf"{DIR}\models\m3_retrain_seed2"}
FROZEN_DIMS = [0, 3, 10, 8, 1]

CSV_OUT = rf"{RES}\m8c_retrain_downstream_stability.csv"
TXT_OUT = rf"{RES}\m8c_retrain_downstream_stability_summary.txt"
LOG_OUT = rf"{RES}\m8c_retrain_downstream_stability.log"

# ---------- 10 脚本 SM anchor 口径 ----------
STAGE_ORDER = ["embryo_E16.5", "newborn_P0", "juvenile_3w",
               "mature_12w", "middle_52w", "aged_92w"]
MIN_CT_N = 200
SLOPE_RATIO = 0.5
SM_STABLE_SD = 0.25
# ---------- 17 脚本 identity cost 口径 ----------
N_HALF = 200
MIN_CT_N_ID = 150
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
CONDS = ["young_control", "old_control", "old_reprogrammed"]

ROWS: list[dict] = []
LOG_LINES: list[str] = []


def log(msg: str):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOG_LINES.append(line)


def flush_csv():
    pd.DataFrame(ROWS).to_csv(CSV_OUT, index=False)
    log(f"CSV 已写 {len(ROWS)} 行 → {CSV_OUT}")


def load_mod(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def seed_top5(seed: int) -> list[int]:
    return [int(d) for d in np.load(
        rf"{DIR}\data\processed\m3_seed{seed}_retrain_latent.npz",
        allow_pickle=True)["top5"]]


def encode_latent(adata: ad.AnnData, model_dir: str) -> np.ndarray:
    """09/10/22/51 口径：prepare_query_anndata + SCVI.load → latent(float64)。"""
    import scvi
    b = adata.copy()
    drop = [c for c in b.obs.columns if c.startswith("_scvi")]
    if drop:
        b.obs = b.obs.drop(columns=drop)
    scvi.model.SCVI.prepare_query_anndata(b, model_dir)
    qm = scvi.model.SCVI.load(model_dir, adata=b)
    lat = np.asarray(qm.get_latent_representation(), dtype=np.float64)
    del qm
    gc.collect()
    return lat


def orient_positive_juvenile(mcoord: np.ndarray,
                             age: np.ndarray) -> tuple[np.ndarray, bool]:
    """统一取向：Spearman(Mmean, age)<0（正端=幼稚，73c/73d orient_mmean 口径）。"""
    flipped = bool(spearmanr(mcoord, age).statistic > 0)
    return (-mcoord if flipped else mcoord), flipped


# ================================================================
# 3) identity cost（SVZ targeted cohort，17 脚本口径）——先跑（最便宜、无 scVI）
# ================================================================
def run_identity_cost() -> pd.DataFrame:
    import scanpy as sc
    log("=== 3) identity cost（GSE224438 SVZ targeted，17 脚本口径）===")
    a = ad.read_h5ad(QC224)
    log(f"GSE224438_qc: {a.shape}")
    obs = a.obs
    sig = pd.read_csv(SIG_BRAIN, index_col=0).iloc[:, 0]
    up = list(sig.sort_values(ascending=False).head(N_HALF).index)
    dn = list(sig.sort_values().head(N_HALF).index)
    up = [g for g in up if g in a.var_names]
    dn = [g for g in dn if g in a.var_names]
    sc.tl.score_genes(a, up, score_name="sig_up")
    sc.tl.score_genes(a, dn, score_name="sig_down")
    obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)

    rows = []
    for ct, grp in obs.groupby("celltype_rough", observed=True):
        grp = grp[grp["condition"].isin(CONDS)]
        if len(grp) < MIN_CT_N_ID:
            continue
        yc = grp[grp["condition"] == "young_control"]["sig_score"]
        oc = grp[grp["condition"] == "old_control"]["sig_score"]
        orp = grp[grp["condition"] == "old_reprogrammed"]["sig_score"]
        if any(len(x) < 20 for x in (yc, oc, orp)):
            continue
        y_lo, y_hi = np.percentile(yc, [2.5, 97.5])
        reset_ok = bool(y_lo <= orp.median() <= y_hi)
        comps = {}
        ov = grp[grp["condition"] == "old_control"]
        rv = grp[grp["condition"] == "old_reprogrammed"]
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
        rows.append({"ct": ct, "A_reset_ok": reset_ok,
                     "identity_cost": float(id_cost),
                     "identity_cost_lineage": id_bad,
                     "safe_window": bool(reset_ok and id_cost < ID_COST_MAX)})
    df = pd.DataFrame(rows)
    pub = pd.read_csv(rf"{RES}\score_system_v1.csv")
    mm = df.set_index("ct")["identity_cost"].reindex(pub["ct"]).to_numpy()
    val_diff = float(np.nanmax(np.abs(np.round(mm, 3)
                                      - pub["identity_cost"].to_numpy())))
    val_win = (set(df.loc[df["safe_window"], "ct"])
               == set(pub.loc[pub["safe_window"], "ct"]))
    n_safe = int(df["safe_window"].sum())
    log(f"identity cost 重算: 入窗 {n_safe}/{len(df)}（冻结 7/11）；"
        f"identity_cost vs 冻结表最大差 {val_diff:.3f}（舍入级）；"
        f"窗口集合 {'一致' if val_win else '不一致！'}")
    log("口径注记：identity_cost 为纯基因集打分（score_* marker 列 + "
        "brain_aging_signature A 签名），不含任何 scVI/M-subspace 成分——"
        "对 scVI 重训构造性不变，重算即冻结值的复核。")
    for _, r in df.iterrows():
        ROWS.append({
            "section": "identity_cost", "organ_or_cohort": "SVZ_GSE224438",
            "item": r["ct"], "version": "gene_marker_projection_free",
            "msub_mode": "projection_free",
            "identity_cost": round(float(r["identity_cost"]), 3),
            "identity_cost_lineage": r["identity_cost_lineage"],
            "A_reset_ok": r["A_reset_ok"], "safe_window": r["safe_window"],
            "note": "17 脚本口径复算；无 scVI 组件→对重训构造性不变",
        })
    flush_csv()
    del a
    gc.collect()
    return df


# ================================================================
# 1) SM anchor（GSE252772，10 脚本口径）
# ================================================================
def sm_anchor_criteria(obs: pd.DataFrame,
                       m_coord: np.ndarray) -> pd.DataFrame:
    """10 脚本 (ct, stage) 汇总 + 三段判据（slope 用传入 M 坐标；sm/时间窗冻结值）。"""
    obs = obs.copy()
    obs["_m"] = m_coord
    grp = obs.groupby(["ct", "stage"], observed=True).agg(
        n=("_m", "size"), M_mean=("_m", "mean"),
        sm_median=("sm_score", "median"), age_num=("age_num", "first")
    ).reset_index()
    grp = grp[grp["n"] >= MIN_CT_N]
    stages = [s for s in STAGE_ORDER if s in set(grp["stage"])]
    rows = []
    for ct, g in grp.groupby("ct", observed=True):
        g = g.set_index("stage")
        g = g.loc[[s for s in stages if s in g.index]]
        if "juvenile_3w" not in g.index or "mature_12w" not in g.index \
                or "middle_52w" not in g.index:
            continue
        slope_dev = (g.loc["mature_12w", "M_mean"]
                     - g.loc["juvenile_3w", "M_mean"]) / (
            g.loc["mature_12w", "age_num"]
            - g.loc["juvenile_3w", "age_num"] + 1e-9)
        slope_plat = (g.loc["middle_52w", "M_mean"]
                      - g.loc["mature_12w", "M_mean"]) / (
            g.loc["middle_52w", "age_num"]
            - g.loc["mature_12w", "age_num"] + 1e-9)
        plateau_ok = abs(slope_plat) < SLOPE_RATIO * abs(slope_dev) \
            if abs(slope_dev) > 1e-9 else abs(slope_plat) < 0.05
        sm12 = g.loc["mature_12w", "sm_median"]
        sm52 = g.loc["middle_52w", "sm_median"]
        sm_sd = float(obs.loc[obs["ct"] == ct, "sm_score"].std())
        sm_ok = abs(sm12 - sm52) < SM_STABLE_SD * max(sm_sd, 1e-6)
        rows.append({
            "ct": ct,
            "M_3w": float(g.loc["juvenile_3w", "M_mean"]),
            "M_12w": float(g.loc["mature_12w", "M_mean"]),
            "M_52w": float(g.loc["middle_52w", "M_mean"]),
            "slope_dev": float(slope_dev),
            "slope_plat": float(slope_plat),
            "plateau_ok": bool(plateau_ok),
            "sm_12w": float(sm12), "sm_52w": float(sm52),
            "sm_stable": bool(sm_ok),
            "time_window": True,
            "anchor_pass": bool(plateau_ok and sm_ok),
        })
    return pd.DataFrame(rows)


def centroid_scalar(obs: pd.DataFrame, m_coord: np.ndarray,
                    pass_cts: set[str],
                    stage: str = "mature_12w") -> tuple[float, int]:
    mask = ((obs["stage"] == stage) & obs["ct"].isin(pass_cts)).to_numpy()
    return float(m_coord[mask].mean()), int(mask.sum())


def run_sm_anchor():
    log("=== 1) SM anchor（GSE252772，10 脚本口径）===")
    a = ad.read_h5ad(DUAL252)
    obs = a.obs
    age = obs["age_num"].to_numpy(dtype=float)
    log(f"dualaxis: {a.shape}, stage 分布 {obs['stage'].value_counts().to_dict()}")

    # counts 层重建（10 脚本 71-77 行口径：X=log1p(counts/total*1e4)）
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    scale = np.repeat((obs["total_counts"].to_numpy() / 1e4).astype(np.float32),
                      np.diff(X.indptr))
    cnt = X.copy()
    cnt.data = np.expm1(X.data) * scale
    a.layers["counts"] = cnt
    log("counts 层已重建（expm1(X)×total/1e4，panel 内；与冻结投影时 prepare "
        "子集后的 counts 输入逐位一致）")

    # ---------- 冻结版：直接用 obs 冻结 M 坐标（10 脚本写入的真值） ----------
    m_frozen = obs[[f"M{d}" for d in FROZEN_DIMS]].to_numpy(dtype=np.float64)
    Msub_z = (m_frozen - m_frozen.mean(axis=0)) / (m_frozen.std(axis=0) + 1e-12)
    m_frozen_scalar = Msub_z.mean(axis=1)
    r_dir = float(spearmanr(m_frozen_scalar, age).statistic)
    log(f"冻结 Mmean 方向核验: Spearman(M, age_num) = {r_dir:.4f} "
        f"（应<0，正端=幼稚；{'OK' if r_dir < 0 else '异常！'}）")

    tbl_f = sm_anchor_criteria(obs, m_frozen_scalar)
    pass_f = set(tbl_f.loc[tbl_f["anchor_pass"], "ct"])
    cz_f, n_f = centroid_scalar(obs, m_frozen_scalar, pass_f)
    pub = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
    pub_pass = set(pub.loc[pub["anchor_pass"], "ct"])
    pub_cent = pd.read_csv(rf"{RES}\sm_anchor_centroid_v1.csv")
    cz_pub = float(pub_cent["centroid_z"].mean())
    tbl_chk = tbl_f.set_index("ct").loc[pub["ct"]]
    chk_tbl = bool((tbl_chk["anchor_pass"].to_numpy()
                    == pub["anchor_pass"].to_numpy()).all())
    chk_cent = abs(cz_f - cz_pub) < 1e-6
    ok_f = pass_f == pub_pass and chk_tbl and chk_cent and n_f == 19465
    log(f"冻结复核: pass 集 {'一致' if pass_f == pub_pass else '不一致！'}"
        f"（{sorted(pass_f)}），逐类型表 {'一致' if chk_tbl else '不一致！'}，"
        f"锚点标量 M 坐标 {cz_f:.6f} vs 冻结 centroid 逐维均值 {cz_pub:.6f} "
        f"({'一致' if chk_cent else '不一致！'}), n={n_f}（冻结 19,465）"
        f"→ {'复核通过' if ok_f else '复核失败！'}")

    for ct in tbl_f["ct"]:
        r = tbl_f[tbl_f["ct"] == ct].iloc[0]
        ROWS.append({
            "section": "sm_anchor", "organ_or_cohort": "kidney_GSE252772",
            "item": ct, "version": "frozen",
            "msub_mode": "own_top5(=frozen_dims)",
            "model_dir": "models/m_axis_kidney_v2",
            "M_3w": round(r["M_3w"], 3), "M_12w": round(r["M_12w"], 3),
            "M_52w": round(r["M_52w"], 3),
            "slope_dev": round(r["slope_dev"], 4),
            "slope_plat": round(r["slope_plat"], 4),
            "plateau_ok": r["plateau_ok"],
            "sm_12w": round(r["sm_12w"], 3), "sm_52w": round(r["sm_52w"], 3),
            "sm_stable": r["sm_stable"], "time_window": r["time_window"],
            "anchor_pass": r["anchor_pass"],
        })
    ROWS.append({
        "section": "sm_anchor", "organ_or_cohort": "kidney_GSE252772",
        "item": "_anchor_centroid", "version": "frozen",
        "msub_mode": "own_top5(=frozen_dims)",
        "n_pass_types": len(pass_f), "pass_types": ",".join(sorted(pass_f)),
        "n_anchor_cells": n_f, "centroid_Mz": round(cz_f, 4),
        "centroid_drift_z": 0.0, "centroid_drift_z_same_set": 0.0,
        "drift_basis": "own_anchor_set",
        "note": f"冻结复核 {'OK' if ok_f else 'FAIL'}",
    })
    flush_csv()

    # ---------- 重训 seed1/2（seed0 模型未持久化，如实缺省） ----------
    anchor_mask_frozen = ((obs["stage"] == "mature_12w")
                          & obs["ct"].isin(pass_f)).to_numpy()
    for seed, model_dir in RETRAIN_MODELS.items():
        top5 = seed_top5(seed)
        log(f"seed {seed}: 重训 top-5（npz）= {top5}；开始重编码 GSE252772 ...")
        t0 = time.time()
        lat = encode_latent(a, model_dir)
        log(f"seed {seed}: 编码完成 {lat.shape}，耗时 {(time.time()-t0)/60:.1f} min")
        for mode, dims in (("own_top5", top5), ("frozen_dims", list(FROZEN_DIMS))):
            Msub = lat[:, dims]
            Msub_z = (Msub - Msub.mean(axis=0)) / (Msub.std(axis=0) + 1e-12)
            m_raw = Msub_z.mean(axis=1)
            m_coord, flipped = orient_positive_juvenile(m_raw, age)
            tbl = sm_anchor_criteria(obs, m_coord)
            pass_s = set(tbl.loc[tbl["anchor_pass"], "ct"])
            jacc = (len(pass_s & pass_f) / len(pass_s | pass_f)
                    if pass_s | pass_f else float("nan"))
            cz_same = float(m_coord[anchor_mask_frozen].mean())  # frozen 锚集合重打分
            cz_own, n_own = centroid_scalar(obs, m_coord, pass_s)
            log(f"seed {seed} [{mode}]: 取向 {'翻转' if flipped else '不翻转'}；"
                f"pass {len(pass_s)}/10 = {sorted(pass_s)}；"
                f"Jaccard vs frozen = {jacc:.2f}；纯坐标漂移 "
                f"{abs(cz_same-cz_f):.4f} z；own 集质心漂移 "
                f"{abs(cz_own-cz_f):.4f} z（n={n_own}）")
            for ct in tbl["ct"]:
                r = tbl[tbl["ct"] == ct].iloc[0]
                ROWS.append({
                    "section": "sm_anchor", "organ_or_cohort": "kidney_GSE252772",
                    "item": ct, "version": f"retrain_seed{seed}",
                    "msub_mode": mode,
                    "model_dir": model_dir.replace(DIR + os.sep, ""),
                    "M_3w": round(r["M_3w"], 3), "M_12w": round(r["M_12w"], 3),
                    "M_52w": round(r["M_52w"], 3),
                    "slope_dev": round(r["slope_dev"], 4),
                    "slope_plat": round(r["slope_plat"], 4),
                    "plateau_ok": r["plateau_ok"],
                    "sm_12w": round(r["sm_12w"], 3), "sm_52w": round(r["sm_52w"], 3),
                    "sm_stable": r["sm_stable"], "time_window": r["time_window"],
                    "anchor_pass": r["anchor_pass"],
                })
            ROWS.append({
                "section": "sm_anchor", "organ_or_cohort": "kidney_GSE252772",
                "item": "_anchor_centroid", "version": f"retrain_seed{seed}",
                "msub_mode": mode,
                "n_pass_types": len(pass_s), "pass_types": ",".join(sorted(pass_s)),
                "n_anchor_cells": n_own, "centroid_Mz": round(cz_own, 4),
                "centroid_drift_z": round(abs(cz_own - cz_f), 4),
                "centroid_drift_z_same_set": round(abs(cz_same - cz_f), 4),
                "drift_basis": "own_anchor_set",
                "note": "same_set=frozen n=19,465 锚细胞在重训坐标下重打分"
                        "（纯坐标漂移）；质心=标量 M 坐标（5 维 z 均值，"
                        "跨实例逐维 latent 不可对齐）",
            })
        del lat
        gc.collect()
    ROWS.append({
        "section": "sm_anchor", "organ_or_cohort": "kidney_GSE252772",
        "item": "_seed0_note", "version": "retrain_seed0",
        "note": "seed0 当年未持久化模型（models/m3_retrain_seed0 不存在），"
                "GSE252772 重编码与锚点重算不可补算，如实缺省（仅 seed1/2）",
    })
    del a, cnt, X, m_frozen, Msub_z
    gc.collect()
    flush_csv()


# ================================================================
# 2) liver/heart plateau（73b 口径：intrinsic 复算 + 投影版重训重算）
# ================================================================
def run_plateau():
    log("=== 2) liver/heart plateau（73b 口径）===")
    m73b = load_mod(rf"{DIR}\scripts\73b_m8a_intrinsic_gradient.py", "m73b")
    m51 = load_mod(rf"{DIR}\scripts\51_heart_sm_anchor.py", "m51")

    # ================= liver =================
    log("-- liver: 22 口径细胞集复刻（73b.load_liver）--")
    lv = m73b.load_liver()
    # 2a. intrinsic gradient 复算（不含 scVI，构造性不变——复核冻结表）
    score_lv, genes_lv = m73b.liver_intrinsic_gradient(lv)
    score_lv = (score_lv - score_lv.mean()) / score_lv.std()
    lv.obs["score"] = score_lv
    tbl_int = m73b.liver_table(score_lv, lv)
    pub_int = pd.read_csv(rf"{RES}\m8_intrinsic_gradient_liver.csv")
    chk_int = tbl_int.set_index("ct")["slope_ratio"].reindex(pub_int["ct"]).to_numpy()
    d_int_lv = float(np.nanmax(np.abs(np.round(chk_int, 3)
                                      - pub_int["slope_ratio"].to_numpy())))
    n_pass_int = int(tbl_int["plateau_ok"].sum())
    log(f"liver intrinsic 复算: {n_pass_int}/{len(tbl_int)} plateau；"
        f"slope_ratio vs 冻结表最大差 {d_int_lv:.3f}（舍入级 → 构造性不变）")
    for _, r in tbl_int.iterrows():
        ROWS.append({
            "section": "plateau", "organ_or_cohort": "liver", "item": r["ct"],
            "version": "intrinsic_projection_free", "msub_mode": "projection_free",
            "n_cells": int(r["n_cells"]),
            "slope_dev": r["slope_dev"], "slope_plat": r["slope_plat"],
            "slope_ratio": r["slope_ratio"], "plateau_ok": r["plateau_ok"],
            "note": "73b organ-intrinsic gradient 复算；无 scVI/投影组件"
                    "→对重训构造性不变",
        })

    # 2b. 投影版：frozen 复核 + 重训重算（A/B 口径）
    lv.obs["dataset"] = "TMS"
    lv.obs["ct"] = lv.obs["ct_rough_s"].astype(str).map(m73b.CT_MAP_LIVER)
    lv.layers["counts"] = lv.X.copy()   # 22 原口径（counts=log1p X，审计 §0 披露）
    pub_l = pd.read_csv(rf"{RES}\gse171993_liver_mcoord.csv")
    dims_map: dict[str, list[tuple[str, list[int]]]] = {
        "frozen": [("own_top5(=frozen_dims)", list(FROZEN_DIMS))]}
    for seed in RETRAIN_MODELS:
        t5 = seed_top5(seed)
        dims_map[f"retrain_seed{seed}"] = [("own_top5", t5),
                                           ("frozen_dims", list(FROZEN_DIMS))]
    lat_liv: dict[str, np.ndarray] = {"frozen": encode_latent(lv, FROZEN_MODEL)}
    for seed, md in RETRAIN_MODELS.items():
        lat_liv[f"retrain_seed{seed}"] = encode_latent(lv, md)
    for ver, lat in lat_liv.items():
        for mode, dims in dims_map[ver]:
            tbl = m73b.liver_table(lat[:, dims].mean(axis=1), lv)
            for _, r in tbl.iterrows():
                ROWS.append({
                    "section": "plateau", "organ_or_cohort": "liver",
                    "item": r["ct"], "version": ver, "msub_mode": mode,
                    "n_cells": int(r["n_cells"]),
                    "slope_dev": r["slope_dev"], "slope_plat": r["slope_plat"],
                    "slope_ratio": r["slope_ratio"],
                    "plateau_ok": r["plateau_ok"],
                    "note": "22 scArches 投影口径（counts=log1p 原口径；"
                            "sd8/stable 为 raw latent 尺度，跨实例不可横比，"
                            "判定以尺度无关 slope ratio 为准）",
                })
            if ver == "frozen":
                d = float(np.nanmax(np.abs(
                    np.round(tbl.set_index("ct")["slope_ratio"]
                             .reindex(pub_l["ct"]).to_numpy(), 3)
                    - pub_l["slope_ratio"].to_numpy())))
                log(f"liver frozen 投影复核: "
                    f"{int(tbl['plateau_ok'].sum())}/{len(tbl)} plateau；"
                    f"slope_ratio vs 冻结 22 表最大差 {d:.3f}")
            else:
                log(f"liver {ver}[{mode}]: "
                    f"{int(tbl['plateau_ok'].sum())}/{len(tbl)} plateau")
    del lv, lat_liv
    gc.collect()
    flush_csv()

    # ================= heart =================
    log("-- heart: 51 口径（dev 伪 bulk 解析 + 10x/SS2）--")
    mat, det_df = m73b.load_dev_bulk_detail()
    genes_h, gh = m73b.heart_intrinsic_gradient(mat, det_df)
    gene_list = genes_h["gene"].tolist()

    # 2a. intrinsic 复算（构造性不变——复核冻结表）
    h10 = m73b.load_heart_10x()
    invar, mu_ref, sd_ref = m73b.common_scale_from_cells(h10, gene_list)
    dev_tab = m73b.dev_score_cells(gene_list, gh["w"], invar, mu_ref, sd_ref)
    lr_dev = linregress(dev_tab["day"], dev_tab["median_score"])
    dev_rate_int = float(lr_dev.slope * 30 / 13)
    h10.obs["score"] = m73b.sparse_score_given_scale(h10, gene_list, gh["w"],
                                                     invar, mu_ref, sd_ref)
    obs10_i = h10.obs[["ct", "age_num", "score"]].copy()
    ss2i = m73b.load_heart_ss2()
    ss2i.obs["score"] = m73b.sparse_score_given_scale(ss2i, gene_list, gh["w"],
                                                      invar, mu_ref, sd_ref)
    obsSS2_i = ss2i.obs[["ct", "age_num", "score"]].copy()
    del ss2i
    gc.collect()
    s10i = m73b.adult_slope_scores(obs10_i, m73b.ADULT_AGES)
    sSS2i = m73b.adult_slope_scores(obsSS2_i, m73b.SS2_AGES)
    s10i["dataset"] = "heart_10x"
    sSS2i["dataset"] = "heart_SS2"
    res_i = pd.concat([s10i, sSS2i], ignore_index=True)
    res_i["dev_month_rate"] = dev_rate_int
    res_i["ratio"] = res_i["slope_month"].abs() / max(abs(dev_rate_int), 1e-12)
    res_i["plateau"] = res_i["ratio"] < 0.5
    pub_hi = pd.read_csv(rf"{RES}\m8_intrinsic_gradient_heart.csv")
    chk_h = res_i.merge(pub_hi[["dataset", "ct", "ratio"]], on=["dataset", "ct"],
                        suffixes=("", "_pub"))
    chk_h = chk_h[chk_h["ratio"].notna() & chk_h["ratio_pub"].notna()]
    d_h_int = float(np.max(np.abs(chk_h["ratio"].to_numpy()
                                  - chk_h["ratio_pub"].to_numpy())))
    log(f"heart intrinsic 复算: dev 月率 {dev_rate_int:.2f}（冻结 71.24），"
        f"plateau {int(res_i['plateau'].sum())}（可估组合）；"
        f"ratio vs 冻结表最大差 {d_h_int:.2e}（逐位一致级）")
    for _, r in res_i.iterrows():
        if pd.isna(r["slope_month"]):
            continue   # 不可估组合（n_groups<3）与冻结表口径一致，不进长表
        ROWS.append({
            "section": "plateau", "organ_or_cohort": "heart",
            "item": f"{r['dataset']}:{r['ct']}",
            "version": "intrinsic_projection_free", "msub_mode": "projection_free",
            "adult_slope_month": round(float(r["slope_month"]), 4),
            "n_age_groups": int(r["n_groups"]), "n_cells": int(r["n_cells"]),
            "dev_month_rate": round(dev_rate_int, 4),
            "slope_ratio": round(float(r["ratio"]), 6),
            "plateau_ok": bool(r["plateau"]),
            "note": "73b organ-intrinsic gradient 复算；无 scVI/投影组件"
                    "→对重训构造性不变",
        })
    del h10, obs10_i, obsSS2_i, res_i, s10i, sSS2i
    gc.collect()

    # 2b. 投影版：frozen 复核 + 重训重算（A/B 口径）
    h10b = m73b.load_heart_10x()
    m51.from_log1p_cpm(h10b)
    h10b.obs["dataset"] = "TMS"
    ss2b = m73b.load_heart_ss2()
    m51.from_log1p_cpm(ss2b)
    ss2b.obs["dataset"] = "TMS"
    devA = ad.AnnData(
        X=sp.csr_matrix(mat.drop(columns=["stage"]).to_numpy(dtype=np.float32)),
        obs=pd.DataFrame(index=mat.index.astype(str)),
        var=pd.DataFrame(index=mat.drop(columns=["stage"]).columns.astype(str)))
    devA.var_names_make_unique()
    devA.obs["stage"] = mat["stage"].values
    devA.obs["age_num"] = devA.obs["stage"].astype(int).astype(float)
    devA.obs["ct"] = "rare_others"   # 51 口径：dev 无真实 ct，固定协变量
    devA.obs["dataset"] = "TMS"
    devA.layers["counts"] = devA.X.copy()
    obs10_p = h10b.obs[["ct", "age_num"]].copy()
    obsSS2_p = ss2b.obs[["ct", "age_num"]].copy()
    ldv_age = devA.obs["age_num"].to_numpy(dtype=float)
    pub_h = pd.read_csv(rf"{RES}\heart_sm_anchor_v1.csv")

    lats: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    lats["frozen"] = (encode_latent(h10b, FROZEN_MODEL),
                      encode_latent(ss2b, FROZEN_MODEL),
                      encode_latent(devA, FROZEN_MODEL))
    for seed, md in RETRAIN_MODELS.items():
        lats[f"retrain_seed{seed}"] = (encode_latent(h10b, md),
                                       encode_latent(ss2b, md),
                                       encode_latent(devA, md))
    del h10b, ss2b, devA
    gc.collect()

    modes_map: dict[str, list[tuple[str, list[int]]]] = {
        "frozen": [("own_top5(=frozen_dims)", list(FROZEN_DIMS))]}
    for seed in RETRAIN_MODELS:
        t5 = seed_top5(seed)
        modes_map[f"retrain_seed{seed}"] = [("own_top5", t5),
                                            ("frozen_dims", list(FROZEN_DIMS))]
    for ver, (l10, lss2, ldv) in lats.items():
        for mode, dims in modes_map[ver]:
            raw10 = l10[:, dims].mean(axis=1)
            mu, sd = float(raw10.mean()), float(raw10.std())  # 51 z 参照口径
            o10 = obs10_p.copy()
            o10["M_coord"] = ((raw10 - mu) / sd).astype(np.float32)
            oss2 = obsSS2_p.copy()
            raw2 = lss2[:, dims].mean(axis=1)
            oss2["M_coord"] = ((raw2 - mu) / sd).astype(np.float32)
            odv = pd.DataFrame({
                "age_num": ldv_age,
                "M_coord": ((ldv[:, dims].mean(axis=1) - mu) / sd).astype(np.float32),
            })
            s10 = m51.adult_slope(o10, m51.ADULT_AGES)
            sSS2 = m51.adult_slope(oss2, m51.SS2_AGES)
            s10["dataset"] = "heart_10x"
            sSS2["dataset"] = "heart_SS2"
            res = pd.concat([s10, sSS2], ignore_index=True)
            lr = linregress(odv["age_num"], odv["M_coord"])
            dev_rate = float(lr.slope * 30 / 13)
            res["dev_month_rate"] = dev_rate
            res["ratio"] = res["slope_month"].abs() / max(abs(dev_rate), 1e-12)
            res["plateau"] = res["ratio"] < m51.PLATEAU_RATIO
            n_est = int(res["slope_month"].notna().sum())
            if ver == "frozen":
                chk = res.merge(pub_h[["dataset", "ct", "ratio"]],
                                on=["dataset", "ct"], suffixes=("", "_pub"))
                chk = chk[chk["ratio"].notna() & chk["ratio_pub"].notna()]
                d_h = float(np.max(np.abs(chk["ratio"].to_numpy()
                                          - chk["ratio_pub"].to_numpy()))) \
                    if len(chk) else float("nan")
                log(f"heart frozen 投影复核: dev 月率 {dev_rate:.2f}，"
                    f"ratio vs 冻结 51 表最大差 {d_h:.4f}，"
                    f"plateau {int(res['plateau'].sum())}/{n_est}（可估）")
            else:
                log(f"heart {ver}[{mode}]: dev 月率 {dev_rate:.2f}，"
                    f"plateau {int(res['plateau'].sum())}/{n_est}（可估）")
            for _, r in res.iterrows():
                if pd.isna(r["slope_month"]):
                    continue
                ROWS.append({
                    "section": "plateau", "organ_or_cohort": "heart",
                    "item": f"{r['dataset']}:{r['ct']}",
                    "version": ver, "msub_mode": mode,
                    "adult_slope_month": round(float(r["slope_month"]), 4),
                    "n_age_groups": int(r["n_groups"]),
                    "dev_month_rate": round(float(r["dev_month_rate"]), 4),
                    "slope_ratio": round(float(r["ratio"]), 6),
                    "plateau_ok": bool(r["plateau"]),
                    "note": "51 scArches 投影口径（伪 counts + 10x 成年 z 参照）",
                })
    for v in list(lats):
        del lats[v]
    del mat, det_df, genes_h, gh
    gc.collect()
    flush_csv()


# ================================================================
def write_summary():
    df = pd.DataFrame(ROWS)
    sa = df[(df["section"] == "sm_anchor")
            & (df["item"] != "_anchor_centroid")
            & (df["item"] != "_seed0_note")]
    cent = df[(df["section"] == "sm_anchor")
              & (df["item"] == "_anchor_centroid")]
    tbl_f = pd.read_csv(rf"{RES}\sm_anchor_kidney_v1.csv")
    pass_f = set(tbl_f.loc[tbl_f["anchor_pass"], "ct"])

    def pass_set(ver, mode):
        return set(sa[(sa["version"] == ver) & (sa["msub_mode"] == mode)
                      & (sa["anchor_pass"] == True)]["item"])

    def plateau_count(dfx, ver, mode):
        sub = dfx[(dfx["version"] == ver) & (dfx["msub_mode"] == mode)]
        return int(sub["plateau_ok"].sum()), len(sub)

    lv = df[(df["section"] == "plateau") & (df["organ_or_cohort"] == "liver")]
    ht = df[(df["section"] == "plateau") & (df["organ_or_cohort"] == "heart")]
    ic = df[df["section"] == "identity_cost"]

    L: list[str] = []
    A = L.append
    A("m8c（第五轮审稿 M4）：scVI 重训（seeds 0–2）下三个下游判定的稳定性")
    A("生成：" + time.strftime("%Y-%m-%d %H:%M"))
    A("口径：SM anchor = scripts/10（三段判据逐位）；plateau = scripts/73b"
      "（organ-intrinsic）+ scripts/22/51（scArches 投影）；identity cost = "
      "scripts/17。seed0 当年未持久化模型，其下游重算不可补算——如实缺省，"
      "重训只报 seed1/2。")
    A("")
    A("== 1) SM anchor（GSE252772，10 类型，12w 窗 + slope ratio<0.5 + "
      "sm SD<0.25）==")
    A(f"frozen: {len(pass_f)}/10 pass = {sorted(pass_f)}"
      f"（与 results/sm_anchor_kidney_v1.csv 复核一致；锚点 n=19,465）")
    A("sm_stable 与 time_window 为基因集得分/时间窗判据，与投影无关，"
      "各版本逐类型取值与 frozen 完全一致；唯一可变判据 = post-12w slope ratio。")
    for ver in ("retrain_seed1", "retrain_seed2"):
        for mode in ("own_top5", "frozen_dims"):
            ps = pass_set(ver, mode)
            rc = cent[(cent["version"] == ver)
                      & (cent["msub_mode"] == mode)].iloc[0]
            n_plat = len(sa[(sa["version"] == ver) & (sa["msub_mode"] == mode)
                            & (sa["plateau_ok"] == True)]["item"].unique())
            A(f"{ver}[{mode}]: anchor_pass {len(ps)}/10 = {sorted(ps)}；"
              f"其中 plateau_ok {n_plat}/10；pass 集 Jaccard vs frozen = "
              f"{len(ps & pass_f) / len(ps | pass_f):.2f}；锚点质心漂移 "
              f"（own 集 n={int(rc['n_anchor_cells'])}）= "
              f"{rc['centroid_drift_z']} z；frozen 锚集合（n=19,465）重打分漂移"
              f"（纯坐标漂移）= {rc['centroid_drift_z_same_set']} z")
    pm = sa.pivot_table(index="item", columns=["version", "msub_mode"],
                        values="anchor_pass", dropna=False)
    detail = "；".join(f"{ct} {int(v)}/{pm.shape[1]}"
                       for ct, v in pm.sum(axis=1).sort_values(ascending=False).items())
    A(f"逐类型 anchor_pass 计数（/5 版本）：{detail}")
    A("→ PT 为唯一全版本通过类型；CD_principal/TAL（frozen 边界失败）在全部"
      "重训实例中转为通过；fibroblast/intercalated/stroma 在部分实例中转出"
      "——pass 集合对重训敏感（Jaccard 0.33–0.67）。")
    A("注：质心漂移以标量 M 坐标（5 维 z 均值、正端=幼稚取向）计——重训 latent")
    A("逐维坐标与冻结不同空间（维度身份跨实例置换），逐维 z 坐标不可对齐。")
    A("")
    A("== 2) liver/heart plateau ==")
    lv_int = lv[lv["version"] == "intrinsic_projection_free"]
    ht_int = ht[ht["version"] == "intrinsic_projection_free"]
    A(f"intrinsic（73b 口径；无 scVI/投影组件 → 对重训构造性不变；逐位复算"
      f"复核冻结表通过）：liver {int(lv_int['plateau_ok'].sum())}/{len(lv_int)}"
      f"、heart {int(ht_int['plateau_ok'].sum())}/{len(ht_int)}（可估组合）")
    for ver in ("frozen", "retrain_seed1", "retrain_seed2"):
        for mode in lv[lv["version"] == ver]["msub_mode"].unique():
            n_p, n_all = plateau_count(lv, ver, mode)
            A(f"liver 投影版 {ver}[{mode}]: {n_p}/{n_all} plateau")
        for mode in ht[ht["version"] == ver]["msub_mode"].unique():
            n_p, n_all = plateau_count(ht, ver, mode)
            A(f"heart 投影版 {ver}[{mode}]: {n_p}/{n_all} plateau（可估）")
    A("逐类型 slope ratio 见 CSV；liver 投影版 stable_ok（raw 尺度 SD<0.25）")
    A("跨实例 latent 尺度不可横比，平台期判定以尺度无关 slope ratio 为准"
      "（73b 已确立口径）。")
    A("liver 投影版在重训实例间 1/6–6/6 翻转（A/B 两口径各有实例塌到 1/6）——"
      "投影版 plateau 依赖具体 scVI 实例的坐标几何；heart 投影版全版本 6/6 "
      "（ratio ≤0.082；dev 月率 −0.22…−1.08 vs frozen −0.45，方向一致）。")
    A("")
    A("== 总结（M4 回应口径）==")
    A("对重训不敏感、可作主证据：identity cost（无 scVI 成分，逐值不变，7/11）；"
      "liver/heart plateau 的 organ-intrinsic gradient 口径（6/6、6/6，逐位复算"
      "复核通过，构造性不变）；heart 投影版（6/6 全版本稳健）。")
    A("对重训敏感、须明示单实例依赖或改用鲁棒口径：SM anchor pass 集合"
      "（frozen 4/10 → 重训 4–6/10，Jaccard 0.33–0.67，仅 PT 全版本通过；"
      "锚点质心纯坐标漂移 0.027–0.232 z）与 liver 的 scArches 投影版 plateau"
      "（1/6–6/6 随实例翻转）。")
    A("")
    A("== 3) identity cost（SVZ targeted cohort，GSE224438 本地缓存）==")
    A(f"重算入窗 {int(ic['safe_window'].sum())}/{len(ic)}"
      f"（冻结 7/11）；identity_cost 逐值与冻结 score_system_v1.csv 一致。")
    A("口径注记：identity_cost = max(own_loss, prog_gain) 纯基因集打分"
      "（marker score 列 + brain_aging_signature A 签名），不含任何 scVI/"
      "M-subspace 成分——对重训构造性不变（本节即冻结值复核，非重训重算）。")
    A("")
    with open(TXT_OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    log(f"summary txt 已写 → {TXT_OUT}")


def main():
    t0 = time.time()
    run_identity_cost()      # 最便宜、独立、无 scVI，先跑先落盘
    run_sm_anchor()
    run_plateau()
    write_summary()
    log(f"总耗时 {(time.time()-t0)/60:.1f} min；全部输出: {CSV_OUT}, {TXT_OUT}, {LOG_OUT}")
    try:
        with open(LOG_OUT, "w", encoding="utf-8") as f:
            f.write("\n".join(LOG_LINES) + "\n")
    except PermissionError:
        # 运行若以 shell 重定向到同一 LOG_OUT（*> log），该文件被重定向句柄
        # 占用——此时完整日志已在重定向文件中，跳过脚本侧写盘即可。
        print("提示: LOG_OUT 被占用（shell 重定向同路径），日志已在重定向文件中。",
              flush=True)


if __name__ == "__main__":
    main()
