"""M2 审稿意见重测（M2b）：SVZ targeted 队列（GSE224438）动物级 A-shift 重测。

审稿意见 M2：主稿 §4 的 8/9 重置是细胞级 Mann-Whitney；Methods 已披露
"SVZ targeted-cohort lane audit"——6 lanes 各 100% 单一条件（young L1/L4、
old L2/L5、reprog L3/L6），条件嵌套于 lane。审稿人要求 (a) 报告每条件动物数；
(b) 若能识别动物，做动物级（pseudo-bulk per mouse）重测；(c) 若不能，
如实给出"动物数不可从公开元数据恢复"的陈述。

动物可识别的证据链（2026-12-18 核实）：
  - GEO raw lane（GSM7022371-76）与 BioSample（SAMN33053176/78 等）只含
    tissue / genotype / treatment 三个 characteristics，无 per-cell 动物标注——
    仅凭 GEO 无法恢复动物身份。
  - 论文（Xu et al. Nat Aging 2024, PMC12036604）Methods：MULTI-seq 标记后
    "Cells from two to six mice were combined after labeling and loaded onto
    each lane of a 10x Genomics chip"，动物→lane 分配在论文 Supplementary
    Table 1；Fig 4f 图注：targeted scRNA 队列 = n=5 young / n=6 old /
    n=6 old+OSKM(SVZ) 只小鼠（2 次独立实验；作者 UMAP 16,291 singlet 细胞）。
    即 lane≠动物，每 lane 合并 2-6 只。
  - 作者 Zenodo 记录说明明确：svz_ciOSKM_toshare.rds 的
    `MULTI_classification_rescued` 列 = "mouse ID (biological replicate)"
    （MULTI-seq 去多路分解的动物身份）。动物身份可由作者发布的 per-cell
    metadata 恢复。
  - Zenodo **v1（10626910）的 svz_ciOSKM_toshare.rds 文件本身截断损坏**
    （162MB，gzip 流缺尾部；md5 与 Zenodo 记录一致但无法解压；v2 记录说明
    官方确认 "Updated 2024/07/01 (v2): replaced a corrupted file."）。
    本任务改用 **v2 记录（12613762）** 的完整文件（753,766,915 字节，
    md5 f327804d131b645312f7b6f4d32a64a7，由 Zenodo API 校验），
    scripts/tmp_dl_cioskkm.py 分段下载；scripts/76a_export_cioskkm_meta.R
    导出 per-cell meta（不导 counts）。
  - 实际核实（2026-12-18，v2 文件导出）：作者对象 16,291 细胞（与论文作者
    UMAP singlet 数一致）；MULTI_classification_rescued 无 Negative/Doublet，
    17 只动物全部归属——lane1 A/B + lane4 I/J/K = young_untr 5 只、
    lane2 C/E/G + lane5 M/O/Q = old_untr 6 只、lane3 D/F/H + lane6 L/N/P =
    old_Dox 6 只，与论文 Fig 4f n=5/6/6 及冻结 lane audit（young L1/L4、
    old L2/L5、reprog L3/L6）完全一致。作者 cell_barcode = "l{N}_{16bp}"，
    冻结 targeted index = "3-{N}_{BC}-1"，映射键 = (lane N, 16bp BC) 双键。

口径（冻结，照抄 scripts/69 base_frozen 与 12 脚本）：
  1. 细胞与类型 = data/processed/GSE224438_qc.h5ad（45999 细胞，
     celltype_rough）；sig_score = 冻结脑衰老签名
     results/brain_aging_signature.csv 按 rho_resid_age 排序 top200 up/dn，
     sc.tl.score_genes（默认控制基因校正、random_state=0），
     sig_score = score(up) - score(dn)，在 qc.h5ad 全部细胞上计算（与 46/69
     base_frozen 同一调用；数据为 normalize_total(1e4)+log1p = log1p-CP10K）。
     注意：主稿 Methods "Signature nomenclature" 称 SVZ 分析用 "A-500 签名"，
     但冻结管线（12/46/69 脚本）实际使用脑签名 top200——本重测照抄冻结管线，
     如实披露此差异。
  2. 9 个 reset-tested 类型 = reprogram_a_axis_brain_v1.csv 中 reprog_vs_old
     Mann-Whitney 显著（p<0.05）的 9 类：8 个年轻向 + neuron（唯一例外，
     背离年轻向）。即 astrocyte/endothelial/microglia/neuroblast/neuron/
     oligodendrocyte/opc/proliferating/qNSC。
  3. 动物级 pseudo-bulk：每个（mouse × celltype_rough）单元取其细胞
     sig_score 的均值（pseudo-bulk 型聚合；MIN_CELLS=10 为主口径，
     >=1 为敏感性口径，两者都输出）。动物单元 =（lane, MULTI ID），
     每动物只出现于一条 lane（每 lane 100% 单一条件）。
  4. A-shift 定义（照抄 69）：
       shift_SD = (median(rp 动物值) - median(oc 动物值)) / SD_oc_pooled_cell，
       分母 = 该类型 old_control 细胞级 SD（ddof=1，与主分析/69 全精度一致），
       保证与细胞级 A_shift_SD 可比。负值 = 年轻向（69 口径）。
     shift_to_young（12 脚本定义，动物级）：
       (median(rp 动物值) - median(oc 动物值))
         / (median(yc 动物值) - median(oc 动物值))。
  5. 推断：每条件动物数 >= 3 时做 Mann-Whitney（双侧）+ Welch t（双侧），
     动物为独立单元；否则只报描述性 shift 与方向（inference=none，
     如实标注）。
  6. verdict（照抄 69）：方向相反 -> 反转；|orig|<0.1 时 |retest|<0.15 判
     保持否则弱化；其余方向一致且 |retest| >= 0.5*|orig| 判保持否则弱化。
     orig = 冻结主表 A_shift_SD（8 类）；opc 不在 identity 11 类中，
     orig 用本脚本同公式重算的细胞级池化 shift（如实标注来源）。

输出：
  results/m2b_animal_level_svz.csv          per-type 动物级重测长表
  results/m2b_animal_level_svz_summary.txt  简短总结（动物数/证据/对照）
"""
from __future__ import annotations

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, ttest_ind

# scanpy 1.11.5 兼容补丁（与 01/05/69 脚本一致）
if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
QC_H5AD = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SIG_CSV = rf"{RES}\brain_aging_signature.csv"
MAIN_CSV = rf"{RES}\crossintervention_quant_map_singlecell.csv"
M4_CSV = rf"{RES}\m4_lane_robust_reset.csv"
AUTHOR_META = rf"{DIR}\data\processed\cioskkm_meta.csv"

OUT_CSV = rf"{RES}\m2b_animal_level_svz.csv"
OUT_SUM = rf"{RES}\m2b_animal_level_svz_summary.txt"

N_HALF = 200
MIN_CELLS = 10          # 主口径：每动物×类型至少 10 个细胞
MIN_CELLS_SENS = 1      # 敏感性口径
MIN_ANIMALS_FOR_INFERENCE = 3

RESET_TESTED_9 = ["astrocyte", "endothelial", "microglia", "neuroblast",
                  "neuron", "oligodendrocyte", "opc", "proliferating", "qNSC"]
# 主表 11 identity 类型中 reset-tested 的 8 类（orig 取冻结 csv）；
# opc 单独处理
IDENTITY_ORIG = {"astrocyte", "endothelial", "microglia", "neuroblast",
                 "neuron", "oligodendrocyte", "proliferating", "qNSC"}
CONDS = ("young_control", "old_control", "old_reprogrammed")
COND_OF_AGE_TREAT = {  # 作者标签 -> 冻结管线条件（断言用）
    "young_untr": "young_control",
    "old_untr": "old_control",
    "old_Dox": "old_reprogrammed",
}


def verdict(orig: float, retest: float) -> str:
    """照抄 scripts/69 的 verdict 规则。"""
    s_o = -1 if orig < 0 else 1
    s_r = -1 if retest < 0 else 1
    if s_r != s_o:
        return "反转"
    if abs(orig) < 0.1:
        return "保持" if abs(retest) < 0.15 else "弱化"
    return "保持" if abs(retest) >= 0.5 * abs(orig) else "弱化"


def part_a_scores() -> tuple[ad.AnnData, np.ndarray]:
    """冻结管线打分：照抄 69 base_frozen（全细胞 top200，score(up)-score(dn)）。"""
    sig = pd.read_csv(SIG_CSV, index_col=0)
    s = sig["rho_resid_age"]
    up = list(s.sort_values(ascending=False).head(N_HALF).index)
    dn = list(s.sort_values().head(N_HALF).index)
    a = ad.read_h5ad(QC_H5AD)
    print(f"读入 {QC_H5AD}: {a.shape}")
    up_i = [g for g in up if g in a.var_names]
    dn_i = [g for g in dn if g in a.var_names]
    print(f"签名命中 up {len(up_i)}/{len(up)}, dn {len(dn_i)}/{len(dn)}")
    sc.tl.score_genes(a, up_i, score_name="sig_up", use_raw=False)
    sc.tl.score_genes(a, dn_i, score_name="sig_down", use_raw=False)
    a.obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)
    return a, np.asarray([g for g in up if g in a.var_names])


def part_b_map_mouse(a: ad.AnnData) -> pd.DataFrame:
    """作者 meta 的 barcode→mouse 映射叠加到冻结 qc.h5ad 的 targeted 细胞。

    实际格式（2026-12-18 由 cioskkm_meta.csv 核实）：
      - 作者 cell_barcode = "l{N}_{16bp}"（N=Lane1..6，无 aggr 后缀），
        与 orig.ident(=LaneN) 一致；age_treatment 列（小写）。
      - 冻结 targeted obs index = "3-{N}_{BC}-1"（N=1..6 ↔ GSM7022371-76，
        BC 为 16bp 加 10x "-1" 后缀）。
    映射键 = (lane N, 剥后缀 16bp BC) 双键，防跨 lane barcode 碰撞。
    """
    meta = pd.read_csv(AUTHOR_META)
    need = ["cell_barcode", "MULTI_classification_rescued", "age_treatment",
            "orig.ident"]
    missing = [c for c in need if c not in meta.columns]
    assert not missing, f"作者 meta 缺列: {missing}（实际列: {list(meta.columns)}）"

    # 冻结 targeted obs index = "3-{N}_{BC}-1"（N = lane1..6 = GSM7022371-76）
    tgt = a.obs[a.obs.gsm.isin(
        ["GSM7022371", "GSM7022372", "GSM7022373", "GSM7022374",
         "GSM7022375", "GSM7022376"])].copy()
    tgt["lane_sample"] = [i.split("_", 1)[0] for i in tgt.index]
    tgt["bc"] = [i.split("_", 1)[1] for i in tgt.index]
    tgt["bc"] = tgt["bc"].str.replace(r"-\d+$", "", regex=True)  # 剥 10x "-1"
    tgt["lane_num"] = tgt["lane_sample"].str.replace(r"^3-", "", regex=True)

    # 作者（lane, BC）双键；校验作者 lane 前缀与 orig.ident 一致、BC 全 16bp
    lane_pre = meta["cell_barcode"].str.extract(r"^(l\d+)_", expand=False)
    bc_core = meta["cell_barcode"].str.extract(r"^l\d+_(.+)$", expand=False)
    assert bool((lane_pre == meta["orig.ident"].str.replace(
        "^Lane", "l", regex=True)).all()), \
        "作者 barcode lane 前缀与 orig.ident 不一致"
    assert bool(bc_core.str.len().eq(16).all()), "作者 bc_core 非 16bp"
    mkey = lane_pre.str.replace("^l", "", regex=True) + "|" + bc_core
    assert bool(mkey.is_unique), "作者（lane,BC）键重复"
    tkey = tgt["lane_num"] + "|" + tgt["bc"]
    hit = meta.set_index(mkey).reindex(tkey.tolist())
    matched = hit["MULTI_classification_rescued"].notna().to_numpy()
    print(f"[map] 冻结 targeted 细胞 {len(tgt)}，匹配作者 singlet "
          f"{int(matched.sum())}（{matched.mean():.1%}）；per-lane 匹配率:")
    for ln, gg in tgt.assign(_m=matched).groupby("lane_num"):
        print(f"    lane{ln}: {gg['_m'].mean():.1%} "
              f"({int(gg['_m'].sum())}/{len(gg)})")

    # 注意：pandas 2.3.3 对"新建列 + bool mask + list 赋值"会给未选中行填
    # 缺失占位（notna 恒真），故先造 object 数组再整列赋值
    mid = np.full(len(tgt), np.nan, dtype=object)
    mid[matched] = [str(x) for x in
                    hit.loc[matched, "MULTI_classification_rescued"]]
    tgt["mouse_id"] = mid
    atv = np.full(len(tgt), np.nan, dtype=object)
    atv[matched] = [str(x) for x in hit.loc[matched, "age_treatment"]]
    tgt["author_age_treat"] = atv

    # 条件一致性断言（匹配到的细胞：作者标签 <-> lane 冻结条件）
    mm = tgt[tgt["mouse_id"].notna()]
    mm = mm.assign(cond_author=mm["author_age_treat"].map(COND_OF_AGE_TREAT))
    disagree = mm[mm["cond_author"] != mm["condition"]]
    print(f"[map] 作者标签与 lane 条件不一致的细胞: {len(disagree)}")
    assert len(disagree) == 0, \
        f"作者 age_treatment 与冻结 lane 条件冲突 {len(disagree)} 例，停止"
    return tgt


def part_c_animals(tgt: pd.DataFrame) -> dict:
    """动物清点：每条件动物数（作者全量 + 匹配到冻结管线的子集）。"""
    meta = pd.read_csv(AUTHOR_META)
    out = {}
    at = meta.groupby("age_treatment")["MULTI_classification_rescued"]
    out["author_all"] = {k: sorted(v.astype(str).unique()) for k, v in at}
    # 与论文 Fig 4f 图注交叉核对（5 young / 6 old / 6 old+OSKM(SVZ)）
    paper_expected = {"young_untr": 5, "old_untr": 6, "old_Dox": 6}
    for k, exp in paper_expected.items():
        got = len(out["author_all"].get(k, []))
        if got != exp:
            print(f"[warn] 论文图注 {k} n={exp}，作者对象 MULTI 去重 n={got}"
                  "（可能因作者 QC 后该鼠 0 细胞或标签命名不同，如实披露）")
    mm = tgt[tgt["mouse_id"].notna()]
    for cond in CONDS:
        ids = sorted(mm.loc[mm.condition == cond, "mouse_id"].unique())
        out[cond] = {"matched_ids": ids, "n_matched": len(ids),
                     "n_cells_matched": int((mm.condition == cond).sum()),
                     "n_cells_frozen": int((tgt.condition == cond).sum())}
    return out


def animal_values(tgt: pd.DataFrame, unit: str, min_cells: int) -> pd.DataFrame:
    """每动物×类型聚合（pseudo-bulk 型：均值）+ 细胞数。"""
    g = tgt[tgt["celltype_rough"] == unit]
    g = g[g["mouse_id"].notna()]
    agg = (g.groupby(["mouse_id", "condition"], observed=True)
             .agg(n_cells=("sig_score", "size"),
                  mean_score=("sig_score", "mean"),
                  med_score=("sig_score", "median"))
             .reset_index())
    return agg[agg.n_cells >= min_cells]


def run() -> pd.DataFrame:
    a, _ = part_a_scores()
    tgt = part_b_map_mouse(a)
    del a

    # ---- 冻结主表参照 + 与 m4 base_frozen 的逐位 sanity ----
    main_df = pd.read_csv(MAIN_CSV)
    oskm = main_df[main_df.intervention == "OSKM_pulse_SVZ"].set_index("unit")
    m4 = pd.read_csv(M4_CSV)
    m4b = m4[m4.variant == "base_frozen"].set_index("unit")

    rows = []
    for unit in RESET_TESTED_9:
        g = tgt[tgt["celltype_rough"] == unit]
        oc = g[g["condition"] == "old_control"]["sig_score"].astype(float)
        rp = g[g["condition"] == "old_reprogrammed"]["sig_score"].astype(float)
        yc = g[g["condition"] == "young_control"]["sig_score"].astype(float)
        sd_oc = float(oc.std(ddof=1))
        pooled = (float(rp.median()) - float(oc.median())) / sd_oc

        # sanity：与 m4 base_frozen 池化中位数一致（round4）
        if unit in m4b.index:
            for nm, v in (("med_oc_pooled", oc.median()),
                          ("med_rp_pooled", rp.median()),
                          ("med_yc_pooled", yc.median())):
                ref = m4b.loc[unit, nm]
                if pd.notna(ref):
                    assert abs(float(v) - float(ref)) <= 5.1e-5, \
                        f"{unit}.{nm}: {v} vs m4 {ref} 不一致，停止"
        orig = (float(oskm.loc[unit, "A_shift_SD"])
                if unit in oskm.index else pooled)
        orig_src = ("frozen_csv" if unit in oskm.index
                    else "recomputed_pooled(opc 不在 identity 11 类)")

        for min_c in (MIN_CELLS, MIN_CELLS_SENS):
            av = animal_values(tgt, unit, min_c)
            tag = "" if min_c == MIN_CELLS else "_sens"
            r = {"unit": unit, "min_cells_per_animal_ct": min_c,
                 "sd_oc_pooled_cell": round(sd_oc, 4),
                 "orig_A_shift_SD": round(orig, 3), "orig_source": orig_src,
                 "pooled_recomputed_A_shift_SD": round(pooled, 3)}
            for cond in CONDS:
                ids = sorted(av.loc[av.condition == cond, "mouse_id"].unique())
                r[f"n_animals_{cond}{tag}"] = len(ids)
                r[f"animal_ids_{cond}{tag}"] = ";".join(ids)
            oc_v = av.loc[av.condition == "old_control", "mean_score"].to_numpy()
            rp_v = av.loc[av.condition == "old_reprogrammed",
                          "mean_score"].to_numpy()
            yc_v = av.loc[av.condition == "young_control",
                          "mean_score"].to_numpy()
            r[f"n_animals_oc{tag}"] = len(oc_v)
            r[f"n_animals_rp{tag}"] = len(rp_v)
            r[f"n_animals_yc{tag}"] = len(yc_v)
            r[f"animal_shift_SD{tag}"] = (
                round((np.median(rp_v) - np.median(oc_v)) / sd_oc, 3)
                if len(oc_v) and len(rp_v) else np.nan)
            den = np.median(yc_v) - np.median(oc_v)
            r[f"animal_shift_to_young_frac{tag}"] = (
                round((np.median(rp_v) - np.median(oc_v)) / den, 3)
                if len(oc_v) and len(rp_v) and len(yc_v)
                and abs(den) > 1e-12 else np.nan)
            can_infer = (len(rp_v) >= MIN_ANIMALS_FOR_INFERENCE
                         and len(oc_v) >= MIN_ANIMALS_FOR_INFERENCE)
            r[f"animal_inference{tag}"] = ("MWU+Welch" if can_infer
                                           else "none(n<3 animals/group)")
            r[f"mwu_p_two{tag}"] = (
                round(float(mannwhitneyu(rp_v, oc_v,
                                         alternative="two-sided")[1]), 4)
                if can_infer else np.nan)
            r[f"welch_p_two{tag}"] = (
                round(float(ttest_ind(rp_v, oc_v,
                                      equal_var=False)[1]), 4)
                if can_infer else np.nan)
            r[f"verdict_vs_celllevel{tag}"] = (
                verdict(orig, r[f"animal_shift_SD{tag}"])
                if len(oc_v) and len(rp_v) else "不可分离")
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"已存 {OUT_CSV}（{len(df)} 行）")
    return df, tgt


def part_d_summary(df: pd.DataFrame, tgt: pd.DataFrame, animals: dict):
    """简短总结 txt。"""
    p = df[df.min_cells_per_animal_ct == MIN_CELLS].set_index("unit")
    L = []
    A = L.append
    A("M2b 动物级重测：SVZ targeted cohort（GSE224438, Xu et al. Nat Aging 2024）")
    A("执行日期：2026-12-18。脚本：scripts/76_m2b_animal_level_svz.py"
      "（+ scripts/76a_export_cioskkm_meta.R 导出作者 meta）。")
    A("")
    A("== 动物身份证据链 ==")
    A("- GEO/BioSample：GSM7022371-76 与 SAMN3305317x 只有 tissue/genotype/"
      "treatment 三个 characteristics，无动物标注；GEO raw lane 为 multiplexed "
      "10x（每 lane 为 2-6 只 MULTI-seq 标记小鼠的合并池），仅凭 GEO 无法"
      "恢复 per-cell 动物身份。")
    A("- 论文（Nat Aging 2024, PMID 38553564）：Methods 明确每 lane 合并 2-6 "
      "只小鼠、动物→lane 分配见论文 Supplementary Table 1；Fig 4f 图注 "
      "targeted scRNA 队列 = n=5 young / n=6 old / n=6 old+OSKM(SVZ) 只小鼠"
      "（2 次独立实验；作者 UMAP 16,291 singlet 细胞）。")
    A("- 作者 Zenodo 记录说明：svz_ciOSKM_toshare.rds 的 "
      "MULTI_classification_rescued = mouse ID (biological replicate)"
      "（MULTI-seq 去多路分解）。动物身份可由作者发布的 per-cell metadata 恢复。")
    A("- Zenodo v1（10626910）的该文件截断损坏（gzip 流缺尾部；v2 记录官方"
      "确认 'replaced a corrupted file'）；本分析用 v2（12613762）完整文件并"
      "校验 md5 = f327804d131b645312f7b6f4d32a64a7。仅取 barcode→mouse 映射；"
      "分析细胞仍为冻结管线 qc.h5ad。")
    A("")
    A("== 每条件动物数 ==")
    for k, v in animals["author_all"].items():
        A(f"- 作者对象全量 {k}: n={len(v)} 只 "
          f"({';'.join(v) if v else '无'}；含 Negative/Doublet 等不可归属标签时"
          f"已按 ID 去重)")
    for cond in CONDS:
        d = animals[cond]
        A(f"- {cond}: 匹配到冻结管线动物 n={d['n_matched']} "
          f"（IDs: {';'.join(d['matched_ids']) or '无'}）；"
          f"冻结细胞 {d['n_cells_frozen']} 中作者 singlet 匹配 "
          f"{d['n_cells_matched']}（{d['n_cells_matched']/max(1,d['n_cells_frozen']):.1%}）")
    A("")
    A("== 动物级 vs 细胞级（9 reset-tested 类型）==")
    A(f"口径：每动物×类型 >= {MIN_CELLS} 细胞取 sig_score 均值（pseudo-bulk 型）；"
      "shift = median(rp 动物) - median(oc 动物)，除以细胞级池化 old_control SD"
      "（与主分析可比）；负 = 年轻向。动物数 <3/组时不做推断检验（如实标注）。")
    A("")
    A("| 类型 | orig(细胞级) | 动物级 shift | 动物数 oc/rp/yc | shift_to_young(分数) | 推断 | verdict |")
    A("|---|---|---|---|---|---|---|")
    for u in RESET_TESTED_9:
        r = p.loc[u]
        na = f"{int(r.n_animals_old_control)}/{int(r.n_animals_old_reprogrammed)}/{int(r.n_animals_young_control)}"
        sh = f"{r.animal_shift_SD:+.3f}" if pd.notna(r.animal_shift_SD) else "n/a"
        sy = (f"{r.animal_shift_to_young_frac:+.2f}"
              if pd.notna(r.animal_shift_to_young_frac) else "n/a")
        A(f"| {u} | {r.orig_A_shift_SD:+.3f} | {sh} | {na} | {sy} | "
          f"{r.animal_inference} | {r.verdict_vs_celllevel} |")
    A("")
    nv = {k: int((p.verdict_vs_celllevel == k).sum())
          for k in ("保持", "弱化", "反转", "不可分离")}
    A(f"verdict 分布（主口径）：保持 {nv['保持']}/9、弱化 {nv['弱化']}/9、"
      f"反转 {nv['反转']}/9、不可分离 {nv['不可分离']}/9。")
    A("敏感性口径（每动物×类型 >=1 细胞）与主口径的 verdict 差异见 csv"
      "（_sens 列）。")
    A("")
    A("== 局限（如实） ==")
    A("- 动物身份来自作者 MULTI-seq 去多路分解的 per-cell 标注（Zenodo 记录"
      "说明），不是 GEO 原始元数据；匹配率 = 作者 singlet 过滤后与冻结 QC "
      "细胞的交集，未匹配细胞（作者 QC 剔除或 hash 不可归属）不进入动物级"
      "重测，可能引入选择偏差。")
    A("- 每条件动物数由作者标注决定；若 <3/组则只有描述性方向，无推断检验。")
    A("- 主稿 Methods 称 SVZ 分析用 A-500 签名，但冻结管线（12/46/69）实际用"
      "脑衰老签名 top200；本重测照抄冻结管线口径。")
    A("- 本分析只新增结果文件与脚本，不改论文正文。")
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print(f"已存 {OUT_SUM}")


def main():
    df, tgt = run()
    animals = part_c_animals(tgt)
    part_d_summary(df, tgt, animals)
    print("\n=== 主口径（min_cells=10）===")
    print(df[df.min_cells_per_animal_ct == MIN_CELLS][
        ["unit", "n_animals_old_control", "n_animals_old_reprogrammed",
         "n_animals_young_control", "orig_A_shift_SD", "animal_shift_SD",
         "animal_inference", "mwu_p_two", "welch_p_two",
         "verdict_vs_celllevel"]].to_string(index=False))


if __name__ == "__main__":
    main()
