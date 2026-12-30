"""盲测（预注册）：GSE224438 whole-body iOSKM 队列 × 冻结框架。

预注册文件 results/blindtest_preregistered.md 写于触碰结局数据之前（2026-12-02），
本脚本逐条实现其冻结参数（与靶向队列脚本 12/17 同口径）：
  1. 脑衰老签名 = brain_aging_signature.csv top200 up/dn（log1p CPM，
     sc.tl.score_genes 控制基因校正），sig_score = score(up) - score(dn)。
  2. QC：n_genes 200-6000、mt≤15%（marepro.qc_filter 同阈值）。
  3. A_reset_ok = shift_to_young > 0 且 MWU 双侧 p < 0.05；
     shift_to_young = (median_rp − median_oc) / (median_yc − median_oc)。
  4. identity_cost = max(own_loss, prog_gain)（old_control 的 young_control SD），
     阈值 0.5 SD；安全窗 = A_reset_ok 且 identity_cost < 0.5。
  5. 置换检验：每细胞类型内 rp/oc 标签随机重排 1000 次 → A 位移单侧经验 p
     （单侧方向 = 预注册预测 P1 的年轻复位方向）。
  6. 进入检验：rp≥20 且 oc≥20；shift/identity 另需 yc≥20（n_young 列记录）。
  7. 细胞类型分组 = 作者注释（零再注释自由度）；身份打分 = 01 脚本 SVZ_MARKERS
     同表确定性打分。

输入: data/processed/blindtest_cohort{1,2}/（meta.csv, counts.mtx,
      features.tsv, barcodes.tsv —— 由 48a_export_blindtest_rds.R 导出）
输出: results/blindtest_wholebody_v1.csv, figures/fig_blindtest_wholebody.png
"""
from __future__ import annotations

import gc
import sys

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
import marepro

DIR = r"D:\code\bioinformatics\repro"
N_HALF = 200
ID_COST_MAX = 0.5
N_PERM = 1000
MIN_OC_RP = 20
MIN_YC = 20
RNG = np.random.default_rng(0)  # 冻结随机种子

# 条件/细胞类型列：48a 导出 meta 后按作者标签实际列名填入（冻结，不可再改）
#   cohort1（GSM7022367）作者元数据仅 Treatment（2Dox0/untr），GEO SOFT 确认该
#   批次全部为 old 动物（old_control_and_old_reprogrammed），无 young 对照
#   → shift/安全窗不可计算，仅 MWU 方向 + identity_cost（old_control SD 参照）
#   cohort2（GSM7022368-70）作者 Age_Treatment 列含完整三元组
COND_COL = {"cohort1": "Treatment", "cohort2": "Age_Treatment"}
CT_COL = {"cohort1": "Celltype", "cohort2": "Celltype"}
# 作者标签 → 预注册标准条件名（机械映射；2Dox5 两批均 0 细胞，落映射外即丢弃并计数）
COND_MAP = {
    "cohort1": {"untr": "old_control", "2Dox0": "old_reprogrammed"},
    "cohort2": {"young_untr": "young_control", "old_untr": "old_control",
                "old_2Dox0": "old_reprogrammed"},
}

SVZ_MARKERS = {  # 与 01 脚本逐字一致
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
PRIMARY_SCORE = {  # 与 17 脚本一致
    "microglia": "score_microglia", "oligodendrocyte": "score_oligodendrocyte",
    "endothelial": "score_endothelial", "mural": "score_mural",
    "neuron": "score_neuron", "neuroblast": "score_neuroblast",
    "astrocyte": "score_astrocyte", "opc": "score_opc",
    "ependymal": "score_ependymal", "qNSC": "score_qNSC",
    "aNSC_NPC": "score_aNSC_NPC", "proliferating": "score_tac1_tap",
    "tac1_tap": "score_tac1_tap",
}
PROGENITOR_SCORES = ["score_qNSC", "score_aNSC_NPC", "score_tac1_tap"]
PROGENITOR_CTS = {"qNSC", "aNSC_NPC", "proliferating", "tac1_tap"}
CONDS = ["young_control", "old_control", "old_reprogrammed"]

# 作者 Celltype 标签 → 主谱系得分（机械 token 映射，非再注释；无对应键的类型
# 仅用 prog_gain 计 identity_cost，同 17 脚本 prim 缺失分支）
LABEL2PRIM = {
    "Microglia": "score_microglia", "Oligodendrocyte": "score_oligodendrocyte",
    "Astrocyte_qNSC": "score_astrocyte", "Endothelial": "score_endothelial",
    "Mural": "score_mural", "Ependymal": "score_ependymal", "OPC": "score_opc",
    "Neuroblast": "score_neuroblast", "aNSC_NPC": "score_aNSC_NPC",
}
# PROGENITOR_CTS 豁免判定 = 作者标签对词表的精确匹配（"aNSC_NPC" 命中；
# "Astrocyte_qNSC" 不豁免——标签主体为 astrocyte，qNSC 含量正是 prog_gain 所测）


def detect_cols(meta: pd.DataFrame, cohort: str):
    """自动识别条件列与细胞类型列（打印候选，供人工确认）。"""
    cond_col, ct_col = COND_COL[cohort], CT_COL[cohort]
    if cond_col is None:
        for c in meta.columns:
            vals = set(pd.unique(meta[c].astype(str)))
            if len(CONDS & vals) >= 2:
                cond_col = c
                break
    if ct_col is None:
        for cand in ("celltype", "cell_type", "CellType", "celltype_rough",
                     "annotation", "celltype_major"):
            if cand in meta.columns:
                ct_col = cand
                break
    print(f"[{cohort}] cond_col={cond_col}, ct_col={ct_col}")
    print(f"[{cohort}] 全部 metadata 列: {list(meta.columns)}")
    if cond_col:
        print(f"[{cohort}] {cond_col} 分布:\n{meta[cond_col].value_counts()}")
    if ct_col:
        print(f"[{cohort}] {ct_col} 分布:\n{meta[ct_col].value_counts().head(30)}")
    assert cond_col is not None, f"{cohort}: 未找到条件列，请人工确认 COND_COL"
    assert ct_col is not None, f"{cohort}: 未找到细胞类型列，请人工确认 CT_COL"
    return cond_col, ct_col


def run_cohort(cohort: str, sig_up: list[str], sig_dn: list[str],
               mt_max: float = 15, gene_min: int = 200, gene_max: int = 6000,
               rng=None) -> pd.DataFrame:
    # 默认参数 = 预注册冻结值；mt_max/gene_min/gene_max/rng 仅由 49 稳健性
    # 扫描覆盖（base 变体必须与冻结结果逐字一致）
    if rng is None:
        rng = RNG
    d = rf"{DIR}\data\processed\blindtest_{cohort}"
    meta = pd.read_csv(rf"{d}\meta.csv", index_col=0)
    cond_col, ct_col = detect_cols(meta, cohort)

    print(f"读入 {cohort} counts ...")
    X = scipy.io.mmread(rf"{d}\counts.mtx")  # genes × cells
    X = sp.csr_matrix(X).T.tocsr()           # cells × genes
    features = pd.read_csv(rf"{d}\features.tsv", header=None)[0].astype(str).to_numpy()
    barcodes = pd.read_csv(rf"{d}\barcodes.tsv", header=None)[0].astype(str).to_numpy()
    meta = meta.reindex(barcodes)
    print(f"{cohort}: {X.shape}")

    a = ad.AnnData(X=X.astype(np.float32), obs=meta, var=pd.DataFrame(index=features))
    del X
    gc.collect()

    # ---- QC（冻结阈值，同 marepro.qc_filter） ----
    a.var["mt"] = a.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    n0 = a.n_obs
    keep = ((a.obs["n_genes_by_counts"] >= gene_min)
            & (a.obs["n_genes_by_counts"] <= gene_max)
            & (a.obs["pct_counts_mt"] <= mt_max))
    a = a[keep].copy()
    print(f"QC: {n0} -> {a.n_obs} ({a.n_obs/n0:.1%})")

    # ---- log1p CPM + 签名打分（冻结口径） ----
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    up_i = [g for g in sig_up if g in a.var_names]
    dn_i = [g for g in sig_dn if g in a.var_names]
    print(f"签名命中: up {len(up_i)}/{len(sig_up)}, dn {len(dn_i)}/{len(sig_dn)}")
    sc.tl.score_genes(a, up_i, score_name="sig_up")
    sc.tl.score_genes(a, dn_i, score_name="sig_down")
    a.obs["sig_score"] = (a.obs["sig_up"] - a.obs["sig_down"]).astype(np.float32)
    for ct, genes in SVZ_MARKERS.items():
        valid = [g for g in genes if g in a.var_names]
        if valid:
            sc.tl.score_genes(a, valid, score_name=f"score_{ct}", use_raw=False)

    obs = a.obs.copy()
    del a
    gc.collect()
    obs[cond_col] = obs[cond_col].astype(str)
    obs[ct_col] = obs[ct_col].astype(str)
    # 作者标签 → 预注册标准条件名（机械映射；映射外的标签如 2Dox5 丢弃并计数）
    cmap = COND_MAP[cohort]
    unmapped = obs.loc[~obs[cond_col].isin(cmap), cond_col].value_counts()
    if len(unmapped):
        print(f"[{cohort}] 映射外条件标签丢弃: {dict(unmapped)}")
    obs[cond_col] = obs[cond_col].map(cmap)
    obs = obs[obs[cond_col].isin(CONDS)]

    rows = []
    for ct, grp in obs.groupby(ct_col, observed=True):
        oc = grp[grp[cond_col] == "old_control"]
        rp = grp[grp[cond_col] == "old_reprogrammed"]
        yc = grp[grp[cond_col] == "young_control"]
        if len(rp) < MIN_OC_RP or len(oc) < MIN_OC_RP:
            continue
        r = {"cohort": cohort, "ct": ct,
             "n_young": len(yc), "n_old": len(oc), "n_reprog": len(rp)}
        s_oc, s_rp = oc["sig_score"].to_numpy(), rp["sig_score"].to_numpy()
        u, p = mannwhitneyu(s_rp, s_oc, alternative="two-sided")
        r["reprog_vs_old_p"] = float(p)
        r["med_old"] = round(float(np.median(s_oc)), 3)
        r["med_reprog"] = round(float(np.median(s_rp)), 3)
        # 置换：rp/oc 标签重排 1000 次，单侧经验 p，方向 = 预注册预测 P1
        # （A 轴向年轻复位 = median(oc)-median(rp) 为正；初版实现误取 oldward
        # 侧，修正于此并已在 prereg 结果记录披露：修正发生在首次运行之后）
        pool = np.concatenate([s_rp, s_oc])
        n_rp = len(s_rp)
        obs_stat = np.median(s_oc) - np.median(s_rp)
        cnt = 0
        for _ in range(N_PERM):
            idx = rng.permutation(len(pool))
            perm_stat = (np.median(pool[idx[n_rp:]])
                         - np.median(pool[idx[:n_rp]]))
            if perm_stat >= obs_stat:
                cnt += 1
        r["perm_p_youngward"] = round((cnt + 1) / (N_PERM + 1), 4)
        # 身份代价（17 脚本公式，old_control SD 参照；不依赖 young）
        comps = {}
        prim = LABEL2PRIM.get(ct) or PRIMARY_SCORE.get(ct)
        if prim in obs.columns:
            s = oc[prim].astype(float).std()
            if s > 1e-6:
                comps[f"own_loss({prim})"] = (
                    (oc[prim].astype(float).mean()
                     - rp[prim].astype(float).mean()) / s)
        if ct not in PROGENITOR_CTS:
            for c in PROGENITOR_SCORES:
                if c not in obs.columns:
                    continue
                s = oc[c].astype(float).std()
                if s < 1e-6:
                    continue
                comps[f"prog_gain({c})"] = (
                    (rp[c].astype(float).mean()
                     - oc[c].astype(float).mean()) / s)
        id_cost = max(comps.values()) if comps else np.nan
        r["identity_cost"] = round(float(id_cost), 3) if comps else None
        r["identity_cost_lineage"] = (max(comps, key=comps.get)
                                      if comps else None)
        # shift / 安全窗需 young 参照（cohort1 无 young → 如实留空）
        if len(yc) >= MIN_YC:
            s_yc = yc["sig_score"].to_numpy()
            r["med_young"] = round(float(np.median(s_yc)), 3)
            shift = ((np.median(s_rp) - np.median(s_oc))
                     / (np.median(s_yc) - np.median(s_oc) + 1e-12))
            r["shift_to_young"] = round(float(shift), 3)
            r["A_reset_ok"] = bool(shift > 0 and p < 0.05)
            r["efficiency"] = (round(shift / max(float(id_cost), 0.1), 2)
                               if comps else None)
            r["safe_window"] = bool(r["A_reset_ok"] and id_cost < ID_COST_MAX) \
                if comps else None
        rows.append(r)
    df = pd.DataFrame(rows)
    return df


def main():
    sig = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)
    s = sig.iloc[:, 0]
    sig_up = list(s.sort_values(ascending=False).head(N_HALF).index)
    sig_dn = list(s.sort_values().head(N_HALF).index)

    dfs = []
    for cohort in ("cohort1", "cohort2"):
        import os
        if os.path.isdir(rf"{DIR}\data\processed\blindtest_{cohort}"):
            dfs.append(run_cohort(cohort, sig_up, sig_dn))
            gc.collect()
    df = pd.concat(dfs, ignore_index=True)
    out = rf"{DIR}\results\blindtest_wholebody_v1.csv"
    df.to_csv(out, index=False)
    print(df.to_string(index=False))

    # ---- 图：A 位移 + 安全窗散点（每 cohort） ----
    cohorts = [c for c in df["cohort"].unique()]
    fig, axes = plt.subplots(3, 1, figsize=(9, 11))
    # Panel A: rp-oc 中位数差（批次稳健的直接读数），标注置换 p
    ax = axes[0]
    order = sorted(df["ct"].unique())
    ypos, ylabels = [], []
    for i, cohort in enumerate(cohorts):
        s2 = df[df["cohort"] == cohort].set_index("ct").reindex(order)
        mask = s2["med_reprog"].notna()
        y = [j + (i - 0.5) * 0.32 for j in range(len(order)) if mask.iloc[j]]
        vals = (s2["med_reprog"] - s2["med_old"])[mask].to_numpy()
        ps = s2["perm_p_youngward"][mask].to_numpy()
        ax.barh(y, vals, height=0.28, color=["#4c72b0", "#dd8452"][i],
                label=f"{cohort} (rp-oc)")
        for yy, v, pp in zip(y, vals, ps):
            star = "*" if pp < 0.05 else " ns"
            ax.annotate(star, (v, yy), xytext=(3 if v >= 0 else -3, 0),
                        textcoords="offset points",
                        va="center", ha="left" if v >= 0 else "right", fontsize=6)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7)
    ax.axvline(0, ls="--", c="gray", lw=0.8)
    ax.set_xlabel("A-score median difference (reprogrammed - old_control)")
    ax.legend(fontsize=7, loc="lower right")
    ax.set_title("Pre-registered blind test, whole-body OSKM cohorts: "
                 "no significant A-axis reset in any cell type")
    # Panel B: cohort2 young-old 参照分离度（lane/批次混淆的诊断）
    ax = axes[1]
    s2 = df[(df["cohort"] == "cohort2") & df["med_young"].notna()]
    vals = (s2.set_index("ct")["med_young"]
            - s2.set_index("ct")["med_old"]).reindex(order).dropna()
    ax.barh([order.index(c) for c in vals.index], vals.to_numpy(),
            color="#55a868", height=0.5)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7)
    ax.axvline(0, ls="--", c="gray", lw=0.8)
    ax.set_xlabel("A-score median difference (young - old_control), cohort2")
    ax.set_title("cohort2 reference separation young vs old: near zero\n"
                 "(young cells all in one 2020 lane - age/batch confounded; "
                 "shift_to_young uninterpretable)")
    # Panel C: identity cost（两批，0.5 SD 阈值线）
    ax = axes[2]
    for i, cohort in enumerate(cohorts):
        s2 = df[(df["cohort"] == cohort) & df["identity_cost"].notna()]
        y = [order.index(c) + (i - 0.5) * 0.32 for c in s2["ct"]]
        ax.barh(y, s2["identity_cost"].clip(lower=-0.6).to_numpy(),
                height=0.28, color=["#4c72b0", "#dd8452"][i], label=cohort)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7)
    ax.axvline(ID_COST_MAX, ls="--", c="gray", lw=1)
    ax.axvline(0, ls="--", c="gray", lw=0.8)
    ax.set_xlabel("Identity cost (SD, old_control reference)")
    ax.legend(fontsize=7, loc="lower right")
    ax.set_title("Identity cost stays below the 0.5 SD window "
                 "(no reset above it to certify)")
    fig.tight_layout()
    fig.savefig(rf"{DIR}\figures\fig_blindtest_wholebody.png", dpi=150)
    plt.close(fig)
    print(f"已存 {out} + figures/fig_blindtest_wholebody.png")


if __name__ == "__main__":
    main()
