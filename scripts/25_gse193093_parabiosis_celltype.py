"""模块5-④b+：异体共生细胞类型分辨率重分析（GSE193093）。

动机（24 脚本的升级）：24 号以 mouse×tissue 伪bulk 为单位，多数组织每条件仅 2 鼠，
功效受限（A 轴 HA<IA 仅 10/14 方向一致，Stouffer p=0.125）。本脚本把分析细化到
细胞类型层（marker 注释 8 类粗分型），预期伪bulk 混合稀释的信号在类型层显现。

设计：
  - 注释：组织内逐基因 z → marker 模块均值分 → argmax 分配
    （T/B/NK/髓系/DC/内皮/上皮/间质/肝细胞；红细胞丢弃，低分 unknown）
  - 分析单位 = mouse×tissue×celltype 伪bulk（≥30 细胞）
  - 每类型每组织 MWU（2v2 方向信息）→ 跨组织 Stouffer（主检验，与 24 口径一致）
  - 功效增强检验：每类型跨组织合并 mouse 级均值 MWU（组织内已 z 化，跨组织可比）
  - 签名：MACA 器官匹配 top200 up/dn（复用 24 脚本构建函数）+ MHC-II 轴 + 靶点轴
输出: results/gse193093_parabiosis_celltype.csv（每组织×类型行）
      results/gse193093_parabiosis_celltype_summary.csv（每类型汇总）
      figures/fig_parabiosis_celltype.png
"""
from __future__ import annotations

import gc
import importlib.util
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu, norm

DIR = r"D:\code\bioinformatics\repro"
SCRIPT24 = rf"{DIR}\scripts\24_gse193093_parabiosis_validation.py"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"

# 复用 24 脚本：MACA 签名构建、TISSUE2ORGAN、MHC-II 基因、TARGETS 常量
spec = importlib.util.spec_from_file_location("pv24", SCRIPT24)
pv24 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pv24)

MIN_CELLS_MOUSE = 10      # mouse×tissue×ct 伪bulk 最少细胞（多数组织仅 ~2800 细胞/20 鼠）
MIN_CELLS_TYPE = 150      # 组织内类型总细胞下限
MIN_TISSUES = 3           # 汇总 Stouffer 所需最少有效组织数
MARK_MIN = 0.2            # marker 分阈值（低于则 unknown）

# 粗分型 marker（dataset 基因名全大写）
MARKERS = {
    "T_cell": ["CD3D", "CD3E", "CD3G", "LCK", "TRAC"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "BANK1", "VPREB3"],
    "NK_cell": ["NKG7", "GNLY", "KLRD1", "KLRF1"],
    "Myeloid": ["LYZ2", "CD68", "CSF1R", "ITGAM", "FCGR3", "FCN1"],
    # DC 用 cDC 特异 marker（避免 H2-Ab1 等与巨噬细胞/MHC-II 轴循环定义）
    "DC": ["FLT3", "CLEC9A", "XCR1", "BATF3", "IRF8"],
    "Endothelial": ["PECAM1", "KDR", "CLDN5", "VWF", "EGFL7"],
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "Mesenchymal": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "PDGFRB"],
    "Hepatocyte": ["ALB", "TTR", "APOA1", "APOA2"],
    "Erythroid": ["HBB-BS", "HBA-A1", "ALAS2", "HBB-BT"],
}
# 免疫亚型合并入 Immune_bar 类（避免 DC 与髓系 argmax 竞争的歧义）？
# 保留细分：DC 单列（MHC-II 轴生物学相关），分析时 T/B/NK/髓系/DC 均独立报告。


def annotate_and_score(a, tis, sig, gidx_all):
    """单组织：logCPM→组织内 z→marker 分型 + 三模块细胞级得分。

    float32 + bincount 流式实现：不构造稠密中间矩阵，峰值内存约 3×nnz(float32)。
    """
    X = a.X
    if not hasattr(X, "indptr"):        # backed SparseDataset
        X = X.to_memory()
    X = X.tocsr().astype(np.float32)
    nrow, ncol = X.shape
    nnz_per_row = np.diff(X.indptr)
    row = np.repeat(np.arange(nrow, dtype=np.int32), nnz_per_row)
    col = X.indices
    # log2-CPM（行缩放后逐元素 log2）
    lib = np.bincount(row, weights=X.data, minlength=nrow)
    scale = (np.float64(1e6) / np.maximum(lib, 1)).astype(np.float32)
    data = X.data * np.repeat(scale, nnz_per_row)
    data = np.log2(data + np.float32(1.0))
    del X
    gc.collect()
    # 逐基因 z：mu/sd 直接由 data/col bincount 得到（避免 power(2) 矩阵）
    mu = np.bincount(col, weights=data, minlength=ncol) / nrow
    ex2 = np.bincount(col, weights=data * data, minlength=ncol) / nrow
    sd = np.sqrt(np.maximum(ex2 - mu ** 2, 1e-18))
    sd[sd < 1e-9] = 1e-9

    def zset_mean(idx):
        if not idx:
            return None
        w = np.zeros(ncol, dtype=np.float64)
        w[idx] = 1.0 / len(idx)
        w2 = (w / sd).astype(np.float32)
        dot = np.bincount(row, weights=data * w2[col], minlength=nrow)
        const = float(w2.astype(np.float64) @ mu)
        return dot - const

    # marker 模块分
    mark_names, mark_scores = [], []
    for name, genes in MARKERS.items():
        idx = [gidx_all[g] for g in genes if g in gidx_all]
        if len(idx) < 2:
            continue
        s = zset_mean(idx)
        if s is None:
            continue
        mark_names.append(name)
        mark_scores.append(s)
    M = np.vstack(mark_scores)
    lab = [mark_names[i] for i in np.argmax(M, axis=0)]
    mx = M.max(axis=0)
    lab = [l if m >= MARK_MIN else "unknown" for l, m in zip(lab, mx)]

    scores = {}
    if sig is not None:
        up = [gidx_all[g] for g in sig["up"] if g in gidx_all]
        dn = [gidx_all[g] for g in sig["dn"] if g in gidx_all]
        if up and dn:
            scores["A_axis"] = zset_mean(up) - zset_mean(dn)
    scores["MHC2_axis"] = zset_mean(
        [gidx_all[g] for g in pv24.MOUSE_MHC2 if g in gidx_all])
    scores["target_axis"] = zset_mean(
        [gidx_all[g] for g in gidx_all["_target_genes_"] if g in gidx_all])
    return lab, scores, nrow


def main():
    sigs = pv24.build_maca_signatures()
    tgt = pd.read_csv(pv24.TARGETS)
    target_genes = list(tgt.loc[tgt["passes"], "gene"])

    import anndata as ad
    # backed 模式：X 按组织流式读取（全量 int32 indices 就要 ~892MB）
    a = ad.read_h5ad(pv24.PB, backed="r")
    print(f"parabiosis: {a.shape}")
    obs = a.obs
    mouse_all = obs["mouse_id"].astype(str).to_numpy()
    cond_all = obs["condition"].astype(str).to_numpy()

    rows = []
    tissues = sorted(t for t in obs["tissue"].unique()
                     if t in pv24.TISSUE2ORGAN and pv24.TISSUE2ORGAN[t] in sigs)
    print(f"可检验组织: {len(tissues)} {tissues}")

    for tis in tissues:
        sub = a[obs["tissue"] == tis]
        genes = list(sub.var_names)
        gidx_all = {}
        for i, g in enumerate(genes):
            gidx_all.setdefault(g.upper(), i)
        gidx_all["_target_genes_"] = target_genes  # 占位，score 函数内部展开
        labels, scores, n_cells = annotate_and_score(
            sub, tis, sigs[pv24.TISSUE2ORGAN[tis]], gidx_all)
        m_tis = mouse_all[obs["tissue"].values == tis]
        c_tis = cond_all[obs["tissue"].values == tis]
        vc = pd.Series(labels).value_counts()
        print(f"{tis}: {n_cells} cells | top: "
              + ", ".join(f"{k}={v}" for k, v in vc.head(8).items()))

        lab_arr = np.array(labels)
        df_all = pd.DataFrame({
            "ct": lab_arr, "m": m_tis, "c": c_tis})
        for ct, cnt in pd.Series(lab_arr).value_counts().items():
            if ct in ("unknown", "Erythroid") or cnt < MIN_CELLS_TYPE:
                continue
            # Hepatocyte 标注依赖 ALB/TTR，脉络丛等肝外组织为假阳性，限制肝组织
            if ct == "Hepatocyte" and tis != "liver":
                continue
            mask = lab_arr == ct
            for name, s in scores.items():
                if s is None:
                    continue
                d = pd.DataFrame({"m": m_tis[mask], "c": c_tis[mask],
                                  "s": np.asarray(s)[mask]})
                agg = d.groupby(["m", "c"])["s"].agg(["mean", "size"])
                agg = agg[agg["size"] >= MIN_CELLS_MOUSE]["mean"]
                if agg.empty:
                    continue
                piv = agg.unstack("c")
                for test, yc, oc, expect in [
                        ("rejuv_HA_vs_IA", "HA", "IA", "down"),
                        ("transfer_HY_vs_IY", "HY", "IY", "up")]:
                    if yc not in piv or oc not in piv:
                        continue
                    y, o = piv[yc].dropna(), piv[oc].dropna()
                    if len(y) < 2 or len(o) < 2:
                        continue
                    try:
                        _, pv_ = mannwhitneyu(y, o, alternative="two-sided")
                    except ValueError:
                        pv_ = np.nan
                    delta = float(y.mean() - o.mean())
                    ok = (delta < 0) if expect == "down" else (delta > 0)
                    rows.append({
                        "tissue": tis, "organ_sig": pv24.TISSUE2ORGAN[tis],
                        "cell_type": ct, "n_cells_type": int(cnt),
                        "module": name, "test": test,
                        "n_young_mice": len(y), "n_old_mice": len(o),
                        "mean_young_cond": round(float(y.mean()), 3),
                        "mean_old_cond": round(float(o.mean()), 3),
                        "delta_young_minus_old": round(delta, 3),
                        "expected": expect, "direction_ok": ok,
                        "p_mwu": float(pv_) if pv_ == pv_ else None,
                    })
        del lab_arr, df_all, scores, labels, sub
        gc.collect()

    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\gse193093_parabiosis_celltype.csv", index=False)
    print(f"\n每组织×类型行数: {len(df)}")

    # 每类型汇总 1：跨组织 Stouffer（主检验，与 24 口径一致）
    summ = []
    for (ct, module, test), grp in df.groupby(
            ["cell_type", "module", "test"]):
        d = grp.dropna(subset=["p_mwu"]).copy()
        if len(d) < MIN_TISSUES:
            continue
        p = np.clip(d["p_mwu"].astype(float).values, 1e-12, 1.0)
        z = np.clip(norm.isf(np.clip(p / 2.0, 1e-16, 1 - 1e-16)), -8, 8)
        s = np.where(d["direction_ok"].values, 1.0, -1.0)
        zz = float((z * s).sum() / np.sqrt(len(z)))
        k = int(d["direction_ok"].sum())
        n = len(d)
        summ.append({
            "cell_type": ct, "module": module, "test": test,
            "n_tissues": n, "frac_direction_ok": round(k / n, 3),
            "stouffer_z": round(zz, 3),
            "p_stouffer": float(norm.sf(abs(zz))),
            "sign_p": float(binomtest(k, n, 0.5, alternative="two-sided").pvalue),
        })
    ds = pd.DataFrame(summ)

    # 每类型汇总 2：跨组织合并 MWU（功效增强检验；组织内 z 化后跨组织可比）
    pooled = []
    for (ct, module, test), grp in df.groupby(
            ["cell_type", "module", "test"]):
        d = grp.dropna(subset=["p_mwu"])
        if d.empty:
            continue
        expect = d["expected"].iloc[0]
        # mouse 级均值跨组织合并（每 tissue×mouse 一条）
        vals_y, vals_o = [], []
        for tis, gtis in d.groupby("tissue"):
            vals_y.append(gtis["mean_young_cond"].values)
            vals_o.append(gtis["mean_old_cond"].values)
        y = np.concatenate(vals_y)
        o = np.concatenate(vals_o)
        if len(y) < 4 or len(o) < 4:
            continue
        try:
            _, pv_ = mannwhitneyu(y, o, alternative="two-sided")
        except ValueError:
            pv_ = np.nan
        pooled.append({
            "cell_type": ct, "module": module, "test": test,
            "n_mice_young": len(y), "n_mice_old": len(o),
            "delta": round(float(y.mean() - o.mean()), 3),
            "p_mwu_pooled": float(pv_) if pv_ == pv_ else None,
        })
    dp = pd.DataFrame(pooled)
    summary = ds.merge(dp, on=["cell_type", "module", "test"], how="left")
    summary.to_csv(rf"{RES}\gse193093_parabiosis_celltype_summary.csv",
                   index=False)
    key = summary[(summary["module"] == "A_axis")]
    print("\n=== A 轴 细胞类型层汇总 ===")
    print(key.to_string(index=False))

    # 图：A 轴 rejuv 每类型 Stouffer z（带 pooled p 标注）
    dplot = key[key["test"] == "rejuv_HA_vs_IA"].sort_values("stouffer_z")
    if not dplot.empty:
        colors = ["#c44e52" if z > 0 else "#999999" for z in dplot["stouffer_z"]]
        fig, ax = plt.subplots(figsize=(6.5, 0.45 * len(dplot) + 1.8))
        yt = np.arange(len(dplot))
        ax.barh(yt, dplot["stouffer_z"], color=colors)
        for i, (z, p) in enumerate(zip(dplot["stouffer_z"],
                                       dplot["p_mwu_pooled"])):
            if p is None or p != p:
                continue
            star = "**" if p < 0.01 else ("*" if p < 0.05 else "")
            ax.text(z + (0.02 if z >= 0 else -0.02), i,
                    f"{star} pooled p={p:.3g}",
                    va="center", ha="left" if z >= 0 else "right", fontsize=7)
        ax.axvline(0, c="k", lw=0.8)
        ax.set_yticks(yt)
        ax.set_yticklabels(dplot["cell_type"], fontsize=8)
        ax.set_xlabel("Stouffer z across tissues (HA<IA rejuvenation)")
        ax.set_title("Parabiosis cell-type-resolved A-axis reset")
        fig.tight_layout()
        fig.savefig(rf"{FIG}\fig_parabiosis_celltype.png")
        plt.close(fig)
    warnings.filterwarnings("ignore")
    print("已存 results/gse193093_parabiosis_celltype*.csv + "
          "figures/fig_parabiosis_celltype.png")


if __name__ == "__main__":
    main()
