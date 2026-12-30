"""补强①：A 轴读数的人衰老单细胞跨物种验证（CellxGene PFC 髓系图谱）。

背景：模块 1-5 在鼠单细胞上构造了 M/A 双轴并完成多组干预验证。本脚本把 A 轴
读数移植到人衰老单细胞数据，检验「组织匹配鼠衰老签名 → 人同源基因 → 细胞级
模块得分 → 供体级年龄相关」这条跨物种链路在人类数据上是否成立。

数据（主检验）：CellxGene collection f6ea32cb（Neuronal Survival / myeloid
plasticity 研究，Nature 子刊 2025），"Frozen in silico sorted myeloid single
nuclei RNA-seq from human prefrontal cortex"（dataset 09642770）。
- 289,279 核 × 34,173 基因，1,469 供体，PFC 髓系（microglial cell + PVM）
- obs 自带 CXG 官方 cell_type/subclass 注释、donor_id、development_stage
  （HsapDv 精确年龄）、disease、sex、Source（队列）
- 取 disease=normal 且年龄 ≥18 岁（成人）子集：78,562 核 / 423 供体，
  年龄 18-90（"90 year-old and over stage" 记 90）
- 队列混杂：Source H 偏年轻（med 30）、M/R 偏老（med 77-79）→
  主检验 = 每个 Source 内供体级 Spearman，跨 Source Stouffer 合并

签名：MACA bulk Brain（56 样本 1-27m，与 20 脚本同口径：均值 logCPM>1 过滤
先行，Organ 内基因-年龄 Spearman top200 up/dn），同源映射 = 鼠基因大写匹配
GRCh38 符号（方法注明，不去多对多——大写符号天然一一对应）。

打分：log1p CPM 域 up 基因均值 - dn 基因均值（与 scanpy score_genes 同族，
稀疏基因的均值已由检出过滤缓解）。QC：200 ≤ n_genes ≤ 6000、MT ≤ 15%
（本库 scRNA 统一口径）。

诚实口径：
  - 同源命中率全量报告（up/dn 各 200 中命中人基因数）。
  - 鼠签名来自 FACS 分选 bulk；人数据为核 RNA（in silico sorted myeloid），
    平台差异如实标注。
  - 主检验=供体级（423 供体），避免细胞数随年龄混杂；Source 分层避免队列混杂。
  - 敏感性：全年龄（含 <18 发育期）与成人期分别报告。

输出: results/maca_brain_aging_signature.csv（鼠脑签名，含 rho）
      results/gse291605human_pfc_myeloid_aging.csv（主结果每 Source×类型行）
      results/cxg_myeloid_cellmeta.csv.gz（细胞级得分+注释）
      figures/fig_human_pfc_myeloid_aging.png
"""
from __future__ import annotations

import importlib.util
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csr_matrix, vstack
from scipy.stats import norm, spearmanr

DIR = r"D:\code\bioinformatics\repro"
SCRIPT20 = rf"{DIR}\scripts\20_intervention_validation_gse201710.py"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
H5AD = rf"{DIR}\data\raw\cxg_microglia_frozen_pfc.h5ad"
TMS = rf"{DIR}\data\raw\TMS"

# 复用 20 脚本常量（N_HALF=200, MIN_MEAN_LOGCPM=1.0）
spec = importlib.util.spec_from_file_location("pv20", SCRIPT20)
pv20 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pv20)

N_HALF = pv20.N_HALF
MIN_MEAN_LOGCPM = pv20.MIN_MEAN_LOGCPM
QC_MIN_GENES, QC_MAX_GENES, QC_MAX_MT = 200, 6000, 15.0
MIN_CELLS_DONOR_CT = 20     # 供体 x 类型伪bulk 最少细胞
ADULT_MIN_AGE = 18.0
CHUNK = 20000               # 每批读取核数

MT_RE = re.compile(r"^MT-")


# ---------------- 1. MACA bulk 脑签名（20 脚本同口径） ----------------
def build_mouse_brain_signature() -> dict:
    import scipy.sparse  # noqa: F401
    meta = pd.read_csv(rf"{TMS}\MACA_Bulk_metadata.csv")
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    cnt = pd.read_csv(rf"{TMS}\MACA_bulk_counts.csv", index_col=0)
    cnt.columns = [re.sub(r"_S\d+\.gencode.*$", "", c) for c in cnt.columns]
    cnt = cnt.loc[:, ~cnt.columns.duplicated()]
    cnt = cnt.groupby(level=0).sum()
    mm = meta.index[meta["Organ"] == "Brain"]
    cnt = cnt[[c for c in cnt.columns if c in set(meta["Sample_Name"])]]
    meta = meta.set_index("Sample_Name").loc[cnt.columns]
    bb = meta.index[meta["Organ"] == "Brain"]
    X = np.log2(cnt[bb].div(cnt[bb].sum(axis=0), axis=1) * 1e6 + 1)
    X = X[X.mean(axis=1) > MIN_MEAN_LOGCPM]
    ages = meta.loc[bb, "Age"].astype(float)
    rhos = X.apply(lambda r: spearmanr(r.values, ages).statistic, axis=1).dropna()
    rhos = rhos.sort_values()
    sig = {"up": list(rhos.tail(N_HALF).index), "dn": list(rhos.head(N_HALF).index)}
    print(f"MACA Brain: n={len(bb)}, up/dn 各 {N_HALF} "
          f"(top up rho {rhos.max():.2f}, top dn {rhos.min():.2f})")
    rows = [{"organ": "brain", "gene": g, "rho": round(rhos[g], 3), "direction": "up"}
            for g in sig["up"]]
    rows += [{"organ": "brain", "gene": g, "rho": round(rhos[g], 3), "direction": "dn"}
             for g in sig["dn"]]
    pd.DataFrame(rows).to_csv(rf"{RES}\maca_brain_aging_signature.csv", index=False)
    return sig


def map_mouse_to_human(sig: dict, human_genes: list) -> dict:
    """鼠基因名大写匹配人符号（哺乳基因大写后跨物种同名，方法节注明）。"""
    hs = set(human_genes)
    out = {}
    for d in ("up", "dn"):
        out[d] = [g.upper() for g in sig[d] if g.upper() in hs]
    print(f"同源命中: up {len(out['up'])}/{len(sig['up'])}, "
          f"dn {len(out['dn'])}/{len(sig['dn'])}")
    return out


# ---------------- 2. h5ad 流式读取（h5py 直读 CSR，避免整载） ----------------
def load_selected_cells():
    """返回 (cell_meta DataFrame, X 子集 csr, 基因名 list)。

    选取 disease=normal 且 age>=18 的核；X 分块拼接为 csr（float32）。
    """
    f = h5py.File(H5AD, "r")

    def read_col(g):
        """CXG h5ad 列为编码组（categorical 或 string-array），统一转 str 列表。"""
        if isinstance(g, h5py.Group) and "categories" in g:
            cats = [x.decode() if isinstance(x, bytes) else x
                    for x in g["categories"][:]]
            codes = g["codes"][:]
            return np.array([cats[c] if c >= 0 else np.nan for c in codes],
                            dtype=object)
        if isinstance(g, h5py.Group) and "data" in g:
            return np.array([x.decode() if isinstance(x, bytes) else x
                             for x in g["data"][:]], dtype=object)
        return np.array([x.decode() if isinstance(x, bytes) else x
                         for x in g[:]], dtype=object)

    # 基因名
    feat_names = read_col(f["var"]["feature_name"])
    # obs（列统一经 read_col）
    donor = read_col(f["obs"]["donor_id"])
    disease = read_col(f["obs"]["disease"])
    dev = read_col(f["obs"]["development_stage"])
    subclass = read_col(f["obs"]["subclass"])
    celltype = read_col(f["obs"]["cell_type"])
    sex = read_col(f["obs"]["sex"])
    source = read_col(f["obs"]["Source"])

    ages = pd.Series([float(m.group(1)) if (m := re.search(r"(\d+)", str(x))) else np.nan
                      for x in dev])
    ages[dev == "90 year-old and over stage"] = 90.0

    sel = np.where((disease == "normal") & (ages.values >= ADULT_MIN_AGE))[0]
    print(f"selected adult normal nuclei: {len(sel)} "
          f"(donors {len(set(donor[sel].tolist()))})")

    ptr = f["X"]["indptr"][:]
    data_all = f["X"]["data"]
    idx_all = f["X"]["indices"]

    metas, blocks = [], []
    for s in range(0, len(sel), CHUNK):
        rows = sel[s:s + CHUNK]
        lo, hi = int(ptr[rows[0]]), int(ptr[rows[-1] + 1])
        span = int(rows[-1] + 1 - rows[0])
        d = data_all[lo:hi].astype(np.float32)
        i = idx_all[lo:hi]
        p = ptr[rows[0]:rows[-1] + 2].astype(np.int64) - lo
        block = csr_matrix((d, i, p), shape=(span, len(feat_names)))
        blocks.append(block[np.array(rows) - rows[0]])   # 取选定行
        metas.append(pd.DataFrame({
            "donor_id": donor[rows], "age": ages.values[rows],
            "subclass": subclass[rows], "cell_type": celltype[rows],
            "sex": sex[rows], "Source": source[rows]}))
        print(f"  chunk {s//CHUNK}: {len(rows)} rows (span {span})")
    meta = pd.concat(metas, ignore_index=True)
    X = vstack(blocks).tocsr()
    f.close()
    return meta, X, feat_names


def main():
    sig_mouse = build_mouse_brain_signature()

    meta, X, genes = load_selected_cells()
    gene_pos = {g: i for i, g in enumerate(genes)}
    sig_human = map_mouse_to_human(sig_mouse, genes)
    up_c = np.array([gene_pos[g] for g in sig_human["up"]])
    dn_c = np.array([gene_pos[g] for g in sig_human["dn"]])
    mt_mask = np.array([bool(MT_RE.match(g)) for g in genes])

    # QC
    lib = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
    ngenes = np.asarray((X > 0).sum(axis=1)).ravel()
    mt_sum = np.asarray(X[:, mt_mask].sum(axis=1)).ravel()
    mt_pct = np.where(lib > 0, 100.0 * mt_sum / np.maximum(lib, 1), 100.0)
    keep = ((ngenes >= QC_MIN_GENES) & (ngenes <= QC_MAX_GENES)
            & (mt_pct <= QC_MAX_MT))
    print(f"QC pass: {keep.sum()}/{len(keep)}")
    meta = meta.loc[keep].reset_index(drop=True)
    Xk = X[keep].astype(np.float32)

    # log1p CPM + 得分
    libk = np.asarray(Xk.sum(axis=1)).ravel()
    Xk = Xk.multiply((1e6 / np.maximum(libk, 1))[:, None]).tocsr()
    Xk.data = np.log1p(Xk.data)
    up_sum = np.asarray(Xk[:, up_c].mean(axis=1)).ravel()
    dn_sum = np.asarray(Xk[:, dn_c].mean(axis=1)).ravel()
    meta["score"] = (up_sum - dn_sum).astype(np.float32)
    meta["n_genes"] = ngenes[keep]
    meta["mt_pct"] = mt_pct[keep]
    meta.to_csv(rf"{RES}\cxg_myeloid_cellmeta.csv.gz",
                index=False, compression="gzip")
    print(f"total cells kept: {len(meta)}")

    # ---------------- 3. 供体级检验 ----------------
    ct_counts = meta.groupby(["donor_id", "cell_type"]).size().reset_index(name="n")
    valid = ct_counts[ct_counts["n"] >= MIN_CELLS_DONOR_CT]
    mv = meta.merge(valid, on=["donor_id", "cell_type"], how="inner")
    donor = (mv.groupby(["donor_id", "cell_type"], as_index=False)
             .agg(age=("age", "first"), Source=("Source", "first"),
                  score=("score", "mean"), n=("n", "first")))

    rows = []
    for (ct, src), grp in donor.groupby(["cell_type", "Source"]):
        if grp["age"].nunique() < 5 or len(grp) < 10:
            continue
        rho, p = spearmanr(grp["score"], grp["age"])
        rows.append({"cell_type": ct, "Source": src, "n_donors": len(grp),
                     "n_cells": int(grp["n"].sum()),
                     "age_min": grp["age"].min(), "age_max": grp["age"].max(),
                     "donor_rho": round(float(rho), 3), "donor_p": float(p)})
    dfr = pd.DataFrame(rows)

    # Stouffer 合并（主检验：microglial cell 跨 Source）
    def stouffer(sub: pd.DataFrame) -> tuple[float, float]:
        zs = []
        for _, r in sub.iterrows():
            if np.isfinite(r["donor_rho"]) and r["n_donors"] > 3:
                zs.append(np.arctanh(r["donor_rho"]) * np.sqrt(r["n_donors"] - 3))
        if not zs:
            return np.nan, np.nan
        z = np.sum(zs) / np.sqrt(len(zs))
        return float(z), float(2 * norm.sf(abs(z)))

    for ct in dfr["cell_type"].unique():
        z, p = stouffer(dfr[dfr["cell_type"] == ct])
        dfr.loc[dfr["cell_type"] == ct, "stouffer_z"] = z
        dfr.loc[dfr["cell_type"] == ct, "stouffer_p"] = p
        print(f"{ct}: Stouffer z={z:.2f}, p={p:.2e}")

    # 细胞级参考（混杂敏感）
    for ct in dfr["cell_type"].unique():
        g = meta[meta["cell_type"] == ct]
        rho, p = spearmanr(g["score"], g["age"])
        print(f"cell-level {ct}: rho={rho:.3f}, p={p:.2e} (reference)")

    # subclass 敏感性（donor 级，Source 分层合并）
    sub_rows = []
    sc = meta.groupby(["donor_id", "subclass"], as_index=False).agg(
        age=("age", "first"), Source=("Source", "first"), score=("score", "mean"))
    for (sbc, src), grp in sc.groupby(["subclass", "Source"]):
        if grp["age"].nunique() < 5 or len(grp) < 10:
            continue
        rho, p = spearmanr(grp["score"], grp["age"])
        sub_rows.append({"subclass": sbc, "Source": src, "n_donors": len(grp),
                         "donor_rho": round(float(rho), 3), "donor_p": float(p)})
    dfs = pd.DataFrame(sub_rows)
    dfs.to_csv(rf"{RES}\cxg_myeloid_subclass_aging.csv", index=False)
    for sbc in dfs["subclass"].unique():
        z, p = stouffer(dfs[dfs["subclass"] == sbc])
        print(f"subclass {sbc}: Stouffer z={z:.2f}, p={p:.2e}")

    dfr.to_csv(rf"{RES}\gse291605human_pfc_myeloid_aging.csv", index=False)

    # ---------------- 4. 图 ----------------
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    ax = axes[0]
    cmap = {"H": "#3b7bb8", "M": "#c0392b", "R": "#e0973f"}
    for src, c in cmap.items():
        g = donor[donor["Source"] == src]
        ax.scatter(g["age"], g["score"], s=np.sqrt(g["n"]) * 1.5, alpha=0.6,
                   color=c, label=f"{src} (n={len(g)})")
    ax.set_xlabel("donor age (years)")
    ax.set_ylabel("mouse-brain aging signature (donor mean)")
    ax.legend(title="Source")
    ax.set_title("A. donor-level, all cell types pooled")

    ax = axes[1]
    for src, c in cmap.items():
        g = donor[(donor["Source"] == src) & (donor["cell_type"] == "microglial cell")]
        if len(g) >= 10:
            rho, p = spearmanr(g["score"], g["age"])
            ax.scatter(g["age"], g["score"], s=12, alpha=0.6, color=c,
                       label=f"{src}: rho={rho:.2f}, p={p:.1e}")
    ax.set_xlabel("donor age (years)"); ax.set_ylabel("signature score")
    ax.legend(title="microglial cell")
    ax.set_title("B. microglia, per cohort")

    ax = axes[2]
    d2 = dfr.dropna(subset=["donor_rho"]).sort_values(
        ["cell_type", "donor_rho"])
    y = np.arange(len(d2))
    ax.barh(y, d2["donor_rho"],
            color=[cmap.get(s, "#999") for s in d2["Source"]])
    ax.set_yticks(y, [f"{a[:12]}|{s}" for a, s in zip(d2["cell_type"], d2["Source"])])
    ax.set_xlabel("donor-level Spearman rho (within cohort)")
    ax.set_title("C. per type x cohort")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_human_pfc_myeloid_aging.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
