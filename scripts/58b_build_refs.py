"""task34-② 预备：TMS FACS 逐组织参考谱构建（58b）。

参考源改为 FACS（Smart-seq2 官方注释对象；与 bulk RNA-seq 同为
全转录本覆盖平台；文件体积在当前限速网络下可行）：
  - Liver / Lung / Limb_Muscle：S3 下载的 facs-processed-official
    h5ad（下载脚本见 dl_ncbi_parallel.py 调用记录）
  - Brain（cortex 参考）：本地 Brain_NonMyeloid + Brain_Myeloid
    两文件合并（同 FACS 系列），subtissue 过滤皮层

每组织构建：
  - S_young (genes × K)：young adult（3m；若存在加 6m）每类型线性
    CPM 均值（类型 n≥500），检出率≥5% 过滤
  - S_all：全年龄同口径（参考谱年龄敏感性对照）
  - A_mean：每类型 A 轴签名分均值（CP10k log1p + score_genes up−dn）
输出 results/bulk_ref_profiles_<tissue>.npz + meta json。
"""
from __future__ import annotations

import gc
import json
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

DIR = r"D:\code\bioinformatics\repro"
TMS = rf"{DIR}\data\raw\TMS"
RES = rf"{DIR}\results"
A_SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
N_TOP = 500
DET_MIN = 0.05
MIN_CELLS = 500
YOUNG_AGES = (3.0, 6.0)
QC_MIN_GENES, QC_MAX_GENES = 200, 6000
# Brain 皮层 FACS 参考细胞少（神经元捕获失败），放宽保留阈值；
# 结果仍只作探索性（见预注册修订记录）
MIN_CELLS_BY_T = {"Brain": 150}

FACS_NAME = "tabula-muris-senis-facs-processed-official-annotations-{t}.h5ad"
DROPLET_NAME = ("tabula-muris-senis-droplet-processed-official-"
                "annotations-{t}.h5ad")
BRAIN_PARTS = ["Brain_NonMyeloid.h5ad", "Brain_Myeloid.h5ad"]


def facs_file(t: str) -> str:
    return rf"{TMS}\{FACS_NAME.format(t=t)}"


def ref_file(t: str) -> str:
    """Liver/Lung/Limb_Muscle 用 droplet（组成无分选偏倚，bulk 反卷积
    必须）；Brain 仅 FACS 存在（探索性）。"""
    if t == "Brain":
        return None
    return rf"{TMS}\{DROPLET_NAME.format(t=t)}"


def load_counts(a: ad.AnnData):
    """优先 raw.X（counts）；否则 X 若为 log 域则 expm1 还原。"""
    if a.raw is not None:
        return sparse.csr_matrix(a.raw.X), list(a.raw.var_names)
    X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
    if float(X.max()) > 30:
        return X, list(a.var_names)
    return sparse.csr_matrix(X).expm1(), list(a.var_names)


def load_tissue(t: str):
    if t == "Brain":
        parts = []
        common_genes = None
        for p in BRAIN_PARTS:
            a = ad.read_h5ad(rf"{TMS}\{p}")
            X, genes = load_counts(a)
            obs = a.obs.copy()
            st = obs["subtissue"].astype(str)
            print(f"  [{p}] {X.shape} ages={sorted(set(obs['age']))} "
                  f"subtissue={sorted(set(st))[:8]}")
            if st.nunique() > 1 and st.str.lower().str.contains("cortex").any():
                keep = st.str.lower().str.contains("cortex").to_numpy()
                X, obs = X[keep], obs.iloc[keep]
                print(f"  [cortex filter] keep {keep.sum()}/{len(keep)}")
            parts.append((X, obs, genes))
            del a
            gc.collect()
        common = sorted(set(parts[0][2]) & set(parts[1][2]))
        gi0 = {g: i for i, g in enumerate(parts[0][2])}
        gi1 = {g: i for i, g in enumerate(parts[1][2])}
        X = sparse.vstack([parts[0][0][:, [gi0[g] for g in common]],
                           parts[1][0][:, [gi1[g] for g in common]]]).tocsr()
        obs = pd.concat([parts[0][1], parts[1][1]], axis=0)
        return X, obs, common
    a = ad.read_h5ad(ref_file(t))
    X, genes = load_counts(a)
    obs = a.obs.copy()
    del a
    gc.collect()
    return X, obs, genes


def cp10k(X: sparse.csr_matrix) -> sparse.csr_matrix:
    s = np.asarray(X.sum(axis=1)).ravel()
    s[s == 0] = 1.0
    return sparse.diags(1e4 / s) @ X


def process(t: str):
    print(f"===== {t} =====")
    X, obs, genes = load_tissue(t)
    print(f"[{t}] merged: {X.shape}")

    age = obs["age"].astype(str).str.rstrip("m").astype(float).to_numpy()
    ct = obs["cell_ontology_class"].astype(str).to_numpy()
    ng = (obs["n_genes"].to_numpy() if "n_genes" in obs.columns
          else np.asarray((X > 0).sum(axis=1)).ravel())
    # droplet 3m 批次 obs.n_genes 全 NaN（n_counts 正常）→ 从 X 重算
    if np.isnan(np.asarray(ng, dtype=float)).any():
        ng = ng.astype(float)
        ng[np.isnan(ng)] = np.asarray((X[np.isnan(ng)] > 0).sum(axis=1)).ravel()
        print(f"[{t}] n_genes NaN {np.isnan(obs['n_genes'].to_numpy()).sum()} 个已从 X 重算")
    qc = (ng >= QC_MIN_GENES) & (ng <= QC_MAX_GENES)
    X, age, ct = X[qc], age[qc], ct[qc]
    print(f"[{t}] QC keep {qc.sum()}/{len(qc)}; ages "
          f"{dict(pd.Series(age.astype(int)).value_counts().sort_index())}")

    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    gkeep = det >= DET_MIN
    X = X[:, gkeep]
    genes = [g for g, k in zip(genes, gkeep) if k]
    print(f"[{t}] genes det>=5%: {len(genes)}")

    Xc = cp10k(X).tocsr().astype(np.float64)
    Xlog = Xc.copy()
    Xlog.data = np.log1p(Xlog.data)
    sig = pd.read_csv(A_SIG, index_col=0).iloc[:, 0]
    up = [g for g in sig.sort_values(ascending=False).head(N_TOP).index
          if g in set(genes)]
    dn = [g for g in sig.sort_values().head(N_TOP).index if g in set(genes)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.settings.verbosity = 0
        tmp = ad.AnnData(
            Xlog.astype(np.float32),
            obs=pd.DataFrame(index=[f"c{i}" for i in range(Xlog.shape[0])]),
            var=pd.DataFrame(index=genes))
        sc.tl.score_genes(tmp, up, score_name="A_up")
        sc.tl.score_genes(tmp, dn, score_name="A_dn")
        A_cell = (tmp.obs["A_up"].to_numpy() - tmp.obs["A_dn"].to_numpy())
    print(f"[{t}] A 基因命中 up {len(up)} dn {len(dn)}")
    del tmp, Xlog
    gc.collect()

    out = {}
    n_young = 0
    min_cells = MIN_CELLS_BY_T.get(t, MIN_CELLS)
    # 锚点定义（预注册修订3）：droplet liver/lung/muscle 无 3m/6m，
    # young 锚 = 1m（TMS droplet 最年轻采样）；18m 锚 = 最年轻成年
    # 采样；all = 全年龄上限对照。Brain（FACS，3m 存在）young = 3m/6m。
    young_ages = YOUNG_AGES if t == "Brain" else (1.0, 3.0)
    adult_ages = (18.0,)
    young_mask = np.isin(age, young_ages)
    adult_mask = np.isin(age, adult_ages)
    # 预注册修订规则：若 young K<5，放宽 MIN_CELLS 至 300 并披露
    young_n = [(ct[young_mask] == k).sum()
               for k in sorted(set(ct[young_mask]))]
    if sum(1 for n in young_n if n >= min_cells) < 5 and \
            sum(1 for n in young_n if n >= 300) >= 5:
        min_cells = 300
        print(f"[{t}] young K<5 不足，放宽 MIN_CELLS=300（预注册修订规则）")
    for tag, mask in [("young", young_mask), ("18m", adult_mask),
                      ("all", np.ones(len(age), dtype=bool))]:
        types = [k for k in sorted(set(ct[mask]))
                 if (ct[mask] == k).sum() >= min_cells]
        S = np.zeros((len(genes), len(types)))
        A_mean = np.zeros(len(types))
        for j, k in enumerate(types):
            m = mask & (ct == k)
            S[:, j] = np.asarray(Xc[m].mean(axis=0)).ravel()
            A_mean[j] = A_cell[m].mean()
        S = S / np.clip(S.sum(axis=0, keepdims=True), 1e-12, None)
        out[tag] = {"S": S, "types": types, "A_mean": A_mean}
        if tag == "young":
            n_young = int(mask.sum())
        print(f"[{t}] {tag}: K={len(types)} n_cells={int(mask.sum())}")

    np.savez_compressed(rf"{RES}\bulk_ref_profiles_{t}.npz",
                        S_young=out["young"]["S"], S_18m=out["18m"]["S"],
                        S_all=out["all"]["S"],
                        types_y=np.array(out["young"]["types"], dtype=object),
                        types_18=np.array(out["18m"]["types"], dtype=object),
                        types_a=np.array(out["all"]["types"], dtype=object),
                        A_mean_young=out["young"]["A_mean"],
                        A_mean_18m=out["18m"]["A_mean"],
                        A_mean_all=out["all"]["A_mean"],
                        genes=np.array(genes, dtype=object))
    with open(rf"{RES}\bulk_ref_profiles_meta_{t}.json", "w") as fh:
        json.dump({"n_cells_qc": int(qc.sum()), "n_genes": len(genes),
                   "K_young": len(out["young"]["types"]),
                   "K_18m": len(out["18m"]["types"]),
                   "K_all": len(out["all"]["types"]),
                   "n_young": n_young,
                   "young_anchor_ages": list(young_ages),
                   "platform": "droplet" if t != "Brain" else "facs",
                   "ages": sorted(set(age.astype(int).tolist()))}, fh, indent=1)
    del X, Xc
    gc.collect()


def main():
    import os
    for t in ["Brain", "Liver", "Lung", "Limb_Muscle"]:
        if t != "Brain" and not os.path.exists(facs_file(t)):
            print(f"===== {t} 缺数据文件，跳过 =====")
            continue
        process(t)


if __name__ == "__main__":
    main()
