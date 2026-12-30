"""增量 C：跨物种（小鼠→人）A 轴签名外测（54 脚本）。

预注册：results/preregistered_human_crosstissue.md（2026-12-03 冻结，
触碰结局数据前已冻结）。方法/口径/终点均以预注册为准。

数据（cellxgene 直链，h5ad，obs 含标准化 development_stage）：
  1) cxg_kidney_harmonized.h5ad      194,504 cells, 62 donors, 29-76y（肾）
  2) cxg_living_donor_kidney.h5ad     27,675 cells, 19 donors, 33-65y（健康活体肾）
  3) cxg_retina_all.h5ad             265,767 cells, 20 donors, 42-89y（视网膜）

流程：
  1) MGI HMD_HumanMouse.rpt（orthologtype=M 人工审校）mouse→human 映射；
  2) a_axis_signature_v3 top200 up/dn 映射到人类基因（记录命中数）；
  3) 各数据集：log1p CPM → score_genes（gene_pool=全部命中 ortholog，
     ctrl_size 50 / n_bins 25）→ sig_score = up - dn；
  4) 主要终点：per-donor 细胞均值 Spearman vs 年龄（供者 >=200 cells）；
  5) 次要终点：细胞类型 >=150 cells Spearman + 加权 rho（11 脚本口径）。

输出: results/human_validation_v1.csv, figures/fig_human_validation_v1.png
"""
from __future__ import annotations

import gc
import os
import re
import sys

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

DIR = r"D:\code\bioinformatics\repro"
SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
HMD = rf"{DIR}\data\raw\human\biomart_human_mouse_orthologs.tsv"
OUT = rf"{DIR}\results\human_validation_v1.csv"
FIG = rf"{DIR}\figures\fig_human_validation_v1.png"
N_TOP = 200          # up/dn 各取前 200（11/39 脚本口径）
MIN_DONOR_CELLS = 200
MIN_CT_CELLS = 150
AGE_RE = re.compile(r"(\d+)-year-old")

DATASETS = {
    "kidney_harmonized": rf"{DIR}\data\raw\human\cxg_kidney_harmonized.h5ad",
    "kidney_livingdonor": rf"{DIR}\data\raw\human\cxg_living_donor_kidney.h5ad",
    "retina": rf"{DIR}\data\raw\human\cxg_retina_all.h5ad",
}

# 宽类映射：人类官方 cell_type -> 宽类（子串规则，覆盖两肾+视网膜）
def ct_broad(t: str) -> str:
    s = t.lower()
    if any(k in s for k in ("endothelial", "vasa recta", "capillary",
                            "blood vessel", "endocardial")):
        return "endothelial"
    if any(k in s for k in ("fibroblast", "mural", "smooth muscle",
                            "mesangial", "stromal", "pericyte")):
        return "fibroblast_stromal"
    if any(k in s for k in ("t cell", "b cell", "lymphocyte", "nk cell",
                            "myeloid", "monocyte", "dendritic", "macrophage",
                            "phagocyte", "leukocyte", "mast cell",
                            "plasma cell", "neutrophil")):
        return "immune"
    if any(k in s for k in ("neuron", "neuronal", "amacrine", "bipolar",
                            "ganglion", "horizontal", "muller", "glia",
                            "retinal pigment epithelial", "photoreceptor",
                            "rod ", "cone ")):
        return "neuronal_neuroecto"
    if any(k in s for k in ("epithelial", "podocyte", "principal",
                            "intercalated", "parietal", "nephron")):
        return "epithelial"
    return "other"


def parse_hmd() -> dict[str, list[str]]:
    """Ensembl BioMart one2one -> mouse symbol -> [human symbols]。

    预注册修订（2026-12-03）：MGI HMD 已下架，改用 BioMart
    ortholog_one2one（jun2026 归档）。"""
    df = pd.read_csv(HMD, sep="\t", header=None,
                     names=["human", "mouse", "otype"])
    df = df[df["otype"] == "ortholog_one2one"]
    df = df[(df["human"].notna()) & (df["mouse"].notna())]
    m: dict[str, set[str]] = {}
    for ms, hs in zip(df["mouse"], df["human"]):
        m.setdefault(str(ms), set()).add(str(hs))
    print(f"BioMart one2one: {len(m)} 个 mouse 基因")
    return {k: sorted(v) for k, v in m.items()}


def map_signature(mouse_sig: pd.Series,
                  ortho: dict[str, list[str]]) -> tuple[list[str], int]:
    """mouse top 签名 -> human 基因集合（未映射者剔除并计数）。"""
    out, miss = [], 0
    for g in mouse_sig.index:
        hs = ortho.get(g)
        if not hs:
            miss += 1
            continue
        out.extend(hs)
    return sorted(set(out)), miss


def lognorm_inplace(a: ad.AnnData) -> None:
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    a.X = X


def score_genes_lowmem(a: ad.AnnData, gene_list: list[str],
                       gene_pool: list[str], *, ctrl_size: int = 50,
                       n_bins: int = 25, score_name: str) -> None:
    """sc.tl.score_genes 的低内存等价实现（预注册 2026-12-04 修订）。

    等价性依据：
      - 列均值逐列独立：全矩阵 X.mean(axis=0) 后按 pool 列索引取值，
        与 scanpy 对 pool 子集求均值逐位一致（前提：数据无 NaN，先验证）；
      - 分箱 rank(method="min")//n_items 与逐 bin sample(ctrl_size)
        复刻 _score_genes_bins 原逻辑，np.random.seed(0) 起始 RNG 序列一致；
      - score = mean(gene_list) - mean(control) 仅涉及小基因集合，
        scipy 列子集内存安全。
    scanpy 原函数在 _sparse_nanmean 中对 pool 子集做两次全量拷贝，
    2.7 亿非零元下超 8GB 内存。
    """
    np.random.seed(0)                      # 同 scanpy：每次调用重置种子
    var_names = pd.Index(a.var_names)
    glist = pd.Index(gene_list).intersection(var_names)
    gpool = pd.Index(gene_pool).intersection(var_names)
    X = a.X
    if np.isnan(X.data).any():             # _sparse_nanmean 等价性前提
        raise ValueError("X 含 NaN，低内存等价实现不适用")
    # 注意：X.mean(axis=0) 内部先标量乘整个 data（1.15GB 拷贝），
    # sum(axis=0) 走 csr@ones 向量路径，零大拷贝
    col_sums = np.asarray(X.sum(axis=0)).ravel()
    col_means = col_sums / X.shape[0]
    obs_avg = pd.Series(col_means[var_names.get_indexer(gpool)], index=gpool)
    obs_avg = obs_avg[np.isfinite(obs_avg)]
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    control = pd.Index([], dtype="string")
    for cut in np.unique(obs_cut.loc[glist]):
        r = obs_cut[obs_cut == cut].index
        if ctrl_size < len(r):
            r = r.to_series().sample(ctrl_size).index
        control = control.union(r.difference(glist))
    # per-cell 均值用 matvec（csr @ 0/1 权重向量）：遍历 nnz 但零大拷贝，
    # 与列子集 mean(axis=1) 逐位一致（fancy 切片在 2.7 亿 nnz 下会 OOM）
    def cell_mean(idx_genes: pd.Index) -> np.ndarray:
        w = np.zeros(X.shape[1], dtype=np.float64)
        w[var_names.get_indexer(idx_genes)] = 1.0
        return np.asarray(X.dot(w)).ravel() / len(idx_genes)

    m_list = cell_mean(glist)
    m_ctrl = cell_mean(control)
    a.obs[score_name] = m_list - m_ctrl
    print(f"score_genes_lowmem[{score_name}]: {len(glist)} genes, "
          f"{len(control)} control genes")


def read_cxg(path: str) -> ad.AnnData:
    """分块读取 X + 小表 obs/var（跳过 raw/uns/obsm）。

    双重内存问题：read_h5ad 会把 /raw/X（另一份等规模矩阵）整个读入；
    且磁盘 indices 为 int64，整块读需 2.3GB 峰值。此处用 backed 模式
    按行块（2 万细胞）读取，逐块降 int32 组装 CSR，峰值 <3GB。"""
    import h5py  # noqa: F401  (backed 模式内部使用)
    b = ad.read_h5ad(path, backed="r")
    Xb = b.X
    n, g = Xb.shape
    with h5py.File(path, "r") as f:
        nnz = int(f["X/indices"].shape[0])
    data = np.empty(nnz, dtype=np.float32)
    indices = np.empty(nnz, dtype=np.int32)
    indptr = np.empty(n + 1, dtype=np.int64)
    indptr[0] = 0
    pos = 0
    step = 20000
    for start in range(0, n, step):
        stop = min(start + step, n)
        blk = Xb[start:stop]
        k = blk.nnz
        data[pos:pos + k] = blk.data
        indices[pos:pos + k] = blk.indices
        indptr[start + 1:stop + 1] = (np.asarray(blk.indptr[1:], dtype=np.int64)
                                      + pos)
        pos += k
    X = sp.csr_matrix((data, indices, indptr), shape=(n, g))
    obs = b.obs.copy()
    var = b.var.copy()
    b.file.close()
    return ad.AnnData(X=X, obs=obs, var=var)


def main():
    # 可选命令行参数：只跑指定数据集（如 python 54_human_validation.py kidney_harmonized kidney_livingdonor）
    subset = sys.argv[1:] if len(sys.argv) > 1 else list(DATASETS)
    datasets = {k: v for k, v in DATASETS.items() if k in subset}
    ortho = parse_hmd()
    sig = pd.read_csv(SIG, index_col=0)["rho_resid_age"]
    up_m = list(sig.sort_values(ascending=False).head(N_TOP).index)
    dn_m = list(sig.sort_values().head(N_TOP).index)
    up_h, miss_u = map_signature(pd.Series(0, index=up_m), ortho)
    dn_h, miss_d = map_signature(pd.Series(0, index=dn_m), ortho)
    print(f"签名映射: up {len(up_h)}/{len(up_m)} (miss {miss_u}), "
          f"dn {len(dn_h)}/{len(dn_m)} (miss {miss_d})")

    rows = []
    per_frames = []
    for name, path in datasets.items():
        print(f"\n=== {name} ===")
        a = read_cxg(path)
        if "counts" in a.layers:
            a.X = a.layers["counts"]
            del a.layers["counts"]
        # 避免不必要的格式/dtype 拷贝（8GB 内存约束）
        X = a.X
        if not sp.issparse(X):
            X = sp.csr_matrix(X)
        elif X.format != "csr":
            X = X.tocsr()
        if X.dtype != np.float32:
            X = X.astype(np.float32)
        if X.indices.dtype == np.int64:   # int32 索引省 1.1GB（nnz < 2^31）
            X.indices = X.indices.astype(np.int32)
        a.X = X
        a.var_names_make_unique()
        # CXG schema: var 为 ENSEMBL，feature_name 为 symbol
        if "feature_name" in a.var.columns:
            a.var_names = a.var["feature_name"].astype(str).values
            a.var_names_make_unique()
        # X 尺度判定：CXG 产物已是 log1p CPM（max<20），原始 counts 才归一化
        Xd = a.X.data
        if Xd.size and float(Xd.max()) > 20.0:
            lognorm_inplace(a)
            print("X 为 counts → 已 log1p CPM")
        else:
            print("X 已为 log1p CPM，直接使用")

        # 年龄（不做行子集：score_genes 逐细胞独立，年龄缺失细胞在
        # 聚合阶段排除；a[ok].copy() 在 8GB 内存下会 OOM）
        ages = a.obs["development_stage"].astype(str).str.extract(AGE_RE)[0]
        a.obs["age_num"] = pd.to_numeric(ages, errors="coerce")
        n_miss = int(a.obs["age_num"].isna().sum())
        print(f"年龄缺失: {n_miss} / {a.shape[0]}（聚合阶段排除）")

        # 基因命中
        vi = pd.Index(a.var_names)
        up_i = [g for g in up_h if g in vi]
        dn_i = [g for g in dn_h if g in vi]
        pool = [g for g in set(x for v in ortho.values() for x in v) if g in vi]
        print(f"命中: up {len(up_i)}, dn {len(dn_i)}, ortholog pool {len(pool)}")

        # score_genes 低内存等价实现（见函数 docstring 与预注册修订记录；
        # gene_pool = 全部命中 ortholog 作参考宇宙）
        score_genes_lowmem(a, up_i, pool, ctrl_size=50, n_bins=25,
                           score_name="sig_up")
        score_genes_lowmem(a, dn_i, pool, ctrl_size=50, n_bins=25,
                           score_name="sig_down")
        obs = a.obs[["age_num", "cell_type", "sig_up", "sig_down"]].copy()
        if "donor_id" in a.obs.columns:
            obs["donor"] = a.obs["donor_id"].astype(str).values
        else:
            obs["donor"] = a.obs_names.astype(str)
        obs = obs[obs["age_num"].notna()]          # 排除年龄缺失细胞（小表操作）
        obs["ct_broad"] = obs["cell_type"].astype(str).map(ct_broad)
        obs["sig_score"] = obs["sig_up"] - obs["sig_down"]
        obs["dataset"] = name
        del a
        gc.collect()

        # 主要终点：per-donor
        cnt = obs.groupby("donor", observed=True).size()
        good = cnt[cnt >= MIN_DONOR_CELLS].index
        per = (obs[obs["donor"].isin(good)]
               .groupby("donor", observed=True)
               .agg(age=("age_num", "first"), score=("sig_score", "mean"),
                    n=("sig_score", "size")))
        rho, p = spearmanr(per["score"], per["age"])
        rows.append({"dataset": name, "level": "per_donor", "group": "overall",
                     "n": len(per), "rho": round(float(rho), 3),
                     "p": float(p), "weighted_rho": None})
        print(f"per-donor overall: rho={rho:.3f}, p={p:.3g}, n={len(per)}")
        pf = per.reset_index()
        pf["dataset"] = name
        per_frames.append(pf[["dataset", "donor", "age", "score", "n"]])

        # 次要终点：细胞类型（probe 定稿 CT_MAP 后启用；空则用官方 cell_type 全类）
        ct_key = "ct_broad" if "ct_broad" in obs else "cell_type"
        zs = []
        for ct, grp in obs.groupby(ct_key, observed=True):
            if len(grp) < MIN_CT_CELLS or grp["age_num"].nunique() < 3:
                continue
            rho2, p2 = spearmanr(grp["sig_score"], grp["age_num"])
            zs.append((ct, len(grp), rho2, p2))
            rows.append({"dataset": name, "level": "cell_type", "group": ct,
                         "n": len(grp), "rho": round(float(rho2), 3),
                         "p": float(p2), "weighted_rho": None})
        if zs:
            w = np.array([z[1] for z in zs])
            r = np.array([z[2] for z in zs])
            rows.append({"dataset": name, "level": "cell_type",
                         "group": "_weighted", "n": int(w.sum()), "rho": None,
                         "p": None,
                         "weighted_rho": round(float((r * w).sum() / w.sum()), 3)})

    df = pd.DataFrame(rows)
    # 分段运行时合并旧结果（按 dataset 替换）
    if subset != list(DATASETS) and os.path.exists(OUT):
        old = pd.read_csv(OUT)
        old = old[~old["dataset"].isin(subset)]
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(OUT, index=False)
    print("\n" + df.to_string())

    # 图：per-donor sig_score vs 年龄（各数据集散点）
    per_all = pd.concat(per_frames, ignore_index=True)
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, len(datasets), figsize=(11, 3.4))
    for ax, name in zip(axes, datasets):
        sub = per_all[per_all["dataset"] == name]
        ax.scatter(sub["age"], sub["score"], s=18, alpha=0.7)
        lr = np.polyfit(sub["age"], sub["score"], 1)
        xs = np.array([sub["age"].min(), sub["age"].max()])
        ax.plot(xs, np.polyval(lr, xs), "r--", lw=1)
        ax.set_title(f"{name} (n={len(sub)} donors)")
        ax.set_xlabel("donor age (years)")
    axes[0].set_ylabel("A-axis signature score")
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    print(f"已存 {OUT} / {FIG}")


if __name__ == "__main__":
    main()
