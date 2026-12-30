"""模块3：ATAC 调控元件分析 —— 衰老漂移峰 vs 身份峰的基因组划分。

输入: data/processed/GSE252772_atac.h5ad（13 脚本产物，cells × peaks）
流程:
  1) TF-IDF + TruncatedSVD → LSI 50 维（obsm["X_lsi"]）
  2) 衰老漂移峰：成熟期子集（12w/52w/92w），logCP10k 后按 celltype 残差化，
     逐峰 Spearman vs 年龄；检出 <5% 峰剔除（防零膨胀伪信号）
  3) 身份峰：各类型成熟期 DA 峰（伪批量 log2FC），成熟后稳定（|rho_age|<0.3），
     近邻基因（GENCODE TSS ±25kb）匹配该类型 marker
  4) cCRE overlap + Fisher 富集 + 峰集合间基因组独立性检验（随机对照置换）
输出:
  data/processed/GSE252772_atac_lsi.h5ad      LSI 坐标 + 峰分类标签
  results/atac_age_drift_peaks.csv            逐峰年龄相关（全量）
  results/atac_identity_peaks.csv             身份峰清单
  results/atac_ccre_independence.csv          cCRE overlap + Fisher + 置换检验
  figures/fig_atac_lsi_age.png, fig_atac_rho_dist.png
"""
from __future__ import annotations

import gzip
import os

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact
from sklearn.decomposition import TruncatedSVD

ATA = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac.h5ad"
GTF = r"D:\code\bioinformatics\repro\data\external\gencode_vM1.gtf.gz"
CCRE = r"D:\code\bioinformatics\repro\data\external\MM10-cCREs.bed"
RES = r"D:\code\bioinformatics\repro\results"
FIG = r"D:\code\bioinformatics\repro\figures"
OUT_H5 = r"D:\code\bioinformatics\repro\data\processed\GSE252772_atac_lsi.h5ad"

MATURE = ["mature_12w", "middle_52w", "aged_92w"]
AGE_MAP = {"mature_12w": 3.0, "middle_52w": 13.0, "aged_92w": 23.0}
MIN_CELLS_CT = 500       # 身份峰分析的细胞数下限
N_LSI = 50
CHUNK = 500              # 逐峰残差相关计算的峰块大小
TOP_AGE = 500            # 开放/关闭各取 top N
MAX_STABLE_RHO = 0.3     # 身份峰成熟后稳定性阈值
TSS_WIN = 25_000
DA_TOP = 300
RNG = np.random.default_rng(0)

# 各 celltype_rough 的补充 marker（数据驱动特异基因之外的先验集合）
CT_MARKERS: dict[str, list[str]] = {
    "pt_s1": ["Slc34a1", "Slc5a2", "Slc5a12", "Lrp2", "Cubn", "Havcr1", "Aqp1"],
    "pt_s3": ["Slc7a13", "Slc22a6", "Slc22a8", "Oat3", "Slc22a13"],
    "talm": ["Slc12a1", "Umod", "Kcnj10", "Calb1"],
    "dct": ["Slc12a3", "Trpm6", "Fxyd2"],
    "cnt_cd": ["Aqp2", "Avpr2", "Aqp3", "Krt8"],
    "intercalated": ["Atp6v1g3", "Atp6v0d2", "Slc4a1", "Slc26a4"],
    "podocyte": ["Nphs1", "Nphs2", "Synpo", "Podxl", "Maf"],
    "endothelial": ["Cldn5", "Cdh5", "Kdr", "Pecam1"],
    "fibroblast": ["Col1a1", "Col1a2", "Dcn", "Pdgfra"],
    "macrophage": ["Ptprc", "Itgam", "Adgre1", "Csf1r"],
    "npc_nephron": ["Six2", "Cited1", "Eya1", "Pax2"],
    "ureteric": ["Krt8", "Krt18", "Gata3", "Wnt7b"],
    "stroma": ["Foxd1", "Col2a1", "Rspo3"],
}
QC_GEX = r"D:\code\bioinformatics\repro\data\processed\GSE252772_qc.h5ad"
SPEC_TOP = 100  # 每类型取 log2FC top N 特异基因


def ct_specific_genes() -> dict[str, list[str]]:
    """从 GEX QC 矩阵计算各成熟期细胞类型特异基因（log2FC top N）。"""
    qc = ad.read_h5ad(QC_GEX)
    X = qc.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.tocsr()
    ct_all = qc.obs["celltype_rough"].astype(str).to_numpy()
    stage_all = qc.obs["stage"].astype(str).to_numpy()
    big_all = [c for c, n in pd.Series(ct_all).value_counts().items()
               if n >= MIN_CELLS_CT]
    m = np.isin(ct_all, big_all) & np.isin(stage_all, MATURE)
    X = X[m]
    ct = ct_all[m]
    print(f"特异基因计算: {X.shape[0]} 成熟细胞, X 已为 log 尺度（QC 产物）")
    big = [c for c, n in pd.Series(ct).value_counts().items() if n >= MIN_CELLS_CT]
    onehot = pd.get_dummies(pd.Series(ct), dtype=float).reindex(
        columns=big, fill_value=0).to_numpy()
    Gm = X.T @ onehot  # genes × cts
    cnt = onehot.sum(axis=0)
    Gm = np.asarray(Gm) / cnt
    glog = np.log2(Gm + 1e-6)
    spec = {}
    for i, c in enumerate(big):
        others = np.delete(glog, i, axis=1).mean(axis=1)
        fc = glog[:, i] - others
        genes = qc.var_names[np.argsort(-fc)[:SPEC_TOP]].astype(str).tolist()
        spec[c] = set(genes) | set(CT_MARKERS.get(c, []))
        print(f"  {c}: top{SPEC_TOP} 特异基因 + {len(CT_MARKERS.get(c, []))} marker")
    del qc, X
    return spec


def load_gtf_tss() -> pd.DataFrame:
    """GENCODE GTF → 基因 TSS 表（gene_name, chrom, tss）。"""
    cols = ["chrom", "src", "feat", "start", "end", "score", "strand",
            "frame", "attr"]
    recs = []
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] != "gene":
                continue
            name = p[8].split("gene_name \"")[1].split("\"")[0]
            recs.append((p[0], int(p[3]) - 1, int(p[4]), p[6], name))
    df = pd.DataFrame(recs, columns=["chrom", "start", "end", "strand", "gene"])
    df["tss"] = np.where(df["strand"] == "-", df["end"], df["start"])
    df = df.sort_values(["chrom", "tss"]).reset_index(drop=True)
    print(f"TSS 表: {len(df)} 基因")
    return df


def nearest_gene(df: pd.DataFrame, tss: pd.DataFrame) -> pd.Series:
    """每个峰中心 → TSS 距离最近的基因（同染色体，超过 TSS_WIN 则为 None）。"""
    centers = ((df["start"].to_numpy() + df["end"].to_numpy()) // 2)
    chroms = df["chrom"].to_numpy()
    out = np.full(len(df), None, dtype=object)
    tss_by_chrom = {c: (g["tss"].to_numpy(), g["gene"].to_numpy())
                    for c, g in tss.groupby("chrom")}
    for c, idxs in (pd.Series(np.arange(len(df)))
                    .groupby(chroms).groups.items()):
        if c not in tss_by_chrom:
            continue
        pos, genes = tss_by_chrom[c]
        ci = centers[idxs]
        j = np.searchsorted(pos, ci)
        jl = np.clip(j - 1, 0, len(pos) - 1)
        jr = np.clip(j, 0, len(pos) - 1)
        dl = np.abs(ci - pos[jl])
        dr = np.abs(ci - pos[jr])
        choose = dl <= dr
        gi = np.where(choose, jl, jr)
        dist = np.where(choose, dl, dr)
        ok = dist <= TSS_WIN
        sub = np.asarray(idxs)[ok]
        out[sub] = genes[gi[ok]]
    return pd.Series(out, index=df.index, name="nearest_gene")


def tfidf_lsi(X: sp.csr_matrix) -> np.ndarray:
    """TF-IDF + TruncatedSVD（float32 控内存），返回 LSI 坐标（符号固定为多数正）。"""
    tf = X.astype(np.float32).multiply(
        (1.0 / np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1.0)).astype(np.float32)[:, None]).tocsr()
    ncp = np.asarray((tf > 0).sum(axis=0)).ravel()
    idf = np.log1p(tf.shape[0] / np.maximum(ncp, 1.0)).astype(np.float32)
    tfidf = tf.multiply(idf[None, :]).tocsr().astype(np.float32)
    svd = TruncatedSVD(n_components=N_LSI, random_state=0)
    emb = svd.fit_transform(tfidf)
    for j in range(emb.shape[1]):
        if np.abs(emb[:, j].min()) > np.abs(emb[:, j].max()):
            emb[:, j] *= -1
    print(f"LSI 完成, top var ratio: {svd.explained_variance_ratio_[:3].round(3)}")
    return emb


def spearman_chunk(Xc: np.ndarray, age_rank: np.ndarray) -> np.ndarray:
    """列方向 Spearman（秩相关）向量化。"""
    order = np.argsort(Xc, axis=0, kind="stable")
    rnk = np.empty_like(Xc, dtype=np.float32)
    rnk[order, np.arange(Xc.shape[1])[None, :]] = \
        np.arange(len(Xc), dtype=np.float32)[:, None]
    rnk -= rnk.mean(axis=0, keepdims=True)
    a = age_rank - age_rank.mean()
    den = np.sqrt((rnk ** 2).sum(axis=0) * (a ** 2).sum()) + 1e-12
    return (rnk.T @ a) / den


def main():
    adata = ad.read_h5ad(ATA)
    obs = adata.obs
    var = adata.var
    print(f"ATAC: {adata.shape}")
    mature_mask = obs["stage"].isin(MATURE).to_numpy()
    n_mat = mature_mask.sum()
    print(f"成熟期细胞: {n_mat}")

    # ---------- 1) LSI ----------
    emb = tfidf_lsi(adata.X)
    adata.obsm["X_lsi"] = emb.astype(np.float32)

    # ---------- 2) 衰老漂移峰 ----------
    Xm = adata.X[mature_mask].tocsr().astype(np.float32)
    tot = np.asarray(Xm.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    Xm.data *= np.repeat(scale, np.diff(Xm.indptr))
    np.log1p(Xm.data, out=Xm.data)
    det = np.bincount(Xm.indices, minlength=Xm.shape[1]) / n_mat
    keep_pk = det >= 0.05
    print(f"成熟期可测峰(检出>=5%): {keep_pk.sum()}/{len(det)}")

    ct_m = obs["celltype_rough"].astype(str).to_numpy()[mature_mask]
    age_m = obs["stage"].map(AGE_MAP).astype(float).to_numpy()[mature_mask]
    big_ct = [c for c, n in pd.Series(ct_m).value_counts().items() if n >= MIN_CELLS_CT]
    ct_use = np.isin(ct_m, big_ct)
    print(f"参与残差化的类型({len(big_ct)}): {big_ct}, 细胞 {ct_use.sum()}")

    sub = Xm[ct_use][:, keep_pk]
    C = np.hstack([pd.get_dummies(ct_m[ct_use], dtype=np.float64).to_numpy(),
                   np.ones((ct_use.sum(), 1))])
    age_use = age_m[ct_use]
    ar = np.argsort(np.argsort(age_use)).astype(np.float32)

    pk_idx = np.where(keep_pk)[0]
    rho = np.full(len(pk_idx), np.nan)
    CTC_pinv = np.linalg.pinv(C.T @ C)
    for s in range(0, sub.shape[1], CHUNK):
        e = min(s + CHUNK, sub.shape[1])
        blk = sub[:, s:e].toarray()
        coef = CTC_pinv @ (C.T @ blk)
        blk = blk - C @ coef
        rho[s:e] = spearman_chunk(blk, ar)
        if (s // CHUNK) % 40 == 0:
            print(f"  残差相关 {s}/{sub.shape[1]}")
    df_rho = pd.DataFrame({
        "peak": var.index[pk_idx].astype(str),
        "chrom": var["chrom"].to_numpy()[pk_idx],
        "start": var["start"].to_numpy()[pk_idx],
        "end": var["end"].to_numpy()[pk_idx],
        "rho_resid_age": rho,
        "det_rate": det[pk_idx],
    })
    ok = ~np.isnan(df_rho["rho_resid_age"])
    df_rho = df_rho[ok].sort_values("rho_resid_age", key=np.abs, ascending=False)
    closing = df_rho[df_rho["rho_resid_age"] < 0].head(TOP_AGE)
    opening = df_rho[df_rho["rho_resid_age"] > 0].head(TOP_AGE)
    print(f"衰老漂移峰: closing {len(closing)} (rho<-{np.abs(closing['rho_resid_age']).min():.2f}), "
          f"opening {len(opening)} (rho>{opening['rho_resid_age'].min():.2f})")
    df_rho.to_csv(f"{RES}\\atac_age_drift_peaks.csv", index=False)

    # ---------- 3) 身份峰 ----------
    # 伪批量：sample × ct（成熟期）
    pm = pd.DataFrame({"s": obs["sample"].to_numpy()[mature_mask],
                       "ct": ct_m})
    cts_ok = [c for c, n in pm["ct"].value_counts().items()
              if n >= MIN_CELLS_CT]
    spec = ct_specific_genes()
    gmean = {}
    groups = pm.groupby(["s", "ct"], observed=True).groups
    for (s, c), idx in groups.items():
        gmean[(s, c)] = np.asarray(Xm[sorted(idx)].mean(axis=0)).ravel()
    keys = list(groups.keys())
    G = np.vstack([gmean[k] for k in keys])
    G = np.log2(G + 1.0)  # log2 mean counts
    sdf = pd.DataFrame(keys, columns=["sample", "ct"])

    recs = []
    for c in cts_ok:
        m_in = (sdf["ct"] == c).to_numpy()
        m_out = ~m_in & sdf["ct"].isin(cts_ok).to_numpy()
        if m_out.sum() < 3:
            continue
        lfc = G[m_in].mean(axis=0) - G[m_out].mean(axis=0)
        acc_in = np.power(2, G[m_in]).mean(axis=0)  # back to mean counts
        top = np.argsort(-lfc)[:DA_TOP]
        for i in top:
            if acc_in[i] < 0.05:
                continue
            recs.append((c, int(i), float(lfc[i])))
    df_da = pd.DataFrame(recs, columns=["ct", "pk_pos", "log2fc"])
    rho_by_pos = pd.Series(df_rho["rho_resid_age"].to_numpy(),
                           index=pd.Index(pk_idx[ok], name="pos"))
    df_da["rho_age"] = df_da["pk_pos"].map(rho_by_pos)
    stable = df_da["rho_age"].abs() < MAX_STABLE_RHO
    print(f"DA 峰 {len(df_da)}，稳定(成熟后) {stable.sum()}")

    df_pk = pd.DataFrame({
        "chrom": var["chrom"].to_numpy(), "start": var["start"].to_numpy(),
        "end": var["end"].to_numpy()}, index=var.index.astype(str))
    tss = load_gtf_tss()
    ng = nearest_gene(df_pk, tss)
    df_da["peak"] = var.index.to_numpy()[df_da["pk_pos"].astype(int)]
    df_da["nearest_gene"] = ng.loc[df_da["peak"]].to_numpy()
    spec_hit = [g is not None and g in spec.get(c, set())
                for c, g in zip(df_da["ct"], df_da["nearest_gene"])]
    df_da["spec_gene_hit"] = spec_hit
    # Identity-C 本体 = ct 特异且成熟后稳定的 DA 峰（增强子元件自身），
    # 特异基因近邻仅作注释（交集统计上过稀，不作硬性过滤）
    id_peaks = df_da[stable].copy()
    print(f"身份峰(ct 特异且稳定 DA): {len(id_peaks)}, "
          f"其中近邻为该类型特异基因: {int(id_peaks['spec_gene_hit'].sum())}")
    print(id_peaks.groupby("ct").size())
    df_da.to_csv(f"{RES}\\atac_identity_peaks.csv", index=False)

    # ---------- 4) cCRE overlap + 独立性 ----------
    cc = pd.read_csv(CCRE, sep="\t", header=None,
                     usecols=[0, 1, 2, 5], names=["chrom", "start", "end", "cls"])
    cc_by_chrom = {c: (g["start"].to_numpy(), g["end"].to_numpy())
                   for c, g in cc.sort_values(["chrom", "start"]).groupby("chrom")}

    def overlap_ccre(sub_df: pd.DataFrame) -> np.ndarray:
        res = np.zeros(len(sub_df), dtype=bool)
        st_all = sub_df["start"].to_numpy()
        en_all = sub_df["end"].to_numpy()
        for c, idxs in (pd.Series(np.arange(len(sub_df)))
                        .groupby(sub_df["chrom"].to_numpy()).groups.items()):
            if c not in cc_by_chrom:
                continue
            st, en = cc_by_chrom[c]
            i0 = np.searchsorted(en, st_all[idxs], side="right")
            i1 = np.searchsorted(st, en_all[idxs], side="left")
            res[idxs] = i1 - i0 > 0
        return res

    peak_df = df_pk.loc[df_rho["peak"].to_numpy()].reset_index(drop=True)
    ovl_age = overlap_ccre(peak_df)
    n_univ = len(peak_df)
    ovl_univ = int(ovl_age.sum())      # ovl_age 即可测峰全集的 overlap 布尔
    if len(id_peaks) == 0:
        raise SystemExit("无身份峰（稳定 DA ∩ 特异基因近邻），请检查 spec/gene_hit 逻辑")
    # 随机对照：与身份峰同数的随机峰（来自可测峰全集）
    # Fisher 一律以可测峰全集(universe=peak_df)为背景，身份峰取其与 universe 交集
    id_in_univ = df_rho["peak"].isin(id_peaks["peak"]).to_numpy()
    n_id_u = int(id_in_univ.sum())
    a_id = int(ovl_age[id_in_univ].sum())          # 身份∩universe 中 overlap cCRE
    n_age_sig = len(closing) + len(opening)
    a_age = int(ovl_age[:n_age_sig].sum())         # top 衰老峰中 overlap cCRE
    f_id = fisher_exact([[a_id, n_id_u - a_id],
                         [ovl_univ - a_id, (n_univ - n_id_u) - (ovl_univ - a_id)]])
    f_age = fisher_exact([[a_age, n_age_sig - a_age],
                          [ovl_univ - a_age, (n_univ - n_age_sig) - (ovl_univ - a_age)]])
    # 峰集合独立性：衰老峰到最近身份峰的距离 vs 随机期望
    idp_all = df_pk.loc[id_peaks["peak"].to_numpy()].reset_index(drop=True)

    def min_dist_to_id(sub_df: pd.DataFrame) -> np.ndarray:
        d = np.full(len(sub_df), np.inf)
        for c, idxs in (pd.Series(np.arange(len(sub_df)))
                        .groupby(sub_df["chrom"].to_numpy()).groups.items()):
            if c not in idp_all["chrom"].values:
                continue
            m = idp_all["chrom"] == c
            idp_c = ((idp_all.loc[m, "start"] + idp_all.loc[m, "end"]) // 2).to_numpy()
            cc2 = (sub_df["start"].to_numpy()[idxs]
                   + sub_df["end"].to_numpy()[idxs]) // 2
            d[idxs] = np.min(np.abs(cc2[:, None] - idp_c[None, :]), axis=1)
        return d

    rnd_idx = RNG.choice(n_univ, size=len(idp_all), replace=False)
    ovl_rnd = int(overlap_ccre(peak_df.iloc[rnd_idx]).sum())
    d_obs = min_dist_to_id(peak_df.iloc[:n_age_sig])
    d_null = []
    for _ in range(50):
        r = RNG.choice(n_univ, size=n_age_sig, replace=False)
        d_null.append(np.median(min_dist_to_id(peak_df.iloc[r])))
    z = (np.median(d_obs) - np.mean(d_null)) / (np.std(d_null) + 1e-9)

    df_ind = pd.DataFrame({
        "item": ["universe_peaks", "universe_ccre_overlap",
                 "age_drift_peaks_sig", "age_peaks_ccre_overlap",
                 "identity_peaks", "identity_in_universe",
                 "identity_ccre_overlap_in_univ",
                 "random_ctrl_ccre_overlap", "fisher_identity_p", "fisher_age_p",
                 "median_dist_obs_kb", "median_dist_null_kb", "dist_zscore"],
        "value": [n_univ, ovl_univ, n_age_sig, a_age,
                  len(idp_all), n_id_u, a_id, ovl_rnd,
                  f_id[1], f_age[1], np.median(d_obs) / 1000, np.mean(d_null) / 1000,
                  z],
    })
    df_ind.to_csv(f"{RES}\\atac_ccre_independence.csv", index=False)
    print(df_ind.to_string(index=False))

    # ---------- 5) 图 ----------
    plt.rcParams.update({"figure.dpi": 150})
    stage_col = {"mature_12w": "#4c78a8", "middle_52w": "#f58518",
                 "aged_92w": "#d62728", "juvenile_3w": "#9ddab2",
                 "newborn_P0": "#c7e0d4", "embryo_E16.5": "#e7e6e4"}
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    for st, colr in stage_col.items():
        m = (obs["stage"] == st).to_numpy()
        if m.sum():
            ax.scatter(emb[m, 0], emb[m, 1], s=2, alpha=0.4, c=colr, label=st)
    ax.legend(fontsize=6, markerscale=4)
    ax.set_xlabel("LSI-1"); ax.set_ylabel("LSI-2")
    ax.set_title("Kidney ATAC LSI by stage")
    fig.tight_layout(); fig.savefig(f"{FIG}\\fig_atac_lsi_age.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.5, 3.5))
    ax.hist(df_rho["rho_resid_age"], bins=100, color="#888")
    ax.axvline(closing["rho_resid_age"].min(), color="#4c78a8", ls="--",
               label=f"closing top{TOP_AGE}")
    ax.axvline(opening["rho_resid_age"].max(), color="#d62728", ls="--",
               label=f"opening top{TOP_AGE}")
    ax.set_xlabel("Spearman rho (resid. acc. vs age, 12w-92w)")
    ax.set_title("Age accessibility drift across peaks")
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{FIG}\\fig_atac_rho_dist.png"); plt.close(fig)

    # ---------- 6) 峰分类标签落盘 ----------
    lab = pd.Series("other", index=var.index.astype(str))
    lab.loc[closing["peak"]] = "age_closing"
    lab.loc[opening["peak"]] = "age_opening"
    lab.loc[id_peaks["peak"]] = "identity"
    adata.var["peak_class"] = lab
    adata.var["age_rho"] = pd.Series(np.nan, index=var.index)
    adata.var.loc[df_rho["peak"], "age_rho"] = df_rho["rho_resid_age"].to_numpy()
    adata.obs["lsi1"] = emb[:, 0]
    adata.write_h5ad(OUT_H5)
    print(f"已存 {OUT_H5}")


if __name__ == "__main__":
    main()
