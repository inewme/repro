# -*- coding: utf-8 -*-
"""task51 脚本 63：构建 pan-organ 单细胞反卷积参考谱（预注册 R1 冻结口径）。

输入：data/raw/TMS/ 本地 droplet/FACS h5ad
输出：results/deconv_ref_profiles.csv（全基因 S_z 跨类型 z）、
      results/deconv_ref_profiles_linear.csv（线性均值，稳健性）、
      results/deconv_ref_typescore.csv（逐列 Ā_k + n_cells）、
      results/deconv_ref_immunegroup.csv（免疫归组，人工复核表）、
      results/deconv_ref_markers.txt（嵌入用 marker 并集）
预注册：results/preregistered_panorgan_deconv_gtex_macaque.md（先于本脚本冻结）
"""
import os
import re
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
TMS = os.path.join(DIR, "data", "raw", "TMS")
OUT = os.path.join(DIR, "results")

# 预注册 R1.2：类型保留阈值
MIN_CELLS = 150
MIN_CELLS_FALLBACK = 100
# 预注册 R1：young 锚
YOUNG_DROPLET = {"1m", "3m"}
YOUNG_FACS_BRAIN = {"3m"}
# 预注册 R1.6：免疫组正则
IMMUNE_RE = re.compile(
    r"macrophage|monocyte|microglia|NK cell|T cell|B cell|neutrophil|"
    r"dendritic|plasmacytoid|plasma cell|leukocyte|lymphocyte|myeloid|"
    r"mast cell|kupffer", re.I)

# (文件, source 名, 类型注释列, 平台, n_genes QC 范围)
SOURCES = [
    ("tabula-muris-senis-droplet-processed-official-annotations-Liver.h5ad",
     "Liver", "cell_ontology_class", "droplet", (200, 6000)),
    ("tabula-muris-senis-droplet-processed-official-annotations-Lung.h5ad",
     "Lung", "cell_ontology_class", "droplet", (200, 6000)),
    ("tabula-muris-senis-droplet-processed-official-annotations-Limb_Muscle.h5ad",
     "Muscle", "cell_ontology_class", "droplet", (200, 6000)),
    ("Kidney.h5ad",
     "Kidney", "cell_ontology_class", "droplet", (200, 6000)),
    ("TMS_Heart_10x.h5ad",
     "Heart", "free_annotation", "droplet_cxg", (200, 6000)),
    ("Brain_Myeloid.h5ad",
     "Brain_Myeloid", "cell_ontology_class", "facs", (500, 20000)),
    ("Brain_NonMyeloid.h5ad",
     "Brain_NonMyeloid", "cell_ontology_class", "facs", (500, 20000)),
]


def to_linear_cpm_log(a, platform):
    """返回 (log1p(CP10k) 稀疏矩阵, 保留掩码)。X 可能是 raw counts 或已 log。"""
    X = a.X
    if sparse.issparse(X):
        X = X.tocsr()
    mx = X.max() if not sparse.issparse(X) else X.data.max() if X.nnz else 0.0
    if mx <= 30.0:
        # 已是 log 空间（cxg 处理版）——expm1 回线性
        print(f"    X 看似已 log（max={mx:.2f}）→ expm1 回线性")
        if sparse.issparse(X):
            X = X.copy()
            X.data = np.expm1(X.data)
        else:
            X = np.expm1(X)
    # CP10k：逐细胞除以 libsize
    if sparse.issparse(X):
        lib = np.asarray(X.sum(axis=1)).ravel()
    else:
        lib = X.sum(axis=1)
    lib[lib == 0] = 1.0
    if sparse.issparse(X):
        X = sparse.diags(1.0 / lib) @ X
    else:
        X = X / lib[:, None]
    # QC 掩码（基于检出基因数）
    ng = a.obs["n_genes"].values.astype(float)
    qc = (ng >= QC_RANGE[platform][0]) & (ng <= QC_RANGE[platform][1])
    return np.log1p(X), qc


QC_RANGE = {"droplet": (200, 6000), "droplet_cxg": (200, 6000),
            "facs": (500, 20000)}

col_means = {}       # (source,type) -> pd.Series(gene -> mean log1p CP10k)
type_score_rows = []
n_cells_young_all = {}
hit_report = []

# 签名（panorgan bulk core）
sig = {"up": [], "dn": []}
sig_df = pd.read_csv(os.path.join(OUT, "panorgan_core_shell.csv"))
for _, row in sig_df.iterrows():
    if row["status"] == "core":
        sig[row["direction"]].append(row["gene"])
SIG_UP, SIG_DN = set(sig["up"]), set(sig["dn"])
print(f"签名: up={len(SIG_UP)} dn={len(SIG_DN)}")

for fn, source, ctcol, platform, (ng_lo, ng_hi) in SOURCES:
    p = os.path.join(TMS, fn)
    print(f"=== {source} ({fn})", flush=True)
    a = ad.read_h5ad(p)
    # 心 cxg 文件 nan 注释剔除
    ct = a.obs[ctcol].astype(str).values
    valid_ct = ~pd.isna(a.obs[ctcol].values) & (ct != "nan")
    age_raw = a.obs["age"].astype(str).values
    young = YOUNG_DROPLET if platform != "facs" else YOUNG_FACS_BRAIN
    young_m = np.isin(age_raw, list(young)) & valid_ct
    print(f"  total={a.n_obs}, young={young_m.sum()}", flush=True)
    # var 名诊断
    vn = a.var_names.astype(str).values
    n_ens = sum(1 for g in vn[:200] if g.startswith("ENSM"))
    if n_ens > 100:
        # Ensembl 索引 → 找 var 内 symbol 列
        symcol = None
        for c in ["gene_symbols", "gene_name", "feature_name", "symbol"]:
            if c in a.var.columns:
                symcol = c
                break
        if symcol is None:
            print("  [WARN] var 为 Ensembl 且无 symbol 列 → 该 source 剔除")
            a.file.close() if hasattr(a, "file") else None
            continue
        vn = a.var[symcol].astype(str).values
    print(f"  var head: {list(vn[:5])}", flush=True)
    # 机械去重：var_names 重复（Heart cxg 实测有重复基因）→ 保留首次出现
    vidx = pd.Index(vn)
    dup = vidx.duplicated(keep="first")
    if dup.any():
        print(f"  [披露] var 重复 {int(dup.sum())} 行 → 保留首次出现", flush=True)
        keep_rows = np.where(~dup)[0]
        vn = vidx[~dup].values
    else:
        keep_rows = np.arange(a.n_vars)
    print(f"  var head: {list(vn[:5])}", flush=True)
    L, qc = to_linear_cpm_log(a, platform)
    # 去重列裁剪（keep_rows 与 L 列对齐）
    if len(keep_rows) != a.n_vars:
        L = L[:, keep_rows]
    keep = qc & valid_ct
    print(f"  QC 保留 {keep.sum()}/{a.n_obs}", flush=True)
    # young 锚内逐类型均值 + 打分
    ys = np.where(young_m & keep)[0]
    ct_y = ct[ys]
    vc = pd.Series(ct_y).value_counts()
    thr = MIN_CELLS
    kept_types = sorted(vc[vc >= thr].index)
    if len(kept_types) < 4:
        thr = MIN_CELLS_FALLBACK
        kept_types = sorted(vc[vc >= thr].index)
        print(f"  [披露] young K<4 @150 → MIN_CELLS 降 {thr}")
    print(f"  young 类型 K={len(kept_types)} (thr={thr}): {kept_types}", flush=True)
    dropped = vc[(vc < thr) & (vc >= 20)]
    if len(dropped):
        print(f"  [披露] young 弃置类型(20<=n<{thr}): "
              f"{dict(dropped)}", flush=True)
    n_cells_young_all[source] = dict(vc[vc >= thr])
    # 打分（修订：与 bulk A_sig 同链的手动逐基因 z——见预注册执行记录；
    # sc.tl.score_genes 1.11 在本数据输出量级异常 ~1e-4，弃用）
    hits_u = SIG_UP & set(vn)
    hits_d = SIG_DN & set(vn)
    hit_report.append(dict(source=source, up=len(hits_u), dn=len(hits_d),
                           up_pct=round(len(hits_u) / len(SIG_UP), 3),
                           dn_pct=round(len(hits_d) / len(SIG_DN), 3)))
    Ly = L[ys]
    if not sparse.issparse(Ly):
        Ly = sparse.csr_matrix(Ly)
    sel = [i for i, g in enumerate(vn) if g in hits_u] + \
          [i for i, g in enumerate(vn) if g in hits_d]
    Msig = np.asarray(Ly[:, sel].todense())
    mu = Msig.mean(axis=0)
    sd = Msig.std(axis=0)
    sd[sd == 0] = 1.0
    Zsig = (Msig - mu) / sd
    nu = len(hits_u)
    a_score = Zsig[:, :nu].mean(axis=1) - Zsig[:, nu:].mean(axis=1)
    for t in kept_types:
        m = ct_y == t
        cm = np.asarray(Ly[m].mean(axis=0)).ravel()
        col_means[(source, t)] = pd.Series(cm, index=vn)
        type_score_rows.append(dict(
            column=f"{source}|{t}", source=source, ctype=t,
            n_cells_young=int(m.sum()), a_score=float(a_score[m].mean())))
    del a, L, Ly
    print(f"  done: K={len(kept_types)}", flush=True)

# 汇总（tuple 键 -> "source|type" 字符串列名）
M = pd.DataFrame(col_means)
M.columns = [f"{s}|{t}" for s, t in M.columns]
print(f"\nS 矩阵: {M.shape[0]} genes x {M.shape[1]} 列")
# 跨类型逐基因 z（主口径空间）
S_z = M.sub(M.mean(axis=1), axis=0)
sd_ = M.std(axis=1, ddof=0)
S_z = S_z.div(sd_.replace(0, np.nan), axis=0)
S_z = S_z.fillna(0.0)

# 免疫归组
ig_rows = []
for col in M.columns:
    src, t = col.split("|", 1)
    ig_rows.append(dict(column=col, source=src, ctype=t,
                        immune=bool(IMMUNE_RE.search(t))))
ig = pd.DataFrame(ig_rows)
imm_cols = ig[ig["immune"]]["column"].tolist()
print(f"免疫列 {len(imm_cols)}/{len(ig)}：", imm_cols)
print("\n免疫归组复核表：")
print(ig.to_string())

# marker 并集：逐列 top120 特异性
eps = 1e-6
markers = set()
for col in M.columns:
    others = M.drop(columns=[col]).mean(axis=1)
    spec = np.log2(M[col] + eps) - np.log2(others + eps)
    markers |= set(spec.nlargest(120).index)
markers = sorted(markers)
print(f"\nmarker 并集: {len(markers)} 基因")

# 落盘
M.to_csv(os.path.join(OUT, "deconv_ref_profiles_linear.csv"))
S_z.loc[markers].to_csv(os.path.join(OUT, "deconv_ref_profiles.csv"))
pd.DataFrame(type_score_rows).to_csv(
    os.path.join(OUT, "deconv_ref_typescore.csv"), index=False)
ig.to_csv(os.path.join(OUT, "deconv_ref_immunegroup.csv"), index=False)
with open(os.path.join(OUT, "deconv_ref_markers.txt"), "w") as f:
    f.write("\n".join(markers))
pd.DataFrame(hit_report).to_csv(
    os.path.join(OUT, "deconv_ref_hitreport.csv"), index=False)

print("\n打分 hit 报告：")
print(pd.DataFrame(hit_report).to_string())
print("\nĀ_k 表：")
print(pd.DataFrame(type_score_rows).to_string())
print("\n输出完成：deconv_ref_*.csv / deconv_ref_markers.txt")
