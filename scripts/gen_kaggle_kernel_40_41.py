"""生成③冻结 kernel（task40-frozen：AD 锚点冻结分析）与
②阶段1 kernel（task41-stage1：GSE176206 schema 发现）。
③预注册 results/preregistered_ad_scna_anchors.md。
"""
import json

DIR = r"D:\code\bioinformatics\repro"
import pandas as pd

pan = pd.read_csv(rf"{DIR}\results\panorgan_core_shell.csv", index_col=0)
core = pan[pan["status"] == "core"]
UP_CORE = list(core[core["direction"] == "up"].index)
DN_CORE = list(core[core["direction"] == "dn"].index)
brain = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
UP_B = list(brain.sort_values(ascending=False).head(500).index)
DN_B = list(brain.sort_values().head(500).index)

# ---------- ③ 冻结 kernel ----------
SCRIPT_40F = '''"""task40 冻结：AD 临床锚点（预注册 results/preregistered_ad_scna_anchors.md）。
主锚点 GSE174367 snRNA（AD vs Control，Age/Tangle/Plaque）；
次锚点 GSE138852 EC scRNA。三向判读，全部如实。
"""
import glob, gzip, io, json, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "pandas"], check=False)
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind
import urllib.request

UP_CORE = {UP_CORE_JSON}
DN_CORE = {DN_CORE_JSON}
UP_B = {UP_B_JSON}
DN_B = {DN_B_JSON}

W = "/kaggle/working"
IN = "/kaggle/input"
allin = glob.glob(f"{IN}/**/*", recursive=True)
print("INPUT tree:", allin, flush=True)
h5path = glob.glob(f"{IN}/**/gse174367_snRNA.h5", recursive=True)[0]
cntpath = glob.glob(f"{IN}/**/gse138852_counts.csv.gz", recursive=True)[0]

# ---- meta 下载（小文件）----
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/"
meta_b = urllib.request.urlopen(
    FTP + "GSE174367_snRNA-seq_cell_meta.csv.gz", timeout=300).read()
meta = pd.read_csv(io.StringIO(
    gzip.decompress(meta_b).decode("utf-8", "ignore")))
print("META shape:", meta.shape, "| cols:", meta.columns.tolist(), flush=True)
print("META donors:", meta.groupby(["SampleID", "Diagnosis", "Age"]).size().to_string(), flush=True)

# ---- h5 读取（10x）----
with h5py.File(h5path, "r") as f:
    root = list(f.keys())[0]
    g = f[root]
    shape = g["shape"][:]
    n_gene, n_cell = int(shape[0]), int(shape[1])
    barcodes = [b.decode() for b in g["barcodes"][:]]
    if "gene_names" in g:
        gene_names = [x.decode() for x in g["gene_names"][:]]
    elif "features/name" in g:
        gene_names = [x.decode() for x in g["features/name"][:]]
    else:
        gene_names = [x.decode() for x in g["features/gene_names"][:]]
    data = g["data"][:]
    indices = g["indices"][:]
    indptr = g["indptr"][:]
print("H5 10x shape genes x cells:", n_gene, n_cell, flush=True)
X = sp.csc_matrix((data, indices, indptr), shape=(n_gene, n_cell))
del data, indices, indptr
# 列和（库大小）+ CPM log1p（稀疏列缩放）
lib = np.asarray(X.sum(axis=0)).ravel()
scale = 1e4 / np.maximum(lib, 1)
X = X.multiply(scale).tocsr()
X.data = np.log1p(X.data)
X = X.T.tocsr()  # cells x genes
print("X (cells x genes):", X.shape, X.dtype, flush=True)

gn = pd.Index(gene_names)
if not gn.is_unique:
    keep = np.asarray(~gn.duplicated(keep="first"))
    print("GENE dup:", int((~keep).sum()), "duplicates dropped (first kept)", flush=True)
    X = X[:, keep]
    gn = gn[keep]
gn_up = gn.str.upper()
def zmean_score(panel, name):
    idx = gn_up.get_indexer(pd.Index([g.upper() for g in panel]))
    idx = idx[idx >= 0]
    print(f"SIG {name}: overlap {len(idx)}/{len(panel)}", flush=True)
    if len(idx) < 10:
        return None, len(idx)
    sub = X[:, idx].toarray().astype(np.float32)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1), len(idx)

a_core, n1 = zmean_score(UP_CORE, "UP_core")
d_core, n2 = zmean_score(DN_CORE, "DN_core")
a_b, n3 = zmean_score(UP_B, "UP_brain")
d_b, n4 = zmean_score(DN_B, "DN_brain")
if any(v is None for v in (a_core, d_core, a_b, d_b)):
    print("PREREG VERDICT: NOT-TESTABLE (sig overlap <10)", flush=True)
    sys.exit(0)
A_sig_core = a_core - d_core
A_sig_brain = a_b - d_b

# ---- 条码对齐（meta.Barcode vs h5 barcodes；机械性）----
mb = meta["Barcode"].astype(str).str.strip()
hb = pd.Index([b.strip() for b in barcodes])
m_ok = mb.isin(hb)
print("META barcode match:", int(m_ok.sum()), "/", len(mb), flush=True)
meta2 = meta[m_ok].copy()
pos = hb.get_indexer(mb[m_ok])
res = pd.DataFrame({"Barcode": meta2["Barcode"].values,
                    "Diagnosis": meta2["Diagnosis"].values,
                    "CellType": meta2["Cell.Type"].values,
                    "Age": meta2["Age"].values, "Sex": meta2["Sex"].values,
                    "Batch": meta2["Batch"].values,
                    "SampleID": meta2["SampleID"].values,
                    "Tangle": meta2["Tangle.Stage"].values,
                    "Plaque": meta2["Plaque.Stage"].values,
                    "A_core": A_sig_core[pos], "A_brain": A_sig_brain[pos]})
res.to_csv(f"{W}/task40_cell_level.csv", index=False)
print("CELLS per diagnosis:", res["Diagnosis"].value_counts().to_dict(), flush=True)

# ---- 主检验：逐细胞类型 AD vs Control（三向判读）----
print("MAIN per-celltype AD vs Control (A_core):", flush=True)
rows = []
for ct, sub in res.groupby("CellType"):
    if len(sub) < 300:
        print(f"MAIN {ct}: skipped n={len(sub)} <300", flush=True)
        continue
    ad = sub[sub["Diagnosis"] == "AD"]["A_core"].to_numpy()
    ct_ = sub[sub["Diagnosis"] == "Control"]["A_core"].to_numpy()
    _, p = mannwhitneyu(ad, ct_, alternative="two-sided")
    d = float(np.median(ad) - np.median(ct_))
    rows.append({"celltype": ct, "n_ad": len(ad), "n_ct": len(ct_),
                 "d_med": round(d, 4), "p": float(p)})
    print(f"MAIN {ct}: dA={d:+.4f} p={p:.3g} (n={len(ad)}v{len(ct_)})", flush=True)
tab = pd.DataFrame(rows)
tab.to_csv(f"{W}/task40_main_celltype.csv", index=False)
pos_n = int(((tab["d_med"] > 0) & (tab["p"] < 0.05)).sum())
neg_n = int(((tab["d_med"] < 0) & (tab["p"] < 0.05)).sum())
if pos_n >= 4:
    verdict = "AD-ADDS(AxisUp)"
elif neg_n >= 4:
    verdict = "MISALIGN(AxisDown-in-AD)"
else:
    verdict = "DECOUPLED(no-systematic-shift)"
print(f"PREREG VERDICT: {verdict} | pos_sig={pos_n}/7 neg_sig={neg_n}/7", flush=True)

# ---- 供体层 ----
don = res.groupby(["SampleID", "Diagnosis", "Age", "Batch"]).agg(
    A_core=("A_core", "median"), n=("A_core", "size"),
    Tangle=("Tangle", "first"), Plaque=("Plaque", "first"),
    Sex=("Sex", "first")).reset_index().dropna(subset=["A_core"])
don.to_csv(f"{W}/task40_donor_level.csv", index=False)
print("DONOR table:", don.to_string(), flush=True)
ad_d = don[don["Diagnosis"] == "AD"]["A_core"].to_numpy()
ct_d = don[don["Diagnosis"] == "Control"]["A_core"].to_numpy()
if len(ad_d) >= 3 and len(ct_d) >= 3:
    _, pd_ = ttest_ind(ad_d, ct_d, equal_var=False)
    print(f"DONOR AD vs Control: dA={np.median(ad_d)-np.median(ct_d):+.4f} "
          f"p(welch)={pd_:.3g} (n={len(ad_d)}v{len(ct_d)})", flush=True)

# ---- 病理分期 / 年龄（供体层 spearman）----
for col, lab in [("Tangle", "Tangle.Stage"), ("Plaque", "Plaque.Stage")]:
    sub = don[(don["Diagnosis"] == "AD") & don[col].notna()].copy()
    if len(sub) >= 5:
        sub[col] = pd.to_numeric(
            sub[col].astype(str).str.extract(r"(\d+)")[0], errors="coerce")
        sub = sub[sub[col].notna()]
        r = spearmanr(sub[col].astype(float), sub["A_core"].astype(float))
        print(f"PATH AD donors A_sig vs {lab}: rho={r.statistic:.3f} "
              f"p={r.pvalue:.3g} n={len(sub)}", flush=True)
sub = don[don["Diagnosis"] == "Control"]
if len(sub) >= 5:
    r = spearmanr(sub["Age"].astype(float), sub["A_core"].astype(float))
    print(f"AGE Control donors A_sig vs Age: rho={r.statistic:.3f} "
          f"p={r.pvalue:.3g} n={len(sub)}", flush=True)

# ---- 批次/构成披露 ----
print("BATCH x Diagnosis (donors):", don.groupby(["Batch", "Diagnosis"]).size().to_dict(), flush=True)
comp = res.groupby(["CellType", "Diagnosis"]).size().unstack(fill_value=0)
comp["frac_AD"] = comp.get("AD", 0) / (comp.get("AD", 0) + comp.get("Control", 0))
print("COMPOSITION frac_AD per celltype:", comp["frac_AD"].round(3).to_dict(), flush=True)

# ---- 次锚点 GSE138852 ----
print("==== GSE138852 EC 次锚点 ====", flush=True)
cnt = pd.read_csv(cntpath, index_col=0)
cov_b = urllib.request.urlopen(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl/"
    "GSE138852_covariates.csv.gz", timeout=300).read()
cov = pd.read_csv(io.StringIO(gzip.decompress(cov_b).decode("utf-8", "ignore")))
cov.columns = [str(c).replace("oupSample.", "") for c in cov.columns]
print("COV cols:", cov.columns.tolist(), "| shape:", cov.shape, flush=True)
print("COV batchCond:", cov["batchCond"].value_counts().to_dict(), flush=True)
print("COV cellType:", cov["cellType"].value_counts().to_dict(), flush=True)
# counts 基因 x 细胞 → cells x genes
cnt.columns = [c.strip() for c in cnt.columns]
lib2 = cnt.sum(0)
L = np.log1p(cnt.div(lib2, axis=1) * 1e4).T  # cells x genes
gn2 = pd.Index(L.columns); gn2u = gn2.str.upper()
idcol = cov.columns[0]
cov[idcol] = cov[idcol].astype(str).str.strip()
L.index = L.index.astype(str).str.strip()
print("COV id sample:", cov[idcol].head(3).tolist(), "| counts idx sample:", L.index[:3].tolist(), flush=True)
common = cov[cov[idcol].isin(L.index)].copy()
print("COV-counts barcode match:", len(common), "/", len(cov), flush=True)
Ls = L.loc[common[idcol].values]
def z2(panel, name):
    idx = gn2u.get_indexer(pd.Index([g.upper() for g in panel]))
    idx = idx[idx >= 0]
    print(f"SIG138 {name}: overlap {len(idx)}/{len(panel)}", flush=True)
    if len(idx) < 10:
        return None
    sub = Ls[gn2[idx]].to_numpy().astype(np.float32)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)
a1, a2 = z2(UP_CORE, "UP_core"), z2(DN_CORE, "DN_core")
common["A_core"] = a1 - a2
print("MAIN138 per-celltype AD vs ct (A_core):", flush=True)
for ct, sub in common.groupby("cellType"):
    ad = sub[sub["batchCond"] == "AD"]["A_core"].to_numpy()
    ctl = sub[sub["batchCond"] == "ct"]["A_core"].to_numpy()
    if len(ad) < 30 or len(ctl) < 30:
        print(f"MAIN138 {ct}: low n={len(ad)}v{len(ctl)} (reported)", flush=True)
        continue
    _, p = mannwhitneyu(ad, ctl, alternative="two-sided")
    print(f"MAIN138 {ct}: dA={np.median(ad)-np.median(ctl):+.4f} p={p:.3g} "
          f"(n={len(ad)}v{len(ctl)})", flush=True)
common.to_csv(f"{W}/task40_138852_cell_level.csv", index=False)
print("DONE", flush=True)
'''

SCRIPT_40F = (SCRIPT_40F.replace("{UP_CORE_JSON}", json.dumps(UP_CORE))
                         .replace("{DN_CORE_JSON}", json.dumps(DN_CORE))
                         .replace("{UP_B_JSON}", json.dumps(UP_B))
                         .replace("{DN_B_JSON}", json.dumps(DN_B)))

# ---------- ② 阶段1 kernel（GSE176206 schema 发现） ----------
SCRIPT_41S = '''"""task41 阶段1：GSE176206 老年×SOKM h5ad schema 发现（机械性）。
adipo_sokm（9.1GB gz）+ msc_sokm（5.2GB gz）：流式 gunzip 到 /tmp，
打印 obs/var 结构与 age x treatment 分组计数，不保存大文件。
"""
import glob, gzip, os, shutil, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "h5py"], check=False)
import h5py
import numpy as np
from collections import Counter
import urllib.request
from scipy import sparse as sp

FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176206/suppl/"
FILES = ["GSE176206_adipo_sokm.h5ad.gz", "GSE176206_msc_sokm.h5ad.gz"]

def dl(url, dst, retries=4):
    import time
    for i in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=1800) as r, open(dst, "wb") as f:
                shutil.copyfileobj(r, f, 1024 * 1024 * 8)
            return
        except Exception as e:
            print(f"DL retry {i+1}: {type(e).__name__}", flush=True)
            time.sleep(10 * (i + 1))
    raise RuntimeError("download failed")

for fname in FILES:
    gzp = f"/tmp/{fname}"
    print(f"==== {fname} 下载 ====", flush=True)
    dl(FTP + fname, gzp)
    print("DL done size GB:", round(os.path.getsize(gzp) / 1e9, 2), flush=True)
    dst = gzp[:-3]
    print("gunzip ...", flush=True)
    with gzip.open(gzp, "rb") as fi, open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo, 1024 * 1024 * 8)
    os.remove(gzp)
    print("decompressed GB:", round(os.path.getsize(dst) / 1e9, 2), flush=True)
    with h5py.File(dst, "r") as f:
        def walk(name, obj):
            if isinstance(obj, h5py.Dataset):
                print("H5", name, obj.shape, obj.dtype, flush=True)
        f.visititems(walk)
        Xg = f["X"]
        print("H5 X dense?" , isinstance(Xg, h5py.Dataset), flush=True)
        if isinstance(Xg, h5py.Dataset):
            print("H5 X shape:", Xg.shape, Xg.dtype, flush=True)
        else:
            print("H5 X sparse shape:", Xg["shape"][:], flush=True)
        # 分类列计数（obs/<col> int8 索引 + obs/__categories/<col>）
        if "obs/__categories" in f:
            cg = f["obs/__categories"]
            for col in cg.keys():
                cats = [c.decode() if isinstance(c, bytes) else str(c)
                        for c in cg[col][:]]
                vals = f[f"obs/{col}"][:]
                from collections import Counter as _C
                cnt_ = _C(vals.tolist())
                print(f"DISC obs[{col}]:",
                      {c: int(cnt_.get(i, 0)) for i, c in enumerate(cats)},
                      flush=True)
        for col in f["obs"].keys():
            if col in ("_index", "__categories"):
                continue
            item = f[f"obs/{col}"]
            if isinstance(item, h5py.Dataset) and item.dtype.kind in "fbiu":
                continue
        vi = f["var/_index"][:]
        print("H5 var sample:", [x.decode() for x in vi[:10]], flush=True)
        print("H5 var dup:", len(vi) - len(set(x.decode() for x in vi)),
              flush=True)
    os.remove(dst)
    print("removed tmp; disk GB free:", round(shutil.disk_usage("/tmp").free / 1e9, 1), flush=True)
print("DONE", flush=True)
'''

open(rf"{DIR}\kaggle_kernel\task40_frozen\task40_frozen.py", "w",
     encoding="utf-8").write(SCRIPT_40F)
open(rf"{DIR}\kaggle_kernel\task41_stage1\task41_stage1.py", "w",
     encoding="utf-8").write(SCRIPT_41S)
print("generated ok")
