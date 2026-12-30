# 调试2：手动打分 vs score_genes，隔离问题
import warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy import sparse

sig = {"up": [], "dn": []}
for _, row in pd.read_csv(r"D:\code\bioinformatics\repro\results\panorgan_core_shell.csv").iterrows():
    if row["status"] == "core":
        sig[row["direction"]].append(row["gene"])
SIG_UP, SIG_DN = set(sig["up"]), set(sig["dn"])

a = ad.read_h5ad(r"D:\code\bioinformatics\repro\data\raw\TMS\tabula-muris-senis-droplet-processed-official-annotations-Liver.h5ad")
X = a.X
if sparse.issparse(X):
    X = X.copy(); X.data = np.expm1(X.data)
else:
    X = np.expm1(X)
lib = np.asarray(X.sum(axis=1)).ravel(); lib[lib == 0] = 1
if sparse.issparse(X):
    X = sparse.diags(1.0/lib) @ X
else:
    X = X / lib[:, None]
L = np.log1p(X)
ng = a.obs["n_genes"].values.astype(float)
young = np.isin(a.obs["age"].astype(str).values, ["1m", "3m"]) & (ng >= 200) & (ng <= 6000)
ct = a.obs["cell_ontology_class"].astype(str).values
ys = np.where(young)[0]
vn = np.array([str(v) for v in a.var_names])
iu = [i for i, g in enumerate(vn) if g in SIG_UP]
idn = [i for i, g in enumerate(vn) if g in SIG_DN]
print("hits up/dn:", len(iu), len(idn))
Ly = L[ys]
if not sparse.issparse(Ly):
    Ly = sparse.csr_matrix(Ly)
Mu = np.asarray(Ly[:, iu].mean(axis=1)).ravel()
Md = np.asarray(Ly[:, idn].mean(axis=1)).ravel()
raw_score = Mu - Md
print("raw mean diff per cell: mean", raw_score.mean(), "sd", raw_score.std())
# 逐基因 z 版本
Lsub = Ly.toarray()
zu = (Lsub[:, iu] - Lsub[:, iu].mean(0)) / (Lsub[:, iu].std(0) + 1e-12)
zd = (Lsub[:, idn] - Lsub[:, idn].mean(0)) / (Lsub[:, idn].std(0) + 1e-12)
z_score = zu.mean(1) - zd.mean(1)
print("z-score per cell: mean", z_score.mean(), "sd", z_score.std())
df = pd.DataFrame({"ct": ct[ys], "z": z_score})
print(df.groupby("ct")["z"].agg(["mean", "std", "count"]).to_string())
# score_genes 对照
sub = ad.AnnData(X=Ly.tocsr(), var=pd.DataFrame(index=vn))
sc.tl.score_genes(sub, [vn[i] for i in iu], score_name="s_up")
sg = np.asarray(sub.obs["s_up"], float)
print("\nscore_genes s_up: mean", sg.mean(), "sd", sg.std())
print("corr(sg, z-score up-side):")
zu_only = zu.mean(1)
print(np.corrcoef(sg, zu_only)[0, 1])
