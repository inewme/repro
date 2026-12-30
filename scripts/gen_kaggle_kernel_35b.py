"""生成 Kaggle kernel 包（task35②-空间）：脚本内嵌脑签名 top500 up/dn。"""
import json
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
PKG = rf"{DIR}\kaggle_kernel\task35b_spatial"
os.makedirs(PKG, exist_ok=True)

sig = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
up500 = list(sig.sort_values(ascending=False).head(500).index)
dn500 = list(sig.sort_values().head(500).index)

MARKERS = {
    "qNSC": ["Sox2", "Nestin", "Pax6", "Gli1", "Fgf1"],
    "astro": ["Aqp4", "Aldh1l1", "Gfap", "Aldoc"],
    "neuroblast": ["Ascl1", "Dcx", "Tubb3", "Stmn2"],
    "neuron": ["Slc17a7", "Gad1", "Gad2", "Rbfox3"],
    "oligo": ["Mbp", "Mog", "Pdgfra", "Sox10"],
    "endothelial": ["Pecam1", "Cldn5", "Slco1c1"],
    "microglia": ["C1qa", "C1qb", "Aif1", "Cx3cr1", "P2ry12"],
}

SCRIPT = '''"""task35②-空间（阶段1+2）：Sun 2024 MERFISH reprogramming 阳性复现
预注册: results/preregistered_sun2024_spatial_oskm.md (冻结 2026-12-05)。
阶段1 = schema 发现（机械）；阶段2 = 冻结口径 A 重置 + 身份代价。
"""
import json, os, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "anndata", "scanpy"],
               check=False)
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

UP = {UP_JSON}
DN = {DN_JSON}
MARKERS = {MARKERS_JSON}
ZEN = "https://zenodo.org/api/records/13883177/files/reprogramming.h5ad/content"

# ---------- 阶段 1: 下载 + schema ----------
raw = "/kaggle/working/reprogramming.h5ad"
if not os.path.exists(raw):
    r2 = subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-o", raw, ZEN],
                        check=False, capture_output=True, text=True)
    print("curl rc:", r2.returncode, r2.stderr[:500] if r2.stderr else "",
          flush=True)
    if r2.returncode != 0 or not os.path.exists(raw):
        raise RuntimeError(f"download failed rc={r2.returncode}")
print("size:", os.path.getsize(raw), flush=True)
import hashlib
h = hashlib.md5()
with open(raw, "rb") as f:
    for b in iter(lambda: f.read(1 << 22), b""):
        h.update(b)
print("md5:", h.hexdigest(), "expect c2add110cdf718f6156a2a59c2051a1d", flush=True)

a = ad.read_h5ad(raw)
print("shape:", a.shape, flush=True)
print("obs cols:", list(a.obs.columns), flush=True)
for c in a.obs.columns:
    if a.obs[c].dtype.name in ("category", "object", "bool") and a.obs[c].nunique() <= 30:
        print(f"  {c}: {a.obs[c].value_counts().to_dict()}", flush=True)
Xmax = float(a.X.max() if sp.issparse(a.X) else np.asarray(a.X).max())
print("Xmax:", Xmax, flush=True)
if Xmax > 50:
    sc_tot = np.asarray(a.X.sum(1)).ravel() if sp.issparse(a.X) else np.asarray(a.X).sum(1)
    print("counts scale -> normalize", flush=True)
    a.X = a.X.astype(np.float32)
    if sp.issparse(a.X):
        a.X.data *= np.repeat((1e4 / np.maximum(sc_tot, 1)).astype(np.float32),
                              np.diff(a.X.indptr)).astype(np.float32)
        np.log1p(a.X.data, out=a.X.data)
    else:
        a.X = np.log1p(a.X / np.maximum(sc_tot[:, None], 1) * 1e4)
print("var n:", a.var_names.size, flush=True)

panel = set(a.var_names)
up_hit = [g for g in UP if g in panel]
dn_hit = [g for g in DN if g in panel]
print("panel overlap: up", len(up_hit), "/500 dn", len(dn_hit), "/500", flush=True)

# ---------- 阶段 2: 冻结分析 ----------
def score(genes):
    gg = [g for g in genes if g in panel]
    if not gg:
        return np.zeros(a.n_obs, dtype=np.float32)
    sub = a[:, gg].X
    sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return (sub.mean(1) - mu.sum()) / max(len(gg), 1) / 1.0 if False else \
        (pd.DataFrame(sub).sub(mu).div(sd).mean(1).to_numpy())

a.obs["sig_up"] = score(UP)
a.obs["sig_dn"] = score(DN)
a.obs["A_sig"] = a.obs["sig_up"] - a.obs["sig_dn"]

# 条件/细胞类型列探测（机械）
def find_col(cands, require=None):
    for c in a.obs.columns:
        vals = set(str(v).lower() for v in a.obs[c].unique()[:30])
        if require and any(require in v for v in vals):
            return c
        if not require and any(k in c.lower() for k in cands):
            return c
    return None

col_cond = None
for c in a.obs.columns:
    vals = [str(v).lower() for v in a.obs[c].unique()[:30]]
    if any(("reprogram" in v) or ("oskm" in v) or ("4f" in v) or ("dox" in v) for v in vals) \\
       and any("control" in v or "veh" in v or "none" in v for v in vals):
        col_cond = c
        break
col_ct = None
for c in ["annotation", "cell_type", "celltype", "cell_ontology_class",
          "free_annotation", "cluster", "leiden"]:
    if c in a.obs.columns:
        col_ct = c
        break
print("col_cond:", col_cond, "col_ct:", col_ct, flush=True)

if col_cond and col_ct:
    a.obs["cond"] = a.obs[col_cond].astype(str)
    a.obs["ct"] = a.obs[col_ct].astype(str)
    rows = []
    for ct, grp in a.obs.groupby("ct"):
        if len(grp) < 50:
            continue
        regr = grp[grp["cond"].str.lower().str.contains("reprogram|oskm|4f|dox")]["A_sig"]
        ctrl = grp[grp["cond"].str.lower().str.contains("control|veh|none")]["A_sig"]
        young = grp[grp["cond"].str.lower().str.contains("young|2mo|3mo|jun|juv")]["A_sig"]
        r = {"ct": ct, "n": len(grp), "n_reprog": len(regr), "n_ctrl": len(ctrl),
             "med_ctrl": round(float(ctrl.median()), 3) if len(ctrl) else None,
             "med_reprog": round(float(regr.median()), 3) if len(regr) else None,
             "med_young": round(float(young.median()), 3) if len(young) else None}
        if len(regr) >= 20 and len(ctrl) >= 20:
            _, p = mannwhitneyu(regr, ctrl, alternative="two-sided")
            r["p_mwu"] = float(p)
            r["toward_rejuv"] = bool(regr.median() < ctrl.median())
            if len(young) >= 20:
                r["shift_to_young"] = round(float(
                    (regr.median() - ctrl.median()) /
                    (young.median() - ctrl.median() + 1e-12)), 3)
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv("/kaggle/working/spatial_a_reset_by_ct.csv", index=False)
    print(res.to_string(), flush=True)

    # 身份代价
    comp = (a.obs.groupby(["cond", "ct"]).size().unstack(fill_value=0)
            .pipe(lambda d: d.div(d.sum(1), axis=0)).round(4))
    comp.to_csv("/kaggle/working/spatial_composition.csv")
    print(comp.to_string(), flush=True)
    mrows = []
    for name, genes in MARKERS.items():
        s = score(genes)
        mrows.append({"marker_set": name,
                      "n_panel": sum(g in panel for g in genes),
                      **{f"{cv}": round(float(s[a.obs["cond"] == cv].mean()), 3)
                         for cv in a.obs["cond"].unique()}})
    pd.DataFrame(mrows).to_csv("/kaggle/working/spatial_identity_markers.csv",
                               index=False)
    print(pd.DataFrame(mrows).to_string(), flush=True)
else:
    print("SCHEMA_AUTODETECT_FAILED - 需要阶段1人工确认", flush=True)

# schema 留档
with open("/kaggle/working/schema_report.txt", "w") as f:
    f.write(f"shape {a.shape}\\nobs cols {list(a.obs.columns)}\\n"
            f"Xmax {Xmax}\\npanel up {len(up_hit)} dn {len(dn_hit)}\\n"
            f"col_cond {col_cond} col_ct {col_ct}\\n")
print("DONE", flush=True)
'''

SCRIPT = (SCRIPT.replace("{UP_JSON}", json.dumps(up500))
                .replace("{DN_JSON}", json.dumps(dn500))
                .replace("{MARKERS_JSON}", json.dumps(MARKERS)))

with open(rf"{PKG}\task35b_spatial.py", "w", encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task35b-spatial",
    "title": "task35b-spatial",
    "code_file": "task35b_spatial.py",
    "language": "python",
    "kernel_type": "script",
    "is_private": "true",
    "enable_gpu": "false",
    "enable_internet": "true",
    "dataset_sources": [],
    "competition_sources": [],
    "kernel_sources": [],
}
with open(rf"{PKG}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)
print("package ready:", PKG)
