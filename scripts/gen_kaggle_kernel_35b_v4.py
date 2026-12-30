"""生成 Kaggle kernel v4：基于 v3 schema 发现（cohort/celltype 列）跑冻结分析。"""
import json
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
PKG = rf"{DIR}\kaggle_kernel\task35b_spatial_v4"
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

SCRIPT = '''"""task35②-空间 v4（冻结分析）：cohort 列 = old_notreatment / old_treatment
/ young_notreatment。预注册 results/preregistered_sun2024_spatial_oskm.md。
主检验（冻结口径）：逐细胞类型 A_sig(reprog) vs A_sig(old_ctrl) MWU
+ shift-to-young。post-hoc（如实标注）：小鼠层面（每鼠中位数，n=4v4）。
身份代价：组成 + marker 打分。
"""
import json, os, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "anndata", "scanpy"],
               check=False)
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, ttest_ind

UP = {UP_JSON}
DN = {DN_JSON}
MARKERS = {MARKERS_JSON}
ZEN = "https://zenodo.org/api/records/13883177/files/reprogramming.h5ad/content"

raw = "/kaggle/working/reprogramming.h5ad"
if not os.path.exists(raw):
    subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-o", raw, ZEN], check=False)
import hashlib
h = hashlib.md5()
with open(raw, "rb") as f:
    for b in iter(lambda: f.read(1 << 22), b""):
        h.update(b)
assert h.hexdigest() == "c2add110cdf718f6156a2a59c2051a1d", "md5 mismatch"

a = ad.read_h5ad(raw)
tot = np.asarray(a.X.sum(1)).ravel()
a.X = a.X.astype(np.float32)
if sp.issparse(a.X):
    a.X.data *= np.repeat((1e4 / np.maximum(tot, 1)).astype(np.float32),
                          np.diff(a.X.indptr)).astype(np.float32)
    np.log1p(a.X.data, out=a.X.data)
else:
    a.X = np.log1p(a.X / np.maximum(tot[:, None], 1) * 1e4).astype(np.float32)
panel = set(a.var_names)
up_hit = [g for g in UP if g in panel]
dn_hit = [g for g in DN if g in panel]
print("panel overlap: up", len(up_hit), "dn", len(dn_hit), flush=True)

def score(genes):
    gg = [g for g in genes if g in panel]
    if not gg:
        return np.zeros(a.n_obs, dtype=np.float32)
    sub = a[:, gg].X
    sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return (pd.DataFrame(sub.astype(np.float64)).sub(mu).div(sd)
            .mean(1).to_numpy().astype(np.float32))

a.obs["A_sig"] = score(UP) - score(DN)
COND_MAP = {"old_notreatment": "old_ctrl", "old_treatment": "reprog",
            "young_notreatment": "young"}
a.obs["cond"] = a.obs["cohort"].astype(str).map(COND_MAP)
a.obs["ct"] = a.obs["celltype"].astype(str)
a.obs["mouse"] = a.obs["mouse_id"].astype(str)
print(a.obs["cond"].value_counts().to_dict(), flush=True)

rows, mrows = [], []
for ct, grp in a.obs.groupby("ct"):
    if len(grp) < 50:
        continue
    oc = grp[grp["cond"] == "old_ctrl"]["A_sig"].to_numpy()
    orp = grp[grp["cond"] == "reprog"]["A_sig"].to_numpy()
    yg = grp[grp["cond"] == "young"]["A_sig"].to_numpy()
    r = {"ct": ct, "n": len(grp), "n_ctrl": len(oc), "n_reprog": len(orp),
         "med_ctrl": round(float(np.median(oc)), 3),
         "med_reprog": round(float(np.median(orp)), 3),
         "med_young": round(float(np.median(yg)), 3)}
    if len(orp) >= 20 and len(oc) >= 20:
        _, p = mannwhitneyu(orp, oc, alternative="two-sided")
        r["p_mwu_cell"] = float(p)
        r["toward_rejuv"] = bool(np.median(orp) < np.median(oc))
        r["shift_to_young"] = round(float(
            (np.median(orp) - np.median(oc)) /
            (np.median(yg) - np.median(oc) + 1e-12)), 3)
    # post-hoc: 小鼠层面
    gm = grp.groupby(["cond", "mouse"])["A_sig"].median()
    mo = [gm.get(("old_ctrl", m)) for m in set(grp["mouse"]) if ("old_ctrl", m) in gm.index]
    mp = [gm.get(("reprog", m)) for m in set(grp["mouse"]) if ("reprog", m) in gm.index]
    if len(mo) >= 3 and len(mp) >= 3:
        r["mouse_mean_ctrl"] = round(float(np.mean(mo)), 3)
        r["mouse_mean_reprog"] = round(float(np.mean(mp)), 3)
        r["p_mouse_welch"] = float(ttest_ind(mp, mo, equal_var=False).pvalue)
    rows.append(r)
res = pd.DataFrame(rows)
res.to_csv("/kaggle/working/spatial_a_reset_by_ct.csv", index=False)
print(res.to_string(), flush=True)

comp = (a.obs.groupby(["cond", "ct"]).size().unstack(fill_value=0)
        .pipe(lambda d: d.div(d.sum(1), axis=0)).round(4))
comp.to_csv("/kaggle/working/spatial_composition.csv")
print(comp.to_string(), flush=True)

mrows = []
for name, genes in MARKERS.items():
    s = score(genes)
    d = {"marker_set": name, "n_panel": sum(g in panel for g in genes)}
    for cv in ["old_ctrl", "reprog", "young"]:
        d[cv] = round(float(s[a.obs["cond"] == cv].mean()), 3)
    mrows.append(d)
mk = pd.DataFrame(mrows)
mk.to_csv("/kaggle/working/spatial_identity_markers.csv", index=False)
print(mk.to_string(), flush=True)

# 主要细胞类型的主终点汇总（预注册判据）
major = ["Neuron-Excitatory", "Neuron-Inhibitory", "Oligodendrocyte",
         "Astrocyte", "Endothelial", "Microglia", "NSC", "Neuroblast"]
sub = res[res["ct"].isin(major)]
n_pos = int(sub["toward_rejuv"].fillna(False).sum())
n_sig = int((sub["p_mwu_cell"] < 0.05).fillna(False).sum())
print(f"PREREG VERDICT: toward_rejuv {n_pos}/{len(sub)} major CTs, "
      f"p<0.05 {n_sig}/{len(sub)} (阳性判据: >=2 向且 p<0.05)", flush=True)
print("DONE", flush=True)
'''

SCRIPT = (SCRIPT.replace("{UP_JSON}", json.dumps(up500))
                .replace("{DN_JSON}", json.dumps(dn500))
                .replace("{MARKERS_JSON}", json.dumps(MARKERS)))

with open(rf"{PKG}\task35b_spatial_v4.py", "w", encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task35b-spatial-v4",
    "title": "task35b-spatial-v4",
    "code_file": "task35b_spatial_v4.py",
    "language": "python",
    "kernel_type": "script",
    "is_private": "true",
    "enable_gpu": "false",
    "enable_internet": "true",
    "dataset_sources": [],
    "competition_sources": [],
    "kernel_sources": ["williamhlq/task35b-spatial"],
}
with open(rf"{PKG}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)
print("package ready:", PKG)
