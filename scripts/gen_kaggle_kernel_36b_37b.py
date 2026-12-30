"""生成 v2 kernel 包：
task36-perturb-frozen：PNAS2025 perturb-seq 阶段2 冻结分析
（预注册 results/preregistered_pnas2025_perturbseq.md 阶段2 口径）。
task37-young-pancreas-v2：GSE188819 修机械 bug（counts 为 cells×genes，
条码在行索引），冻结口径不变。
"""
import json
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"

brain = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
UP = list(brain.sort_values(ascending=False).head(500).index)
DN = list(brain.sort_values().head(500).index)

HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1",
                  "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}

# ---------- task36 阶段2 冻结分析 ----------
SCRIPT_36F = '''"""task36 阶段2：PNAS2025 perturb-seq 冻结分析。
预注册 results/preregistered_pnas2025_perturbseq.md 阶段2 口径：
hits={E2F3@CRA,EZH2@CRA,STAT3@CRI,ZFX@CRI}，ΔA_sig vs 同 arm NT，
MWU 单侧 less。肝 bulk：aged_EZH2 vs aged_GFP。
"""
import glob, json, os, re, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy"], check=False)
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind

UP = {UP_JSON}
DN = {DN_JSON}
HUMAN_MHC2 = {MHC2_JSON}
HUMAN_IFN = {IFN_JSON}
TARGET_HOMOLOG = {TARGET_JSON}

W = "/kaggle/working"
cands = glob.glob("/kaggle/input/**/exp3_merged_not_normalized.h5ad",
                  recursive=True)
print("h5ad found:", cands, flush=True)
a = ad.read_h5ad(cands[0])
tot = np.asarray(a.X.sum(1)).ravel()
a.X = a.X.astype(np.float32)
if sp.issparse(a.X):
    a.X.data *= np.repeat(
        (1e4 / np.maximum(tot, 1)).astype(np.float32),
        np.diff(a.X.indptr)).astype(np.float32)
    np.log1p(a.X.data, out=a.X.data)
else:
    a.X = np.log1p(a.X / np.maximum(tot[:, None], 1) * 1e4).astype(np.float32)

panel = set(a.var_names)
up_idx = a.var_names.get_indexer(
    [g.upper() for g in UP if g.upper() in panel])
dn_idx = a.var_names.get_indexer(
    [g.upper() for g in DN if g.upper() in panel])
up_idx = up_idx[up_idx >= 0]
dn_idx = dn_idx[dn_idx >= 0]
print("sig overlap: up", len(up_idx), "dn", len(dn_idx), flush=True)


def zmean(idx):
    sub = a.X[:, idx]
    sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)


a.obs["A_sig"] = (zmean(up_idx) - zmean(dn_idx)).astype(np.float32)
mhc_idx = a.var_names.get_indexer([g for g in HUMAN_MHC2 if g in panel])
ifn_idx = a.var_names.get_indexer([g for g in HUMAN_IFN if g in panel])
mhc_idx = mhc_idx[mhc_idx >= 0]
ifn_idx = ifn_idx[ifn_idx >= 0]
print("axis overlap: mhc2", len(mhc_idx), "ifn", len(ifn_idx), flush=True)
a.obs["MHC2"] = zmean(mhc_idx)
a.obs["IFN"] = zmean(ifn_idx)

# ---- guide 分配（冻结规则：全部 guide 列 argmax，max=0 → unassigned）----
gcols = [c for c in a.obs.columns
         if re.match(r"^.+_(CRA|CRI)[12]$", c) or re.match(r"^NT_\\d+$", c)]
print("guide cols:", len(gcols), flush=True)
G = a.obs[gcols].to_numpy()
gi = G.argmax(1)
gmax = G[np.arange(G.shape[0]), gi]
a.obs["guide"] = [gcols[i] if m > 0 else "unassigned"
                  for i, m in zip(gi, gmax)]

def guide_group(g):
    m = re.match(r"^(.+?)_(CRA|CRI)[12]$", g)
    return f"{m.group(1)}@{m.group(2)}" if m else "NT"

a.obs["ggroup"] = [guide_group(g) for g in a.obs["guide"]]
a.obs["arm"] = np.where(a.obs["CRA"] == 1, "CRA",
                        np.where(a.obs["CRI"] == 1, "CRI", "none"))
print("arm x ggroup counts(head20):", flush=True)
print(a.obs.groupby(["arm", "ggroup"]).size().sort_values(
    ascending=False).head(20), flush=True)

# ---- 逐 TF 组 ΔA_sig（vs 同 arm NT）----
nt_mask = a.obs["ggroup"] == "NT"
deltas, rows = {}, []
for grp, sub in a.obs[a.obs["arm"].isin(["CRA", "CRI"])].groupby("ggroup"):
    arm = grp.split("@")[1] if "@" in grp else None
    if arm is None:
        continue
    nt_arm = a.obs[nt_mask & (a.obs["arm"] == arm)]["A_sig"].to_numpy()
    v = sub["A_sig"].to_numpy()
    if len(nt_arm) < 20 or len(v) < 10:
        continue
    d = float(np.median(v) - np.median(nt_arm))
    _, p = mannwhitneyu(v, nt_arm, alternative="two-sided")
    deltas[grp] = d
    rows.append({"group": grp, "n": len(v), "n_nt": len(nt_arm),
                 "med": round(float(np.median(v)), 4),
                 "med_nt": round(float(np.median(nt_arm)), 4),
                 "dA": round(d, 4), "p_mwu": float(p),
                 "low_n": len(v) < 50})
tf = pd.DataFrame(rows).sort_values("dA")
tf.to_csv(f"{W}/task36_perTF_dA.csv", index=False)
print(tf.to_string(), flush=True)

HITS = ["E2F3@CRA", "EZH2@CRA", "STAT3@CRI", "ZFX@CRI"]
missing = [h for h in HITS if h not in deltas]
hits_d = [deltas[h] for h in HITS if h in deltas]
others_d = [v for k, v in deltas.items() if k not in HITS]
if len(hits_d) == len(HITS) and len(others_d) >= 10:
    _, p_prim = mannwhitneyu(hits_d, others_d, alternative="less")
    verdict = ("SUPPORTED" if (np.median(hits_d) < 0 and p_prim < 0.05)
               else "NOT SUPPORTED")
    print(f"PREREG VERDICT: {verdict} | hits dA median="
          f"{np.median(hits_d):.4f} p(one-sided less)={p_prim:.3g} "
          f"| hits={['%.3f' % d for d in hits_d]}", flush=True)
else:
    print(f"PREREG VERDICT: NOT-TESTABLE (missing hits {missing}; "
          f"others n={len(others_d)})", flush=True)

# ---- 次级：MHC2/IFN 轴 + 候选靶点（hits vs 同 arm NT）----
sec = []
for h in HITS:
    if h not in deltas:
        continue
    arm = h.split("@")[1]
    sub = a.obs[a.obs["ggroup"] == h]
    nt = a.obs[nt_mask & (a.obs["arm"] == arm)]
    row = {"hit": h, "n": len(sub), "n_nt": len(nt)}
    for ax in ["MHC2", "IFN"]:
        row[f"{ax}_med"] = round(float(sub[ax].median()), 3)
        row[f"{ax}_nt_med"] = round(float(nt[ax].median()), 3)
        _, p = mannwhitneyu(sub[ax].to_numpy(), nt[ax].to_numpy(),
                            alternative="two-sided")
        row[f"{ax}_p"] = float(p)
    for mg, hg in TARGET_HOMOLOG.items():
        if hg in panel:
            j = a.var_names.get_loc(hg)
            x = a.X[:, j]
            x = x.toarray().ravel() if sp.issparse(x) else np.asarray(x).ravel()
            row[f"tgt_{hg}"] = round(float(x[a.obs["ggroup"] == h].mean() -
                                           x[nt_mask & (a.obs["arm"] == arm)].mean()), 4)
    sec.append(row)
sec = pd.DataFrame(sec)
sec.to_csv(f"{W}/task36_hits_axes.csv", index=False)
print(sec.to_string(), flush=True)

# ---- PD 漂移参照（WT=1 未扰动）----
wt = a.obs[a.obs["WT"] == 1]
pdmap = {"PD14": 14, "PD26": 26, "PD32": 32}
pdcol = wt["SampleName"].map(pdmap)
for name, cond in [("PD14", wt["SampleName"] == "PD14"),
                   ("PD26", wt["SampleName"] == "PD26"),
                   ("PD32", wt["SampleName"] == "PD32")]:
    print(f"WT {name}: A_sig median={wt.loc[cond, 'A_sig'].median():.4f} "
          f"n={int(cond.sum())}", flush=True)
rho = spearmanr(pdcol.astype(float), wt["A_sig"].astype(float))
print("WT PD drift spearman:", round(float(rho.statistic), 3),
      "p=", f"{rho.pvalue:.2g}", flush=True)

# ---- 肝 bulk：aged_EZH2 vs aged_GFP ----
fc = glob.glob("/kaggle/input/**/mouse_liver_raw_count_figshare.csv",
               recursive=True)[0]
sn = glob.glob("/kaggle/input/**/mouse_rnaseq_sample_name.csv",
               recursive=True)[0]
cnt = pd.read_csv(fc, index_col=0)
names = pd.read_csv(sn)
print("liver samples:", names.to_dict("records"), flush=True)
cnt.columns = [str(c) for c in cnt.columns]
names["sample_label"] = names["sample_label"].astype(str)
names = names.set_index("sample_label")
lab = {c: str(names.loc[c, "full_name"]) if c in names.index else c
       for c in cnt.columns}
groups = {}
for c, full in lab.items():
    for g in ["young_GFP", "young_EZH2", "aged_GFP", "aged_EZH2"]:
        if g in full:
            groups[c] = g
print("group map:", groups, flush=True)
L = np.log1p(cnt / cnt.sum(0) * 1e4).T  # samples x genes
pnl = set(L.columns)
def mset(genes):
    gg = [g for g in genes if g in pnl or g.upper() in pnl]
    return [g if g in pnl else g.upper() for g in gg]
def bulk_score(genes):
    gg = mset(genes)
    print("  bulk overlap:", len(gg), "/", len(genes), flush=True)
    sub = L[gg].to_numpy()
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)
bs = pd.DataFrame({"A_sig": bulk_score(UP) - bulk_score(DN),
                   "MHC2": bulk_score(mset(HUMAN_MHC2)),
                   "IFN": bulk_score(mset(HUMAN_IFN))}, index=L.index)
bs["group"] = [groups.get(s, "?") for s in bs.index]
bs.to_csv(f"{W}/task36_liver_bulk.csv")
print(bs.to_string(), flush=True)
ae = bs[bs["group"] == "aged_EZH2"]["A_sig"].to_numpy()
ag = bs[bs["group"] == "aged_GFP"]["A_sig"].to_numpy()
ye = bs[bs["group"] == "young_EZH2"]["A_sig"].to_numpy()
yg = bs[bs["group"] == "young_GFP"]["A_sig"].to_numpy()
if len(ae) >= 2 and len(ag) >= 2:
    _, p = ttest_ind(ae, ag, equal_var=False)
    print(f"LIVER aged_EZH2 vs aged_GFP: dA={np.median(ae)-np.median(ag):.4f} "
          f"p(welch)={p:.3g} (n={len(ae)}v{len(ag)}); "
          f"young_GFP median={np.median(yg):.4f}", flush=True)
print("DONE", flush=True)
'''

SCRIPT_36F = (SCRIPT_36F.replace("{UP_JSON}", json.dumps(UP))
                         .replace("{DN_JSON}", json.dumps(DN))
                         .replace("{MHC2_JSON}", json.dumps(HUMAN_MHC2))
                         .replace("{IFN_JSON}", json.dumps(HUMAN_IFN))
                         .replace("{TARGET_JSON}", json.dumps(TARGET_HOMOLOG)))

# ---------- task37 v2：读入 v1 生成结果并修机械 bug ----------
v1 = open(rf"{DIR}\kaggle_kernel\task37_young_pancreas\task37_young_pancreas.py",
          encoding="utf-8").read()

FIXES = [
    # 0) 复用 kernel_sources 输入，避免重复下载
    ("import json, os, re, subprocess, sys, warnings",
     "import glob, json, os, re, shutil, subprocess, sys, warnings"),
    ('''    dst = f"{W}/{fl}"
    if not os.path.exists(dst):
        subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-o", dst,
                        BASE + fl], check=False)''',
     '''    dst = f"{W}/{fl}"
    if not os.path.exists(dst):
        src = glob.glob(f"/kaggle/input/**/{fl}", recursive=True)
        if src:
            shutil.copy(src[0], dst)
        else:
            subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-o", dst,
                            BASE + fl], check=False)'''),
    # 1) 条码在行索引（cells×genes；read_counts 已归一化方向）
    ('meta = read_meta(f"{W}/{mf}", pd.Index(cnt.columns.astype(str)))',
     'meta = read_meta(f"{W}/{mf}", pd.Index([str(x) for x in cnt.index]))'),
    # 2) common 取自行索引
    ('common = [c for c in cnt.columns if str(c) in set(meta.index)]',
     'common = [c for c in cnt.index if str(c) in set(meta.index)]'),
    ('cnt = cnt[common]', 'cnt = cnt.loc[common]'),
    # 3) pou5f1 子群：cells 在行
    ('set(map(str, cnt.columns[mask]))', 'set(map(str, cnt.index[mask]))'),
]
for old, new in FIXES:
    assert old in v1, f"pattern missing: {old[:60]}"
    v1 = v1.replace(old, new)

# 输出包
PKG36 = rf"{DIR}\kaggle_kernel\task36_perturb_frozen_v2"
os.makedirs(PKG36, exist_ok=True)
with open(rf"{PKG36}\task36_perturb_frozen_v2.py", "w", encoding="utf-8") as f:
    f.write(SCRIPT_36F)
meta = {"id": "williamhlq/task36-perturb-frozen-v2",
        "title": "task36-perturb-frozen-v2",
        "code_file": "task36_perturb_frozen_v2.py", "language": "python",
        "kernel_type": "script", "is_private": "true",
        "enable_gpu": "false", "enable_internet": "true",
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": ["williamhlq/task36-perturb-discovery"]}
with open(rf"{PKG36}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)

PKG37 = rf"{DIR}\kaggle_kernel\task37_young_pancreas_v2"
os.makedirs(PKG37, exist_ok=True)
with open(rf"{PKG37}\task37_young_pancreas_v2.py", "w", encoding="utf-8") as f:
    f.write(v1)
meta = {"id": "williamhlq/task37-young-pancreas-v2",
        "title": "task37-young-pancreas-v2",
        "code_file": "task37_young_pancreas_v2.py", "language": "python",
        "kernel_type": "script", "is_private": "true",
        "enable_gpu": "false", "enable_internet": "true",
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": ["williamhlq/task37-young-pancreas"]}
with open(rf"{PKG37}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)

print("packages ready:", PKG36, PKG37)
