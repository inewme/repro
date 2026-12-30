"""task36⑥（肝 bulk）：Ensembl→symbol 机械映射（mygene）后按冻结口径打分。
aged_EZH2 vs aged_GFP Welch + young 参照；MHC2/IFN 轴（case-insensitive
匹配，重叠数如实）。数据 = data/raw/kaggle_out/mouse_liver_raw_count_figshare.csv。
"""
import json
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

DIR = r"D:\code\bioinformatics\repro"
brain = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
UP = list(brain.sort_values(ascending=False).head(500).index)
DN = list(brain.sort_values().head(500).index)
HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]

cnt = pd.read_csv(rf"{DIR}\data\raw\kaggle_out\mouse_liver_raw_count_figshare.csv",
                  index_col=0)
names = pd.read_csv(rf"{DIR}\data\raw\kaggle_out\mouse_rnaseq_sample_name.csv")
names["sample_label"] = names["sample_label"].astype(str)
emap = {s.split(".")[0]: s for s in cnt.index}

# Ensembl REST：只查签名所需基因（symbol->id，反向建映射；快）
import time

want = sorted({g for g in UP + DN + HUMAN_MHC2 + HUMAN_IFN} |
              {g.upper() for g in UP + DN + HUMAN_MHC2 + HUMAN_IFN})
sym_by_id = {}
for i in range(0, len(want), 100):
    chunk = want[i:i + 100]
    for t in range(3):
        try:
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/symbol/mus_musculus",
                data=json.dumps({"symbols": chunk}).encode(),
                headers={"Content-Type": "application/json",
                         "Accept": "application/json"})
            res = json.load(urllib.request.urlopen(req, timeout=30))
            break
        except Exception as e:
            print("  retry", t, repr(e), flush=True)
            time.sleep(2)
            res = {}
    for k, v in res.items():
        if v and v.get("id"):
            sym_by_id[v["id"].split(".")[0]] = k
    print(f"  chunk {i//100 + 1}: total ids {len(sym_by_id)}", flush=True)
print("wanted", len(want), "gene ids found:", len(sym_by_id), flush=True)

cnt.index = [sym_by_id.get(s.split(".")[0], s) for s in cnt.index]
pnl = set(cnt.index)
up_hit = [g for g in UP if g in pnl]
dn_hit = [g for g in DN if g in pnl]
print("sig overlap: up", len(up_hit), "dn", len(dn_hit))

lab = {str(r.sample_label): r.full_name for r in names.itertuples()}
groups = {c: next((g for g in ["young_GFP", "young_EZH2", "aged_GFP", "aged_EZH2"]
                   if g in lab.get(str(c), "")), "?") for c in cnt.columns}
L = np.log1p(cnt / cnt.sum(0) * 1e4).T  # samples x genes

def score(genes):
    gg = [g for g in genes if g in pnl]
    sub = L[gg].to_numpy() if gg else np.full((L.shape[0], 1), np.nan)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)

bs = pd.DataFrame({"A_sig": score(up_hit) - score(dn_hit),
                   "MHC2": score([g for g in HUMAN_MHC2 if g.upper() in
                                  {p.upper() for p in pnl}]),
                   "IFN": score([g for g in HUMAN_IFN if g.upper() in
                                 {p.upper() for p in pnl}])}, index=L.index)
mhc_up = [p for p in pnl if p.upper() in {g.upper() for g in HUMAN_MHC2}]
ifn_up = [p for p in pnl if p.upper() in {g.upper() for g in HUMAN_IFN}]
print("axis overlap: mhc2", len(mhc_up), mhc_up, " ifn", len(ifn_up))
bs["group"] = [groups.get(s, "?") for s in bs.index]
print(bs.to_string())

ae = bs[bs["group"] == "aged_EZH2"]["A_sig"].to_numpy()
ag = bs[bs["group"] == "aged_GFP"]["A_sig"].to_numpy()
_, p = ttest_ind(ae, ag, equal_var=False)
print(f"\nLIVER aged_EZH2 vs aged_GFP: dA={np.median(ae)-np.median(ag):.4f} "
      f"p(welch)={p:.3g} (n={len(ae)}v{len(ag)})")
print("young_GFP median:", round(float(bs[bs["group"] == 'young_GFP']['A_sig'].median()), 4))
print("young_EZH2 median:", round(float(bs[bs["group"] == 'young_EZH2']['A_sig'].median()), 4))
for ax in ["MHC2", "IFN"]:
    a2 = bs[bs["group"] == "aged_EZH2"][ax].to_numpy()
    g2 = bs[bs["group"] == "aged_GFP"][ax].to_numpy()
    _, p2 = ttest_ind(a2, g2, equal_var=False)
    print(f"{ax}: aged_EZH2 median={np.median(a2):.3f} vs aged_GFP "
          f"{np.median(g2):.3f} p={p2:.3g}")

out = rf"{DIR}\results\liver_bulk_ezh2_asig.csv"
bs.to_csv(out)
print("saved", out)
