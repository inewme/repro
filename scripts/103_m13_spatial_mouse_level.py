"""103 (M13): animal-level secondary analysis of the independent Sun 2024 spatial cohort.

Primary (pre-registered, frozen) analysis is cell-level (results/spatial_a_reset_by_ct.csv:
8 major types, 6/8 significant youngward). Responding to the lane/animal-level critique,
this script performs a post-hoc *mouse-level* reanalysis:

  - reuse the exact frozen spatial scoring (global per-gene z-score over the 300-gene
    panel; A_sig = mean z(up25 panel genes) - mean z(dn9 panel genes); identical to
    task35b kernel and scripts/68b streaming implementation);
  - aggregate A_sig to per-mouse per-celltype medians, matching the frozen kernel
    (4 old-control, 4 old-treated, 4 young mice; 12 mice total);
  - animal-level tests: Welch t and exact permutation test over all C(8,4)=70
    assignments of the 8 old mice to treated/control, for each major type and for
    two pre-specified composites (all-cell per-mouse median; unweighted mean of the
    8 major-type per-mouse medians).
  - explicitly exploratory: n=4 vs 4, 300-gene panel, no new mice.

Memory-safe streaming via h5py (the dense X is 1,015,177 x 300 float64 = 2.4 GB;
this machine has ~8 GB RAM).

Outputs:
  results/m13_spatial_mouse_level_per_mouse_type.csv
  results/m13_spatial_mouse_level_per_mouse.csv
  results/m13_spatial_mouse_level_tests.csv
  results/m13_spatial_mouse_level_summary.txt
"""
from __future__ import annotations

import gc
import itertools
import json
import os

import h5py
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"D:\code\bioinformatics\repro"
RES = os.path.join(BASE, "results")
H5 = os.path.join(BASE, "data", "raw", "Sun2024_spatial", "reprogramming_full.h5ad")
OBS = os.path.join(BASE, "data", "processed", "Sun2024_spatial_obs_salvage.csv")
VAR = os.path.join(BASE, "data", "processed", "Sun2024_spatial_var_salvage.json")
CH = 20000
MAJOR = ["Neuron-Excitatory", "Neuron-Inhibitory", "Oligodendrocyte",
         "Astrocyte", "Endothelial", "Microglia", "NSC", "Neuroblast"]


def perms_p(ctrl, rep, one_sided=True):
    """Exact permutation test over all splits of n=4 vs n=4 (70 splits)."""
    allv = np.concatenate([ctrl, rep])
    obs = ctrl.mean() - rep.mean()          # positive = youngward/lower in treated
    diffs = []
    for idx in itertools.combinations(range(len(allv)), 4):
        a = allv[list(idx)]
        b = np.delete(allv, list(idx))
        diffs.append(a.mean() - b.mean())
    diffs = np.array(diffs)
    p_ge = float((diffs >= obs - 1e-12).mean())
    p_le = float((diffs <= obs + 1e-12).mean())
    if one_sided:
        return p_ge if obs >= 0 else p_le
    return min(1.0, 2 * min(p_ge, p_le))


def main():
    genes = json.load(open(VAR))
    sig = pd.read_csv(os.path.join(RES, "brain_aging_signature.csv"), index_col=0).iloc[:, 0]
    up = list(sig.sort_values(ascending=False).head(500).index)
    dn = list(sig.sort_values().head(500).index)
    gidx = {g: i for i, g in enumerate(genes)}
    up_idx = np.array([gidx[g] for g in up if g in gidx])
    dn_idx = np.array([gidx[g] for g in dn if g in gidx])
    assert len(up_idx) == 25 and len(dn_idx) == 9, (len(up_idx), len(dn_idx))

    obs = pd.read_csv(OBS, usecols=["cohort", "celltype", "mouse_id"],
                      dtype="category")
    coh_cat = list(obs["cohort"].cat.categories)
    ct_cat = list(obs["celltype"].cat.categories)
    mouse_cat = list(obs["mouse_id"].cat.categories)
    coh_codes = obs["cohort"].cat.codes.to_numpy(np.int32)
    ct_codes = obs["celltype"].cat.codes.to_numpy(np.int32)
    mouse_codes = obs["mouse_id"].cat.codes.to_numpy(np.int32)
    del obs
    gc.collect()
    n = len(coh_codes)
    n_mouse, n_ct = len(mouse_cat), len(ct_cat)
    mt_key = (mouse_codes * n_ct + ct_codes).astype(np.int64)
    m_key = mouse_codes.astype(np.int64)
    print("obs:", n, "mice", n_mouse, "ct", n_ct, flush=True)

    f = h5py.File(H5, "r")
    ds = f["X"]
    assert ds.shape == (n, len(genes)), ds.shape
    # pass 1: per-gene mean/sd of log1p-CPM
    s1 = np.zeros(len(genes), dtype=np.float64)
    s2 = np.zeros(len(genes), dtype=np.float64)
    for i in range(0, n, CH):
        x = np.asarray(ds[i:i + CH], dtype=np.float64)
        lib = x.sum(1, keepdims=True)
        x *= 1e4 / np.maximum(lib, 1)
        np.log1p(x, out=x)
        s1 += x.sum(0)
        s2 += (x * x).sum(0)
        del x
    mu = s1 / n
    var = np.maximum(s2 / n - mu * mu, 0)
    sd = np.sqrt(var) + 1e-12
    print("pass1 done; max mu", mu.max(), flush=True)

    # pass 2: A_sig per cell, kept in memory (1.0M float64 ~ 8 MB)
    a_all = np.empty(n, dtype=np.float64)
    for i in range(0, n, CH):
        x = np.asarray(ds[i:i + CH], dtype=np.float64)
        lib = x.sum(1, keepdims=True)
        x *= 1e4 / np.maximum(lib, 1)
        np.log1p(x, out=x)
        x -= mu
        x /= sd
        a = x[:, up_idx].mean(1) - x[:, dn_idx].mean(1)
        sl = slice(i, i + len(a))
        a_all[sl] = a
        del x, a
    f.close()

    # frozen kernel aggregates per mouse with the median (task35b_spatial_v4.py lines 82-89)
    dfc = pd.DataFrame({
        "mouse": pd.Categorical.from_codes(mouse_codes, mouse_cat),
        "ct": pd.Categorical.from_codes(ct_codes, ct_cat),
        "A": a_all,
    })
    med = (dfc.groupby(["mouse", "ct"], observed=True)["A"]
           .median().rename("median_A_sig").reset_index())
    cnt = (dfc.groupby(["mouse", "ct"], observed=True)["A"]
           .size().rename("n_cells").reset_index())
    pt = med.merge(cnt, on=["mouse", "ct"])
    m2c = {}
    for mi, mouse in enumerate(mouse_cat):
        mc = int(coh_codes[mouse_codes == mi][0])
        m2c[mouse] = coh_cat[mc]
    pt["cohort"] = pt["mouse"].map(m2c)
    pt = pt.rename(columns={"mouse": "mouse_id", "ct": "celltype"})
    pt = pt[["mouse_id", "cohort", "celltype", "n_cells", "median_A_sig"]]
    pt.to_csv(os.path.join(RES, "m13_spatial_mouse_level_per_mouse_type.csv"), index=False)

    allmed = dfc.groupby("mouse", observed=True)["A"].median().rename("median_A_sig_allcells")
    per = []
    for mouse in mouse_cat:
        cohort = m2c[mouse]
        g = pt[pt["mouse_id"] == mouse]
        major = g[g["celltype"].isin(MAJOR)]
        per.append({
            "mouse_id": mouse, "cohort": cohort, "n_cells": int(g["n_cells"].sum()),
            "median_A_sig_allcells": float(allmed[mouse]),
            "n_major_present": int((major["n_cells"] > 0).sum()),
            "mean_of_major_medians": float(major["median_A_sig"].mean()) if len(major) else np.nan,
        })
    pm = pd.DataFrame(per)
    pm.to_csv(os.path.join(RES, "m13_spatial_mouse_level_per_mouse.csv"), index=False)

    # tests
    old = pm[pm["cohort"] == "old_notreatment"].set_index("mouse_id")
    rep = pm[pm["cohort"] == "old_treatment"].set_index("mouse_id")
    young = pm[pm["cohort"] == "young_notreatment"].set_index("mouse_id")
    tests = []

    def test_endpoint(name, ctrl_vals, rep_vals, young_vals=None):
        ctrl_vals = np.asarray(ctrl_vals, float)
        rep_vals = np.asarray(rep_vals, float)
        eff = ctrl_vals.mean() - rep_vals.mean()
        t = stats.ttest_ind(ctrl_vals, rep_vals, equal_var=False)
        p_perm1 = perms_p(ctrl_vals, rep_vals, one_sided=True)
        p_perm2 = perms_p(ctrl_vals, rep_vals, one_sided=False)
        row = {"endpoint": name, "n_ctrl": len(ctrl_vals), "n_reprog": len(rep_vals),
               "mean_ctrl": round(ctrl_vals.mean(), 4),
               "mean_reprog": round(rep_vals.mean(), 4),
               "effect_ctrl_minus_reprog": round(eff, 4),
               "welch_p": round(float(t.pvalue), 4),
               "perm_p_one_sided": round(p_perm1, 4),
               "perm_p_two_sided": round(p_perm2, 4)}
        if young_vals is not None:
            yv = np.asarray(young_vals, float)
            row["mean_young"] = round(yv.mean(), 4)
            gap = ctrl_vals.mean() - yv.mean()
            row["aging_gap_ctrl_minus_young"] = round(gap, 4)
            row["effect_as_frac_aging_gap"] = round(eff / gap, 3) if abs(gap) > 1e-9 else np.nan
        tests.append(row)

    test_endpoint("COMPOSITE_allcells", old["median_A_sig_allcells"], rep["median_A_sig_allcells"],
                  young["median_A_sig_allcells"])
    test_endpoint("COMPOSITE_major_unweighted", old["mean_of_major_medians"],
                  rep["mean_of_major_medians"], young["mean_of_major_medians"])
    for ct in MAJOR:
        g = pt[pt["celltype"] == ct]
        c = g[g["cohort"] == "old_notreatment"].sort_values("mouse_id")["median_A_sig"].to_numpy()
        r = g[g["cohort"] == "old_treatment"].sort_values("mouse_id")["median_A_sig"].to_numpy()
        y = g[g["cohort"] == "young_notreatment"].sort_values("mouse_id")["median_A_sig"].to_numpy()
        if len(c) == 4 and len(r) == 4:
            test_endpoint("type:" + ct, c, r, y if len(y) == 4 else None)
    tt = pd.DataFrame(tests)
    tt.to_csv(os.path.join(RES, "m13_spatial_mouse_level_tests.csv"), index=False)

    # validation against frozen cell-level table mouse means
    frozen = pd.read_csv(os.path.join(RES, "spatial_a_reset_by_ct.csv"))
    frozen = frozen[frozen["ct"].isin(MAJOR)]
    lines = [
        "M13: animal-level secondary analysis of Sun 2024 spatial MERFISH cohort",
        "(post-hoc, exploratory; pre-registered primary remains cell-level)",
        "A_sig: identical frozen scoring (global z-score, up25 - dn9 panel genes)",
        f"mice: 12 (old_ctrl 4, old_treated 4, young 4); cells {n:,}",
        "",
        "Per-mouse composites:",
        pm.round(4).to_string(index=False),
        "",
        "Animal-level tests (effect = ctrl - reprog; positive = lower A_sig in treated = frozen 'youngward' convention):",
        tt.round(4).to_string(index=False),
        "",
        "Frozen cell-level reference (major types):",
        frozen[["ct", "p_mwu_cell", "toward_rejuv", "p_mouse_welch"]].round(4).to_string(index=False),
        "",
        "Reading: see summary; n=4 vs 4 exact permutation min p=0.0143 (one-sided) / 0.0286 (two-sided).",
    ]
    open(os.path.join(RES, "m13_spatial_mouse_level_summary.txt"), "w",
         encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[-35:]))


if __name__ == "__main__":
    main()
