"""104: pre-registered external test of the frozen brain A signature in GSE276656
(mPFC engram OSK partial reprogramming; Neuron 2026; APP/PS1 model).

Frozen criteria: results/preregistered_gse276656_engram_osk.md
Primary: animal-level one-sided exact permutation of per-mouse median A_sig in
infected mPFC cells, AD_OSK (n=4) vs AD_GFP (n=3).
"""
from __future__ import annotations

import glob
import itertools
import os
import re

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.stats as st

BASE = r"D:\code\bioinformatics\repro"
RAW = os.path.join(BASE, "data", "raw", "GSE276656")
RES = os.path.join(BASE, "results")
SOURCES = {
    "GSM8503732_AD_GFP_21556": ("AD_GFP", "21556"),
    "GSM8503733_AD_GFP_21452": ("AD_GFP", "21452"),
    "GSM8503734_AD_GFP_21561": ("AD_GFP", "21561"),
    "GSM8503735_AD_OSK_21559": ("AD_OSK", "21559"),
    "GSM8503736_AD_OSK_21479": ("AD_OSK", "21479"),
    "GSM8503737_AD_OSK_21467": ("AD_OSK", "21467"),
    "GSM8503738_AD_OSK_21635": ("AD_OSK", "21635"),
}


def perm_test(ctrl, rep):
    """ctrl: AD_GFP medians; rep: AD_OSK medians; effect = mean(ctrl) - mean(rep) > 0 youngward."""
    allv = np.concatenate([ctrl, rep])
    obs = ctrl.mean() - rep.mean()
    diffs = []
    for idx in itertools.combinations(range(len(allv)), len(ctrl)):
        a = allv[list(idx)]
        b = np.delete(allv, list(idx))
        diffs.append(a.mean() - b.mean())
    diffs = np.array(diffs)
    p_ge = float((diffs >= obs - 1e-12).mean())
    p_le = float((diffs <= obs + 1e-12).mean())
    return obs, p_ge if obs >= 0 else p_le, min(1.0, 2 * min(p_ge, p_le))


def main():
    sig = pd.read_csv(os.path.join(RES, "brain_aging_signature.csv"), index_col=0).iloc[:, 0]
    up = list(sig.sort_values(ascending=False).head(200).index)
    dn = list(sig.sort_values().head(200).index)

    rows = []
    feature_report = []
    for name, (group, mouse) in SOURCES.items():
        path = os.path.join(RAW, name + ".h5")
        if not os.path.exists(path):
            raise FileNotFoundError(path)
        a = sc.read_10x_h5(path, gex_only=True)
        a.var_names_make_unique()
        # report viral features without looking at A outcome
        viral = [g for g in a.var_names if re.search(r"WPRE|CW3SL|GFP|OSK|Oct4|Sox2|Klf4", g, re.I)]
        feature_report.append({"sample": name, "groups": group, "mouse": mouse,
                               "n_raw": int(a.n_obs), "viral_features": ";".join(viral[:30])})
        a.var["mt"] = a.var_names.str.lower().str.startswith("mt-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
        n0 = a.n_obs
        keep = ((a.obs["total_counts"] > 500) & (a.obs["total_counts"] < 30000)
                & (a.obs["n_genes_by_counts"] > 200) & (a.obs["n_genes_by_counts"] < 9000)
                & (a.obs["pct_counts_mt"] < 2))
        a = a[keep].copy()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        up_i = [g for g in up if g in a.var_names]
        dn_i = [g for g in dn if g in a.var_names]
        sc.tl.score_genes(a, up_i, score_name="sig_up", random_state=0)
        sc.tl.score_genes(a, dn_i, score_name="sig_down", random_state=0)
        a_sig = (a.obs["sig_up"] - a.obs["sig_down"]).to_numpy()

        def has_expr(g):
            if g not in a.var_names:
                return np.zeros(a.n_obs, dtype=bool)
            v = a[:, g].X
            v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
            return v > 0

        infected = has_expr("WPRE") | has_expr("CW3SL")
        exc = (has_expr("Slc17a7") | has_expr("Slc17a6")) & (~has_expr("Gad1")) & (~has_expr("Gad2"))
        rows.append(pd.DataFrame({
            "sample": name, "group": group, "mouse": mouse,
            "A_sig": a_sig, "infected": infected, "excitatory": exc,
        }))
        print(name, group, "raw", n0, "qc", a.n_obs, "infected", int(infected.sum()),
              "inf_exc", int((infected & exc).sum()), flush=True)

    cells = pd.concat(rows, ignore_index=True)
    cells.to_csv(os.path.join(RES, "m14_gse276656_cells.csv"), index=False)
    pd.DataFrame(feature_report).to_csv(os.path.join(RES, "m14_gse276656_features.csv"), index=False)

    # per-mouse summary in infected cells
    inf = cells[cells["infected"]].copy()
    per = (inf.groupby(["group", "mouse"], as_index=False)
           .agg(n_cells=("A_sig", "size"), median_A_sig=("A_sig", "median"),
                mean_A_sig=("A_sig", "mean")))
    per.to_csv(os.path.join(RES, "m14_gse276656_per_mouse.csv"), index=False)
    print(per.to_string(index=False), flush=True)

    ctrl = per[per["group"] == "AD_GFP"]["median_A_sig"].to_numpy()
    rep = per[per["group"] == "AD_OSK"]["median_A_sig"].to_numpy()
    obs, p1, p2 = perm_test(ctrl, rep)
    welch = st.ttest_ind(ctrl, rep, equal_var=False)
    mw = st.mannwhitneyu(inf[inf.group == "AD_OSK"]["A_sig"],
                         inf[inf.group == "AD_GFP"]["A_sig"], alternative="two-sided")
    lines = [
        "M14: pre-registered external test, GSE276656 mPFC engram OSK (Neuron 2026)",
        "Primary: infected cells, per-mouse median A_sig, AD_OSK (4) vs AD_GFP (3)",
        f"per-mouse medians: AD_GFP {np.round(ctrl,4).tolist()} | AD_OSK {np.round(rep,4).tolist()}",
        f"effect (AD_GFP - AD_OSK) = {obs:.4f}",
        f"exact permutation one-sided p = {p1:.4f} (min possible 0.0286); two-sided p = {p2:.4f}",
        f"Welch p (two-sided) = {welch.pvalue:.4f}",
        f"cell-level MWU two-sided p = {mw.pvalue:.3e} (pseudoreplicated, supportive only)",
        "individual n_infected:",
        per.to_string(index=False),
        "",
        "Support criterion (frozen): primary one-sided permutation p < 0.05 and effect > 0.",
    ]
    txt = "\n".join(lines) + "\n"
    open(os.path.join(RES, "m14_gse276656_primary_summary.txt"), "w", encoding="utf-8").write(txt)
    print("\n".join(lines), flush=True)


if __name__ == "__main__":
    main()
