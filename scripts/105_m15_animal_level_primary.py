"""M15: SVZ targeted cohort with animal-level primary inference.

Addresses reviewer Major #4 / Priority 1:
  - the primary analysis unit is the mouse, not the cell;
  - per-cell-type animal-level effect (pseudo-bulk mean per mouse),
    standardized by the pooled cell-level old-control SD;
  - Welch 95% CI and exact two-sided permutation p (all label assignments);
  - Benjamini-Hochberg FDR across the 12 tested cell types;
  - cell-level Mann-Whitney statistics are retained only as descriptive.

The signature score is computed with a scanpy-score_genes-equivalent routine
(mean(gene list) - mean(control genes sampled from matched expression bins,
ctrl_size=50, n_bins=25, seed=0)) directly on the h5ad CSR matrix, avoiding a
slow scanpy import and dense column slicing. The pooled cell-level medians and
Mann-Whitney p values are asserted against the frozen table
results/reprogram_a_axis_brain_v1.csv.

Outputs:
  results/m15_animal_level_primary.csv
  results/m15_animal_level_primary_summary.txt
"""
from __future__ import annotations

import itertools

import h5py
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, t as tdist

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
H5 = rf"{DIR}\data\processed\GSE224438_qc.h5ad"
SIG = rf"{RES}\brain_aging_signature.csv"
META = rf"{DIR}\data\processed\cioskkm_meta.csv"

TESTED_12 = ["aNSC_NPC", "astrocyte", "endothelial", "ependymal", "microglia",
             "mural", "neuroblast", "neuron", "oligodendrocyte", "opc",
             "proliferating", "qNSC"]
MIN_CELLS = 10
MIN_ANIMALS = 3


def load_obs_var():
    f = h5py.File(H5, "r")
    obs = {}
    o = f["obs"]
    obs["index"] = np.array([x.decode() for x in o["_index"][:]])
    for col in ("celltype_rough", "condition", "gsm"):
        cats = np.array([x.decode() for x in o[col]["categories"][:]])
        obs[col] = cats[o[col]["codes"][:].astype(int)]
    var_names = np.array([x.decode() for x in f["var"]["_index"][:]])
    X = f["X"]
    data = X["data"][:].astype(np.float32, copy=False)
    indices = X["indices"][:].astype(np.int32, copy=False)
    indptr = X["indptr"][:].astype(np.int64, copy=False)
    f.close()
    return pd.DataFrame(obs), var_names, data, indices, indptr


def gene_means(data, indices, indptr, n_cells, n_genes):
    s = np.bincount(indices, weights=data, minlength=n_genes)
    return s / n_cells


def pick_controls(gene_list, obs_avg, n_bins=25, ctrl_size=50, seed=0):
    np.random.seed(seed)
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    ctrl = []
    for cut in np.unique(obs_cut.loc[gene_list]):
        r = obs_cut[(obs_cut == cut)].index
        if ctrl_size < len(r):
            r = r.to_series().sample(ctrl_size).index
        r = r.difference(gene_list)
        ctrl.extend(list(r))
    return pd.Index(ctrl).unique()


def mean_selected(data, indices, indptr, n_cells, n_genes, cols):
    lookup = np.zeros(n_genes, dtype=bool)
    lookup[cols] = True
    out = np.zeros(n_cells, dtype=np.float64)
    for start in range(0, n_cells, 4000):
        stop = min(n_cells, start + 4000)
        a, b = indptr[start], indptr[stop]
        d = data[a:b]
        ix = indices[a:b]
        m = lookup[ix]
        if not m.any():
            continue
        rows = np.repeat(np.arange(stop - start), np.diff(indptr[start:stop + 1]))
        out[start:stop] = np.bincount(rows[m], weights=d[m],
                                      minlength=stop - start)
    return out / len(cols)


def compute_sig_score(obs, var_names, data, indices, indptr):
    n_cells, n_genes = len(obs), len(var_names)
    sig = pd.read_csv(SIG, index_col=0)["rho_resid_age"]
    up = [g for g in sig.sort_values(ascending=False).head(200).index
          if g in set(var_names)]
    dn = [g for g in sig.sort_values().head(200).index if g in set(var_names)]
    gm = gene_means(data, indices, indptr, n_cells, n_genes)
    obs_avg = pd.Series(gm, index=var_names)
    vi = pd.Index(var_names)
    s = {}
    for name, gl in (("up", up), ("dn", dn)):
        genes = pd.Index(gl)
        gl = genes.intersection(vi)
        ctrl = pick_controls(gl, obs_avg)
        print(f"[score] {name}: genes={len(gl)} controls={len(ctrl)}")
        sel_genes = vi.get_indexer(gl)
        sel_ctrl = vi.get_indexer(ctrl)
        s[name] = (mean_selected(data, indices, indptr, n_cells, n_genes, sel_genes)
                   - mean_selected(data, indices, indptr, n_cells, n_genes, sel_ctrl))
    return (s["up"] - s["dn"]).astype(np.float32)


def map_mouse(obs):
    meta = pd.read_csv(META)
    tgt = obs[obs["gsm"].isin(["GSM7022371", "GSM7022372", "GSM7022373",
                               "GSM7022374", "GSM7022375", "GSM7022376"])].copy()
    tgt = tgt.reset_index(drop=True)
    tgt["lane_sample"] = [i.split("_", 1)[0] for i in tgt["index"]]
    tgt["bc"] = [i.split("_", 1)[1] for i in tgt["index"]]
    tgt["bc"] = tgt["bc"].str.replace(r"-\d+$", "", regex=True)
    tgt["lane_num"] = tgt["lane_sample"].str.replace(r"^3-", "", regex=True)
    lane_pre = meta["cell_barcode"].str.extract(r"^(l\d+)_", expand=False)
    bc_core = meta["cell_barcode"].str.extract(r"^l\d+_(.+)$", expand=False)
    mkey = lane_pre.str.replace("^l", "", regex=True) + "|" + bc_core
    assert bool(mkey.is_unique)
    tkey = tgt["lane_num"] + "|" + tgt["bc"]
    hit = meta.set_index(mkey).reindex(tkey.tolist())
    matched = hit["MULTI_classification_rescued"].notna().to_numpy()
    mid = np.full(len(tgt), np.nan, dtype=object)
    mid[matched] = [str(x) for x in hit.loc[matched, "MULTI_classification_rescued"]]
    tgt["mouse_id"] = mid
    atv = np.full(len(tgt), np.nan, dtype=object)
    atv[matched] = [str(x) for x in hit.loc[matched, "age_treatment"]]
    tgt["author_age_treat"] = atv
    mapping = {"young_untr": "young_control", "old_untr": "old_control",
               "old_Dox": "old_reprogrammed"}
    mm = tgt[tgt["mouse_id"].notna()].copy()
    mm["cond_author"] = mm["author_age_treat"].map(mapping)
    assert int((mm["cond_author"] != mm["condition"]).sum()) == 0
    return tgt


def welch_ci(rp, oc, sd_oc):
    nr, no = len(rp), len(oc)
    diff = float(np.mean(rp) - np.mean(oc))
    vr, vo = np.var(rp, ddof=1), np.var(oc, ddof=1)
    se2 = vr / nr + vo / no
    df = (se2 ** 2) / ((vr / nr) ** 2 / (nr - 1) + (vo / no) ** 2 / (no - 1))
    half = tdist.ppf(0.975, df) * np.sqrt(se2)
    return (diff - half) / sd_oc, (diff + half) / sd_oc, diff / sd_oc, df


def exact_perm_p(rp, oc):
    n = len(rp) + len(oc)
    k = len(oc)
    obs = abs(float(np.mean(rp) - np.mean(oc)))
    pooled = np.concatenate([rp, oc])
    tot = hits = 0
    for idx in itertools.combinations(range(n), k):
        mask = np.zeros(n, dtype=bool)
        mask[list(idx)] = True
        tot += 1
        if abs(float(np.mean(pooled[~mask]) - np.mean(pooled[mask]))) >= obs - 1e-12:
            hits += 1
    return hits / tot, tot


def bh_q(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


def main():
    obs, var_names, data, indices, indptr = load_obs_var()
    print(f"cells={len(obs)} genes={len(var_names)} nnz={len(data)}")
    obs["sig_score"] = compute_sig_score(obs, var_names, data, indices, indptr)
    del data, indices, indptr

    # reproduction check vs frozen cell-level table
    frozen = pd.read_csv(rf"{RES}\reprogram_a_axis_brain_v1.csv")
    for _, r in frozen.dropna(subset=["reprog_vs_old_p"]).iterrows():
        g = obs[obs.celltype_rough == r.ct]
        oc = g[g.condition == "old_control"]["sig_score"]
        rp = g[g.condition == "old_reprogrammed"]["sig_score"]
        p = mannwhitneyu(rp, oc, alternative="two-sided")[1]
        assert abs(float(rp.median()) - r.med_reprog) < 0.002, r.ct
        assert abs(float(oc.median()) - r.med_old) < 0.002, r.ct
        assert abs(p - r.reprog_vs_old_p) / r.reprog_vs_old_p < 1e-2, (r.ct, p, r.reprog_vs_old_p)
    print("[check] pooled medians and Mann-Whitney p reproduce frozen table")

    tgt = map_mouse(obs)
    n_frozen = len(tgt)
    n_matched = int(tgt.mouse_id.notna().sum())
    print(f"frozen targeted cells={n_frozen}; matched={n_matched} "
          f"({n_matched / n_frozen:.1%})")

    frozen12 = frozen[frozen.ct.isin(TESTED_12)].set_index("ct")
    rows = []
    for unit in TESTED_12:
        g = tgt[tgt.celltype_rough == unit]
        oc_cell = g[g.condition == "old_control"]["sig_score"].astype(float)
        sd_oc = float(oc_cell.std(ddof=1))
        gg = g[g.mouse_id.notna()]
        av = (gg.groupby(["mouse_id", "condition"], observed=True)
              .agg(n_cells=("sig_score", "size"), mean_score=("sig_score", "mean"))
              .reset_index())
        av = av[av.n_cells >= MIN_CELLS]
        oc = av.loc[av.condition == "old_control", "mean_score"].to_numpy(float)
        rp = av.loc[av.condition == "old_reprogrammed", "mean_score"].to_numpy(float)
        yc = av.loc[av.condition == "young_control", "mean_score"].to_numpy(float)
        r = {"cell_type": unit, "n_oc_animals": len(oc), "n_rp_animals": len(rp),
             "n_yc_animals": len(yc), "sd_oc_pooled_cell": round(sd_oc, 4),
             "cell_level_shift_SD": float(frozen12.loc[unit, "shift_to_young"])
             if pd.notna(frozen12.loc[unit, "shift_to_young"]) else np.nan,
             "cell_level_p": float(frozen12.loc[unit, "reprog_vs_old_p"])
             if pd.notna(frozen12.loc[unit, "reprog_vs_old_p"]) else np.nan}
        if len(oc) >= MIN_ANIMALS and len(rp) >= MIN_ANIMALS:
            lo, hi, eff, df = welch_ci(rp, oc, sd_oc)
            p_perm, n_perm = exact_perm_p(rp, oc)
            r.update({"animal_level_shift_SD": round(eff, 3),
                      "animal_ci95_lo": round(lo, 3),
                      "animal_ci95_hi": round(hi, 3),
                      "welch_df": round(df, 1), "perm_p_two": round(p_perm, 4),
                      "n_permutations": n_perm,
                      "direction": "youngward" if eff < 0 else "oldward"})
            if len(yc) >= MIN_ANIMALS:
                den = float(np.mean(yc) - np.mean(oc))
                r["youngward_fraction"] = (round(float(np.mean(rp) - np.mean(oc)) / den, 3)
                                           if abs(den) > 1e-12 else np.nan)
            else:
                r["youngward_fraction"] = np.nan
        else:
            r.update({"animal_level_shift_SD": np.nan, "animal_ci95_lo": np.nan,
                      "animal_ci95_hi": np.nan, "welch_df": np.nan,
                      "perm_p_two": np.nan, "n_permutations": 0,
                      "direction": "not_estimable", "youngward_fraction": np.nan})
        rows.append(r)

    df = pd.DataFrame(rows)
    est = df["perm_p_two"].notna()
    df.loc[est, "bh_q"] = bh_q(df.loc[est, "perm_p_two"].to_numpy())
    df["animal_significant_q05"] = df["bh_q"].lt(0.05)
    df["animal_youngward_significant"] = (
        df["animal_significant_q05"] & df["animal_level_shift_SD"].lt(0))
    df.to_csv(rf"{RES}\m15_animal_level_primary.csv", index=False)

    estdf = df[est]
    n_est = len(estdf)
    n_yw = int((estdf["animal_level_shift_SD"] < 0).sum())
    n_q = int(df["animal_significant_q05"].sum())
    n_yw_sig = int(df["animal_youngward_significant"].sum())
    L = []
    A = L.append
    A("M15 SVZ targeted cohort (GSE224438): animal-level PRIMARY analysis")
    A(f"script scripts/105_m15_animal_level_primary.py; frozen QC cells={n_frozen}; "
      f"matched to 17 mice={n_matched} ({n_matched / n_frozen:.1%}); author singlet=16,291")
    A("unit = mouse x cell type pseudo-bulk mean (>=10 cells); standardised by pooled "
      "cell-level old-control SD; 95% CI = Welch; p = exact two-sided permutation over all "
      "animal-label assignments; BH-FDR across the estimable subset of the 12 tested types.")
    A("")
    A(df[["cell_type", "n_oc_animals", "n_rp_animals", "n_yc_animals",
          "animal_level_shift_SD", "animal_ci95_lo", "animal_ci95_hi",
          "perm_p_two", "bh_q", "youngward_fraction",
          "cell_level_shift_SD", "cell_level_p"]].to_string(index=False))
    A("")
    A(f"estimable types: {n_est}/12; youngward direction {n_yw}/{n_est}; "
      f"BH q<0.05: {n_q}/{n_est}; youngward significant: {n_yw_sig}/{n_est}")
    A("Not estimable: neuron (0 old-control animals at >=10 cells; 3 rp), "
      "opc (0 animals per group at >=10 cells). Cell-level claims are descriptive only.")
    with open(rf"{RES}\m15_animal_level_primary_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
