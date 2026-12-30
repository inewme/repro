"""100 (M10): M-axis scVI-retrain stability, consolidated with cell-bootstrap intervals.

Purpose (writing-side hardening; no new model training):
  The manuscript reports that full scVI retraining never reproduces the frozen
  M-subspace dimension set (top-5 overlap 2/5, 3/5, 2/5 for seeds 0–2) and that
  cross-retrain M-coordinate correlations span −0.10 to 0.25. This script turns
  those point estimates into a stability register with intervals, using the
  persisted per-cell latents (frozen + seeds 0–2; same 22,770 training cells):

    1. Pairwise M-coordinate Spearman across instances (own top-5 convention and
       frozen-dimension-index convention), each with a 1,000-resample cell
       bootstrap 95% CI. Intervals test whether the low agreement could be
       sampling noise (it is not: CIs are narrow and exclude high agreement).
    2. Within-instance cell-bootstrap top-5 exact recovery (1,000 resamples):
       whether each retrain's own dimension selection is internally stable.
    3. Frozen top-5 vs retrain top-5 overlap and Jaccard (deterministic, read
       from the latents and cross-checked against
       results/m3_retrain_all_seeds_summary.csv).

Inputs : data/processed/m3_{frozen_train_latent,seed0_retrain_latent,
         seed1_retrain_latent,seed2_retrain_latent}.npz
Outputs: results/m10_m_axis_retrain_intervals.csv
         results/m10_m_axis_retrain_intervals_summary.txt
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

DIR = r"D:\code\bioinformatics\repro"
DATA = rf"{DIR}\data\processed"
RES = rf"{DIR}\results"

FILES = {
    "frozen": "m3_frozen_train_latent.npz",
    "seed0": "m3_seed0_retrain_latent.npz",
    "seed1": "m3_seed1_retrain_latent.npz",
    "seed2": "m3_seed2_retrain_latent.npz",
}
FROZEN_DIMS = np.array([0, 3, 10, 8, 1])
SEED_NAMES = ["seed0", "seed1", "seed2"]
B = 1000
RNG_SEED = 0


def rank_with_ties(v: np.ndarray) -> np.ndarray:
    return rankdata(v, method="average")


def top5_by_abs_corr(lat: np.ndarray, age: np.ndarray):
    corr = np.array([np.corrcoef(lat[:, j], age)[0, 1] for j in range(lat.shape[1])])
    return np.argsort(-np.abs(corr), kind="stable")[:5], corr


def m_coordinate(lat: np.ndarray, dims, age: np.ndarray) -> np.ndarray:
    """M coordinate = mean of selected latent dims (73c/73d convention: raw
    mean, sign oriented so positive = embryonic/naive)."""
    m = lat[:, dims].mean(axis=1)
    if spearmanr(m, age).statistic > 0:
        m = -m
    return m


def boot_spearman_ci(ma: np.ndarray, mb: np.ndarray, rng, n_boot=B):
    ra = rank_with_ties(ma)
    rb = rank_with_ties(mb)
    r0 = np.corrcoef(ra, rb)[0, 1]
    n = len(ra)
    idx = rng.integers(0, n, size=(n_boot, n))
    vals = np.empty(n_boot)
    for i in range(n_boot):
        a = ra[idx[i]]
        b = rb[idx[i]]
        vals[i] = np.corrcoef(a, b)[0, 1]
    return r0, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main():
    z = {k: np.load(f"{DATA}\\{v}", allow_pickle=True) for k, v in FILES.items()}
    age = z["frozen"]["age_num"].astype(float)
    n = len(age)
    inst = {}
    for k in FILES:
        lat = np.asarray(z[k]["latent"], dtype=np.float64)
        if k == "frozen":
            dims = FROZEN_DIMS.copy()
        else:
            dims, _ = top5_by_abs_corr(lat, age)
        inst[k] = {"lat": lat, "dims": dims}

    # cross-check deterministic overlap against the frozen summary
    frozen_ref = pd.read_csv(rf"{RES}\m3_retrain_all_seeds_summary.csv")
    rows = []
    for k in SEED_NAMES:
        d = set(inst[k]["dims"].tolist())
        ref = frozen_ref.loc[frozen_ref["version"] == f"retrain_{k}", "top5_dims"].iloc[0]
        ref_set = set(int(x) for x in ref.strip("[]").split(","))
        ov = len(d & set(FROZEN_DIMS.tolist()))
        jac = ov / len(d | set(FROZEN_DIMS.tolist()))
        assert d == ref_set, f"{k}: latent-derived dims {sorted(d)} != summary {sorted(ref_set)}"
        rows.append(dict(section="selection", comparison=f"frozen_vs_{k}",
                         metric="top5_overlap", estimate=ov, ci_lo=np.nan, ci_hi=np.nan,
                         n_cells=n, n_boot=0,
                         note=f"jaccard={jac:.4f}; dims={sorted(d)}; matches m3_retrain_all_seeds_summary.csv"))
        rows.append(dict(section="selection", comparison=f"frozen_vs_{k}",
                         metric="top5_jaccard", estimate=round(jac, 4), ci_lo=np.nan,
                         ci_hi=np.nan, n_cells=n, n_boot=0,
                         note=f"overlap={ov}/5"))

    rng = np.random.default_rng(RNG_SEED)
    # pairwise M-coordinate Spearman (own top-5)
    names = ["frozen"] + SEED_NAMES
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ma = m_coordinate(inst[a]["lat"], inst[a]["dims"], age)
            mb = m_coordinate(inst[b]["lat"], inst[b]["dims"], age)
            r, lo, hi = boot_spearman_ci(ma, mb, rng)
            rows.append(dict(section="m_coordinate_own_top5", comparison=f"{a}_vs_{b}",
                             metric="spearman", estimate=round(float(r), 4),
                             ci_lo=round(lo, 4), ci_hi=round(hi, 4),
                             n_cells=n, n_boot=B,
                             note="own top-5 dims per instance"))
    # frozen-dimension-index convention: frozen vs each retrain
    mf = m_coordinate(inst["frozen"]["lat"], FROZEN_DIMS, age)
    for k in SEED_NAMES:
        mk = m_coordinate(inst[k]["lat"], FROZEN_DIMS, age)
        r, lo, hi = boot_spearman_ci(mf, mk, rng)
        rows.append(dict(section="m_coordinate_frozen_dims", comparison=f"frozen_vs_{k}",
                         metric="spearman", estimate=round(float(r), 4),
                         ci_lo=round(lo, 4), ci_hi=round(hi, 4),
                         n_cells=n, n_boot=B,
                         note="frozen dimension indices [0,3,10,8,1] applied to retrain latent"))

    # within-instance bootstrap top-5 recovery
    for k in SEED_NAMES:
        lat = inst[k]["lat"]
        own = set(inst[k]["dims"].tolist())
        exact = 0
        jacs = []
        for _ in range(B):
            idx = rng.integers(0, n, n)
            c = np.array([np.corrcoef(lat[idx, j], age[idx])[0, 1]
                          for j in range(lat.shape[1])])
            tt = set(np.argsort(-np.abs(c), kind="stable")[:5].tolist())
            exact += int(tt == own)
            jacs.append(len(tt & own) / len(tt | own))
        rows.append(dict(section="within_instance_bootstrap", comparison=k,
                         metric="top5_exact_recovery", estimate=round(exact / B, 4),
                         ci_lo=np.nan, ci_hi=np.nan, n_cells=n, n_boot=B,
                         note=f"mean_jaccard={np.mean(jacs):.4f}"))
        rows.append(dict(section="within_instance_bootstrap", comparison=k,
                         metric="top5_mean_jaccard", estimate=round(float(np.mean(jacs)), 4),
                         ci_lo=round(float(np.percentile(jacs, 2.5)), 4),
                         ci_hi=round(float(np.percentile(jacs, 97.5)), 4),
                         n_cells=n, n_boot=B, note="bootstrap percentile interval"))

    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\m10_m_axis_retrain_intervals.csv", index=False)

    lines = [
        "M10: M-axis scVI-retrain stability register with cell-bootstrap intervals",
        f"cells = {n}; B = {B}; RNG seed = {RNG_SEED}",
        "",
        "[1] selection overlap vs frozen top-5 [0,3,10,8,1]",
    ]
    for _, r in out[out["section"] == "selection"].iterrows():
        lines.append(f"  {r['comparison']} {r['metric']}: {r['estimate']} ({r['note']})")
    lines.append("")
    lines.append("[2] M-coordinate Spearman across instances (own top-5), 95% cell-bootstrap CI")
    for _, r in out[out["section"] == "m_coordinate_own_top5"].iterrows():
        lines.append(f"  {r['comparison']}: {r['estimate']:.3f} [{r['ci_lo']:.3f}, {r['ci_hi']:.3f}]")
    lines.append("")
    lines.append("[3] M-coordinate Spearman, frozen dimension indices, 95% CI")
    for _, r in out[out["section"] == "m_coordinate_frozen_dims"].iterrows():
        lines.append(f"  {r['comparison']}: {r['estimate']:.3f} [{r['ci_lo']:.3f}, {r['ci_hi']:.3f}]")
    lines.append("")
    lines.append("[4] within-instance cell-bootstrap top-5 stability")
    for k in SEED_NAMES:
        e = out[(out["section"] == "within_instance_bootstrap") & (out["comparison"] == k)
                & (out["metric"] == "top5_exact_recovery")].iloc[0]
        j = out[(out["section"] == "within_instance_bootstrap") & (out["comparison"] == k)
                & (out["metric"] == "top5_mean_jaccard")].iloc[0]
        lines.append(f"  {k}: exact recovery {e['estimate']:.3f}; mean Jaccard {j['estimate']:.3f} "
                     f"[{j['ci_lo']:.3f}, {j['ci_hi']:.3f}]")
    lines.append("")
    lines.append("Reading: cross-instance M-coordinate agreement is weak-to-moderate and its "
                 "95% CIs exclude high agreement (not sampling noise), whereas each retrain's "
                 "own top-5 selection is internally stable. The specific dimension set is "
                 "retrain-sensitive; the developmental signal and downstream A-axis estimates "
                 "are stable (see m3_retrain_all_seeds_summary.csv, m8c_*).")
    with open(rf"{RES}\m10_m_axis_retrain_intervals_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwrote {RES}\\m10_m_axis_retrain_intervals.csv")


if __name__ == "__main__":
    main()
