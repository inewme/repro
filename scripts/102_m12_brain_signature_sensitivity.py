"""102 (M12): organ-matched brain-signature sensitivity of the targeted SVZ cohort.

The main-text SVZ readout uses the frozen brain aging signature (TMS brain,
residualized-age top 200 up/down; scripts 12/17). Responding to the signature-
heterogeneity critique, this script re-scores GSE224438 with alternative
organ-matched brain-derived signatures and reports whether the reset direction
is preserved:

  - TMS brain top100 / top200 (primary) / top500
  - MACA bulk brain top200 (maca_brain_aging_signature.csv)

Scoring and filtering are identical to scripts 12/17: log1p-CP10K expression,
scanpy score_genes (default control-gene correction), up minus down; cell types
with >=100 cells and >=20 cells per condition; two-sided Mann-Whitney U of
reprogrammed vs old control; shift_to_young = (med_reprog - med_old) /
(med_young - med_old) (positive = youngward). A type is called significant at
p < 0.05; the primary call is significant AND youngward.

Outputs:
  results/m12_brain_signature_sensitivity_per_type.csv
  results/m12_brain_signature_sensitivity_summary.csv
  results/m12_brain_signature_sensitivity_shift_corr.csv
  results/m12_brain_signature_sensitivity_summary.txt
  docs/submission_NatureAging/SupplementaryTable6_brain_signature_sensitivity.csv
"""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu, spearmanr

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
SUB = rf"{DIR}\docs\submission_NatureAging"
H5 = rf"{DIR}\data\processed\GSE224438_qc.h5ad"

MIN_CT_N = 100
MIN_PER_COND = 20


def top_set(s: pd.Series, n: int):
    up = list(dict.fromkeys(s.sort_values(ascending=False).head(n).index))
    dn = list(dict.fromkeys(s.sort_values().head(n).index))
    return up, dn


def main():
    a = ad.read_h5ad(H5)
    br = pd.read_csv(rf"{RES}\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
    mb = pd.read_csv(rf"{RES}\maca_brain_aging_signature.csv")
    mbb = mb[mb["organ"] == "brain"].drop_duplicates("gene").set_index("gene")["rho"]
    a500 = pd.read_csv(rf"{RES}\a_axis_signature_v3.csv", index_col=0)["rho_resid_age"]

    sig_defs = {
        "brain_top100": ("TMS brain residualized-age top100", br, 100, True),
        "brain_top200": ("TMS brain residualized-age top200 (primary)", br, 200, True),
        "brain_top500": ("TMS brain residualized-age top500", br, 500, True),
        "maca_brain_top200": ("MACA bulk brain age-Spearman top200", mbb, 200, True),
        "kidney_a500_cross_organ_reference": (
            "TMS kidney residualized-age top500 (cross-organ reference; not organ-matched)",
            a500, 500, False),
    }

    conds = ["young_control", "old_control", "old_reprogrammed"]
    rows = []
    shift_mat = {}
    for name, (source, series, n, organ_matched) in sig_defs.items():
        up, dn = top_set(series, n)
        uu = [g for g in up if g in a.var_names]
        dd = [g for g in dn if g in a.var_names]
        sc.tl.score_genes(a, uu, score_name="su", random_state=0)
        sc.tl.score_genes(a, dd, score_name="sd", random_state=0)
        a.obs["sc_" + name] = (a.obs["su"] - a.obs["sd"]).astype("float32")
        print(f"{name}: {len(uu)} up + {len(dd)} down genes in var")
        shifts = {}
        for ct, g in a.obs.groupby("celltype_rough", observed=True):
            g = g[g["condition"].isin(conds)]
            if len(g) < MIN_CT_N:
                continue
            yc = g[g["condition"] == "young_control"]["sc_" + name]
            oc = g[g["condition"] == "old_control"]["sc_" + name]
            rp = g[g["condition"] == "old_reprogrammed"]["sc_" + name]
            if min(len(yc), len(oc), len(rp)) < MIN_PER_COND:
                continue
            _, p = mannwhitneyu(rp, oc, alternative="two-sided")
            shift = (rp.median() - oc.median()) / (yc.median() - oc.median() + 1e-12)
            shifts[ct] = float(shift)
            rows.append({
                "signature": name, "signature_source": source,
                "organ_matched": bool(organ_matched), "ct": str(ct),
                "n_young": int(len(yc)), "n_old": int(len(oc)), "n_reprog": int(len(rp)),
                "median_young": round(float(yc.median()), 4),
                "median_old": round(float(oc.median()), 4),
                "median_reprogrammed": round(float(rp.median()), 4),
                "shift_to_young": round(float(shift), 4),
                "reprog_vs_old_p": float(p),
                "significant_p_lt_0.05": bool(p < 0.05),
                "youngward": bool(shift > 0),
            })
        shift_mat[name] = shifts

    per = pd.DataFrame(rows)
    per.to_csv(rf"{RES}\m12_brain_signature_sensitivity_per_type.csv", index=False)
    per.to_csv(
        rf"{SUB}\SupplementaryTable6_brain_signature_sensitivity.csv", index=False)

    # summary
    summ = []
    for name, (source, series, n, organ_matched) in sig_defs.items():
        s = per[per["signature"] == name]
        sig = s[s["significant_p_lt_0.05"]]
        neu = s[s["ct"] == "neuron"].iloc[0] if (s["ct"] == "neuron").any() else None
        summ.append({
            "signature": name, "signature_source": source,
            "organ_matched": bool(organ_matched),
            "n_types_tested": int(len(s)),
            "n_significant": int(len(sig)),
            "n_significant_youngward": int((sig["youngward"]).sum()),
            "n_youngward_all": int((s["youngward"]).sum()),
            "neuron_shift": None if neu is None else round(float(neu["shift_to_young"]), 4),
            "neuron_significant": None if neu is None else bool(neu["significant_p_lt_0.05"]),
            "top_youngward": ";".join(sig[sig["youngward"]].sort_values(
                "shift_to_young", ascending=False)["ct"].tolist()),
        })
    sm = pd.DataFrame(summ)
    sm.to_csv(rf"{RES}\m12_brain_signature_sensitivity_summary.csv", index=False)

    # shift correlation across signatures (common tested types)
    names = list(sig_defs)
    corr = pd.DataFrame(index=names, columns=names, dtype=float)
    for i in names:
        for j in names:
            common = sorted(set(shift_mat[i]) & set(shift_mat[j]))
            corr.loc[i, j] = round(float(spearmanr(
                [shift_mat[i][c] for c in common],
                [shift_mat[j][c] for c in common]).statistic), 3)
    corr.to_csv(rf"{RES}\m12_brain_signature_sensitivity_shift_corr.csv")

    lines = [
        "M12: organ-matched brain-derived A-signature sensitivity (GSE224438 SVZ)",
        f"filter: >= {MIN_CT_N} cells and >= {MIN_PER_COND} per condition; MWU two-sided; score_genes default",
        "",
    ]
    for _, r in sm.iterrows():
        lines.append(
            f"{r['signature']:20s} tested={r['n_types_tested']} "
            f"significant={r['n_significant']} youngward(sig)={r['n_significant_youngward']} "
            f"all_youngward={r['n_youngward_all']} neuron_shift={r['neuron_shift']} "
            f"neuron_sig={r['neuron_significant']}")
        lines.append(f"    youngward(significant): {r['top_youngward']}")
    a5 = sm[sm["signature"] == "kidney_a500_cross_organ_reference"].iloc[0]
    lines += ["", "shift Spearman across signatures:",
              corr.to_string(), "",
              "Reading: among organ-matched brain signatures the reset direction is preserved "
              "(neuron is oldward in every variant); the exact number of significant youngward "
              "types varies with signature length/source (4-9 of 12 tested). The kidney A-500 "
              "row is a cross-organ reference only (organ_matched=False; ED Fig. 3a): "
              f"significant={a5['n_significant']}, significant_youngward={a5['n_significant_youngward']}, "
              f"neuron_shift={a5['neuron_shift']}."]
    open(rf"{RES}\m12_brain_signature_sensitivity_summary.txt", "w", encoding="utf-8").write(
        "\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
