"""101 (M11): deterministic number-audit of the main manuscript against frozen results.

Every headline number that appears in the abstract/Results is recomputed from the
frozen result table it came from and matched against the manuscript text
(docs/paper_nc_submission.md). The script fails (exit 1) if any value drifts or
any expected phrase disappears, so re-running after edits catches copy errors.

Outputs:
  results/m11_manuscript_number_audit.csv
  results/m11_manuscript_number_audit.txt
"""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
MD = os.environ.get("MANUSCRIPT_MD", rf"{DIR}\docs\paper_stemcells_submission.md")

# ---------------- helpers ----------------
SUP = str.maketrans({
    "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
    "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "-",
    "×": "x", "–": "-", "—": "-", "−": "-", "≥": ">=",
})


def norm(s: str) -> str:
    s = s.translate(SUP)
    return re.sub(r"\s+", " ", s)


MD_N = norm(open(MD, encoding="utf-8").read())
ROWS = []


def rd(name: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(RES, name))


def close(a: float, b: float, rel: float = 0.02) -> bool:
    return abs(a - b) <= rel * max(abs(b), 1e-300)


def add(cid: str, section: str, expected: str, actual: str, ok: bool,
        source: str, snippets=(), note: str = ""):
    miss = [s for s in snippets if norm(s) not in MD_N]
    ok_all = bool(ok) and not miss
    ROWS.append({
        "id": cid, "section": section, "expected": expected, "actual": actual,
        "claim_in_manuscript": "PASS" if not miss else "MISSING:" + " | ".join(miss),
        "value_check": "PASS" if ok else "FAIL",
        "status": "PASS" if ok_all else "FAIL",
        "source": source, "note": note,
    })


# ---------------- construction / axes ----------------
m2s = rd("m2_asig_stratified.csv")
w = m2s[m2s["ct"] == "_weighted"].set_index(["variant", "src"])["weighted_rho"]
v_avg = float(w.loc[("sig_score_avg_tie_new", "TMS_kidney")])
v_arg = float(w.loc[("sig_score_argsort_old_rep", "TMS_kidney")])
add("a_heldout_avg_tie", "A axis", "+0.27", f"{v_avg:.4f}",
    round(v_avg, 2) == 0.27, "results/m2_asig_stratified.csv",
    ["+0.27 average-tie"])
add("a_heldout_argsort", "A axis", "+0.30", f"{v_arg:.4f}",
    round(v_arg, 2) == 0.30, "results/m2_asig_stratified.csv",
    ["+0.30 original"])

m1 = rd("m1_nested_selection.csv")
nv = m1.loc[m1["variant"] == "nested_avgtie", "rho_strat_weighted_heldout"].to_numpy()
n_mean, n_sd = float(nv.mean()), float(nv.std(ddof=0))
add("a_nested_heldout", "A axis", "0.213 (+/- 0.135)",
    f"{n_mean:.3f} (+/- {n_sd:.3f})",
    abs(n_mean - 0.213) < 0.001 and abs(n_sd - 0.135) < 0.001,
    "results/m1_nested_selection.csv", ["0.213 ± 0.135"])

kid = rd("sm_anchor_kidney_v1.csv")
add("sm_kidney", "SM anchor", "4/10",
    f"{int(kid['anchor_pass'].sum())}/{len(kid)}",
    int(kid["anchor_pass"].sum()) == 4 and len(kid) == 10,
    "results/sm_anchor_kidney_v1.csv", ["kidney 4/10"])

liv = rd("gse171993_liver_mcoord.csv")
add("sm_liver_projected", "SM anchor", "5/6",
    f"{int(liv['plateau_ok'].sum())}/{len(liv)}",
    int(liv["plateau_ok"].sum()) == 5 and len(liv) == 6,
    "results/gse171993_liver_mcoord.csv", ["liver 5/6"])

livi = rd("m8_intrinsic_gradient_liver.csv")
add("sm_liver_intrinsic", "SM anchor", "6/6",
    f"{int(livi['plateau_ok'].sum())}/{len(livi)}",
    int(livi["plateau_ok"].sum()) == 6, "results/m8_intrinsic_gradient_liver.csv",
    ["6/6 intrinsic"])

heart = rd("heart_sm_anchor_v1.csv")
add("sm_heart", "SM anchor", "6/6", f"{int(heart['plateau'].sum())} estimable",
    int(heart["plateau"].sum()) == 6, "results/heart_sm_anchor_v1.csv",
    ["heart 4/4 unique types", "6/6 dataset–type combinations"])

m3 = rd("m3_retrain_all_seeds_summary.csv").set_index("version")
ov = [int(m3.loc[f"retrain_seed{i}", "overlap_with_frozen"]) for i in range(3)]
add("m_retrain_overlap", "M stability", "2/5, 3/5, 2/5", "/".join(map(str, ov)),
    ov == [2, 3, 2], "results/m3_retrain_all_seeds_summary.csv",
    ["overlap 2/5, 3/5, 2/5"])
top1 = m3.loc[[f"retrain_seed{i}" for i in range(3)], "top1_abs_corr"].astype(float)
t_lo, t_hi = top1.min(), top1.max()
add("m_retrain_top1", "M stability", "0.555-0.642 vs 0.557",
    f"{t_lo:.4f}-{t_hi:.4f} vs {m3.loc['frozen(seed0_VAE)','top1_abs_corr']}",
    abs(t_lo - 0.555) <= 0.0006 and abs(t_hi - 0.642) <= 0.0006,
    "results/m3_retrain_all_seeds_summary.csv", ["0.555-0.642", "0.557"])
asig = m3.loc[[f"retrain_seed{i}" for i in range(1, 3)], "asig_weighted_rho"].astype(float)
add("m_retrain_asig", "M stability", "0.2675-0.2767 vs 0.2697",
    f"{asig.min():.4f}-{asig.max():.4f} vs {m3.loc['frozen(seed0_VAE)','asig_weighted_rho']}",
    round(asig.min(), 4) == 0.2675 and round(asig.max(), 4) == 0.2767,
    "results/m3_retrain_all_seeds_summary.csv", ["0.2675-0.2767", "0.2697"])

esc = rd("m_escape_gse106340.csv")
d0 = float(esc[(esc["route"] == "serum") & (esc["tp"] == "D0")]["escape_median"].iloc[0])
d8 = float(esc[(esc["route"] == "serum") & (esc["tp"] == "D8")]["escape_median"].iloc[0])
ipsc = float(esc[esc["tp"] == "iPSC"]["escape_median"].iloc[0])
thr = float(esc["identity_loss_thresh_20pct_iPSC"].iloc[0])
add("m_escape", "M escape", "D0 1.41, D8 3.63, iPSC 3.35, thr 0.67",
    f"{d0:.2f}, {d8:.2f}, {ipsc:.2f}, {thr:.2f}",
    round(d0, 2) == 1.41 and round(d8, 2) == 3.63 and round(ipsc, 2) == 3.35
    and round(thr, 2) == 0.67, "results/m_escape_gse106340.csv",
    ["1.41", "3.63", "3.35", "0.67"])

# ---------------- SVZ targeted cohort ----------------
rp = rd("reprogram_a_axis_brain_v1.csv")
tested = rp[rp["reprog_vs_old_p"].notna()]
sig = tested[tested["reprog_vs_old_p"] < 0.05]
young = int((sig["shift_to_young"] > 0).sum())
oldward = int((sig["shift_to_young"] < 0).sum())
add("svz_8_of_12", "SVZ", "8/12 tested; 9/12 p<0.05; neurons oldward",
    f"{young}/{len(tested)}; {len(sig)}/{len(tested)}; oldward={oldward}",
    len(tested) == 12 and len(sig) == 9 and young == 8 and oldward == 1,
    "results/reprogram_a_axis_brain_v1.csv",
    ["eight significant youngward types",
     "one significant oldward (neurons)"])
mg = rp.loc[rp["ct"] == "microglia"].iloc[0]
qn = rp.loc[rp["ct"] == "qNSC"].iloc[0]
neu = rp.loc[rp["ct"] == "neuron"].iloc[0]
add("svz_microglia", "SVZ", "p=1.2e-15, shift 0.35",
    f"p={mg['reprog_vs_old_p']:.2e}, shift={mg['shift_to_young']:.3f}",
    close(mg["reprog_vs_old_p"], 1.17e-15) and round(mg["shift_to_young"], 2) == 0.35,
    "results/reprogram_a_axis_brain_v1.csv", ["microglia p = 1.2x10-15"])
add("svz_progenitors", "SVZ", "+3.6 SD", f"{qn['shift_to_young']:.3f}",
    round(qn["shift_to_young"], 1) == 3.6,
    "results/reprogram_a_axis_brain_v1.csv", ["qNSC (+3.61 SD)"])
add("svz_neuron", "SVZ", "negative shift", f"{neu['shift_to_young']:.3f}",
    neu["shift_to_young"] < 0, "results/reprogram_a_axis_brain_v1.csv",
    ["one significant oldward (neurons)"])

sc = rd("score_system_v1.csv")
add("svz_overshoot", "SVZ", "5/11 if overshoot unsafe",
    f"{int((sc['safe_window'] & ~(sc['reprog_median'] < sc['young_median'])).sum())}/{len(sc)}",
    int((sc["safe_window"] & ~(sc["reprog_median"] < sc["young_median"])).sum()) == 5,
    "results/m16_overshoot_sensitivity.csv",
    ["sensitivity analysis gives 5/11"])
add("svz_safe_window", "SVZ", "7/11",
    f"{int(sc['safe_window'].sum())}/{len(sc)}",
    int(sc["safe_window"].sum()) == 7 and len(sc) == 11,
    "results/score_system_v1.csv", ["7/11"])

m2b = rd("m2b_animal_level_svz.csv")
main = m2b[m2b["min_cells_per_animal_ct"] == 10]
keep = int((main["verdict_vs_celllevel"] == "保持").sum())
mgb = main.loc[main["unit"] == "microglia"].iloc[0]
add("svz_per_mouse", "SVZ", "6/9; microglia p=0.0022",
    f"{keep}/{len(main)}; p={mgb['mwu_p_two']:.4f}",
    keep == 6 and len(main) == 9 and abs(mgb["mwu_p_two"] - 0.0022) < 1e-4,
    "results/m2b_animal_level_svz.csv", ["6/9", "p = 0.0022"])

m15 = rd("m15_animal_level_primary.csv")
m15est = m15[m15["animal_level_shift_SD"].notna()]
mg15 = m15.loc[m15["cell_type"] == "microglia"].iloc[0]
qn15 = m15.loc[m15["cell_type"] == "qNSC"].iloc[0]
add("svz_mouse_primary", "SVZ", "8/12 estimable; 8/8 youngward; 1/8 q<0.05",
    f"{len(m15est)}/12 estimable; {int((m15est['animal_level_shift_SD']<0).sum())}/{len(m15est)} youngward; "
    f"{int(m15['animal_significant_q05'].sum())}/{len(m15est)} q<0.05; "
    f"microglia eff={mg15['animal_level_shift_SD']:.3f}, CI={mg15['animal_ci95_lo']:.3f}..{mg15['animal_ci95_hi']:.3f}, "
    f"q={mg15['bh_q']:.3f}; qNSC eff={qn15['animal_level_shift_SD']:.3f}, p={qn15['perm_p_two']:.3f}, q={qn15['bh_q']:.3f}",
    len(m15est) == 8 and int((m15est["animal_level_shift_SD"] < 0).sum()) == 8
    and int(m15["animal_significant_q05"].sum()) == 1
    and round(mg15["animal_level_shift_SD"], 3) == -0.237
    and round(mg15["bh_q"], 3) == 0.018,
    "results/m15_animal_level_primary.csv",
    ["8/12 estimable", "8/12 estimable types shifted youngward",
     "effect -0.237 SD, 95% CI -0.366 to -0.107", "q = 0.018",
     "quiescent neural progenitors nominal"])

sd = rd("gse224438_signatures_diff.csv").set_index("signature")
ifn = sd.loc["sig_inflammation_ifn"]
pro = sd.loc["sig_proliferation"]
sen = sd.loc["sig_senescence"]
add("svz_ifn", "SVZ", "delta +0.010, p=4.6e-17",
    f"delta {ifn['delta']:.3f}, p={ifn['p_mw']:.2e}",
    round(ifn["delta"], 3) == 0.010 and close(ifn["p_mw"], 4.6e-17),
    "results/gse224438_signatures_diff.csv",
    ["Δ = +0.010, p < 10-16"])
add("svz_proliferation", "SVZ", "delta +0.048, p=1.6e-20",
    f"delta {pro['delta']:.3f}, p={pro['p_mw']:.2e}",
    round(pro["delta"], 3) == 0.048 and close(pro["p_mw"], 1.6e-20),
    "results/gse224438_signatures_diff.csv",
    ["Δ = +0.048, p < 10-16"])
add("svz_senescence", "SVZ", "p=0.79", f"{sen['p_mw']:.3f}",
    round(sen["p_mw"], 2) == 0.79, "results/gse224438_signatures_diff.csv",
    ["did not (p = 0.79)"])

m4 = rd("m4_lane_robust_reset.csv")
base = m4[m4["variant"] == "base_frozen"]
keep_n = int((base["verdict"] == "保持").sum())
rev_n = int((base["verdict"] == "反转").sum())
add("svz_lane_audit", "SVZ", "10/11, no reversals",
    f"{keep_n}/{base['unit'].nunique()}, reversals={rev_n}",
    keep_n == 10 and base["unit"].nunique() == 11 and rev_n == 0,
    "results/m4_lane_robust_reset.csv",
    ["preserved 10/11 verdicts"])

# ---------------- whole-body blind test ----------------
b = rd("blindtest_wholebody_v1.csv")
g = b.groupby("cohort")
n1, n2 = int(len(g.get_group("cohort1"))), int(len(g.get_group("cohort2")))
r1, r2 = int(g.get_group("cohort1")["A_reset_ok"].sum()), int(g.get_group("cohort2")["A_reset_ok"].sum())
pmin = float(b["reprog_vs_old_p"].min())
add("blind_reset", "Blind test", "0/5 and 0/7", f"{r1}/{n1} and {r2}/{n2}",
    n1 == 5 and n2 == 7 and r1 == 0 and r2 == 0, "results/blindtest_wholebody_v1.csv",
    ["0/5 and 0/7"])
add("blind_pmin", "Blind test", "0.069", f"{pmin:.4f}",
    round(pmin, 3) == 0.069, "results/blindtest_wholebody_v1.csv", ["0.069"])

# ---------------- sustained 4F ----------------
g14 = rd("gse144600_liver_validation.csv")
add("four_f", "Sustained 4F", "4/4, cost 0.85-2.86, shift 0.86-1.71",
    f"{int((g14['frame_judgement']=='identity_break').sum())}/{len(g14)}, "
    f"cost {g14['identity_cost'].min():.2f}-{g14['identity_cost'].max():.2f}, "
    f"shift {g14['A_axis_shift_SD'].min():.2f}-{g14['A_axis_shift_SD'].max():.2f}",
    int((g14["frame_judgement"] == "identity_break").sum()) == 4
    and round(g14["identity_cost"].min(), 2) == 0.85
    and round(g14["identity_cost"].max(), 2) == 2.86
    and round(g14["A_axis_shift_SD"].min(), 2) == 0.86
    and round(g14["A_axis_shift_SD"].max(), 2) == 1.71,
    "results/gse144600_liver_validation.csv",
    ["all four liver types were identity-breaking", "0.85-2.86", "+0.86 to +1.71"])

# ---------------- Perturb-seq ----------------
pm = rd("perturbseq_tf_framework_map.csv")
calls = pm["safety_call"].value_counts().to_dict()
add("perturb_calls", "Perturb-seq", "371; 42 safe; 6 break; 323 no reset; 4 validated",
    f"{len(pm)}; {calls.get('safe')}; {calls.get('identity_break')}; "
    f"{calls.get('no_reset')}; {int(pm['paper_validated'].sum())}",
    len(pm) == 371 and calls.get("safe") == 42 and calls.get("identity_break") == 6
    and calls.get("no_reset") == 323 and int(pm["paper_validated"].sum()) == 4,
    "results/perturbseq_tf_framework_map.csv",
    ["371 perturbations", "42 fell in the safe window (29 at FDR), 6 were identity-breaking, and 323 failed to reset",
     "four experimentally"])
m8b = open(os.path.join(RES, "m8b_safe_window_fdr_summary.txt"), encoding="utf-8").read()
e_null = float(re.search(r"E_null = ([0-9.]+)", m8b).group(1))
p_add1 = float(re.search(r"add-one p = ([0-9.]+)", m8b).group(1))
prec = float(re.search(r"precision = 1 .*?= ([0-9.]+)%", m8b).group(1))
add("perturb_null", "Perturb-seq", "expected 9.2, p=0.001, precision 78%",
    f"expected {e_null:.2f}, p={p_add1:.4f}, precision {prec:.2f}%",
    close(e_null, 9.2) and p_add1 == 0.001 and round(prec, 0) == 78,
    "results/m8b_safe_window_fdr_summary.txt",
    ["9.2 calls", "P(n_safe >= 42) = 0.001", "0.78"])

# ---------------- GTEx / macaque / human ----------------
gt = rd("gtex_tissue_rhos.csv")
ga = rd("m7_gtex_positive_units_batch_audit.csv")
possig = set(gt.loc[gt["sig_pos"], "smtsd"])
surv = int((ga[ga["smtsd"].isin(possig)]["status"].str.contains("存活")).sum())
br = rd("gtex_brain_regions.csv")
add("gtex", "GTEx", "46; 15 pos; 5 neg; 26/46; 12/15; brain 11/11/9",
    f"{len(gt)}; {int(gt['sig_pos'].sum())}; {int(gt['sig_neg'].sum())}; "
    f"{int((gt['rho']>0).sum())}/{len(gt)}; {surv}/15; "
    f"{len(br)}/{(br['rho']>0).sum()}/{int((br['q']<0.05).sum())}",
    len(gt) == 46 and int(gt["sig_pos"].sum()) == 15 and int(gt["sig_neg"].sum()) == 5
    and int((gt["rho"] > 0).sum()) == 26 and surv == 12
    and len(br) == 11 and int((br["rho"] > 0).sum()) == 11 and int((br["q"] < 0.05).sum()) == 9,
    "results/gtex_tissue_rhos.csv; m7_gtex_positive_units_batch_audit.csv; gtex_brain_regions.csv",
    ["15 positive- vs 5 negative-significant", "26/46 positive",
     "12/15 positive units batch-robust", "11 regions all positive, 9 significant"])

mt = rd("task47_tissue_rhos.csv")
add("macaque", "Macaque", "32; 26/32 pos; 14 sig",
    f"{len(mt)}; {int((mt['rho']>0).sum())}/{len(mt)}; {int((mt['q']<0.05).sum())}",
    len(mt) == 32 and int((mt["rho"] > 0).sum()) == 26 and int((mt["q"] < 0.05).sum()) == 14,
    "results/task47_tissue_rhos.csv", ["26/32 units positive, 14 significant"])

pl = rd("plasma_proteome_axis_summary.csv").set_index("module")
mhc = pl.loc["MHC2_axis"]
add("plasma_mhc2", "Human plasma", "z=9.5, p=7.5e-22, 5/5 q<0.05",
    f"z={mhc['stouffer_z_up']:.2f}, p={mhc['p_stouffer_up']:.2e}, n_q={int(mhc['n_q_lt_0.05'])}",
    round(mhc["stouffer_z_up"], 1) == 9.5 and close(mhc["p_stouffer_up"], 7.5e-22)
    and int(mhc["n_q_lt_0.05"]) == 5,
    "results/plasma_proteome_axis_summary.csv", ["z = 9.5, p < 10-16"])

pfc = rd("gse291605human_pfc_myeloid_aging.csv")
pfc_mg = pfc[pfc["cell_type"] == "microglial cell"].iloc[0]
wb = rd("gse291605_wholebrain_ct_aging.csv")
wmg = wb[(wb["cell_type"] == "microglia") & wb["region"].str.contains("Ventrolateral")].iloc[0]
wast = wb[(wb["cell_type"] == "astrocyte") & wb["region"].str.contains("Ventrolateral")].iloc[0]
wb31 = rd("gse291605_wholebrain_donor_aging.csv")["gsm"].nunique()
rob = open(os.path.join(RES, "robustness_summary.csv"), encoding="utf-8").read()
add("human_pfc", "Human brain", "423 donors; microglia z=2.93 p=3.4e-3",
    f"423 donors (summary); z={pfc_mg['stouffer_z']:.2f}, p={pfc_mg['stouffer_p']:.4f}",
    "423 donors" in rob and round(pfc_mg["stouffer_z"], 2) == 2.93
    and close(pfc_mg["stouffer_p"], 3.37e-3),
    "results/gse291605human_pfc_myeloid_aging.csv",
    ["423 donors", "z = 2.93, p = 3.4x10-3"])
add("wholebrain", "Human brain", "31 donors; microglia 0.73 p=2.8e-4; astro 0.59 p=4.6e-3",
    f"{wb31} donors; {wmg['donor_rho']:.3f} p={wmg['donor_p']:.2e}; "
    f"{wast['donor_rho']:.3f} p={wast['donor_p']:.2e}",
    wb31 == 31 and round(wmg["donor_rho"], 2) == 0.73
    and close(wmg["donor_p"], 2.8e-4) and round(wast["donor_rho"], 2) == 0.59
    and close(wast["donor_p"], 4.6e-3),
    "results/gse291605_wholebrain_ct_aging.csv",
    ["31 donors", "0.73, p = 2.8x10-4", "0.59, p = 4.6x10-3"])

cb = rd("clock_bridge_tests.csv").set_index("test")
meth = rd("methylation_pairing_gse295416.csv").set_index("test")
r1v = cb.loc["E2_clock1_vs_A_axis"]
a_ax = meth.loc["RNA_A_axis_aging"]
m_age = meth.loc["methAgeScore_aging"]
cross = meth.loc["methAgeScore_vs_Aaxis"]
add("methylome", "Methylome", "A axis p=3.7e-5; meth age p=1.8e-7; cross rho=0.83",
    f"A p={a_ax['p']:.2e}; age p={m_age['p']:.2e}; cross rho={cross['spearman_rho']:.3f} p={cross['p']:.2e}; "
    f"clock1 rho={r1v['spearman']:.3f}",
    close(a_ax["p"], 3.75e-5) and close(m_age["p"], 1.82e-7)
    and close(cross["p"], 1.96e-5) and round(cross["spearman_rho"], 2) == 0.83,
    "results/methylation_pairing_gse295416.csv; clock_bridge_tests.csv",
    ["in-sample methylation score p = 1.8x10-7", "p = 3.7x10-5", "ρ = 0.83"])

prd = rd("prediction_matrix.csv")
vc = prd["verdict"].value_counts().to_dict()
add("prediction_matrix", "Predictions", "11 supported, 5 partial, 5 falsified/undecidable",
    f"{vc.get('支持')}, {vc.get('部分')}, {vc.get('证伪/不可判定')}",
    len(prd) == 21 and vc.get("支持") == 11 and vc.get("部分") == 5
    and vc.get("证伪/不可判定") == 5,
    "results/prediction_matrix.csv",
    ["11 predictions were supported, 5 partial and 5 falsified or undecidable"])

# natural variation anchor
a2 = rd("a2_threshold_natural_variation.csv")
svz = a2[a2["dataset"] == "SVZ_targeted"]
bm = svz[(svz["analysis"] == "between_mouse_variation") & (svz["group"] == "old_control")]["value_sd"]
bm_med = float(bm.median())
dr = svz[(svz["analysis"] == "natural_aging_drift")
         & (svz["metric"] == "own_drift_young_vs_old_mean")
         & (svz["group"] == "old_vs_young")]["value_sd"].abs().median()
nc = svz[(svz["analysis"] == "natural_identity_cost")
         & (svz["metric"] == "natural_identity_cost")
         & (svz["group"] == "young_as_intervention")]["value_sd"]
nc_med = float(nc.abs().median())
nc_ge = int((nc.abs() >= 0.5).sum())
add("natural_anchor", "Threshold anchor", "2.0x; 2.2x; 1.4x; 3/11",
    f"{0.5/bm_med:.2f}x; {0.5/dr:.2f}x; {0.5/nc_med:.2f}x; {nc_ge}/{len(nc)}",
    round(0.5 / bm_med, 1) == 2.0 and round(0.5 / dr, 1) == 2.2
    and round(0.5 / nc_med, 1) == 1.4 and nc_ge == 3 and len(nc) == 11,
    "results/a2_threshold_natural_variation.csv",
    ["2.0x the between-mouse SD", "2.2x median natural ageing drift",
     "1.4x median natural ageing identity cost", "3/11"])

# brain-signature sensitivity (M12), organ-matched rows only for the 4-9 range
m12 = rd("m12_brain_signature_sensitivity_summary.csv")
m12c = rd("m12_brain_signature_sensitivity_shift_corr.csv").set_index("Unnamed: 0")
m12o = m12[m12["organ_matched"].astype(str).str.lower() == "true"]
corr_200_500 = float(m12c.loc["brain_top200", "brain_top500"])
add("brain_signature_sensitivity", "SVZ", "12 tested; 4-9 youngward; neuron oldward; rho 0.965",
    f"{m12o['n_types_tested'].max()} tested; {int(m12o['n_significant_youngward'].min())}-"
    f"{int(m12o['n_significant_youngward'].max())} youngward; "
    f"neuron shifts {m12o['neuron_shift'].min():.3f} to {m12o['neuron_shift'].max():.3f}; "
    f"corr={corr_200_500:.3f}",
    m12o["n_types_tested"].max() == 12 and m12o["n_significant_youngward"].min() == 4
    and m12o["n_significant_youngward"].max() == 9 and (m12o["neuron_shift"] < 0).all()
    and round(corr_200_500, 3) == 0.965,
    "results/m12_brain_signature_sensitivity_summary.csv; m12_..._shift_corr.csv",
    ["4-9 significant youngward types of 12", "ρ = 0.965"])
a5 = m12[m12["signature"] == "kidney_a500_cross_organ_reference"].iloc[0]
corr_a5_200 = float(m12c.loc["kidney_a500_cross_organ_reference", "brain_top200"])
add("kidney_a500_reference", "SVZ", "7/12 youngward; rho 0.105; neuron flips",
    f"{int(a5['n_significant_youngward'])}/12; rho={corr_a5_200:.3f}; "
    f"neuron_shift={a5['neuron_shift']:.3f}",
    int(a5["n_significant_youngward"]) == 7 and round(corr_a5_200, 3) == 0.105
    and a5["neuron_shift"] > 0,
    "results/m12_brain_signature_sensitivity_summary.csv; m12_..._shift_corr.csv",
    ["kidney A-500 reference gave 7/12 significant youngward types",
     "ρ = 0.105", "reversed neurons"])

# animal-level spatial secondary analysis (M13)
m13 = rd("m13_spatial_mouse_level_tests.csv").set_index("endpoint")
comp = m13.loc["COMPOSITE_allcells"]
maj = m13.loc["COMPOSITE_major_unweighted"]
add("spatial_animal_level", "Spatial", "effect +0.050, p=0.043 one-sided, 0.086 two-sided, major p=0.40",
    f"effect={comp['effect_ctrl_minus_reprog']:.4f}, p1={comp['perm_p_one_sided']:.4f}, "
    f"p2={comp['perm_p_two_sided']:.4f}, major_p1={maj['perm_p_one_sided']:.4f}",
    round(comp["effect_ctrl_minus_reprog"], 3) == 0.050
    and round(comp["perm_p_one_sided"], 3) == 0.043
    and round(comp["perm_p_two_sided"], 3) == 0.086
    and round(maj["perm_p_one_sided"], 2) == 0.40,
    "results/m13_spatial_mouse_level_tests.csv",
    ["+0.050 A-signature units", "p = 0.043", "two-sided 0.086",
     "n = 4 per group"])

# ---------------- write ----------------
out = pd.DataFrame(ROWS)
out.to_csv(os.path.join(RES, "m11_manuscript_number_audit.csv"), index=False)
lines = [
    "M11: main-manuscript number audit against frozen result tables",
    f"manuscript: {MD}",
    f"checks: {len(out)}; PASS: {(out['status']=='PASS').sum()}; FAIL: {(out['status']=='FAIL').sum()}",
    "",
]
for _, r in out.iterrows():
    lines.append(f"[{r['status']}] {r['id']:20s} expected={r['expected']} | actual={r['actual']} | "
                 f"claim={r['claim_in_manuscript']} | source={r['source']}")
if (out["status"] == "FAIL").any():
    lines.append("")
    lines.append("FAILED CHECKS:")
    for _, r in out[out["status"] == "FAIL"].iterrows():
        lines.append(f"  {r['id']}: expected {r['expected']}, actual {r['actual']}, "
                     f"claim {r['claim_in_manuscript']}")
open(os.path.join(RES, "m11_manuscript_number_audit.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
raise SystemExit(0 if (out["status"] == "PASS").all() else 1)
