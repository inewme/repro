# Pre-registered external test: GSE276656 mPFC engram OSK partial reprogramming (Neuron 2026)

**Frozen:** 2026-12-30, before any expression value or A-signature score for GSE276656 was computed.

## Data and arms
- GEO GSE276656: single-nucleus multiome (snRNA-seq + snATAC-seq) of mouse mPFC; 10 RNA samples.
- Primary arms: `AD_GFP` (APP/PS1 + GFP; GSM8503732, GSM8503733, GSM8503734; n = 3 mice) vs `AD_OSK` (APP/PS1 + OSK; GSM8503735, GSM8503736, GSM8503737, GSM8503738; n = 4 mice). `CON_GFP` (WT + GFP; n = 3) is not required for the primary contrast and is not used in the primary test.
- Source paper: Berdugo-Vega et al., Neuron 2026, DOI 10.1016/j.neuron.2025.11.028. The present test is independent and not reported by the source paper.

## Frozen cell processing
- Use RNA counts from `filtered_feature_bc_matrix.h5` (Cell Ranger ARC), Gene Expression features only.
- QC (same thresholds as source code `2_QC_labelling.Rmd`): nCount_RNA 500–30,000; nFeature_RNA 200–9,000; mitochondrial fraction `^mt-` < 2%.
- Normalization: total-count 1e4, log1p (scanpy defaults).
- Infected (engram-targeted) cells: `WPRE > 0` OR `CW3SL > 0` in log-normalized expression, matching source code (`WhichCells(..., expression = WPRE > 0)` / `CW3SL > 0`). If these feature names are absent, the test is declared not testable and no surrogate marker is substituted post hoc.
- Secondary excitatory subset: infected cells with `Slc17a7 > 0` or `Slc17a6 > 0`, and `Gad1 == 0` and `Gad2 == 0`.
- A sample is included only if it has ≥ 20 infected cells; otherwise the primary test is declared not testable at the animal level (no imputation).

## Frozen A readout
- Signature: `results/brain_aging_signature.csv`, top 200 positive and top 200 negative `rho_resid_age` genes (the same frozen TMS brain aging signature used for the targeted SVZ cohort), mouse symbols present in the GSE276656 matrix.
- Scoring: `scanpy.tl.score_genes` separately on up and down lists (default ctrl_size = 50, n_bins = 25, random_state = 0), `A_sig = sig_up - sig_down` (identical to scripts/12_reprogram_brain.py). Lower A_sig = younger (aging raises A_sig).

## Frozen hypotheses and tests
- **Primary (animal-level, one-sided):** per mouse, median A_sig over infected cells. Effect = mean(AD_GFP medians) − mean(AD_OSK medians); positive means OSK shifts A toward young. Test: exact permutation over all C(7,3) = 35 assignments (one-sided p in the pre-specified youngward direction; two-sided p also reported). Alpha = 0.05. Welch t is reported descriptively.
- **Supportive only (pseudoreplicated, not primary):** pooled infected-cell Mann–Whitney U, two-sided, per group.
- **Secondary (animal-level, one-sided):** same test in the infected excitatory subset, reported with BH-FDR adjustment against the primary p (2 tests total).
- **Reporting:** every mouse/median, n cells, permutation p, Welch p, and direction. Positive support requires the primary animal-level one-sided test p < 0.05 with positive effect; otherwise the external test is negative/not supportive, regardless of cell-level p. No subgroup/outcome switching.

## Interpretation bounds
- This is an APP/PS1 disease model with mPFC engram-targeted OSK, not healthy aging and not SVZ; a result informs only whether the frozen A readout responds to targeted OSK in an independent brain cohort, not the SVZ lane-nested claim.
