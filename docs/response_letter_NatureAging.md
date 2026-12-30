# Response to Reviewers — Manuscript: Maturation and aging are separable axes of the single-cell transcriptome, and their decomposition defines an operational safety window for partial reprogramming

**Manuscript type:** Article, *Nature Aging* · **Decision:** Major Revision · **Response date:** December 2026

Dear Editor,

We thank the reviewers for an unusually rigorous reading of the manuscript and for a report that is, in effect, an audit protocol. We have accepted every requested analysis, and every number quoted below is taken from frozen audit outputs in the versioned analysis repository (script and results-file paths given where applicable). The revision contains eight substantive classes of change:

1. **Three claims were downgraded to match their evidence.** The regulatory-partition claim is restated as "identity elements are chromatinically age-invariant; a drift–identity regulatory partition is not supported in either organ tested" (M3); the spatial MERFISH experiment is recharacterized as directional concordance rather than replication, with mouse-level inference and a panel-sampling null (M5); the cross-species conservation claim is explicitly qualified as a composition-dominated immune–inflammatory bulk core (M7).
2. **The threshold-calibration narrative was withdrawn as circular** and the 0.5 SD window is now presented as an operational criterion, robust across 0.3–1.0 SD, with the two readouts' correlation reported (M9).
3. **Three new audits were run:** an average-tie re-audit of the identity peaks and the A-500 signature (M2), a lane×condition audit of the targeted SVZ cohort (M4), and a projection-quality plus organ-intrinsic-gradient audit of the SM-anchor cross-organ replication (M8).
4. **The A-axis signature was re-estimated under nested selection:** held-out ρ = 0.21 ± 0.14; the previously published 0.27–0.30 are now stated in the Abstract itself to be in-sample upper bounds (M1).
5. **The Perturb-seq concordance was made auditable:** "blind" is disclosed as procedural and label-blind — the scoring pipeline was frozen on 2026-12-02, which postdates the Sengstack et al. PNAS publication of 2026-01-09 — and a deflation sensitivity shows the interferon axis contributes zero genes to the scoring signature, with all four validated calls unchanged after removing every interferon/MHC-II/target-axis overlap gene (M6).
6. **Two symmetric M7 additions:** a batch-residualization audit of the 15 GTEx positive units (12/15 survive, 15/15 direction preserved) and a signature-lineage table that terminates the reuse of "interferon/MHC-II axis" across distinct objects.
7. **The methylome–transcriptome section was compressed** to a single paragraph with the clamp caveat stated first (M10).
8. **Figure restructuring** to Nature Aging format: main set consolidated from 8 to 6 figures by script-level re-assembly (mapping and assembly script in `figures_restructure/`); main-text references and captions renumbered; the Extended Data set likewise consolidated from 14 to 10 figures, with withdrawn content cleared and captions synchronized (M11; complete).

Section references below ("§1–§7") follow the revised manuscript's Results sections; Methods subsections are named. Where a reviewer-requested item is still outstanding it is listed in "Remaining items" at the end rather than glossed over.

---

## Major concerns

### M1 — A-axis signature selection leakage and the missing cross-platform validation

**Reviewer point 1:** The A-axis signature was selected on the full TMS kidney sample and evaluated on the same cells (ρ = 0.30 is optimistically biased), the designated cross-platform dataset (GSE153562) carries no reported statistic, and the bulk whole-lifespan correlations include the developmental segment outside the A axis's domain.

**Response:** All three gaps are closed, and the close of the first one changes a headline number. (1) *Cross-platform*: GSE153562 now appears in the main text: the pooled donor-level correlation is at noise level under both tie conventions (+0.056 original convention; −0.072 average-tie; n = 7 samples across three age points), with within-type correlations positive in proximal tubule (+0.19), collecting duct (+0.09), TAL (+0.10) and endothelium (+0.08) and negative in macrophage (−0.07, the pre-registered immune-exception direction); we state explicitly that the cross-platform evidence supports directionality in epithelial/endothelial compartments only. (2) *Nested selection* (scripts/69b_m1_nested_selection.py; results/m1_nested_selection.csv): with GroupShuffleSplit by mouse.id (4 folds), per-fold re-selection of the top-500 signature on training mice only (average-tie ranks, per-fold residualization; held-out mice excluded from all fitting), the held-out stratified-weighted ρ is **0.213 ± 0.135** (pooled 0.254 ± 0.183). The leak decomposition attributes the total optimism of the full-set estimate (0.270 → 0.213, +0.057) mainly to fold-to-fold signature-selection drift (+0.072) rather than score-level evaluation overlap (−0.015); fold 3, whose test mice span only 18–30 months, collapses for all variants, so the mean must be read with its fold-composition limits. We now state plainly that **0.27–0.30 are in-sample upper bounds** carrying roughly 20–25% optimism. (3) *Bulk adult segment*: where the 2–904-day correlations are quoted we now note that these whole-lifespan amplitudes include the developmental segment, in which M-axis variance dominates; the adult-segment (≥90 days) transfer result now reported in the main text is that of the pan-organ bulk core (4/4 tissues, ρ = 0.87–0.95, against a pre-registered ≥3/4 criterion).

**Changes in the manuscript:** Abstract (nested-selection sentence: "yields ρ = 0.21 ± 0.14, confirming that the 0.27–0.30 values are in-sample upper bounds carrying roughly 20–25% optimism"); §1 (GSE153562 paragraph with both tie conventions and within-type directions; adult-segment caveat for GSE167665); Methods "A axis" (nested-selection protocol, per-fold re-selection, decomposition).

### M2 — Estimator audit coverage: identity peaks and A-signature ranking

**Reviewer point 2:** The argsort tie-handling audit that withdrew the kidney drift peaks did not cover the identity-peak age-stability criterion or the A-axis signature ranking, which share the same biased rank estimator.

**Response:** Both objects were re-audited under the corrected estimator (average-tie `rankdata` plus covariates: cell-type dummies and log1p detected-peak count; scripts 68/68b; results/m2_*.csv), with bit-exact replication of the old pipelines first. **Identity peaks are stable:** 533 rows/374 unique peaks → 531/373; unique-peak Jaccard **0.997** (row-level 0.996; 11 of 13 cell types unchanged); one peak is removed (chr2:32712731-32713653, argsort ρ +0.062 → average-tie +0.314) and one is restored (chr17:39843043-39843774, |ρ| 0.305 → 0.124); the cCRE-depletion statistic is effectively unchanged (93.3% overlap vs 99.5% background; Fisher p = 4.1×10⁻²⁹ → 3.8×10⁻²⁹). The audit also surfaced and disclosed a **column-misalignment bug** in the archived per-peak ρ_age table (sorted |ρ| values written by position rank): because every misaligned value had |ρ| < 0.3, the stability criterion had degenerated into a detection-rate filter for the archived set — set membership was unaffected, and this is now disclosed and fixed at source. **The A-500 signature is stable at set level:** 460/500 genes shared (merged Jaccard 0.852; up 0.778 / down 0.872), **zero sign flips** among the original top 500, all exchanges confined to the |ρ| ≈ 0.17 boundary; the stratified-weighted TMS correlation moves 0.296 → 0.270 (pooled 0.329 → 0.314). Two consequences are reported rather than smoothed over: the GSE153562 held-out value moves from +0.056 to −0.072 under average-tie — both conventions are at noise level and the "held-out directional consistency" wording has been weakened accordingly (see M1) — and both tie conventions are now reported side by side wherever ρ-ranked quantities appear.

**Changes in the manuscript:** §2 (average-tie re-audit paragraph with Jaccard, bug disclosure and 460/500); §1 (both conventions quoted); Methods "Regulatory-element analysis (scATAC)" (post-revision re-audit, per-script tie conventions, bug chain); Methods "A axis" (average-tie estimate reported).

### M3 — Regulatory-layer claim exceeds its evidence

**Reviewer point 3:** After the drift-peak withdrawal and the pre-registered liver negative, only age-invariance of identity elements survives, so the Abstract's "map onto distinct regulatory layers" and the Results heading claiming a regulatory partition overstate the evidence.

**Response:** We agree, and the claim has been downgraded to exactly the neutral formulation the reviewer proposed. The Abstract now reads: "the regulatory correlate of the decomposition that survives scrutiny is the chromatinic age-invariance of cell-identity elements, whereas organ-level chromatin aging, where testable, acts predominantly through cell-composition change—and a drift-versus-identity regulatory partition is not supported in either organ tested." The liver pre-registered negative (partition separability p = 0.89; directional enrichment 0/4; opposite-sign cCRE behaviour between the two organs) is elevated from a background note to **a formal boundary of the framework**, stated in the text as such ("reported here as a formal boundary of the framework rather than a background negative"), including the two-organ cCRE sign contrast with its coverage caveat.

**Changes in the manuscript:** Abstract (sentence quoted above); §2 heading ("Identity elements are chromatinically age-invariant; a drift–identity regulatory partition is not supported (Fig. 1d–f)"); §2 closing paragraph (framework-boundary statement); Fig. 1 caption (d–f panels now captioned as chromatinic age-invariance of identity peaks, with the partition "reported as not supported in kidney (estimator audit) and liver (pre-registered negative, Extended Data Fig. 12)").

### M4 — Batch confounding symmetry between the blind-test failure and the positive main result

**Reviewer point 4:** If the whole-body cohorts' failures are read through their lane confound, the targeted SVZ cohort's own condition×lane structure must be disclosed and the A-reset retested with lane accounted for before attributing the contrast to delivery route.

**Response:** We did exactly this audit (scripts/69_m4_lane_condition_audit.py; results/m4_lane_robust_reset.csv, m4_lane_condition_crosstab.csv), with condition labels verified along two independent paths (local SOFT parsing and per-sample GEO web check of GSM7022371–76). **Design disclosure:** the targeted cohort's six lanes are each 100% single-condition — young L1/L4, old L2/L5, reprogrammed L3/L6 — balanced **2/2/2 at lane level** in alternating order, but with conditions **fully nested in lanes**, so cell-level lane and condition effects are not separable; post-QC sizes are also uneven (young reference dominated by lane 4: 9,847 vs 1,471 reprogrammed cells in lane 3). This is not a fully confounded design (two lanes per condition) but a nested one, and we say so. **Retest:** within adjacent old-vs-reprogrammed lane pairs, per-type contrasts preserved the verdict in **10 of 11 types with zero reversals** (ependymal, a near-zero-effect type at |orig| = 0.07, weakens); for the strongest-resetting types the lane/condition effect ratios are 0.15–0.49 (qNSC 0.15, neuron 0.20, microglia 0.49), so lane effects cannot account for the reset direction, while ratios ≥ 1 occur only for near-zero-effect types. **QC sensitivity:** across 8 QC-threshold variants, 7/8 reproduce the base verdict distribution exactly; narrow-signature variants (top100) reverse small-effect types — disclosed. The honest conclusion, now in the text, is that the reset calls remain **cohort-internal**, and the Abstract already bounds the positive claim ("in one targeted SVZ cohort"). We note the residual limitation: with two lanes per condition, the lane-pair contrast has two degrees of freedom, and a fully balanced design would require a new experiment.

**Changes in the manuscript:** Abstract ("in one targeted SVZ cohort, transient in vivo OSKM pulses preferentially reset the A axis"); §4 (new lane-audit paragraph: nesting, 10/11 preserved, ratio 0.15–0.49); Methods "SVZ targeted-cohort lane audit" (full crosstab, label verification, retest statistics, QC-variant family, cohort-internal qualifier).

### M5 — Spatial replication: inference unit and panel coverage

**Reviewer point 5:** Using 10⁵-scale cells as independent units is pseudoreplication; the valid unit is 4 v 4 mice; and the 300-gene panel covers only ~3.4% of the signature, so a panel-sampling null is needed.

**Response:** Accepted in full, and the section is retitled to match. The spatial experiment is now headed "**An independent spatial cohort: directional concordance, not confirmation.**" Three layers of inference are declared. First, the two design facts are stated up front: the panel covers 34/1,000 signature genes (25/500 up, 9/500 down, ≈3.4%), and cell-level tests are pseudoreplicated — the valid inference unit is the mouse. Second, the mouse-level Welch test (4 v 4) is now the declared primary statement: directionally consistent but powered only for large effects (excitatory neurons p = 0.026, not significant after correction across 15 types); cell-level results are demoted to exploratory. Third, the requested panel-sampling null was computed on the **full, md5-verified matrix** (1,015,177 cells × 300 genes; the file was re-downloaded from Zenodo after a local-archive truncation was found, md5 `c2add110…` verified): 1,000 random 34-gene subsets, decile-stratified to match the observed intersection's expression distribution (seed 20261210; scripts/68b_m5_spatial_panel_null_full.py; results/m5_spatial_panel_null_full.csv). Under the full-data null, **2 of 8 major types exceed the panel-sampling noise 95% interval** (excitatory neurons, empirical p = 0.004; oligodendrocytes, p = 0.022) — down from 4/8 in the truncated-subset preview, which we report transparently — while the **directional signal is preserved**: 6 of 8 major types shift toward young, 14/15 types remain directionally concordant, and identity shows no breaking (composition unchanged; marker-program shifts ≤ 0.08 SD). The experiment is accordingly bounded to directional concordance in an independent group, modality and laboratory.

**Changes in the manuscript:** Abstract ("with directional concordance in an independent spatial cohort"); §4 spatial paragraph (retitled; design facts; mouse-level primary; null result); Methods "Independent spatial replication (Sun et al. 2024; pre-registered)" (panel-null protocol, md5 re-download disclosure, 2/8 bound).

### M6 — Perturb-seq "4/4 blind" concordance: information isolation and target-axis leakage

**Reviewer point 6:** The framework-nominated target axis overlaps the interferon program and the A-signature survivors, so the 4/4 concordance could be constructive; the freeze timestamps relative to Sengstack et al. must be disclosed, a deflation sensitivity is required, and new candidates must be labelled hypothesis-generating.

**Response:** (1) *Timestamps.* We disclose this without embellishment: the IMR90 signature and scoring/verdict code were frozen on **2026-12-02** (git commits 98f5bbf, b764c04, c36bd75), which is ~10.7 months **after** the Sengstack et al. PNAS publication (**2026-01-09**). "Blind" is therefore **procedural and label-blind, not temporal**: the signature derives entirely from an independent data source (GSE201710 IMR90 replicative-senescence time course, published 2024, predating that screen's submission), and the original authors' validated list was used only as an after-the-fact evaluation label. Methods states this verbatim. (2) *Premise quantification.* The reviewer's premise does not hold in the actual scoring signature: **the interferon axis contributes zero genes** to the IMR90 top-200 signature (the closest, RSAD2, sits at up-rank 286); the MHC-II axis contributes 3 (B2M, TAP1, TAP2); of the target axis only TAP1 enters. (3) *Deflation sensitivity* (scripts/70_m6_deflation_sensitivity.py; results/m6_deflation_per_perturbation.csv): removing the union of interferon (12), MHC-II (13) and target-axis (6) genes removes 3 signature genes and leaves **all four validated positives safe** (A-shifts −0.28 to −0.19; max |ΔA-shift| = 0.008 across all 371 perturbations, Pearson r = 0.99991; permutation p = 0.001–0.006; identity costs 0.25–0.42; bootstrap CIs all exclude zero); zero verdict changes at the nominal level, and the group-level conclusion is preserved (safe vs non-resetting interferon-axis difference p = 3.8×10⁻⁴ → 4.1×10⁻⁴). The dual-track FDR reporting is retained: discovery family 3/4 (CRISPRi-STAT3 q = 0.065), validation family 4/4 (q ≤ 0.006). New candidates (CRISPRa-STAT3, −0.54 SD at identity cost 0.15; PPARGC1A; RXRB) are explicitly labelled **hypothesis-generating, awaiting functional validation**, and the target-axis suppression by CRISPRi-STAT3 is flagged as partially constructive — internal consistency, not an independent mechanistic prediction.

**Changes in the manuscript:** §6 Perturb-seq paragraphs ("'Blind' here is procedural, not temporal… timestamps in Methods"; deflation sentence; hypothesis-generating and constructive-overlap qualifiers); Methods "Perturb-seq framework mapping" (freeze timestamps, deflation protocol and result); Methods "Perturb-seq mechanism loop" (constructive-overlap note cross-reference).

### M7 — Bulk-core composition dominance and the over-unified "conserved readout"

**Reviewer point 7:** The cross-species carrier is a composition-dominated immune–inflammatory axis; "conserved" is over-extended, "interferon/MHC-II axis" names three distinct objects, the P18 SUPPORTED criterion is not stated, the positive GTEx units lack a symmetric batch audit, and the Limitations omit an interpretive asymmetry.

**Response:** All five items are implemented. (1) The Abstract now reads "**a composition-dominated immune–inflammatory bulk core of the drift axis is conserved across species**", and the Discussion adds the alternative interpretation the reviewer asked for: the brain IFN/MHC-II signals reset by OSKM **could reflect a falling immune-activation state rather than cell-autonomous rejuvenation**, consistent with the bulk core's composition dominance. (2) A **signature-lineage table** was constructed (results/m7_signature_lineage.csv, 120 pairwise overlaps + main table; Supplementary Table 2; Methods "Signature nomenclature"): the A-500 single-cell signature, pan-organ bulk core and IMR90 passage signature are near-disjoint objects (pairwise overlaps **104, 13 and 20** genes), and each interferon/MHC-II axis version (mouse-SVZ 9-gene, human Perturb-seq 12/13-gene, IMR90-intervention variant) is registered separately. (3) The **frozen P18 criterion is now quoted verbatim**: ≥10 testable units, ≥6 positive-significant units, and more positive- than negative-significant units (observed 15/5, 26/46 positive direction). (4) The **symmetric batch audit** of the positive units (results/m7_gtex_positive_units_batch_audit.csv): after within-batch residualization, **12/15 positive-significant units retain significance and 15/15 keep positive direction** (vs the GI negatives' 5 → 2), the verdict grid is unchanged (SUPPORTED, patch-verdict ROBUST), and 4 previously batch-masked positives emerge — the positive side is more batch-robust than the negative side, though batch contributes there as well, which we state. (5) The Limitations/Discussion now state the **interpretive asymmetry** explicitly: negative calls are attributed to power (macaque brain needs ρ ≥ 0.75–0.81 at 17 donors) while 31 of 46 human GTEx units are likewise non-significant.

**Changes in the manuscript:** Abstract (composition-dominated qualifier); §7 (bulk-core composition paragraph; P18 criterion sentence; symmetric-audit sentence; alternative-interpretation caveat); Discussion ("Honest negatives and limits" — asymmetry statement; immune-activation alternative); Methods "Signature nomenclature" (new subsection; lineage table = Supplementary Table 2); Methods "GTEx human age gradient (P18; pre-registered)" (frozen criterion and patches).

### M8 — SM-anchor cross-organ replication: projection semantics and cardiomyocyte evidence

**Reviewer point 8:** Plateau calls rest on scArches projections into a kidney-defined latent vocabulary of unverified quality; an organ-intrinsic gradient check, projection-quality metrics and a weaker "third organ" claim are required.

**Response:** We ran the projection-quality audit first, and it partly substantiates the concern, so the evidence hierarchy has been inverted. **Projection quality** (scripts/73_m8b_projection_quality.py): organ-mean kNN label fidelity (k = 30) is 0.38 (liver), 0.61/0.64 (heart 10x/SS2), but the identity-bearing mappings are the worst — **hepatocyte→PT 0.26** (0.22 under a pseudo-count sensitivity, so the deficit is geometric, not a counts-layer artifact), cardiomyocyte→PT 0.16/0.09, cholangiocyte→DCT 0.08 — and reference–query neighborhoods are nearly fully separated (kBET-style acceptance **0.00–0.25**), although organ-internal type structure is preserved (0.76–0.91). **Plateau validation was therefore re-anchored on organ-intrinsic gradients** (scripts/73b_m8a_intrinsic_gradient.py), bypassing the kidney M-subspace entirely: liver **6/6** types satisfy slope-ratio < 0.5 under the intrinsic gradient (versus 5/6 under projection — the lymphoid boundary moves from 0.540, a marginal failure, to 0.295, a pass, so the independent gradient strengthens the conclusion), and heart **6/6** in both versions (ratios ≤ 0.079, ≥6-fold margin; normalized-inflection differences ≤ 0.32). The manuscript now states that projected coordinates are used for cross-organ comparison only and that plateau validation rests on the intrinsic gradients; the "third organ" sentence survives only in that qualified form, alongside the standing disclosures that 10x cardiomyocytes fall below the pre-registered 100-cells-per-bin threshold (the SS2 arm supplies the cardiomyocyte estimate) and that the 8,613-cell TMS heart 10x set reduces to 7,667 adult-phase cells after filtering — both calibers are now stated in Methods.

**Changes in the manuscript:** §3 (plateau-not-projection-dependent sentence with kNN/kBET numbers; intrinsic-gradient verdicts); Methods "SM-anchor cross-organ replication (GSE171993)" (projection-quality paragraph; intrinsic-gradient re-anchoring; seed-stability disclosure); Methods "Heart SM anchor" (cell-count calibers; not-estable cardiomyocyte bin).

### M9 — 0.5 SD threshold: circular calibration and independence of the two readouts

**Reviewer point 9:** The "20% of full-escape range" argument is not mutual calibration; the identity-cost/A-shift correlation is unreported; and cross-type efficiency comparisons presuppose homogeneous SDs.

**Response:** The calibration narrative is **withdrawn**. §5 now states: "We emphasize that this is a qualitative consistency check, not a mutual calibration: the two thresholds live in different measurement spaces… and both are operational choices. We therefore present the 0.5 SD window as an operational criterion—robust in its calls across 0.3–1.0 SD… with the full-reprogramming ceiling providing an order-of-magnitude anchor rather than an independent validation"; Methods "Identity cost and safety window" carries the same retraction. On independence, the correlation between the two readouts is now reported per stratum: Spearman **ρ = −0.32** across the 11 SVZ types (−0.09 among reset-assessable types), **−0.41** across the 371 perturbations, and **+0.60** within the four sustained-4F liver types — correlated but far from collinear, so the two-dimensional map is not reducible to a one-dimensional order. On SD heterogeneity, Methods now defines reset efficiency as descriptive and states that "because the SD reference is each type's aged-control variance, cross-type efficiency comparisons implicitly assume comparable within-type SDs"; the window-membership robustness across 0.3–1.0 SD (natural gap: highest reset-passing cost 0.43 vs lowest identity-breaking cost 0.85) bounds the practical impact of that assumption.

**Changes in the manuscript:** §5 (calibration paragraph rewritten); §6 unified-map paragraph (correlations by stratum); Methods "Identity cost and safety window" (descriptive-efficiency and SD-reference statements; "order-of-magnitude anchor, not a mutual calibration").

### M10 — Methylation–transcriptome coupling section: information content

**Reviewer point 10:** A two-age-group cohort cannot test register independence; the section's cost exceeds its information; the clamp operation should be caveated first.

**Response:** The section is compressed to a single paragraph, moved to the end of §7, with full detail in Methods and Extended Data Fig. 9. The clamp caveat is now the first design fact stated ("both ages sampled after an identical hyperinsulinemic-euglycemic clamp"), and the limitation is explicit: "Because the design has only two age groups, this coupling is dominated by between-group separation and does not test the independence of the two registers." The retained content is the descriptive statement the reviewer sanctioned — in the only paired cohort, the methylation and transcriptomic aging readouts separate the same 18 animals (sample-level ρ = 0.83, p = 2×10⁻⁵; reproduced by the official Lu et al. pan-mammalian clocks at ρ = 0.83–0.86) — and the P9 retraction of the earlier decorrelation (ρ = 0.05) as a position-alignment artifact is retained with its bug-chain documentation.

**Changes in the manuscript:** §7 final paragraph ("The methylome and the A axis are strongly coupled across the cohort"); Methods "Transcriptome–methylome pairing (GSE295416 + GSE295587)" and "Official pan-mammalian clock bridge" (clamp, two-group limitation, P9 artifact chain); Extended Data Fig. 9.

### M11 — Length, structure and journal format

**Reviewer point 11:** The manuscript exceeds Article format (main text, 8 main figures, 14 ED figures); procedural audit narratives crowd the main line; the title's "defines a safe window" exceeds the evidence.

**Response:** The main text has been compressed to ~6,200 words with process-audit narrative moved to Methods and the repository documentation; result-level summaries remain in the text with pointers (e.g., estimator-audit chains are in Methods "Regulatory-element analysis"; the T1/T2 replication audits are in Methods "Replication audits"). Two new supplementary tables carry the audit density: Supplementary Table 1 (robustness summary) and Supplementary Table 2 (signature lineage). On the title/abstract issue, the Abstract now closes with the reviewer's requested qualification: "This provides an operational, data-derived safety criterion for rejuvenation therapies—**not a clinically validated margin**." **Figure restructuring is now complete**: the main set is consolidated from 8 to 6 figures by script-level re-assembly (not manual compositing): new Fig. 4 = former Figs. 4+5 (calibration ceiling and insufficient-plasticity interventions, panels a–h; a damaged panel of the former Fig. 5 was re-rendered and repaired in the process), new Fig. 5 = former Fig. 6 (human validation), new Fig. 6 = former Figs. 7+8 (blind Perturb-seq calls and cross-species/prediction matrix, panels a–h), Figs. 1–3 unchanged. Panel-level construction is documented in `figures_restructure/fig_mapping.md` (assembly script `scripts/70_main_fig_restructure.py`, re-runnable). The methylome panel was verified to already reside in Extended Data Fig. 9 (no main-figure panel carries methylation content), satisfying the M10 "move to Extended Data" request as-is. Main-text figure references and captions have been renumbered accordingly. **The Extended Data consolidation is now complete**: the ED set is consolidated from 14 to 10 figures (`new_ED_fig1–10`; mapping and synchronized captions in `figures_restructure/ed_mapping.md`; assembly script `scripts/75_ed_restructure.py`, re-runnable), and the panels carrying withdrawn content were cleared — the former ED3 closing-peak motif-scan panel was removed and replaced with identity-peak cCRE content, and the withdrawn kidney drift-peak annotation was removed from the former ED12 — so no withdrawn result remains visually represented anywhere in the figure set; the ten new captions are incorporated in the manuscript's Extended Data figure titles block. In this second revision round the intervention-gradient and bulk-core material (§4–§6, §7) was further compressed by ~390 words of process narrative, with all verdict sentences, numbers and honesty statements preserved verbatim.

**Changes in the manuscript:** Main text compression (all sections); Abstract (final sentence); Supplementary Tables 1 and 3; figure renumbering in main text and the Figure titles block (Figs. 4–6), with the six re-assembled figure files and the panel mapping in `figures_restructure/`; Extended Data consolidation to 10 figures (`new_ED_fig1–10`, `ed_mapping.md`, `scripts/75_ed_restructure.py`) with the renumbered Extended Data figure titles; §4–§6 and §7 word-count compression.

---

## Minor concerns

### m1 — Inconsistent denominators (8/9 vs 7/11)

**Reviewer point:** The reset-test and window-assessment denominators differ without definition.

**Response:** The denominators are now defined at first use: reset was tested in the **nine** types passing the pre-registered cell-count minimums, identity cost was assessable in **eleven**, and the text states that these differing denominators (9 reset-tested, 11 identity-assessed) are used consistently throughout.

**Changes in the manuscript:** §4 first paragraph.

### m2 — Sign convention for the M axis

**Reviewer point:** The M-axis sign convention invites confusion with "toward young" narratives.

**Response:** The convention is now declared once and used consistently: the M coordinate is signed **positive = embryonic/naïve** (Methods "M axis"), and "toward young" on the A axis always means a negative shift under the convention that the A axis increases with age. We kept the original convention rather than re-signing all figures, but every directional statement now parses against the declared rule.

**Changes in the manuscript:** §1; Methods "M axis" (sign-convention sentences).

### m3 — M-subspace dimension selection stability

**Reviewer point:** The choice of latent dims [0,3,10,8,1] lacks stability evidence across VAE seeds.

**Response:** We report this honestly rather than favourably (scripts/73c_m3_seed_stability.py; scripts/73d_m3_retrain_asig.py; results/m3_retrain_all_seeds_summary.csv). The selection rule itself is transparent and robust: re-derived from the frozen model it reproduces the frozen set exactly (**5/5** dimensions), and under 360 latent/input perturbation resamples the top-5 set reproduces **360/360**. But **full scVI retrains under three seeds (0/1/2)** never reproduce the frozen dimension set: overlaps **2/5, 3/5, 2/5** (Jaccard 0.25/0.43/0.25), while the developmental signal reproduces in every instance (top-|corr| **0.555–0.641** vs frozen **0.557**) and downstream A-axis estimates are tightly bounded (A-500 stratified ρ **0.2675/0.2767** across the persisted retrains versus **0.2697** frozen; spread < 0.01). Cross-instance M-coordinate consistency is **weak-to-moderate (0.24–0.30)** by the per-instance top-5 convention; the previously quoted single-seed value **0.545** was the atypical seed-0 value, and pairwise retrain–retrain correlations span **−0.10 to 0.25**. The manuscript states: "the specific latent-dimension set is retrain-sensitive (full scVI retrains under three seeds retain only 2–3 of 5 frozen dimensions, with weak-to-moderate cross-instance M-coordinate consistency), although the selection rule is robust to latent perturbations, the developmental signal reproduces in every retrain, and downstream A-axis estimates are tightly bounded (stratified ρ 0.267–0.277 across retrains versus 0.270 frozen); all downstream analyses use the single frozen model (Methods)."

**Changes in the manuscript:** §1 (disclosure sentence, three-seed numbers); Methods "SM-anchor cross-organ replication" (seed-stability paragraph with the three-seed numbers above; results/m3_retrain_all_seeds_summary.csv).

### m4 — "Orthogonality ≈ 10⁻¹⁶" is a linear-projection statement

**Reviewer point:** Nonlinear dependence between the A axis and non-M latent dimensions should be discussed so that construction orthogonality is not misread as biological independence.

**Response:** Disclosed. The maximum cross-correlation between the A axis and non-M latent dimensions (**0.31**) is now quoted in §1, and Methods "M axis" adds: "the two axes are orthogonal by construction in linear projection, and residual nonlinear dependence… (maximum cross-correlation 0.31) should not be read as biological independence."

**Changes in the manuscript:** §1; Methods "M axis".

### m5 — SVZ signature vs blind-test signature

**Reviewer point:** The main SVZ analysis and the whole-body blind test use different signatures, making their readouts incomparable.

**Response:** Disclosed rather than unified — the blind test was frozen to the main framework's parameters at the time, which used the brain aging signature (TMS brain top-200). Methods "Signature nomenclature" now states: "The main-text SVZ analysis scores reset with the A-500 signature, whereas the whole-body blind test used the brain signature…; the two are not directly comparable and the difference is disclosed where each is used."

**Changes in the manuscript:** Methods "Signature nomenclature"; Methods "External blind test" (signature frozen-parameter statement).

### m6 — scArches projection-quality metrics

**Reviewer point:** Projection quality for external datasets (SVZ, liver, heart) is unreported.

**Response:** Reported in Methods "SM-anchor cross-organ replication": kNN label fidelity by organ and mapped type, joint/within-query variants, kBET-style mixing (acceptance 0.00–0.25, near-full reference–query separation) and the pseudo-counts sensitivity — with the consequence that projected coordinates are restricted to cross-organ comparison (see M8 for numbers). SVZ scoring does not use scArches (raw-10x pipeline with frozen signature), which Methods states.

**Changes in the manuscript:** Methods "SM-anchor cross-organ replication (GSE171993)"; Methods "SVZ targeted-cohort lane audit" (processing pipeline statement).

### m7 — GSE153562 numbers and ID-mapping verification

**Reviewer point:** The cross-platform validation numbers are missing (see M1); the BioMart Entrez→symbol mapping rate should be verified with an unmatched list.

**Response:** The GSE153562 numbers are now in §1 (see M1: pooled +0.056/−0.072, within-type directions). The mapping convention (BioMart jun2026 archive, one-to-one orthologs) is disclosed in Methods "Data sources". A systematic mapping-rate audit is now complete (`scripts/74_m7b_ortholog_mapping_rates.py`; `results/m7b_ortholog_mapping_rates.csv`, with the full 8,997-row unmatched list released as `results/m7b_unmatched_genes.csv`): A-500 → Entrez table 960/1,000 (96.0%); A-500 top200 → one2one 338/400 (84.5%); pan-organ bulk core → one2one up 271/363 (74.7%) / dn 200/227 (88.1%), matching the frozen kernel logs (GTEx 291/363 up, 208/227 dn; macaque 272/363, 198/227); MouseTarget10 → one2one 6/10, independently reproducing the hardcoded target-6 set (6/6); IMR90 → L1000 landmark 44/400 (24 up, 20 dn), as stated in Methods. Unmapped genes are dominated by Rik/Gm and mouse-specific paralogues; for the A-500 top200, the age-correlation of unmapped genes (up +0.172 / dn −0.247) matches mapped genes (up +0.179 / dn −0.253), so mapping loss does not bias signature direction. GTEx/macaque/MPTR mapping tables are not archived locally; those rates are quoted from the frozen kernel logs and flagged as such.

**Changes in the manuscript:** §1; Methods "Data sources" (GSE155740 entry; cross-species transfer entry).

### m8 — Reference formatting

**Reviewer point:** Several references are GEO-accession-only, and 2026 citations lack volume/pages.

**Response:** Completed in full. All **26** references were verified against official journal/database pages; the **16** formerly GEO-accession-only entries now carry full literature citations or data citations, and the verify annotations are cleared to zero. One correction: the former ref 8 ("Ma et al., Cell Res 2022") **does not exist** — GSE153562 is a Guo-lab dataset — and the entry now uses the GEO official citation (**Wang R. et al., Nucleic Acids Res 51, 501–516 (2023)**). 2026/2025 references carry their identifiers where available (Sengstack et al., PNAS e2515183123, 2026; Lee et al., Nat Genet, doi:10.1038/s41588-026-02716-6; Tyshkovskiy et al., PMID 42203874; the macaque multi-omics study, Nat Methods, doi:10.1038/s41592-025-02912-y), and access paths for unpublished datasets are stated in Data availability.

**Changes in the manuscript:** References (26 entries verified; ref 8 corrected; 16 former GEO-only entries replaced by literature or data citations) and Data availability.

### m9 — LINCS landmark-gene subset

**Reviewer point:** 44/400 signature genes are landmark genes (~4.4% of the library's gene space); the pharmacological convergence claim should carry a landmark-subset sampling sensitivity.

**Response:** The landmark subset is quantified in Methods ("44/400 signature genes are L1000 landmark genes (24 up, 20 down) and used throughout"). A landmark-subset sampling sensitivity is now complete (`scripts/75_m9_landmark_sampling_sensitivity.py`; `results/m9_sampling_sensitivity.csv`): the frozen baseline is bit-identical to the archived ranking (4/4 pre-registered p38α-family compounds in top 12; hypergeometric p = 2.19×10⁻⁶; ruxolitinib #4). (i) A random-landmark null (B = 300 draws of 24+20 from the 978 landmarks) never reaches the observed enrichment (0/300 with p ≤ 2.19×10⁻⁶; mean 0.06 of the 4 anchors in top 12)—the convergence is not an artifact of which 44 genes survive subsetting. (ii) Without-replacement 80% subsampling (B = 300): P(all 4 anchors in top 12) = 0.607, P(≥3) = 0.947, median p = 2.19×10⁻⁶, P(p ≤ 0.05) = 0.987, compound-rank Spearman 0.989. (iii) A with-replacement bootstrap stress test (B = 500, effective gene count ~28/44): P(4/4) = 0.364, P(≥3) = 0.684, P(p ≤ 0.05) = 0.888. (iv) Jackknife over the 44 genes: anchor ranks drift 1–16 (SB-203580 within 1–3; rapalogs stable at 205–228). We therefore report the family-level claim (convergence on p38α/JAK anti-inflammatory kinase inhibition) as robust, and the point estimate "4/4 in top 12, p = 2.2×10⁻⁶" as the best case within these sampling intervals; the "8/13 MAPK/JAK family" composition is disclosed as not frozen in the sensitivity script, which targets the pre-registered p38α anchor set.

**Changes in the manuscript:** Methods "LINCS L1000 reversal analysis".

### m10 — Plasma-protein validation: composition interpretation

**Reviewer point:** MHC-II protein rise with age can also reflect immune-cell composition; apply the M7 interpretation symmetrically.

**Response:** The composition reading is now applied symmetrically across modalities: §7 caveats that in bulk tissues the same axis "is composition-dominated… and may there reflect immune-cell activation state rather than cell-autonomous rejuvenation," and the Discussion applies one interpretation to the axis in all settings ("the brain IFN/MHC-II signals reset by OSKM could reflect a falling immune-activation state rather than cell-autonomous rejuvenation, consistent with the composition dominance of the bulk core"). The plasma paragraph reports the module-level concordance as observed, without a cell-autonomy claim.

**Changes in the manuscript:** §7 (IMR90/bulk caveat sentence; plasma paragraph as observational); Discussion ("Honest negatives and limits").

### m11 — ITP: sex combination vs per-sex error control

**Reviewer point:** Directional Stouffer combination coexists with per-sex reporting; the error-rate relationship should be stated.

**Response:** Methods "Population-level lifespan-extending interventions" and "Statistics" now state the combination rule explicitly (directional Stouffer with signed z, defined in "Statistics"), and the reported call is made at the **per-sex** level — the only significant A-axis reset in either sex is lifelong rapamycin+acarbose in **females** (Δ = −0.64 z, p = 0.025), with per-sex Welch results reported for every compound and site effects checked.

**Changes in the manuscript:** §6 ITP paragraph; Methods "Population-level lifespan-extending interventions"; Methods "Statistics".

### m12 — Anchor-as-reference vs per-type criterion tension

**Reviewer point:** The proportion of types satisfying the plateau criterion varies widely across organs; discuss the tension between an organ-level anchor and per-type heterogeneity.

**Response:** §3 now carries the statement verbatim: "the anchor is a reference state defined where maturation plateaus, not a per-type universal—only a subset of types satisfies the plateau criterion in each organ (4/10 kidney types; 5/6 hepatobiliary lineages), with immunocytes the recurring exception, consistent with their continued postnatal maturation."

**Changes in the manuscript:** §3 second paragraph.

### m13 — Terminology consolidation

**Reviewer point:** A axis / A signature / bulk core / shell / register / aging signature are used inconsistently; "young-shift per unit identity cost" needs a definition.

**Response:** Terminology is consolidated in the new Methods "Signature nomenclature" subsection, which enumerates the six distinct objects (A-500 signature; brain aging signature; MACA bulk organ signatures; pan-organ bulk core/shell; IMR90 replicative-senescence signature; interferon/MHC-II axis gene sets), states their construction rules and purposes, points to the signature-lineage table (Supplementary Table 2), and flags the SVZ-vs-blind-test signature difference. Reset efficiency is defined in Methods "Identity cost and safety window" (shift_to_young per unit identity cost, descriptive; see M9 for the SD caveat).

**Changes in the manuscript:** Methods "Signature nomenclature"; Methods "Identity cost and safety window"; §1–§7 terminology pass.

---

## Round 3 — response to the third-round review (N1–N8)

All eight items are file-level additions drawing verbatim on the frozen audit reports; no analysis was re-run.

**N1 (data source and citation chain).** Data availability now lists the four methylation data objects of the dual-clock-plane audit with their accessions: GSE54848 (HDF→iPSC reprogramming time course, Illumina 450K, 30 samples), GSE182991 (HGPS blood, Illumina EPIC, 27 samples: HGPS n = 8, non-classical progeroid laminopathies n = 7, controls n = 12), GSE224361 (heterochronic parabiosis liver, 59 samples) and GSE224352 (longitudinal pregnancy blood, 46 samples, 13 dams × 4 time points). The Bohlin et al. gestational-age clock original paper is added as reference [48] (Bohlin et al., *Genome Biol* **17**, 207 (2016)), cited where the clock is introduced, and Methods states that the Horvath 2013 clock is fully covered on the GSE54848 450K matrix (four-clock feature union 1,074/1,074, no imputation). A new Methods subsection, "Independent dual-clock-plane audit (pre-registered)", documents the clock-application protocol and sanity gates, 450K/EPIC preprocessing, the three-classification criteria transcribed from the audit's frozen final harvest report, the per-sample co-reset rule (25/30, day-0 baseline), and the two pregnancy readings (raw paired and calendar-corrected).

**N2 (supplementary package).** Supplementary Note 1 now carries the audit's frozen criteria verbatim and the per-intervention values (per-sample co-reset counts 25/3/2; D-3 quadrant counts 19/6/2/1; D-4 frozen contrasts and ordered medians; target-quadrant absence with the descriptive-singleton caveat); Note 2's pregnancy numbers were verified against the audit report and were already complete; Note 3 now discloses the TOST equivalence margin and the audit's power register. A "Supplementary material list" section at the end of the manuscript enumerates Notes 1–4 and Tables 1/3/4/5, states that these files are submitted in parallel with the manuscript, and retains the Zenodo DOIs of the audit capsules.

**N3 (TOST wording).** Both "achieves complete decoupling" statements (Discussion and Methods) are rephrased as "could not be certified as fully decoupled (equivalence not established at the pre-set margin)". Methods and Supplementary Note 3 now disclose the margin — the audit's locked biological-displacement register δ_bio (132.15 in the SVZ arm; per-arm registers in the 26 F3 arms) — and the audit's power register: in the SVZ arm the noise floor σ0 657–1293 exceeds δ_bio = 132.15 with the TOST leg power-insufficient by design (df = 5); in the F3 arms κ = σ0/δ_bio = 0.10–0.61 sits above the decidability ceiling 1/t95,2 = 0.233 in most arms, with minimum detectable displacement δ*₈₀ ≈ 1300–1400 (≈ 0.5 δ_bio) versus observed ΔA ~100–800. We state explicitly that no separate per-point TOST power table exists beyond this register and that the audit's own power tables are authoritative.

**N4 (HGPS label).** The frozen D-1 criteria do not support the "pathological on-target ageing" label: the audit's own D-1 analysis declares the quadrant placement not biologically interpretable (the control chronological-age span, including two 15.9/39.4-year controls, dominates the z distribution), with no hyper-acceleration (median +0.5 vs +0.4) and no separation. We downgrade the label to the neutral "coordinates not separable on the plane" in the main text, Methods and Extended Data Fig. 7e, quoting the audit's summary-table label only for provenance. Supplementary Note 1 adds the sample structure, the coverage-versus-sample-size reconciliation (1,029/1,074 EPIC coverage of the four-clock feature union with k-nearest-neighbour imputation; HGPS arm n = 8), and the literature reconciliation as the audit itself states it (rate-type metrics required, absolute clock age not elevated; acceleration terminology per Horvath 2013 [4]).

**N5 (companion-manuscript boundary).** The Discussion sentence is rewritten as an explicit two-paper boundary statement: the present manuscript defines the anchor and replicates the cross-organ plateau; the companion manuscript develops the precise localization procedure, whose minimal sufficient result — first-generation localization (mouse ≈ 2 months, conservative band [1.4, 2] months; human ≈ 18–20 years, band [18, 25] years), two wing-level measured CIs ([0.833, 2.0] and [0.016, 0.411] months) and the four quantified gates — is reproduced verbatim in new Supplementary Note 4 with attribution to the companion manuscript [47]. Reference [47] and [DOI-pending-C] are retained.

**N6 (independence definition).** The Methods subsection defines "independent" once: a separate analysis codebase plus a separate pre-registration chain (git timestamps), executed by the same researcher as the present manuscript — explicitly not third-party independent analysis — with every number entering the manuscript a verbatim transcription of the audit's archived reports. The §7 first mention now carries the same qualifier in abbreviated form.

**N7 (audited-object mapping table).** New Supplementary Table 4 lists every audited object — the SVZ audit arm, the 26 F3 transcriptomic arms, and the five methylation datasets D-1 through D-5 — with data source/accession, n, eAge and devAge displacements, quadrant attribution and criterion reference, all transcribed verbatim from the audit's reports. The main text's "every audited intervention" and the ED Fig. 7 caption's "all audited data" are unified as "all audited interventions and cohort comparisons", with the descriptive-singleton caveat stated at both occurrences.

**N8 (pregnancy disclosure).** The Extended Data Fig. 7 caption now carries the pregnancy-cohort numbers — GSE224352, 13 dams × 4 time points (46 samples), raw paired TP4 +0.229 (p = 0.010, Wilcoxon) versus calendar-corrected +0.106 (p = 0.168) — together with the expected direction per Poganik et al. and the audit's criterion that calendar correction (Δclock age − Δchronological age) is mandatory in longitudinal paired designs; the main-text sentence is synchronised with the same values.

---

## Rounds 4–10 — consolidated responses to subsequent review cycles

After the Round 3 response, further review–revision cycles were executed (commits task85–task97; every
new number has a frozen script and a results file). The manuscript now reflects all items below.

| Item | Revision | Where |
|---|---|---|
| Signature-selection leakage (R5-M1) | Nested-selection re-estimation 0.21 ± 0.14; GSE153562 cross-platform numbers added; in-sample bound labelled | §1, Methods |
| Estimator audit (R5-M2) | Average-tie rank re-audit; identity-peak classification stable; ranking-column misalignment disclosed | §2, Methods, Note 5 |
| Claim calibration (R5-M3/M5/M7) | "immune–inflammatory bulk core"; frozen GTEx criterion quoted; symmetric batch audit (12/15 survive, 15/15 direction-retained); spatial replication requalified direction-only with full-data panel null (2/8 types exceed sampling noise) | §3–§7 |
| Lane audit (R5-M4) | 6 lanes 100% single-condition disclosed; lane-paired re-test 10/11 conclusions unchanged | §4, Methods |
| Independent gradients (R5-M8) | Liver 6/6, heart 6/6 projection-free; projection quality disclosed (kNN fidelity 0.16–0.26) | §3, Methods |
| Calibration narrative (R5-M9) | Withdrawn as mutual calibration; cost×shift correlations (−0.32/−0.41/+0.60) added | §4–§5, Discussion |
| IFN zero-overlap (R6) | 12 IFN genes absent from IMR90 signature; 4/4 positive controls unchanged; procedural blinding specified with timestamps | Methods, §7 |
| GTEx symmetric audit (R6) | Positive-side audit 12/15 survive; signature-lineage table; MACA organ count 17 | §5, Methods, Table 2 |
| Seed stability (R6) | Dimension set retrain-sensitive (2–3/5 overlap), trajectory structure reproducible; A-500 ρ 0.267–0.277 | §1, Methods |
| Errata record (R6) | Consolidated Supplementary Note 5 | Note 5 |
| Animal-level retest (R6-M1) | 17 mice recovered via MULTI-seq deconvolution (Zenodo 12613762 v2); 6/9 direction-retained; microglia q = 0.015 after BH | §4, Methods, Fig. 3 |
| Permutation FDR (R6-M2) | E_null = 9.2, P(n≥42) = 0.001; precision dual caliber (0.78 vs 9.5–19%) reported side by side | §7, Discussion, Methods |
| Retrain instance-dependence (R6-M3) | SM-anchor pass set 4–6/10; projection-based liver plateau 1/6–6/6; projection-free criteria primary | §1/§3/Limitations |
| Title (R6-M4) | "defines an operational safety window" | Title, abstract |
| Blind-test A-500 sensitivity (M9) | Post-hoc, exploratory: 0/5 + 0/7, all displacements aged-ward; single mechanical flag non-certifiable; 0/8→0/7 counting slip corrected | §5, Methods |
| Per-mouse identity cost (R7-M3′) | 9/10 agreement, all 7 in-window types retained, astrocyte 0.501 margin disclosed; Supplementary Table 5 added | §4, Methods, Fig. 3, Table 5 |
| Caption calibers and grammar (R8–R10) | Fig. 3 caption aligned to abstract ("2/9 nominally significant, 1/9 after BH correction"); astrocyte disagreement named in caption; headline-count reconciliation sentence; tables renumbered 3/4/5→2/3/4; Code availability single-entry | Fig. 3, §4, Code availability |
## Remaining items

We list explicitly what is **not** yet complete and will be finalized at resubmission:

1. **Zenodo snapshot DOI.** A versioned snapshot of the complete pipeline, per-figure outputs, per-mouse identity-cost outputs and the pre-registration documents (Code availability) will be deposited before publication; the DOI is inserted at deposition.
2. **Companion-manuscript DOI.** Reference [47] is posted on Research Square and under review; its DOI replaces the placeholder at submission.
3. **Final word-count polish at proof stage.** The requested compression of the intervention-gradient and bulk-core material (§4–§6, §7) has been implemented in this revision; only layout-level adjustments remain for the proofing round.

All previously outstanding items are now complete: the Extended Data consolidation (14 → 10, with withdrawn content cleared and captions synchronized; M11), the reference completion (m8; 26 references verified, ref 8 corrected, all GEO-only entries replaced), the ED Fig. 3 / ED Fig. 12 panel redraws carrying withdrawn content (M11), the LINCS landmark-subset sampling sensitivity (m9), and the Entrez→symbol mapping-rate check with released unmatched list (m7).

---

## 附：修订 commit 清单（供内部核对）

- **task59** (`1d07a2d`)：按审稿意见修订稿件（M3/M5/M7/M9/M10 表述降级与已有数字补入，Methods 增补判据与术语节）。
- **task60** (`ceca35d`)：M2 平均秩重审计入稿（identity peaks Jaccard 0.997；A-500 460/500）与 M5 面板 null 首轮（截断子集口径，4/8 超噪声）。
- **task61** (`d08376f`)：M5 面板 null 全量复跑（Zenodo 完整重下载、md5 校验）：2/8 超噪声、方向性保持，稿件按全量口径更新。
- **task62** (`0ecd99a`)：M4 lane 审计入稿（lane 层 2/2/2 平衡、条件与 lane 完全嵌套，10/11 保持、0 反转）与 M1 嵌套选择入稿（held-out ρ = 0.213±0.135）。
- **task63** (`c9d2140`)：M6 去 IFN/MHC-II/target 敏感性入稿（4/4 保持、IFN 轴在签名中占位为零）与 M7 GTEx 对称审计（12/15 存活、15/15 方向保持）+ 签名谱系表（Supplementary Table 2）入稿。
- **task64** (`d6b3475`)：M8 平台期 organ-intrinsic 梯度复验（肝 6/6、心 6/6）+ 投影质量如实披露（hepatocyte→PT kNN 0.26、kBET 0.00–0.25）+ m3 seed 稳定性披露（重训 2/5 维重合、M 坐标 Spearman 0.545）入稿。
- **task68** (`f6663e0`)：二轮接受条件直接项——Fig3/Fig6 图注限定、Discussion 设计代价句、CRediT 与资助声明、fig_mapping 逐值核对记录。
- **task69** (`af2050d`)：ED 重整落稿（撤回内容清除 + 14→10 + 新图注）与参考文献补全（26 条，ref 8 修正为 Wang R. NAR 2023），ED 引用重编号。
- **task70** (`a4d34b6`)：M-subspace 种子 1/2 重训完成（三种子：维度集不复现、发育信号与 A-500 稳定），Methods 与 §1 披露同步修订。
- **task71a** (`a9ac9cb`)：SuppTable1 撤回残留清除（Regulatory decoupling 行改 avg-tie 审计口径；生成器 Methylome 行同步修正值防回退）。
- **task71**（本次，未 commit）：§4–§6 干预梯度与 §7 bulk core 字数压缩落地（二轮条件 8；净减约 390 词，判定句/数字/诚实口径逐字保留），response letter 同步更新（m3 三种子数字、m8 参考文献完成、M11 ED 14→10 完成、Remaining items 收敛为 2 项）。
