# Supplementary Notes — the methylation register extension, criterion sensitivity, extension analyses and A-only corridor calibration

Companion material for the main manuscript ("Maturation and aging are separable axes of the single-cell transcriptome, and their decomposition defines a safe window for partial reprogramming").

**Provenance and status of these notes.** The content of these notes consolidates, without any reanalysis, the results of an **independent preregistered audit** performed in an **independent codebase** (audit repository "axis2"; final harvest report, tag v1.0-harvest, 2026-12-13; sources: f3_f5_step3_summary, f5_batchD_report, f5_batchD1_report, stage5_report, final_harvest). Every number below is transcribed verbatim from that audit's reports; the frozen transcriptions consumed by the figure pipeline live in `results/register_extension/`. All interpretations are the audit's own readings, quoted or closely paraphrased with attribution, and are not claims of the present manuscript. The audit's replication capsules are listed under Code availability in the main manuscript. Notes 6–7 differ in provenance: they report extension analyses performed within the present manuscript's own codebase and pre-registration chain, not by the independent audit.

---

## Note 1 — The dual-clock plane: developmental co-reset, whole-age exchange, and pathological on-target ageing (independent preregistered audit)

The audit extended the methylation register beyond the single paired cohort of the main manuscript (Extended Data Fig. 7b,c) by scoring public methylation datasets on a dual-clock plane: an aging-clock axis (e.g., Horvath 2013, the official pan-mammalian clock) against a developmental-clock axis (gestational-age clocks, e.g., Bohlin, Knight). Displacements on this plane separate three qualitatively different behaviours that a single-clock reading conflates.

### N1.1 Reprogramming time course behaves as a developmental co-reset (GSE54848; HDF→iPSC, 450K, 30 samples)

Clock medians across the reprogramming time course (audit final harvest §2, transcribed verbatim; clock units = years for horvath2013, gestational-week equivalents for the developmental clocks):

| Time point | horvath2013 (years) | Bohlin (weeks) | Knight (weeks) |
|---|---|---|---|
| day 0 (fibroblast baseline) | 54.17 | 24.71 | 24.76 |
| day 3 | 59.28 | 25.07 | 25.66 |
| day 7 | 46.66 | 24.12 | 25.37 |
| day 11 | 31.02 | 23.36 | 24.05 |
| day 15 | 13.96 | 20.86 | 23.23 |
| day 20 | −0.12 | 15.55 | 17.00 |
| day 28 | −0.46 | 16.27 | 14.02 |
| iPSC passages 1–3 | −0.33 to −0.35 | 16.19–16.68 | 13.29–14.49 |
| hESC H9 | 0.12 | 17.58 | 18.02 |
| iPSC 201B7 | −0.24 | 16.41 | 10.41 |

The audit's reading: the aging clock falls from 54.17 to −0.46 years over days 0–28 (total displacement −54.6 years) and then locks near zero across passages (−0.33 to −0.35 years), while the developmental clocks fall in lockstep (Bohlin −8.44 weeks, 24.71 → 16.27; Knight −10.74 weeks, 24.76 → 14.02), converging to the hESC anchor level (H9 = 17.58 / 18.02 weeks). 25/30 samples fall in the two-clock co-decline quadrant, i.e. reprogramming is a **developmental rollback (co-reset)**, not a selective functional rejuvenation in which the aging clock falls while the developmental clock stays put.

**Measurement caveat (audit's own note).** Gestational-age clocks are a strong extrapolation zone in postnatal and pluripotent samples (the audit's D-1 analysis shows postnatal saturation, Note 1.3); the devAge readings of this time course should be understood as relative displacements in clock units, not as true gestational ages.

### N1.2 Three behaviours the plane separates

| Behaviour | Dataset / arm | Plane signature | Frozen values |
|---|---|---|---|
| Developmental rollback (co-reset) | D-2 reprogramming (GSE54848) | Both clocks fall together | 25/30 samples; aging clock −54.6 y; Bohlin −8.44 wk / Knight −10.74 wk, synchronised |
| Whole-age exchange | D-4 heterochronic parabiosis, liver (GSE224361, mammalian1) | The two endpoints move toward each other, midpoint fixed | OldHet vs OldIso −0.29 (p = 0.032); YoungHet vs YoungIso +0.18 (p = 0.008); group medians YoungIso 0.54 < YoungHet 0.73 < OldHet 1.53 < OldIso 1.81 |
| Pathological on-target ageing | D-1 HGPS blood EPIC (GSE182991, 27 samples) | Aging clock tracks chronological age, no separation | Acceleration median ~+0.5 (HGPS, n = 8, 0.3–9.2 y) vs ~+0.4 (controls, n = 12, 0.4–39.4 y); no hyper-acceleration, consistent with the Horvath 2018 (skin & blood clock) literature reading |

The audit's conclusion: the plane's ability to *discriminate* these behaviours is itself a metrological contribution — "an intervention moves the clock" is not one phenomenon but at least three.

### N1.3 The selective functional-rejuvenation quadrant is absent; GA clocks saturate post-natally

- The target quadrant of the plane (eAge down **and** devAge flat — selective functional rejuvenation) is absent in every audited dataset; the only nominal instance is a descriptive singleton in a 32-sample WGBS cohort without test support (audit final harvest §1.3). The audit's criterion-sensitivity statement: there is no hidden signal that a looser criterion would have surfaced — the absence of positives is a property of the data, not of the criterion.
- On the HGPS cohort specifically, the developmental (gestational-age) clocks are saturated in postnatal blood (~44–45 gestational-week equivalents for all samples; group-median difference < 1.5 weeks), so that cohort cannot serve as a natural dual-axis independence test: the negative returned there is methodological (instrument limitation), not biological evidence about the framework (audit D-1 report §2).

**See also:** Extended Data Fig. 7d (reprogramming time course) and 7e (three-behaviour schematic) in the main manuscript, rendered from the frozen transcriptions in `results/register_extension/`.

### N1.4 The audit's frozen criteria and per-intervention values, verbatim (final harvest report)

- **Co-reset per-sample rule (D-2, GSE54848, 30 samples).** Each sample is assigned to a quadrant by the signs of its two clock displacements relative to the day-0 fibroblast baseline; a sample counts as co-reset ("both clocks fall") when both displacements are negative. Frozen counts: 25/30 samples in the co-reset quadrant, the three day-0 samples defining the baseline, and the remaining two samples in the both-clocks-rise quadrant (audit summary, `gse54848_summary.json` quadrant_counts: 25 / 3 / 2).
- **D-3 (CR/RAP/Ames-dwarf WGBS liver, GSE89275, 32 samples; descriptive, n = 4 per group).** On the large stubbs clock, the two recognised lifespan-extending models sit below Old at 22 months (CR22m 4.37; dwarfHom_22m 3.98 vs Old 5.07, rejuvenating direction; the small petkovich clock is discordant and recorded as such). The developmental axis is degraded for this dataset (no mouse gestational-age clock applicable) — the second axis is a coordinate-based aging clock used as cross-check, not a developmental axis. Quadrant counts against the Young baseline: 19 old+old, 6 co-reset, 2 old+second-young, 1 young+second-old — a descriptive singleton without test support, not evidence of decoupling.
- **D-4 (heterochronic parabiosis liver, GSE224361, mammalian1, 59 samples).** Frozen group contrasts: OldHet vs OldIso −0.29 (p = 0.032, long-term); YoungHet vs YoungIso +0.18 (p = 0.008); group medians fully ordered YoungIso 0.54 < YoungHet 0.73 < OldHet 1.53 < OldIso 1.81 — the two endpoints move toward each other with the midpoint fixed.
- **Target quadrant absent.** The selective functional-rejuvenation quadrant (eAge down ∧ devAge flat) is absent in every audited dataset; the sole nominal instance is the D-3 descriptive singleton above (1/32, no test support). The audit's criterion-sensitivity conclusion: there is no hidden signal that a looser criterion would have surfaced — the absence of positives is a property of the data, not of the criterion.

### N1.5 HGPS (D-1): frozen criteria, sample structure, and reconciliation with the clock literature

- **Sample structure (GSE182991, blood DNA, Illumina EPIC, 27 samples).** HGPS (classical) n = 8 (0.3–9.2 years); controls n = 12 (0.4–39.4 years, including two older controls at 15.9 and 39.4 years); the remaining seven samples are non-classical progeroid laminopathies. Grouping follows the GEO `disease state` field, not title prefixes. One further dataset (GSE33233, EBV-immortalised) is excluded as an immortalisation confound (unchanged from the audit's D-1 report).
- **Frozen criteria and readings (final harvest §4, verbatim values).** Aging clock tracks chronological age: HGPS acceleration median ~+0.5 vs controls ~+0.4 — no hyper-acceleration. Developmental clocks saturated in postnatal blood: bohlin/knight all samples ~44–45 gestational-week equivalents, group-median difference < 1.5 weeks — the GA clocks are a strong extrapolation zone in postnatal blood, and this dataset does not support their use as a postnatal devAge tool. The z-axis high values (+0.44/+3.02σ) come entirely from the two older controls — the control chronological-age span dominates the z distribution — so the quadrant assignment is not biologically interpretable for this cohort; the cohort's correct metrics (per-sample acceleration against chronological age, and age-matched subgroup comparison) both show no HGPS anomaly.
- **Reconciliation with the literature picture.** The audit's own reading (D-1 report §2.4): the result is consistent with the published epigenetic-clock literature on progeria, in which HGPS acceleration appears in rate/slope-type metrics (per-year acceleration) rather than as an elevated absolute clock age; the audit's replication, under both the absolute and the acceleration reading, did not reproduce a "progeria = large aging-axis forward shift" picture, in line with that literature detail (clock-acceleration terminology follows Horvath 2013[4], ref. [4] of the main manuscript). Two instrument-side facts bound the comparison and are recorded by the audit rather than adjudicated: clock CpG coverage (the four-clock feature union is covered at 1,029/1,074 on EPIC, the 45 missing 450K-specific CpGs k-nearest-neighbour imputed, a recorded low-sensitivity-risk deviation) versus sample size (HGPS arm n = 8).
- **Label decision (present manuscript).** The audit's summary table lists this row under the label "pathological on-target ageing"; its own D-1 analysis and final harvest §4 declare the quadrant placement not biologically interpretable and the finding a methodological negative (GA-clock postnatal resolution insufficient + HGPS aging clock not hyper-accelerated), to be stated separately from any claim about the framework. The present manuscript therefore downgrades the label to the neutral reading **"coordinates not separable on the plane"** in main text, Methods and Extended Data Fig. 7e; the audit's summary-table label is quoted here for provenance only.

---

## Note 2 — Pregnancy cohort (GSE224352): non-replication under the official pan-mammalian clock, both readings reported (independent preregistered audit)

**Design.** Longitudinal blood methylation of 13 dams × 4 time points (46 samples; GSE224352), scored with the official mammalian1 clock (Horvath/Lu 2023); paired analysis against each dam's own pre-mating baseline (TP1), Wilcoxon signed-rank. The audit reports **both** the raw paired reading and the calendar-corrected reading (corrected Δacceleration = Δclock age − Δchronological age; postpartum natural ageing at TP4 ≈ +0.115 years), and does not arbitrate between them.

| Time point | Raw paired ΔA (median) | p (Wilcoxon) | Calendar-corrected Δacceleration (median) | p |
|---|---|---|---|---|
| TP2 (early pregnancy) | +0.084 | 0.232 | +0.042 | 0.492 |
| TP3 (late pregnancy) | +0.130 | 0.084 | +0.045 | 0.275 |
| TP4 (postpartum) | +0.229 | **0.010** | +0.106 | 0.168 |

**Audit reading.** Under the official mammalian1 clock this cohort does **not** replicate the pregnancy reversibility reported by Poganik et al. 2023: the raw ΔA direction is *positive* (clock age rises), and the raw TP4 "significant rise" (p = 0.010) no longer reaches significance after calendar correction (p = 0.168). The audit's methodological corollary, recorded as a framework asset: in longitudinal paired designs, calendar correction (Δclock age − Δreal age) is mandatory — without it, this design yields a false positive.

**Candidate sources of the discrepancy, listed by the audit without adjudication:** single official clock vs the original multi-clock combination; n = 13 vs the original study's scale; blood-sample platform/processing differences.

**Limitations of this cohort, stated by the present manuscript (not by the audit):** the cohort is small and its design was not constructed as a replication attempt of the pregnancy-reversibility claim, so it bounds rather than overturns that literature; and with three time points the corrected reading is under-powered (all corrected p ≥ 0.168).

---

## Note 3 — Criterion sensitivity: the safety window (tolerance-based) versus complete decoupling (equivalence-based) (independent preregistered audit)

The main manuscript's positive calls use the **safety window (tolerance-based)**: a criterion that tolerates a bounded, non-zero identity displacement (< 0.5 SD) on top of a significant aging-axis reset. The independent preregistered audit (independent codebase, axis2) additionally scored the same question under a stricter, pre-registered equivalence criterion — **complete decoupling (equivalence-based)**: an aging-axis reset with the maturation axis declared unmoved (ΔM ≈ 0 by TOST equivalence testing) under locked noise registers. The two criteria are strata of one reading, not competing results.

**Supplementary Table 3 — Criterion sensitivity across the three evidence lines.** Independent preregistered audit, independent codebase (axis2); all audit numbers transcribed verbatim (final harvest, tag v1.0-harvest).

| Evidence line | Main-manuscript reading — safety window (tolerance-based) | Independent audit reading — complete decoupling (equivalence-based) | Power register (audit) |
|---|---|---|---|
| SVZ targeted cohort (GSE224438, transcriptomic) | 8/9 reset-tested types reset; 7/11 identity-assessed types within the 0.5-SD window (cohort-internal calls, main text; unchanged) | 0/30 animal×lineage units reach complete decoupling, and the audit's verdict is **undecidable (outcome 3: data insufficient)** — a declared undecidability, not a measured zero | Aging-axis noise floor exceeds the biology scale in all 5 lineages (σ0 657–1293 vs δ_bio = 132.15); control LOO absolute differences 133–2578 all exceed δ_noise (liver-arm controls 42.9–147.9); direction sanity fails (young/old separation reversed; young-untrated ΔA +371 to +1497 in ASC/NEURON lineages) — the arm is locked to undecidable in both directions |
| F3 transcriptomic intervention arms (26 arms: batches A 19 + B 6 + C 1) | not scored in the main manuscript (the audit's F3 datasets are independent of the main text's intervention cohorts) | Target-quadrant hits 0/26; ΔA < 0 Holm-significant in 0 arms (also 0 under raw p < 0.05, so the null is not an artefact of multiplicity correction) | Control LOO κ = σ0/δ_bio = 0.10–0.61, many arms above the decidability ceiling 1/t95,2 = 0.233; minimum detectable displacement δ*₈₀ ≈ 1300–1400 (≈ 0.5 δ_bio) versus observed ΔA ~100–800 — most arms are "undecidable", not "measured no-effect" |
| Methylation register (F5, 5 datasets) | single-cycle OSKM resets the register in 2/3 tissues (main text §4) | Target quadrant (eAge down ∧ devAge flat) absent in all 5 datasets; the only clock movements are co-reset, whole-age exchange and pathological on-target ageing (Note 1) | The plane's three-state discrimination is itself the audit's metrological output; no hidden positive emerges under a looser criterion |

**Reading (fixed wording).** For the SVZ cohort, the two rows are not a contradiction: the same cohort lies beyond measurement feasibility under the stricter pre-registered equivalence criterion, while the tolerance-based window is assessable cohort-internally — **the two readings are criterion stratification, not contradiction**. For F3, the audit explicitly declares undecidability rather than hiding it inside error bars; direction-consistent negative trends (CR/RAP) exist but sit far below the minimum detectable displacement, which the framework reports as a metrological contribution rather than a concealed partial result. The ΔM (maturation-axis) leg of the methylation register is criterion-independent: no pharmacological or dietary arm shows maturation-axis displacement, so the "maturation axis unmoved" half of the conclusion holds even if a future ΔA call changed.

**Three-layer attribution of the SVZ reading difference (recorded only here, in the supplement):** (i) *inference unit* — the audit judges animal×lineage pseudo-bulk units under locked noise registers (30 units), whereas cell-level tests would pseudoreplicate; (ii) *criterion width* — equivalence bound ΔM ≈ 0 by TOST versus the 0.5-SD tolerance of the safety window; (iii) *scoring method* — locked δ registers with leave-one-out control noise scale versus dataset-internal SD references.

**TOST equivalence margin and power register (audit; transcribed from the final harvest report §1).** The equivalence margin is the audit's locked biological-displacement register δ_bio (SVZ arm: 132.15; F3 arms: per-arm δ_bio registers). The audit's power register shows the bound was unreachable rather than merely unmet, and no audited intervention could be certified as fully decoupled (equivalence not established at the pre-set margin): (i) *SVZ arm (stage 5)* — the aging-axis noise floor exceeds the biology scale in all 5 lineages (σ0 657–1293 vs δ_bio = 132.15); control LOO absolute differences 133–2578 all exceed δ_noise (liver-arm controls 42.9–147.9); the equivalence-test leg is power-insufficient by design (df = 5, TOST criterion unreachable); and direction sanity fails (young/old separation reversed) — the arm is locked to undecidable in both directions. (ii) *F3 26 arms* — control LOO κ = σ0/δ_bio = 0.10–0.61, most arms above the decidability ceiling 1/t95,2 = 0.233; minimum detectable displacement δ*₈₀ ≈ 1300–1400 (≈ 0.5 δ_bio) versus observed ΔA ~100–800 — the arms are powered to detect only displacements of order half the pre-set margin or larger, far above the observed effects. No separate per-point TOST power table exists beyond this register; the audit's own power tables are authoritative (final harvest report §1).

*Attribution: independent preregistered audit, independent codebase (axis2); replication capsules listed under Code availability in the main manuscript.*

---

## Note 4 — Minimal sufficient result of the companion locatability manuscript (reproduced verbatim)

The main manuscript's Discussion divides the target-state question at the two-paper boundary: the present paper defines the SM anchor and replicates the cross-organ plateau; the companion manuscript (independent preregistered audit of maturity-plateau locatability[47]; ref. [47] of the main manuscript) develops the precise localization procedure for the maturity-completion point. Its minimal sufficient result is **reproduced verbatim from the companion manuscript [47]** — all numbers, criteria and wording below are the companion paper's own, with no reanalysis.

- **Found (first-generation localization).** The maturity-completion point — defined as the last function to mature — is localized, literature-anchored and cross-checked: **mouse ≈ 2 months (conservative band [1.4, 2] months); human ≈ 18–20 years (conservative band [18, 25] years)**. A sexual-maturity landmark (mouse 0.9–1.4 months; human 14–18 years) precedes the completion point in every checked scenario and is retained as a landmark, not as the completion point.
- **Two wing-level measured CIs** — the first plateau-onset intervals measured under the companion paper's locked criteria on public data: gastrocnemius CI **[0.833, ≤ 2.0] months, grid-censored at the upper bound** (ENCODE4 postnatal snRNA; ΔBIC −12.9; bootstrap support 100%; descriptive grade; scoring-scheme-conditional — structural support vanishes under the preregistered depth-normalized fractional-rank calibration scheme, §5.5) and liver func-panel CI **[0.016, 0.411] months** (GSE58827; ΔBIC versus linear 85.9; bootstrap success 1.0; exploratory, FPKM-based; a registered prediction miss) — both lying below and direction-consistent with the ≈ 2-month anchor. A cortex direction check is concordant: the synaptic panel rises again after its PND36 trough through 2 months, with the post-2-month slope ≈ 8% of the pooled early-window slope (early-window slope CI [80, 121] per month, excluding 0).
- **Why public data reach only literature-anchored precision** (four preregistered, quantified gates): signal-to-noise (technical noise exceeds biological spread 23× on the single-cell pilot — δ_bio 4.95 vs δ_noise 114.7 — and 5.8× on the bulk side); structure (dual breakpoints in 0/17 organs); explanation (four-branch discriminator → inestimable: 1 usable organ below the required 6); human design (no anchor below 20 years; 13/13 GTEx tissues near-linear). Five full-web sweeps under frozen gates identified no functional-measurement density at 4–6 months in public data.
- **Discipline ("found" ≠ "measured").** What was found is the first-generation localization carried by the conservative band; what was *not* achieved is curve-level direct measurement of the completion point under locked criteria on public data — the honest boundary that fixes the band's width. Curve-level measurement is inherited by the companion paper's dual-marker specification experiment.

*Attribution: minimal sufficient result reproduced verbatim from the companion manuscript [47]; the present supplement adds no analysis.*

## Supplementary Table 4 — Audited-object mapping table (dual-clock-plane audit)

Every object audited by the independent preregistered audit, with data source/accession, sample size, frozen displacement readings, quadrant attribution and criterion reference; all values transcribed verbatim from the audit's archived reports (final harvest report, tag v1.0-harvest, and its upstream batch reports). Criterion references point to the supplement notes reproducing them.

| Audited object | Data source / accession | n | eAge displacement | devAge displacement | Quadrant attribution | Criterion |
|---|---|---|---|---|---|---|
| SVZ targeted-cohort audit arm (transcriptomic) | GSE224438 (the main text's targeted cohort) | 30 animal×lineage units | not assessable — aging-axis noise floor exceeds the biology scale (σ0 657–1293 vs δ_bio 132.15) | not assessable — ΔM/ΔF equivalence test power-insufficient by design (df = 5) | undecidable (outcome 3), locked in both directions by the three-fold infeasibility criterion | final harvest §1.1; Note 3 |
| F3 transcriptomic intervention arms | audit F3 batches A/B/C (26 arms: A 19 + B 6 + C 1) | 26 arms | target-quadrant hits 0/26; observed ΔA ~100–800, below the minimum detectable displacement δ*₈₀ ≈ 1300–1400 (≈ 0.5 δ_bio); ΔA < 0 Holm-significant in 0 arms (also 0 under raw p < 0.05) | no arm shows maturation-axis displacement (all bio-equivalent or noise class) | no hits; undecidability declared explicitly (κ = σ0/δ_bio 0.10–0.61 vs decidability ceiling 1/t95,2 = 0.233) | final harvest §1.2; Note 3 |
| D-2 reprogramming time course (HDF→iPSC, 450K) | GSE54848 | 30 samples | Horvath 54.17 → −0.46 years (day 0 → day 28; total −54.6 y), locked near zero across passages (−0.33 to −0.35) | Bohlin −8.44 weeks (24.71 → 16.27); Knight −10.74 weeks (24.76 → 14.02); converging to the hESC H9 anchor (17.58 / 18.02 weeks) | developmental co-reset (25/30 samples) | final harvest §2; Note 1.1, N1.4 |
| D-3 CR/RAP/Ames-dwarf WGBS liver | GSE89275 | 32 samples (n = 4 per group, descriptive) | stubbs clock: CR22m 4.37, dwarfHom_22m 3.98 vs Old 5.07 (rejuvenating direction); petkovich small-clock discordance recorded | developmental axis degraded (no mouse gestational-age clock applicable); second axis = coordinate-based aging-clock cross-check | quadrant counts (Young baseline): 19 old+old, 6 co-reset, 2 old+2nd-young, 1 young+2nd-old — descriptive singleton without test support | final harvest §1.3; Note 1.4 |
| D-4 heterochronic parabiosis, liver | GSE224361 (mammalian1 335/335 + mammalianLifespan 152/152) | 59 samples | OldHet vs OldIso −0.29 (p = 0.032); YoungHet vs YoungIso +0.18 (p = 0.008); group medians ordered YoungIso 0.54 < YoungHet 0.73 < OldHet 1.53 < OldIso 1.81 | plane behaviour: the two endpoints move toward each other, midpoint fixed (clock follows systemic circulatory biology) | whole-age exchange | final harvest §1.3; Note 1.2, N1.4 |
| D-5 pregnancy longitudinal blood | GSE224352 (official mammalian1) | 46 samples (13 dams × 4 time points) | raw paired: TP2 +0.084 (p = 0.232), TP3 +0.130 (p = 0.084), TP4 +0.229 (p = 0.010); calendar-corrected: +0.042 (p = 0.492), +0.045 (p = 0.275), +0.106 (p = 0.168) | not applicable — single-clock design with calendar correction (Δclock age − Δchronological age) | non-replication of the Poganik et al. reversibility direction | final harvest §3; Note 2 |
| D-1 HGPS blood EPIC | GSE182991 | 27 samples (HGPS 8, 0.3–9.2 y; controls 12, 0.4–39.4 y) | acceleration median ~+0.5 (HGPS) vs ~+0.4 (controls) — no hyper-acceleration | Bohlin/Knight saturated at ~44–45 gestational-week equivalents in postnatal blood (group-median difference < 1.5 weeks) | coordinates not separable on the plane — quadrant placement not biologically interpretable (control age span dominates z: +0.44/+3.02σ both from two older controls) | final harvest §4; Note 1.5 |

*All values transcribed verbatim from the audit's archived reports. The audit's own summary-table label for the D-1 row ("pathological on-target ageing") is quoted in Note 1.5 for provenance; the present manuscript reads that row neutrally (coordinates not separable on the plane).*

## Note 5 — Analytical-reliability record (errata, withdrawals and estimator audits)

Consolidated record of every error, withdrawal and estimator audit in the analysis chain, with its detection point, disposition and impact on the main conclusions. Items 1–3 are also documented in Methods and the prediction matrix; this table is the single collated view requested at review.

| # | Analysis | Issue | Detected | Disposition | Impact on main conclusions |
|---|---|---|---|---|---|
| 1 | Kidney scATAC age-drift peaks | argsort rank tie-breaking by cell order, confounded with sample/age structure | Post-hoc estimator audit (2026-12-04) | Drift-peak set and all downstream results withdrawn (spatial independence, motif scan); average-tie ranks adopted pipeline-wide | Kidney regulatory-partition claim removed; identity peaks unaffected (re-audit Jaccard 0.997) |
| 2 | Transcriptome–methylome pairing (P9) | Position-wise pairing across differently ordered sample lists (ρ = 0.046, alignment artifact) | Estimator audit | Index-aligned recomputation ρ = 0.831; source script fixed at origin; P9 reversed in the prediction matrix | Coupling claim reversed (decorrelation → strong coupling); documented, not silently corrected |
| 3 | Whole-body blind test | Label-permutation test counted the opposite tail | During verification, before conclusions | Corrected and disclosed in the pre-registration record before any verdict was drawn | Blind-test verdicts unaffected |
| 4 | Liver ATAC identity peaks (as-implemented kernel) | Degenerate 8-peak identity set (LFC floor + merged pseudo-bulk) | Sensitivity check | Pre-registered pipeline re-run exactly (v8); both runs report the same negative verdict | Liver negative replication unchanged (p = 0.93/0.89) |
| 5 | Single-cycle OSKM RNA register (GSE156558) | Index-based identifiers unmappable to gene symbols (9/590 signature genes) | At scoring | Declared not-testable; no post-hoc reinterpretation | Two-register separation recorded as partial |
| 6 | Spatial MERFISH cohort (Sun et al.) | Local archive truncation discovered | md5 check at re-use | Re-downloaded from Zenodo with md5 verification; full-data panel-sampling null re-run (2/8 major types exceed null) | Spatial claim bounded to directional concordance |
| 7 | Single-cell pan-organ core | 15/16 up-genes are 1700xx-Rik family (suspected ambiguous-mapping/detection artifact) | Composition review | Disclosed; sc core held at exploratory status | Bulk core (the pre-registered cross-species probe) unaffected |
| 8 | Heart SM-anchor pre-registration | Predicted developmental direction mis-stated | Before outcome computation | Corrected in the record; ratio-based criterion made direction-agnostic | Heart plateau verdict (6/6) unaffected |
| 9 | GTEx honesty-patch kernel (task44-gtex-patch) | v1 fatal-intercept bug | Embedded 46-unit hard control | Disclosed in kernel; scoring path verified bit-identical to frozen main kernel | P18 verdict grid unchanged (SUPPORTED) |
| 10 | SVZ targeted-cohort raw data (Zenodo v1) | svz_ciOSKM_toshare.rds truncated/corrupt | md5 failure at animal-level retest | Re-fetched from record v2 (12613762) with independent md5 verification | Animal-level retest (this revision) proceeds on verified data |
| 11 | scVI retrain sensitivity (M-subspace) | Frozen dimension set never reproduces across full retrains (2–3/5 overlap) | Robustness audit | Disclosed; downstream criteria re-tested (Methods); single frozen model used throughout | A-500, identity cost and intrinsic plateaus invariant; projected-coordinate reads demoted to instance-level |

*Every item above is also traceable in the versioned analysis log and, where applicable, the prediction matrix. No conclusion rests on an uncorrected defect; where a defect invalidated a result, the result and its downstream claims were withdrawn rather than re-tuned.*

---

## Note 6 — Extension analyses: threshold natural-variation anchoring, SM-anchor convergence, prediction card P22 and scoring tool

*Provenance: unlike Notes 1–5 (independent preregistered audit), Note 6 reports extension analyses performed in the present manuscript's own codebase (scripts 79–81; tools/a_axis_scorer), each with its own frozen protocol or pre-registration; no accepted main-text result or frozen number is altered.*

### N6.1 Natural-variation anchoring of the 0.5 SD threshold (A2)

`scripts/80_a2_threshold_natural_variation.py`; `results/a2_threshold_natural_variation.csv`. All values are in old-control cell-level SD units (ddof = 1); the identity-cost formula is reused verbatim from the frozen scoring pipeline (`scripts/17_score_system.py`), with young treated as the intervention.

- **SVZ targeted** (11 identity-assessed types; 5 young / 6 old control / 6 old+OSKM mice): within-old_control between-mouse SD median 0.246 (range 0.068–0.443, n = 8 types with ≥2 mice); across all old mice 0.240 (0.010–0.822, n = 11). Median |young − old own-marker drift| 0.225 (0.002–0.749); 2/11 types >0.5 SD (ependymal 0.749, microglia 0.567). Median natural identity cost (young as intervention) 0.347 (0.002–0.749); 3/11 types ≥0.5 SD (ependymal, microglia, oligodendrocyte), comparable to the frozen OSKM intervention (3/11; median |cost| 0.232). 0.5 SD ≈ 2.0× between-mouse SD, 2.2× median natural drift, 1.4× median natural cost.
- **TMS kidney** (16 mice; 3 shared lineage mappings → 5 kidney cell types): old_all between-mouse SD median 0.358; median |drift|/own_loss 0.271 (0.012–0.615); max-based natural cost median 0.380 (0.147–0.510; dominated by non-specific SVZ progenitor scores in 4/5 types — own_loss is the primary readout).
- **Interpretation**: the 0.5-SD window is of the same order as natural variation (≈1.4–2.2× typical), not far above all natural drift; its discriminating power comes from the joint criterion (A-axis reset AND identity cost <0.5 SD), not from the threshold alone. **Limitations**: 5–6 SVZ mice per group (some types 0–1 mice; 71.7% of cells matched to mice); TMS 2–4 mice per age group, 24-month group immune-only; descriptive only, no inferential test.

### N6.2 Exploratory SM-anchor convergence test (A1)

`scripts/79_a1_anchor_convergence.py`; `results/a1_anchor_convergence_svz.csv`. Targeted SVZ cohort (22,632 cells) projected into the frozen kidney M-axis scVI model using the original raw-count layer; kidney-reference z scores recomputed from GSE252772_qc.h5ad (recomputed 12-week centroid matches frozen `sm_anchor_centroid_v1.csv` to 9.8×10⁻¹²); d5 = 5-dimensional Euclidean distance to the anchor centroid.

- **Per type** (12 testable): d5 decreased (toward anchor) in 8/12, increased in 4/12. Significant toward anchor: microglia −0.157 (p = 4.2×10⁻¹², q = 5.0×10⁻¹¹), endothelial −0.096 (p = 1.6×10⁻⁴, q = 9.3×10⁻⁴); neuron −0.230 (nominal p = 0.035, q = 0.070). Significant away: astrocyte +0.183 (q = 0.016), OPC +0.394 (q = 0.010), qNSC +0.181 (q = 1.9×10⁻³). Remaining 6 types not significant (aNSC_NPC, ependymal, mural, neuroblast, oligodendrocyte, proliferating); tac1_tap not tested (old n = 17 < 20).
- **Old vs young**: d5 higher (farther from the kidney anchor) in 10/12 types (9 at p < 0.05) — not the direction expected if ageing moved cells toward this anchor.
- **Per-mouse pseudo-bulk** (71.7% of cells matched; 5/6/6 mice): 10 types evaluable; direction concordant with cell-level in 8/10; 7/10 decrease but none p < 0.05; qNSC significantly away (+0.410, p = 0.0079).
- **Projection quality (honest)**: panel match 2,830/3,000 model genes (94.3%) but only 13.1% of SVZ genes covered; SVZ and kidney nearly fully separable in the 15-dimensional latent space (logistic AUC 0.995; SVZ nearest-neighbour distance 2.12× kidney-internal, 75.9% above kidney p95); SVZ median d5 3.49 vs kidney-internal 2.19 (p95 3.68). Absolute distances therefore reflect organ-domain offset, not distance to an endogenous brain anchor.
- **Conclusion**: mixed/unsupported — significant shifts go both toward (2 types, q < 0.05) and away (3 types, q < 0.05) from the anchor, per-mouse replication gives no significant toward-anchor type, and the two toward-anchor types are those with the cleanest cross-organ cell-type vocabulary and highest kNN fidelity; reported as exploratory only.

### N6.3 Prospective prediction card P22: intermittent cyclic 4F (Browder et al. 2022)

Pre-registration: `results/preregistered_prediction_card_p22.md` (frozen before any expression value was read; only GEO metadata/schema were audited beforehand). Data: GSE190983 (7-month arm, primary; 6 tissues × 4F vs control, 5/5), GSE190984 (1-month, exploratory; old dox-treated vs old non-dox, 3/3), GSE190985 (10-month, exploratory; 4F dox-treated vs 4F non-dox, 3/3; B6 dox-only 2/2 post-hoc). Scoring: raw counts → log1p(CPM) → within-tissue per-gene z → pan-organ bulk core A_sig (uppercase symbol match; up 324/363 = 89.3%, dn 203/227 = 89.4% hits, above the 60% gate) → Δ_t = mean(4F) − mean(control); one-sided Welch t; six-tissue Stouffer.

- **Primary arm**: Δ<0 in 4/6 tissues (kidney −0.035, p = 0.43; liver −0.220, p = 0.18; skin −0.205, p = 0.27; spleen −0.218, p = 0.26), positive in lung (+0.128, p = 0.65) and skeletal muscle (+0.260, p = 0.86); Stouffer z = 0.37, one-sided p = 0.36 → frozen verdict **PARTIAL** (not significant).
- **Exploratory arms**: 1-month 3/6 Δ<0 (Stouffer p = 0.20); 10-month 4F 5/6 Δ<0 (p = 0.24); B6 dox-only control 3/6 (p = 0.61; post-hoc, non-preregistered).
- **Exploratory predictions**: (P2) immune-inflammatory tissues (spleen/liver/lung) deeper than muscle/skin — not supported (mean |Δ| 0.189 vs 0.233); (P3) 1-month weaker than 7-month — mixed (fewer Δ<0 tissues, 3/6 vs 4/6, but larger mean |Δ| among negative tissues, 0.310 vs 0.170); 10-month same direction — supported (5/6 Δ<0); (P4) intermittent cyclic 4F youngward, opposite to sustained 4F — directionally consistent (4/6, non-significant) but not established.
- **Interpretation**: the pre-registered primary prediction is not confirmed; a weak, non-significant youngward tendency is reported as an unresolved partial signal, not as a reset.

### N6.4 Standalone A-axis scoring tool (A4)

`tools/a_axis_scorer/` provides a self-contained CLI and Python API implementing the pan-organ bulk core score exactly as used in the manuscript: raw counts → CPM → log1p → within-tissue per-gene z (ddof = 0) → A_sig = mean(z_up) − mean(z_down). It ships the frozen signature table (`panorgan_core_shell.csv`; core up 363 / dn 227), an example input (20 core genes × 4 samples), the expected output, a regression test (up/dn counts and score agreement with the example) and a README documenting usage and provenance.

---

## Note 7 — A-only corridor calibration and prospective prediction card P23

*Provenance: like Note 6, Note 7 reports extension analyses performed within the present manuscript's own codebase (scripts 82–89), not by the independent audit. All analyses are descriptive/post-hoc calibrations or organ-matched sensitivity analyses used to specify the frozen criteria of P23; they do not validate P23 and do not alter any accepted main-text result or frozen number.*

### N7.1 Organ-matched kidney adult-aging corridor (`scripts/82_kidney_corridor.py`)

Data: `data/processed/aging_kidney_dualaxis.h5ad` (TMS kidney + GSE153562; 21,068 cells; ages 1m–30m plus 1y/2y). Kidney-reference z scores use the A1 frozen mu/sd (dims M0/M3/M10/M8/M1); M_coord = mean of the 5 z dims (positive = immature); d5 = Euclidean distance to the frozen SM-anchor centroid; A = `sig_score`.

- Primary (TMS kidney, 3-month SM-age reference vs ≥18 months; 10 types with ≥30 cells/group): A increased in old in 8/10 types (8/10 p < 0.05; median ΔA = +0.18, median ΔA in 3-month SD units = +0.55 SD); median ΔM_coord = +0.15 z (range +0.07 to +0.26), i.e. 35% of the 0.432 z full-reprogramming M-escape boundary, with |ΔM_coord| < 0.1 z in 5/10 types.
- Interpretation: adult aging is A-dominant, but M is not strictly invariant—M_coord drifts slightly toward the immature direction (consistent with A1, where old cells were farther from the anchor); "M unchanged" is an approximation, not an exact zero.
- Limitations: 3-month cells are limited per type; 3m and old come from different mice within the same TMS cohort; merged GSE153562 adds a dataset batch; M_coord and d5 directions are not fully concordant in every type.

### N7.2 SVZ unified-metric corridor and unified M-escape boundary (`scripts/83_svz_corridor.py`)

SVZ targeted cells (22,632) were projected from the real-count layer into `m_axis_kidney_v2` and expressed in kidney-reference z (re-projection reproduces A1 frozen per-type medians to <0.001). Full reprogramming (GSE106340; D0/D8/iPSC, serum; 2i iPSC) was projected into the same kidney-reference z scale: median escape from the D0 centroid was 0.935 at D0 and 2.159 at iPSC, giving a 20%-of-full-reprogramming boundary of **0.432 z** (the original 0.67 z value in `m_escape_gse106340.csv` is in query-internal z and is not numerically interchangeable).

- 12 testable SVZ types: all 12 had |ΔM_coord| < 0.432 z and |Δescape| < 0.432 z; median ΔM_coord = +0.02 z, median Δescape = +0.07 z, median R_SM (= frozen `shift_to_young`) = +0.35; significant A reset (R_SM > 0 and p < 0.05) in 7/12 types.
- The types closest to the boundary were those with the highest identity cost: qNSC (identity cost 1.05 SD; escape 83% of boundary), neuron (90%), OPC (87%), ependymal (74%). Across evaluable types, identity cost vs ΔM_coord Spearman ρ = +0.43 (p = 0.19) and vs Δescape ρ ≈ 0 (both non-significant).
- Limitations: SVZ → kidney is a cross-organ projection (A1: 15-dimensional latent logistic AUC 0.995); absolute escape values are affected by organ-domain offset; R_SM is the frozen `shift_to_young` relative to 3-month young.

### N7.3 Sustained 4F liver M-escape (`scripts/84_hishida_liver_corridor.py`)

GSE144600 ±Dox 10x data were preprocessed as in `scripts/21_gse144600_liver_validation.py`, projected into `m_axis_kidney_v2` using raw counts (liver-to-kidney cell-type vocabulary as in the liver developmental replication), and expressed in kidney-reference z. A/identity-cost values are taken verbatim from frozen `results/gse144600_liver_validation.csv`.

- 4 assessable types: all 4 were identity-breaking (0.85–2.86 SD) with oldward A shifts (+0.86 to +1.71 SD). Δescape (plusDox − minusDox) was positive in all 4 types and exceeded the 0.432 z boundary in 3/4: hepatocyte 0.607 z (1.41×), Kupffer 0.697 z (1.61×), LSEC 0.919 z (2.13×); immune 0.392 z (0.91×).
- Scalar M_coord direction was mixed: hepatocyte +0.10 z and Kupffer +0.10 z (toward immature), immune −0.12 z and LSEC −0.05 z (toward mature); d5 to the kidney anchor increased in 3/4 types, and hepatocyte distance to the liver D56 scalar anchor (from `gse171993_liver_mcoord.csv`) increased by +0.10.
- Interpretation: sustained 4F crosses the M-escape boundary in 3/4 types and is identity-breaking/oldward, but the scalar M direction is not uniform; the cross-organ liver→kidney projection caveat applies.

### N7.4 Browder cyclic-4F bulk dual signature (`scripts/85_browder_bulk_corridor.py`)

GSE190983 (7-month), GSE190984 (1-month, with 3-month young) and GSE190985 (10-month, 4F/B6 ± dox) raw counts were scored per tissue with (i) the pan-organ bulk core A signature (core up 363 / dn 227; hits up 324/363, dn 203/227) and (ii) a kidney developmental M signature (top 500 positive and top 500 negative genes from `results/m_axis_gene_corr.csv`; hits 493/500 and 495/500), defining Mmat = mean(z_mature) − mean(z_immature) (higher = more mature). Scoring: raw counts → CPM → log1p → within-tissue per-gene z (ddof = 0).

- 7-month arm: ΔA < 0 in 4/6 tissues; ΔMmat was positive (more mature) in **6/6 tissues**, significant in liver (+0.34, p = 0.016) and skin (+0.55, p = 0.015); no tissue moved toward immature.
- 10-month arm (4F dox − non-dox): ΔA < 0 in 5/6 tissues; ΔMmat mostly positive or near zero (no tissue significantly immature).
- 1-month arm: aging gap old − young (3 months) was +0.45 to +1.12 for A but near zero for Mmat in most tissues (kidney +0.01, lung +0.003, muscle +0.20, skin +0.18, spleen +0.19; liver −0.60); dox vs old non-dox ΔA < 0 in 3/6 tissues, with SM-referenced reset fraction R_SM_A = 0.99 (skin), 0.18 (kidney), 0.15 (liver), −0.10 (lung), −0.02 (muscle), −0.30 (spleen); all non-significant (n = 3/group).
- Limitations: bulk composition can confound; the M signature is a bulk approximation of the developmental M coordinate; 1-month n = 3/group; 10-month B6 n = 2 and B6 mice are 25 months vs 22 months for 4F (only within-strain dox vs non comparisons are used); GSE190983/985 lack a 3-month young reference.

### N7.5 Prospective prediction card P23 (frozen)

Full criteria are in `results/preregistered_prediction_card_p23.md` (frozen 2026-12-19, after N7.1–N7.4; the existing data therefore do not validate P23). In brief: on an independent cohort with an SM-age reference, an A-only arm is SUPPORTED if R_SM ≥ 0.5 in ≥4/6 tissues (or ≥1/2 testable types with combined p < 0.05) with M displacement within the 0.432 z boundary (single-cell) or no significant immature Mmat shift (bulk) and identity cost <0.5 SD; sustained 4F/full reprogramming is predicted to exceed the M boundary with identity cost ≥0.5 SD or oldward A shift; across ≥3 doses/time points, A reset is predicted to peak within the boundary and decline or reverse beyond it. Independent validation cohorts should preferably be organ-matched (kidney, liver or a brain developmental reference) with both an SM-age reference and an intervention arm. N7.6–N7.9 below are post-freeze organ-matched and sensitivity analyses added after this freeze; they do not alter the P23 criteria or constitute independent validation.

### N7.6 Organ-matched kidney developmental plateau and SM-A reference (`scripts/86_a1_dev_plateau.py`)

Data: `data/processed/GSE252772_dualaxis.h5ad` (151,632 cells; stages E16.5, P0, 3w, 12w, 52w, 92w; X = log1p(CP10K) over 3,000 HVGs, checked directly; M_coord = mean of the five M-subspace z dims over all cells; sm_score). Because the 3,000-gene panel covers only part of the A signature, A scores were computed within the panel using (i) the pan-organ core signature (hits up 159/363, dn 87/227) and (ii) the kidney A signature top 500 up/down (`results/a_axis_signature_v3.csv`; hits up 167/500, dn 222/500); per-gene z across all cells, A = mean(z_up) − mean(z_dn).

- Seven cell types had ≥200 cells in all four key stages (3w, 12w, 52w, 92w): CD_principal, DCT, PT, TAL, endothelial, macrophage, stroma.
- 12w → 92w: |ΔM_coord| < 0.1 z in 6/7 types; median ΔM = +0.002 z (range −0.084 to +0.109); ΔA_pan > 0 in 7/7 types (all p < 0.05), median +0.025 z (12w cell SD units); ΔA_kid > 0 in 5/7 (4/7 p < 0.05), median +0.032 z.
- 12w → 52w: |ΔM_coord| < 0.1 z in 4/7; median ΔM = +0.089 z (range −0.035 to +0.133); ΔA_pan > 0 in 7/7 (all p < 0.05), median +0.038 z; ΔA_kid > 0 in 3/7.
- Comparing adult aging displacement with the 3w→12w developmental amplitude: |ΔM(12w→92w)| / developmental amplitude < 0.5 in 4/7 types (DCT, TAL, macrophage, stroma), but > 1 in CD_principal and endothelial (PT 0.64). Thus adult M is approximately plateau for most, but not all, types.
- The 12w A median defines the SM-A reference per type, and the 92w − 12w A gap defines the natural-aging denominator for R_SM = (A_old − A_treated)/(A_old − A_12w).
- Limitations: signature coverage is partial within the 3,000-HVG panel; the +0.089 z M shift at 52w shows adult M drift is not exactly zero; stage-wise composition/donor differences are not modelled.

### N7.7 Dose/time dual-signature summary (`scripts/87_b2_dose_time_map.py`)

Bulk datasets were re-scored in a common framework: A = pan-organ core (up 363 / dn 227) within-block per-gene z difference; Mmat = mean(z_mature) − mean(z_immature) from the top 500 positive and top 500 negative M-coordinate genes (higher = more mature; lower = immature/escape direction). Data: GSE155740 (mouse pancreas single-cycle OSKM; RPKM, 13 samples; hits A up 323/363, dn 215/227; M 490/500 and 480/500), GSE201710 (mouse p16-OSK, four tissues; hits A 330/218; M 492/500 and 500/500), GSE165177 (human MPTR part2 and exp1 log2 RPM matrices; hits A up 282/363, dn 201/227; M 480/500 and 470/500), Browder cyclic-4F arms (N7.4), Hishida sustained 4F (N7.3), and GSE167665 natural aging (four tissues, 2d–30m; frozen `gse167665_bulk_dualaxis.csv`) as non-intervention context.

- GSE155740: the kidney A signature moved youngward (Δ = −0.49, one-sided p < 0.05, R_SM = 2.00) but the pan-organ core did not (Δ = +0.20, R_SM = −0.27); Mmat changed by −0.10 (immature direction, not significant, two-sided p = 0.26). The A-signature discrepancy is reported rather than resolved.
- GSE201710 p16-OSK: ΔA_pan < 0 in 3/4 tissues (median −0.11; only bone marrow significant, −0.47, p = 0.029); ΔMmat < 0 in 3/4 (median −0.15; bone marrow −0.23, p = 0.040).
- GSE165177 human MPTR (part2): pooled MPTR vs fibroblast ΔA_pan = −0.045 (near zero; donor Δ < 0 in 1/3; consistent with the frozen P20 result) and ΔA_kid = +0.020; Mmat was higher than fibroblasts in 3/3 donors (+0.13/+0.28/+0.38; pooled +0.31, two-sided p = 9.1 × 10⁻⁵), while iPSC Mmat was lower than fibroblasts (−0.381 vs −0.121). MPTR therefore did not move toward the iPSC/immature direction. In exp1, ΔA_pan < 0 in 3/3 donors (pooled −0.195) and pooled ΔMmat = +0.119 (2/3 donors positive).
- Browder cyclic 4F (N7.4): 7-month arm ΔA < 0 in 4/6 tissues with ΔMmat > 0 in 6/6 (liver +0.34, p = 0.016; skin +0.55, p = 0.015); 10-month 4F arm ΔA < 0 in 5/6 with ΔMmat > 0 in 9/12 strain–tissue contrasts; 1-month arm ΔA < 0 in 3/6 and ΔMmat < 0 in 5/6 (median −0.15, none significant), with R_SM_A = 0.99 (skin), 0.18 (kidney), 0.15 (liver).
- Hishida sustained 4F (N7.3): oldward A shift and identity break in 4/4 types; escape exceeded the 0.432 z boundary in 3/4 (1.41–2.13×).
- Natural aging context (GSE167665; not an intervention): A correlated positively with age in liver (ρ = 0.50, p = 0.049) and muscle (ρ = 0.75, p < 0.001), not in cortex (ρ = 0.30, p = 0.28) or lung (ρ = −0.15); the bulk M maturity score (−M_imm) also rose with age in all four tissues (ρ = 0.52–0.73, all p < 0.05), with small adult slopes (M −0.0016 to +0.0002 per month). Thus the bulk M maturation signature is not strictly flat with age, unlike the approximate single-cell M plateau.
- Inverted-U test: with ≈6 heterogeneous studies/systems and different readouts, a formal cross-study inverted-U is not testable; descriptively, transient/intermittent arms stay within or move away from the immature direction, whereas sustained 4F and full reprogramming cross the boundary. Within the MPTR intensity order (Fib/NC → intermediate → MPTR → failed → iPSC), group-mean A and Mmat rank correlations were ρ = +0.12 and −0.23 (driven by iPSC), which is descriptive only.

### N7.8 Three-axis intervention map (`scripts/88_a5_three_axis_map.py`)

Frozen single-cell maps (`crossintervention_quant_map_singlecell.csv`), the SVZ corridor (N7.2), the sustained-4F liver corridor (N7.3) and the bulk dual-signature map (N7.7) were joined on the common axes: A-axis shift (SD), M displacement/escape (with the 0.432 z unified boundary for single cell), and identity cost (SD).

- Sixteen single-cell points with M projection (12 SVZ types + 4 sustained-4F liver types): 9 SVZ types fell in `corridor_A_reset_M_within`; 3 SVZ types in `no_reset_M_within` (ependymal, neuron, OPC); 3 sustained-4F liver types in `escape_no_A_reset` (hepatocyte, Kupffer, LSEC; 1.41×, 1.61× and 2.13× boundary), and 1 in `no_reset_M_within` (immune, 0.91×).
- Within SVZ (n = 11 with identity cost): identity cost vs Δescape ρ = −0.01 (p = 0.98); identity cost vs ΔM_coord ρ = +0.43 (p = 0.19); R_SM vs Δescape ρ = +0.02 (p = 0.96); A-shift SD vs Δescape ρ = −0.15 (p = 0.67).
- Combined SVZ + sustained 4F (n = 15): identity cost vs Δescape ρ = +0.59 (p = 0.022); A-shift SD vs Δescape ρ = +0.52 (p = 0.048); identity cost vs ΔM_coord ρ = +0.16 (p = 0.58). The combined correlation is driven by the four high-cost, high-escape 4F types and is not independent validation.
- Interpretation: the map is descriptive; it separates a corridor of A-reset/M-within types from an escape zone dominated by sustained 4F, but it does not establish a causal or statistically significant inverted-U.

### N7.9 Brain organ-matched M axis (`scripts/89_b1_brain_maturation.py`)

To remove the cross-organ limitation of the SVZ → kidney projection (A1), we built a neural maturation axis from GSE104323 (mouse dentate gyrus development: E16.5, P0, P5, P18, P19, P23, P120, P132; 24,185 cells; genes × cells counts streamed from the supplementary matrix). Per-gene statistics were computed across expressed genes (9,126 genes; mean ≥ 0.05 and non-zero fraction ≥ 1%); the mature and immature signatures were the top 500 positive and top 500 negative genes by correlation with age (mature r = +0.12 to +0.40; immature r = −0.48 to −0.24), and M_brain = mean(z_mature) − mean(z_immature) (higher = more mature).

- Brain trajectory (median M_brain): E16.5 −0.56, P0 −0.38, P5 −0.22, P18 +0.26, P19 +0.26, P23 −0.02, P120 +0.75, P132 +0.31. P0→P120 amplitude = 1.13; P120→P132 difference = −0.44 (39% of amplitude). Cell-type composition differs strongly (P120: 765 glia / 250 mature neurons; P132: 907 glia / 2,431 mature neurons; mature-neuron median 0.75 vs 0.28). We therefore treat the adult SM anchor (median of P120 + P132 = 0.340) and the 20%-of-amplitude boundary (0.226) as approximations; a strict adult plateau is not established in this dataset.
- SVZ targeted cells scored with the same gene sets (hits: mature 496/500, immature 484/500): among 12 testable types, |ΔM_brain| < 0.226 in 9/12, ΔM_brain < 0 (immature direction) in 8/12, and p < 0.05 and q < 0.05 in 6/12. The types exceeding the boundary toward immature were qNSC (ΔM = −0.581, 2.57×, q = 5.7 × 10⁻¹²), neuron (−0.256, 1.13×, q = 4.9 × 10⁻⁶) and OPC (−0.235, 1.04×, q = 1.6 × 10⁻³); most other types stayed within the boundary (e.g., microglia −0.015, astrocyte −0.045, neuroblast +0.028).
- Identity cost vs ΔM_brain ρ = −0.50 (p = 0.12, n = 10; higher cost trends toward immature); R_SM vs ΔM_brain ρ = +0.31 (p = 0.36).
- Interpretation: with an organ-matched neural maturation signature (rather than the kidney scVI model), the same high-identity-cost types (qNSC, neuron, OPC) cross toward immature while most types remain within the boundary, reproducing the qualitative A1 pattern without cross-organ projection. Limitations: GSE104323 is dentate gyrus rather than SVZ; M_brain is a signature score, not a scVI latent; SVZ and brain z-scoring are dataset-specific; the adult anchor is composition-confounded and the 20% boundary is an analogy, so this remains exploratory.

---

*Chinese internal annotations are kept in the appendix at the end of this file and are not part of the submission text.*

*Chinese internal annotations are kept in the appendix at the end of this file and are not part of the submission text.*

---
---

## Note 8 — Multi-scale equivalence audit, TF-module safe subspace and scoring package (post-freeze; scripts 90–91 and `scoring_package.py`)

### N8.1 Multi-scale TOST alignment audit (`scripts/90_p0_tost_alignment.py`)

We aligned the A-only corridor results with the independent axis2 TOST/δ_bio target-quadrant framework (read-only reuse of `axis2/kaggle_closedloop/results/stage5_svz_scan`; no axis2 files were modified). Under the axis2 bio criterion (δ_bio = 10% of the reference span; leave-one-out noise σ0; hw = t0.95,df·σ0; equivalent if |Δ|+hw < δ_bio, insufficient power if hw ≥ δ_bio), the animal-level SVZ pseudobulk analysis yielded **0/30 target-quadrant hits** across five lineages. OLG_Lin was directionally consistent (ΔA < 0 in 6/6 animals) and showed ΔM bio-equivalence in 6/6 animals, but no ΔA survived Holm correction (minimum raw p = 0.044, Holm = 0.263). IMMUNE_Lin showed ΔM not equivalent in 6/6 animals; ASC_Lin, NEURON_Lin and VASC_Lin had insufficient power for ΔM in 6/6 animals each.

The repro cell-level and per-animal layers are more permissive: cell-level A_reset_ok was 10/11 types, safe_window 7/11, animal-level A direction was maintained in 6/8 evaluable types (2 non-separable), per-mouse identity was preserved in 8/11 types (neuron non-separable), and the brain M_brain boundary was respected in 9/11 types. Requiring animal-level A direction + per-mouse identity + brain M within boundary gave a **loose three-axis corridor of 5/11 types** (astrocyte, endothelial, microglia, neuroblast, oligodendrocyte); **0/11 types met the strict animal-level axis2 target quadrant**. These are criterion stratification of the same cohort, not a contradiction: cell-level positivity does not equal animal-level A-only success, and OLG_Lin provides M-equivalence evidence only.

Bulk TOST was testable only where an in-cohort reference span existed. For GSE155740, all endpoints were `insufficient_power` (n = 4–5): ΔA_pan = +0.20 (oldward), ΔA_kid = −0.49 (youngward), ΔMmat = −0.10 (immature direction). For human MPTR part2, ΔMmat = +0.31 versus a 10% Fib→iPSC span of 0.026 (hw = 0.116, `insufficient_power`); the direction is more mature, not immature, so MPTR does not approach the iPSC state, but M invariance is not established. GSE201710 has no age-reference span and is reported as direction only (A_pan youngward in 3/4 tissues, Mmat immature in 3/4; bone marrow −0.47 A and −0.23 M).

### N8.2 TF/gene-module safe subspace (`scripts/91_p1_tf_module_safe_subspace.py`)

We computed A_pan (pan-organ core; hits up 292 / dn 208), A_kid (kidney A top 500; hits 443/425), and Mmod (developmental M top 500; hits immature 478 / mature 457) scores in the 36,514-cell Perturb-seq dataset (34,262 QC-pass cells; IMR90 log1p-CPM, per-gene module means) and joined them to the frozen 371-perturbation map (323 no_reset, 42 safe, 6 identity_break).

- 41/42 frozen safe calls satisfied the module-level safe definition (A_IMR90 shift < 0, p < 0.05, |ΔMmod| < 0.5 NT SD, identity_cost < 0.5); module_safe was 41/371 overall.
- Safe-call tiers: 6 Tier1 high-confidence (SOX10, PGR, TLX2, FOXP2, FOXA3, BSX), 0 Tier2, 36 Tier3 nominal. The four experimentally validated TFs (ZFX, E2F3, EZH2, STAT3) were all Tier3: supported by the IMR90 A signature (A-shifts −0.19 to −0.28) but not by multi-signature concordance (ZFX/E2F3 A_pan positive; EZH2/STAT3 A_kid positive).
- Across all 371 perturbations, IMR90 A youngward shift correlated with an immature Mmod shift (Spearman ρ = +0.498, p = 1.3 × 10⁻²⁴), whereas identity_cost was uncorrelated with Mmod shift (ρ = −0.053, p = 0.30). A_IMR90 shift was uncorrelated with A_pan (ρ = −0.038, p = 0.47) and weakly anticorrelated with A_kid (ρ = −0.171, p = 9.1 × 10⁻⁴).
- The six identity_break perturbations (CTCFL, STAT4, EGR1, HOXA1, JUN, MYC) had Mmod shifts between −0.21 and +0.22 SD and identity costs 0.51–0.84, indicating that identity break in this screen acts on the fibroblast/progenitor identity module rather than the developmental M module.
- Interpretation: a robust TF-level "A-movable, M-frozen" safe subspace is not established. Safe calls are nominally A-resetting with small M shifts, but the IMR90 aging signature is partly aligned with an immature/dedifferentiation direction, the four validated TFs do not show multi-signature A concordance, and the six Tier1 candidates are unvalidated. Limitations: cross-species mouse-to-human mapping of the M signature, single cell type (IMR90), non-independence of signatures, and an operational 0.5 SD M threshold rather than a pre-registered equivalence test.

### N8.3 Portable scoring package (`scripts/scoring_package.py`)

We implemented the three requested scoring axes as reusable functions with frozen signatures: `sm_distance = 1 − R_SM` (0 = SM anchor, 1 = old, <0 = younger than SM, >1 = worse than old); `age_drift_score` = A signature score (pan-organ core or kidney A or IMR90); `identity_preservation = clip(1 − identity_cost, 0, 1)`; and `m_escape = −ΔM / span` (span 0.432 z kidney, 0.226 brain, or Mmod SD; positive = immature direction). The frozen-result demo produced 416 unified rows across SVZ, Hishida 4F, human MPTR, Browder and Perturb-seq. Under the strict criteria (sm_distance ≤ 0.5, identity_preservation ≥ 0.5, m_escape ≤ 1), only 2/11 SVZ types fell in the corridor (aNSC_NPC, proliferating; 3/11 at an identity-cost threshold of 0.6), and 3/4 Hishida 4F types were classified as M_escape with identity_fail. For MPTR part2, the Fib→iPSC-normalized M-escape was negative for MPTR (more mature than fibroblasts, away from iPSC). All thresholds are operational and dataset-specific; the package is intended to standardize direction and reporting, not to substitute for independent equivalence testing. The implementation now also exposes a CLI (`python scripts/scoring_package.py --input genes_by_samples.csv --output scores.csv`; `--demo` regenerates the frozen table; `--selftest` runs the suite) and a 6-test unit suite (`scripts/test_scoring_package.py`, all passing), covering SM-distance, identity-preservation, M-escape, classification, signature direction and CSV round-trip.

## Note 9 — Transcriptional noise, CpG-layer partition and independent-cohort audit (post-freeze; scripts 92–99)

### N9.1 Transcriptional noise as an A-axis readout (`scripts/92_p4_transcriptional_noise.py`)

We tested whether aging drift is accompanied by transcriptional noise accumulation and whether partial reprogramming reduces it, using three datasets: GSE224438 SVZ targeted cells (young/old/old-reprogrammed), GSE252772 kidney developmental-aging series (12w/52w/92w), and TMS kidney aging (3m vs ≥18m). Metrics per cell type × condition: cell-to-centroid residual dispersion (`cell_disp`), gene-level CV² (`gene_cv2`), and per-cell expression Shannon entropy (`entropy`).

- SVZ: old > young entropy in 9/13 types (6/13 BH q<0.05), but old > young dispersion in only 2/13 types (0/13 q<0.05; most types lower in old). Reprogrammed vs old: entropy lower in 10/13 types (8/13 q<0.05), dispersion lower in 3/13. The neuron was an exception: entropy increased after reprogramming (+0.862, q=1.5×10⁻⁶), whereas qNSC entropy decreased (−0.343, q=1.5×10⁻⁶).
- GSE252772: 92w vs 12w showed increased dispersion in 0/14 types and increased entropy in 1/14 (none q<0.05); 52w vs 12w showed increases in 5/14 (3 q<0.05) and 3/14 (1 q<0.05), respectively.
- TMS kidney: dispersion increased in old vs 3m in 9/11 types (8/11 q<0.05). The X scale of this file made `gene_cv2` undefined and entropy ≈0, so only dispersion is interpretable for this cohort.
- Cross-type correlations of Δentropy (reprogrammed − old) with R_SM (ρ=−0.30, p=0.37) and identity_cost (ρ=−0.56, p=0.071) were not significant (n≈11).
- Interpretation: transcriptional noise is metric- and cohort-dependent and is not a robust cross-cohort independent A-axis readout. Partial signals exist (TMS kidney dispersion; SVZ entropy old↑/reprogrammed↓), with an opposite direction in neurons. Technical depth, composition and cell-cycle differences remain confounders.

### N9.2 CpG-layer A-drift vs M/identity partition and P17 RNA recheck (`scripts/93_p2_cpg_partition.py`)

Local GSE295416 mouse liver EPIC β matrix (18 samples: young 8, old 10; 142,041 CpGs after GPL32543 annotation alignment) yielded 1,975 age-DMPs (old vs young Welch q<0.05 and |Δβ|≥0.05). Promoter-proximal (±2 kb) CpGs of pan-organ A, kidney A, M mature/immature, liver identity and fibroblast/ECM identity genes were tested for age-DMP enrichment (Fisher exact, background = all promoter CpGs).

- No gene set showed significant enrichment after BH correction: A_pan_up OR=1.55 (p=0.092, q=0.73), A_pan_dn OR=0.80 (q=1.0), A_kid_up OR=1.11 (q=1.0), A_kid_dn OR=1.34 (q=0.76), M_mature OR=1.06 (q=1.0), M_immature OR=1.01 (q=1.0); liver and fibroblast identity promoters contained 0 age-DMPs.
- Sample-level promoter β scores: A_kid_up increased with age (p=0.002) and correlated with A_axis (ρ=0.68, p=0.0017) and methAgeScore (ρ=0.88); M_immature also increased with age (p=0.0005) and correlated with A_axis (ρ=0.81) and methAgeScore (ρ=0.87). M_mature correlations were non-significant (ρ=0.27/0.40).
- Interpretation: age-DMPs are not specific to A-gene promoters; M-immature promoters also drift with age and track the A axis/methylation age. Natural-aging liver methylation therefore does not support a CpG-layer "A-drift vs M/identity" partition. GSE156558 raw WGBS (45 cov files, ~1 GB) was not available locally, so its CpG-level partition (A-CpG reset vs M-CpG retention after single-cycle OSKM) was not run; only the frozen methylation age-axis summary (2/3 tissues reset) is retained. GSE231658 (skin WGBS: young 3mo, old 22mo, long-term 4F 22mo) is an independent candidate for this analysis; both this RRBS cohort and GSE231658 were subsequently analysed at promoter level (N9.4), with negative/underpowered results for A-specific CpG partitioning.
- P17 RNA recheck: using the B2 biomart-mapped GSE155740 RPKM sample scores, pan-organ core ΔA_pan = +0.2005 (Welch p=0.425; oldward; R_SM=−0.279), A_kid Δ=−0.4916 (p=0.078; youngward trend; R_SM=2.73), Mmat Δ=−0.1024 (p=0.258). Thus the previously NOT-TESTABLE RNA side is now evaluable: pan-organ A falls in the pre-registered "reset_or_oldward_by_sign" category with an oldward sign (not a youngward reset); the methylome age-axis reset (2/3 tissues) plus no youngward transcriptional A reset still supports an epigenetic–transcriptional layer separation, with the caveats that RNA was RPKM (not CPM) and pancreas-only.

### N9.3 Independent-cohort audit and prospective experiment spec (`scripts/94_p5_independent_search.py`)

A GEO E-utilities search (four query sets: partial reprogramming/OSK/OSKM/Yamanaka × aging/aged; cyclic/transient/partial reprogramming; OSK/OSKM/reprogramming × aging/aged/rejuvenation; partial chemical reprogramming) returned 82 unique GDS records; after excluding repro-used accessions, candidates were keyword-scored and manually audited (see `results/p5_independent_audit.md`).

- **No public cohort met the strict P23 definition** (same in vivo tissue with an SM-age reference, old control, partial-reprogramming arm, and usable expression/multi-omic data).
- Closest candidates: **GSE245385** (primary mouse SVZ NSCs in vitro; young 3–4 mo n=5 vs old 25 mo n=4; inducible OSKM ± dox at 6/18/48 h plus differentiation; bulk RNA-seq 65 samples) — closest independent neural system and suitable for an exploratory P23 replay; **GSE231658/GSE289856** (skin WGBS/ChIP-seq; young 3 mo, old 22 mo, long-term 4F 15→22 mo) — independent CpG-layer candidate; GSE246954/GSE247179 (ear fibroblasts in vitro, 4 mo vs 20 mo, chemical 2c/7c), GSE176206 (adipocytes/MSCs in vitro, young 2–4 mo vs aged 20–30 mo, TetO-SOKM), GSE297233 (human OSK ± dox, no age reference) — exploratory only.
- A minimal prospective experiment is specified in `results/p5_prospective_experiment_spec.md`: C57BL/6J mice at 3w/6w/12w (SM-A reference)/26w/52w/78–92w, n=6–8, 4–5 tissues, arms including old control, intermittent OSKM, sustained OSKM, iPSC boundary and young reference; same-cohort scRNA-seq + scATAC-seq + WGBS; batch orthogonal to age/treatment; pre-registered A/M signatures, animal-level TOST equivalence, identity-preservation and CpG A/M partitions.
- Exploratory replay of GSE245385 (`scripts/96_p5_gse245385_replay.py`; count table retrieved in full via a Kaggle kernel after two truncated direct downloads): 65 bulk RNA-seq samples of primary SVZ NSCs from 9 mice (iOSKM), media NSC/differentiation × 6/18/48 h × Dox/untr. Mouse→age assignment was derived mechanically (Dox-only groups are all old per sample titles) and validated: all 12 group age-counts match the series matrix, and the age gap in A_sig is positive in all 4 testable groups (NSC 18h +0.135, p=0.013). Signature hit rates pass the P23 ≥60% gate (A 315/363 up, 201/227 dn; M 490/500, 495/500). Dox effect (old Dox vs old untr, one-sided Welch, alternative ΔA<0): differentiation 18h ΔA=−0.059 (p=0.067) with R_SM=1.27; differentiation 48h ΔA=−0.060 (p=0.131) with R_SM=1.00; NSC 18h ΔA=−0.029 (p=0.22) with R_SM=0.21; 6h oldward. No comparison reached significance (n=4/group), and Mmat showed no significant immature shift in any group (0/4). The direction is consistent with the A-only corridor (youngward A, M stationary), but with an unstable R_SM denominator in differentiation medium (age gap ≈0.05), negative age_gap_Mmat in all groups (in vitro M behavior differs from in vivo tissue), and no identity readout, this remains an exploratory direction-level result, not a P23 validation.

### N9.4 Independent CpG-layer tests: GSE156557 RRBS and GSE231658 skin WGBS (`scripts/95_cpg_layer_rrbs_wgbs.py`)

To test whether the CpG-layer negative result of N9.2 was specific to the natural-aging liver array, we analysed two independent public methylome cohorts at promoter level. Promoter intervals were TSS ±2 kb from mouse GENCODE M1 (mm10); gene sets were pan-organ core A (A_up 363 / A_dn 227), the 500+500 M immature/mature genes (`m_axis_gene_corr.csv`), canonical tissue identity markers, 2,500 random protein-coding background genes, and 120 genes overlapping multiple sets (reported separately as `overlap`).

- **GSE156557 (RRBS; single-cycle OSKM; pancreas, spleen, liver; 45 samples, 5 per group per tissue; 13w young vs 52–54w old vs old + 1-week dox + 2-week recovery).** After requiring coverage ≥5 in ≥80% of samples per tissue, 6,872 (pancreas), 4,876 (spleen) and 1,308 (liver) promoter CpGs remained. Per-CpG age-DMPs (Welch q<0.05 and |Δβ|≥0.1) were essentially absent: 0, 1 and 0 in pancreas, spleen and liver respectively. The sample-level global promoter age axis (young ≈ 0, old ≈ 1) showed partial OSKM reversal (R = 0.425 pancreas, 0.426 spleen, 0.458 liver), but category-level R was inconsistent and not A-specific: pancreas A_up 0.68 / A_dn 0.11 / M_imm 0.56 / M_mat 0.85 / background 0.68; spleen A_up 0.18 / A_dn 0.09 / M_imm −0.14 / M_mat 0.12 / background −0.10; liver A_up 3.67 / A_dn 1.10 / M_imm 7.63 / M_mat 1.21 / background 0.78, with near-zero age gaps and only liver M_imm reaching p = 0.011 for treat vs old. RRBS promoter coverage is sparse and the analysis is underpowered for per-CpG DMPs; no A-specific CpG reset was observed.
- **GSE231658 (skin WGBS bigWig MML; young 3m n = 3, old 22m n = 4, old + 7 months cyclic 4F 15→22m n = 5; 12 samples, 3,757 promoters).** Global promoter methylation showed an age difference (old vs young mean Δ = −0.012 to −0.025, old hypomethylated; sample-level p = 0.024–0.045) and cyclic 4F shifted it back toward young (global R = 0.581; dox score 0.419). However, the reversal was not A-specific: sample-level R was A_up 0.64, A_dn 0.49, M_imm 0.75, M_mat 0.86 and background 0.72, with p_treat 0.114, 0.164, 0.076, 0.065 and 0.059 respectively; M/identity promoters shifted at least as much as A promoters. No promoter met the per-promoter drift criterion (q<0.05 and |Δ|≥0.03; 0/3,757), and identity_skin R = 11.2 reflects a near-zero age gap rather than a strong reset. GSE231658 is a long-term cyclic 4F arm, not a single-cycle design, and uses bigWig MML promoter means rather than per-CpG DMPs.
- **Interpretation.** Both independent cohorts show only a global partial promoter-methylation reversal, with no preferential reset of A promoters over M/identity promoters. Together with N9.2, the public CpG data therefore do not support a CpG-layer "A-movable / M-frozen" safe subspace; both analyses are exploratory and cannot replace the prospective same-cohort WGBS validation specified in `results/p5_prospective_experiment_spec.md`.

### N9.5 GSE245385 replay sensitivity: NSC identity, sex/plate covariates and per-mouse pairing (`scripts/97_p5_gse245385_strengthened.py`)

We extended the exploratory GSE245385 replay (N9.3) with a bulk NSC identity signature (Nes, Sox2, Sox1, Pax6, Fabp7, Slc1a3, Gfap, Vim, Prom1, Hes1, Notch1, Egfr, Cd44, Ly6a, Aldh1l1, Aqp4, S100b; 16/17 detected) and a differentiation signature (Tubb3, Dcx, Map2, Rbfox3, Syn1, Syp, Nefl, Nefm, Stmn2, Tubb2b, Mbp, Olig2, Pdgfra; 12/13 detected), plus sample sex from the series matrix (old 20F/20M, young 15F/10M; no mouse with discordant sex), well row/column and mouse identity.

- **Age gap (old untreated − young untreated):** A_sig was modestly higher in old (DIFF 18h +0.047, p = 0.29; DIFF 48h +0.060, p = 0.18; NSC 18h +0.135, p = 0.013), while NSC identity score was lower in old (DIFF 18h −0.125, p = 0.0041) and differentiation score higher (DIFF 18h +0.181, p = 0.017; DIFF 6h +0.200, p = 0.039), consistent with an age-related loss of NSC identity in this in-vitro system.
- **Dox effect:** the A_sig Dox effect remained non-significant (DIFF 18h −0.059, Welch p = 0.134; per-mouse paired p = 0.090; OLS covariate-adjusted treat coefficient −0.030, p = 0.254) and Mmat did not shift toward immature (OLS p = 0.568). However, Dox reduced the NSC identity score (DIFF 18h −0.081, Welch p = 0.051, paired p = 0.0045; OLS −0.111, p = 0.0013) and increased the differentiation score (DIFF 48h +0.177, Welch p = 0.077, paired p = 0.0158; OLS +0.113, p = 0.030), suggesting a possible differentiation/identity cost of Dox in differentiation medium rather than a clean A-only reset.
- **Caveats:** n = 4 old mice per group; bulk signatures are not per-cell identity-cost measurements; the GSE245385 design remains in-vitro and exploratory, not a P23 validation.

### N9.6 P1 Tier1 TF external validation search (`scripts/98_p1_tier1_tf_external_search.py`)

For the six unvalidated Tier1 TFs (SOX10, PGR, TLX2, FOXP2, FOXA3, BSX) we searched GEO DataSets (TF + perturb-seq/CRISPR/knockout/overexpression) and PubMed (TF + partial reprogramming/aging/senescence). The search returned no independent perturbation expression dataset that could test "A moved, M/identity unchanged" for these TFs (e.g., GEO counts: SOX10 224, PGR 86, TLX2 0, FOXP2 89, FOXA3 174, BSX 0; PubMed counts: 196, 82, 0, 26, 16, 4). The Tier1 candidates therefore remain experimentally unvalidated; literature hits are not treated as functional validation (`results/p1_tier1_tf_external_search_summary.txt`).

### N9.7 In-vitro A/M replay: GSE246954 chemical 2c/7c and GSE176206 SOKM (`scripts/99_p5_invitro_replay.py`)

Two additional in-vitro systems were replayed as exploratory tests (not P23 validation):

- **GSE246954 (bulk RNA; 4mo/20mo × untreated/2c/7c; n = 4/group; Ensembl-mapped).** Old untreated vs young untreated showed no significant A_pan age gap (Δ = −0.18, p = 0.12; A_kid +0.07, p = 0.25). Treatment did not produce a consistent A-only shift: 2c reduced A_kid (Δ = −0.31, p = 0.0055) but also strongly reduced Mmat (Δ = −0.37, p = 0.0025, i.e. toward immature) and Mimm (Δ = −0.35, p = 0.025); 7c did not shift A_pan (Δ = +0.028, p = 0.77) or A_kid (Δ = −0.088, p = 0.18) but again reduced Mmat (Δ = −0.376, p = 0.0021). The M shift is opposite to an A-only, M-spared pattern.
- **GSE176206 (scRNA; 52,663 adipose/MSC cells; SOKM Tg+ or Tg_Dox vs controls).** Aged vs young control age gaps were small and inconsistent (adipo A_pan +0.003, Mmat +0.113; MSC A_pan −0.015, Mmat +0.010). SOKM induction increased the mature M signature rather than moving toward immature (adipo Aged Tg+ − Aged Tg−: A_pan +0.083, Mmat +0.249, Mimm −0.203; MSC Aged Tg_Dox − Aged NegCtrl: A_pan +0.057, Mmat +0.173, Mimm −0.228). Thus SOKM in these in-vitro systems does not show youngward A reset and instead moves M toward more mature; batch/animal covariates were not modelled, so this remains exploratory.

## 附录：中文内部注记（内部审校用，不进入投稿包；修订扩展任务书要求的中文注记统一放此处）

### A1. 来源与转写纪律
- 本文件 Note 1–2 的全部数字逐字转写自 axis2 独立预注册审计（独立代码库、独立预注册）的收官报告 `D:\code\bioinformatics\axis2\docs\final_harvest.md`（tag v1.0-harvest，commit db3284f），并与其上游报告（f5_batchD_report / f5_batchD1_report / f3_f5_step3_summary / stage5_report）交叉核对；未做任何复算。
- 主稿与本补充材料均不得吸收审计内容为主稿自己的主张；引用一律注明「独立预注册审计，独立代码库」。

### A2. 逐字摘录（axis2 报告原文）
- 重编程（f5_batchD_report §1）：「**发育钟（Bohlin）**：day0 24.7 → ~16.4 收敛到 hESC 水平（H9 = 17.6）」「**判定：25/30 样本落入"两钟同降（co-reset）"象限**——重编程是**发育回拨**，不是"eAge 降而 devAge 不降"的选择性功能年轻化」。精度注记：batchD 报告的 24.7→~16.4 / H9=17.6 为摘要口径，final_harvest §2 精确表为 24.71→16.27（day28）、iPSC 201B7 16.41、H9 17.58——两者相容（舍入级），以 final_harvest 为准。
- 测量学注记（final_harvest §2）：「孕周钟在产后/多能性样本上为强外推区（D-1 已示产后饱和），D-2 的 devAge 读数应理解为"钟单位下的相对位移"，不是真实孕周」。
- 三情形（final_harvest §1.3）：「发育回拨（co-reset）｜重编程 D-2：25/30 样本｜两钟同降（horvath −54.6y 与 bohlin −8.4~−10.7 周同步）」「整体年龄交换｜异体共生 D-4：OldHet −0.29（p=0.032）/ YoungHet +0.18（p=0.008）｜两端相向移动、中点不变——钟跟随系统性循环生物学」「病理性贴龄｜HGPS D-1：加速度中位 +0.5 vs CTRL +0.4｜无超速、无分离」。
- 妊娠（final_harvest §3）：「**未复现声明**：Poganik 2023 报告妊娠期生物年龄可逆性；本数据 mammalian1 口径下原始 ΔA 方向为**正**（钟年龄上升），日历校正（TP4 自然衰老 ≈ +0.115 岁）后不再显著」「差异来源候选（如实列出，不裁决）：单官方钟 vs 原文多钟组合；n=13 vs 原文规模；血样平台/处理差异」「判据敏感性：**若不做日历校正会得到假阳性**（TP4 p=0.010）」。
- 目标象限（final_harvest §1.3）：「目标象限（eAge 降 ∧ devAge 不降 = 选择性功能年轻化）在全部数据中缺席（WGBS 描述性孤例 1/32，无检验支撑）」「不存在"放松判据就出现解耦阳性"的隐藏信号——阳性缺失是数据性质，不是判据过严」。

### A3. 精度差异备忘（非不一致，均取 final_harvest 精确值）
- TP4 校正后 p：final_harvest 0.168 ↔ f5_batchD_report/step3_summary 0.17（两位舍入）。
- TP2/TP3 p：final_harvest 0.232/0.492/0.275 ↔ batchD 0.23/0.49/0.28（舍入）。
- 样本量表述：final_harvest「13 母鼠 × 4 时点」↔ batchD「46 样本，13 母鼠 × 4 时点」（相容）。

### A4. 判据分层措辞模板（修订指令书规定，严格执行）
- 固定术语：**safety window (tolerance-based)**（可容忍的身份位移，非零位移）vs **complete decoupling (equivalence-based)**（ΔM≈0，TOST）——两术语不混用；主稿阳性结论（8/9、7/11、0.5 SD 窗）不改写、不降级。
- SVZ 差异表述模板：「同一队列在更严预注册等效判据下超出测量可行性；两个判读是判据分层，不是矛盾」（= the same cohort lies beyond measurement feasibility under the stricter pre-registered equivalence criterion; the two readings are criterion stratification, not contradiction）。
- 三层归因（推断单元/判据宽度/打分方式）只进 supplement（Note 3），不进主稿。
- SVZ 审计读数（stage5_report §2/§5）：目标象限命中 0/30；结局 3（数据不足以判定）；三重不可行——① aging δ_noise（657–1293）≫ δ_bio（132.15）；② ΔA 显著性与 ΔM/ΔF 等效检验功效不足（df=5、TOST 口径恒不足）；③ 轴方向 sanity 失败——两个方向上都不能作数。
- F3 审计读数（final_harvest §1.2）：目标象限 0/26；κ=0.10–0.61；可判定上限 1/t95,2=0.233；δ*₈₀≈1300–1400（≈0.5 δ_bio）；「判据显式声明了不可判定，而非藏进误差条」。
