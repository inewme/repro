# Point-by-point response to the reviewer report

**Manuscript:** An operationally separable maturation–aging decomposition of the single-cell transcriptome proposes a measurement framework for partial reprogramming
**Author:** Lianqing Huang, Independent Researcher, Changzhi, China; ORCID 0009-0001-7723-066X; ihwork@163.com
**Target journal:** *STEM CELLS* (Original Research Article)

We thank the reviewer for a detailed and unusually constructive report. The major points were largely correct: the previous version overstated a construction-based decomposition as a biological discovery, presented cell-level tests as primary inference in a lane-nested cohort, and did not report several negative results already documented in the supplement. We have restructured the paper as a retrospective public-data methodology framework, changed the primary SVZ inference to the mouse level, added the negative and boundary results to the main text, and corrected the factual, numerical, citation and figure errors. Below, reviewer items are summarised and our changes are described with the resulting values.

---

## Major issues

### 1. Cell-level inference in a lane-nested cohort (Major #4, Priority 1)
**Response:** Accepted in full. The SVZ cohort now has an animal-level primary endpoint specified for this revision (post hoc; not part of the original registration), implemented in a new script (`scripts/105_m15_animal_level_primary.py`) and frozen table (`results/m15_animal_level_primary.csv`). Per-mouse pseudo-bulk means (>=10 cells per mouse and type) were standardised by pooled old-control cell-level SD; uncertainty is a Welch 95% CI, P values are exact two-sided permutation over all animal-label assignments, and BH-FDR is controlled across the 12 tested cell types.

- 8 of 12 types were estimable (>=3 animals per group at >=10 cells/type); all 8 shifted youngward, but only microglia remained significant after FDR (effect −0.237 SD, 95% CI −0.366 to −0.107, exact P = 0.0022, q = 0.018).
- Quiescent neural progenitors were nominal (effect −0.656 SD, 95% CI −1.224 to −0.088, P = 0.024, q = 0.095).
- Four types (aNSC/NPC, ependymal, neuron, OPC) were not estimable at the mouse level, including neurons (0 old-control animals at >=10 cells).
- Cell-level Mann–Whitney results are now labelled descriptive only (8/12 youngward, 9/12 P<0.05, neurons oldward).
- Lane–condition confounding is stated in the Abstract, Results and Discussion; lane-to-condition variance ratios are 0.16–3.29 (not 0.15–0.49), and the within-lane sensitivity check has only 1–2 usable pairs per type, so it cannot separate lane effects.
- Cell-count provenance is explicit: 16,291 author-annotated singlets versus 22,632 cells in the frozen projection set; 16,235 (71.7%; per-lane 46.6–92.9%) matched to 17 mice (5 young, 6 old control, 6 old+OSKM), with unmatched cells excluded and selection bias acknowledged.

### 2. Constructive orthogonality presented as biology (Major #2/#3, Priority 2)
**Response:** Accepted. We removed "statistically orthogonal, functionally distinct, and epigenetically bounded", "This rejects aging as development reversed", the "underdetermination" claim, and the unqualified "two independent biological processes". The revised text states that orthogonality is construction-based, reports residual cross-correlation up to 0.31 (Fig. 1c), acknowledges retrain instability of the latent set (overlap 2/5, 3/5, 2/5; top-1 correlations 0.555–0.642 vs 0.557 frozen), and treats the M/A axes as a coordinate system. The kidney ATAC drift-peak set is explicitly labelled withdrawn after an estimator audit; only the preregistered liver test is interpretable, and its result is negative.

### 3. Confusing "8 of 12 (9 significant; neurons oldward)" (Major #4, Priority 1)
**Response:** Accepted. The Abstract and Results now state: "Eight of 12 types were estimable; all eight shifted youngward; only microglia remained significant after FDR"; the descriptive cell-level tally is given as 8 significant youngward, 1 significant oldward (neurons) and 3 non-significant. The arithmetic is verified by the number audit.

### 4. Contradictory/negative results hidden in the supplement (Major #6)
**Response:** Accepted. Results and Discussion now report:
- Perturb-seq: 42/371 safe calls; 4/4 validated TFs are inside, but only 4/42 calls are experimentally validated; the validated TFs are Tier3 and supported by a single signature; the IMR90 A-axis shift correlates with immature M shift (ρ = +0.498) and a robust "A-movable, M-frozen" subspace is not established (Supplementary Note 8.2). The 78% precision is described as a permutation-based noise lower bound, not experimental precision.
- Methylation: no preferential A-promoter reset over M/identity promoters in liver or two independent cohorts (Supplementary Notes 9.2, 9.4); the CpG layer is explicitly negative.
- Bulk pancreatic OSKM RNA (GSE155740): kidney A signature shows a youngward trend (Δ = −0.49, P = 0.078), but the pan-organ core does not move youngward (Δ = +0.20, P = 0.43); the bulk A reset is signature-dependent.
- Prediction cards: P18–P22 were frozen before testing; P23 was frozen after exploratory examination and is labelled post hoc, not counted as independent validation.

### 5. "Blindly identified", "separating rejuvenation from dedifferentiation" (Major #6)
**Response:** Accepted. The Abstract, Results headings and Discussion now use "scored under procedural blinding of labels", "operational framework", and "associates with" rather than causal or validated classification claims. The Conclusion states the framework is retrospective and not clinically validated.

### 6. Title overstated "safety window" (Major #1/#2)
**Response:** Accepted. New title: "An operationally separable maturation–aging decomposition of the single-cell transcriptome proposes a measurement framework for partial reprogramming." The safety window is presented as one operational product of the framework.

### 7. M subspace selection rule and A1–A10 definitions (Major #2)
**Response:** Added to Materials and Methods: the five of 15 dimensions selected by monotonic developmental correlation (M0, M3, M10, M8, M1; leading ρ = −0.56); A1–A10 are the ten leading M-residualised principal components (not ten signatures); the operational score is the fixed-weight A-500 signature. Retrain stability and pairwise correlations are reported in Results and Methods.

### 8. Identity-cost definition and SD reference (Major #5)
**Response:** Added: identity cost = max(own-lineage marker loss, progenitor-score gain), each standardised by the old-control cell-level SD (not young SD). The 0.5-SD threshold is explicitly post hoc and operational, with stability across 0.3–1.0 SD reported because of the natural gap (0.43–0.85 SD).

### 9. Own publications/pia arguments, "safety window" pre-registered phrasing (Major #6/#7)
**Response:** The phrase "pre-registered safety window" was removed; the window is described as post-hoc/operational. The unpublished companion-manuscript citation was removed from the reference list and supplement text. Pre-registration is described as git-timestamped self-archival, not third-party registration.

### 10. Journal scope (no new experiments) (Reviewer summary item 6)
**Response:** We agree this is the principal remaining editorial risk. The paper is now positioned as a retrospective public-data operational framework and reporting standard, makes no new-experiment or clinical-safety claim, and reports its own negative results. We hope this makes the contribution appropriate for *STEM CELLS* as a methodological framework paper.

---

## Minor issues (factual, numerical, citations, figures)

| Reviewer item | Change made |
|---|---|
| Fig. 1a overlapping text | Fig. 1a redrawn as a clean box schematic; regenerated `new_main_fig1.png`. |
| Fig. 1c "M0–M14" vs 5-dim M subspace; unexplained A1–A10 | Legend and figure title state all 15 dimensions are shown, boxed rows are the 5-dim M subspace, and A1–A10 are M-residualised A components; residual max 0.31 shown in title. |
| Fig. 2b grey band to 12 wk on data ending at 8 wk; Fig. 2c liver 5/6 vs 6/6; Fig. 2d n=12 | Fig. 2b redrawn from the three sampled stages with the 12-week window as a non-sampled reference; Fig. 2c shows kidney 4/10, liver projected 5/6, liver intrinsic slope-ratio 6/6, liver intrinsic full 5/6, heart 6/6 combinations (4 unique types); Fig. 2d legend now states n=12 gene-set pairs (3 M × 4 A) on the same samples, not independent datasets or age groups. |
| Fig. 3a only 6/12 types; Fig. 3b SD reference/sign; Fig. 3c module "reset" sign; Fig. 3d | Fig. 3 fully redrawn from frozen CSVs (`scripts/106_stemcells_fig3.py`): all 12 types; mouse-level forest with 95% CI; operational window with negative = youngward; raw signed module differences explicitly not A-axis oriented; gene-level target scatter with the 10 immune/MHC-II genes highlighted. |
| 0.67 z arithmetic | Corrected: boundary = 20% of iPSC M-coordinate (0.2 × 3.35 = 0.67 z), not 20% of the D0-to-iPSC interval (0.39 z); D0 baseline already exceeds it. Methods, Results and Fig. 4b legend updated. |
| Fig. 4e text list not map | Relabelled as a summary table (text summary), not a quantitative coordinate map. |
| Fig. 4f endothelial P conflict | Legend now states tissue-level Stouffer z = 1.80, P = 0.036; pooled cell-level Mann–Whitney P = 0.44; n = 8 paired tissue contrasts; 10/14 organs pooled P = 0.125. |
| Fig. 5b before/after + significance; Fig. 5d ρ 0.39 vs 0.331 and leakage | Fig. 5 regenerated (`scripts/33_main_fig6_human_validation.py`): panel b states day-125 OSK vs GFP Δ for IFN/MHC-II/target with n = 2 vs 2 and notes IFN remains above day-20 baseline; panel d redrawn from `clock_benchmark_tms_kidney.csv` (ElasticNet ρ = 0.67 vs A 0.39; η² = 0.31 vs 0.45) and text now distinguishes the restricted TMS-only variant (ρ = 0.33, η² = 0.018). |
| Fig. 6b "all four exclude zero"; 6d background proportion; 6g P23 post hoc | Legend corrected (superseded after round 4 bootstrap re-extraction): all four bootstrap CIs exclude zero, including CRISPRi of STAT3 (−0.19 SD, 95% CI −0.35 to −0.03); LINCS hypergeometric background stated (273 compounds; 4/273 p38α, 13/273 MAPK/JAK); P23 marked post hoc and excluded from independent-validation count. |
| Ref. 3 spliced/duplicated; Ref. 5 wrong | Ref. 3 replaced with Mahmoudi & Brunet, *Curr Opin Cell Biol* 24, 744–756 (2012); Ref. 5 corrected to Lu et al., *Nature* 588, 124–129 (2020). |
| Dataset citations (old 13, 23, 30/31, 49, 47) | Merged into full articles: MEF→iPSC now cites Schiebinger et al. *Cell* 176, 928–943 (2019); p16-OSK cites Sahu et al. *Sci Transl Med* 16, eadg1777 (2024); paired liver methylome/RNA cites González et al. *Mech Ageing Dev* 225, 112068 (2025) for both GSE295416 and GSE295587. Old dataset-only refs 47 and 49 were deleted; GSE122706 is now cited in the Data Availability Statement. Reference list renumbered to 45 entries. |
| Missing GEO accessions in DAS | DAS now includes GSE104323, GSE156557, GSE176206, GSE231658, GSE245385, GSE246954, GSE247179, GSE289856, GSE297233, GSE33233, GSE58827 and GSE89275, plus the previously listed series; scripts listed as 01–111. |
| 533 vs 531/373 identity peaks; P = 4.1 vs 3.8×10⁻²⁹ | Main text corrected to 373 unique identity peaks (531 cell-type rows across 13 cell types), Fisher OR = 0.0026, P = 3.8×10⁻²⁹, matching Fig. 1d and the source table. |
| Methylation score not external clock; 3,562 vs 1,975 DMPs | Text calls it a within-data methylation score (top 1,000 age-hypermethylated CpGs), not an external clock; Supplementary Fig. 7 legend now notes 3,562 DMPs at BH<0.05 and 1,975 at q<0.05 with |Δβ|≥0.05 in the promoter re-analysis. |
| Threshold "pre-registered" and organ replication wording | Threshold and window are "post hoc operational" throughout; liver reported as 5/6 projected and 5/6 full intrinsic criterion (6/6 slope-ratio only); heart reported as 6/6 dataset–cell-type combinations (4 unique types). |
| Sign convention inconsistent | Main text and new Fig. 3 use negative = youngward with the SD reference stated; raw module scores are labelled as not A-axis oriented. |
| 9.5–19% precision conflict | Kept as validation-anchored base-rate precision alongside the model-based 78% noise lower bound, with both defined and the 42-call denominator explicit. |
| Word count/format | Abstract 217 words; Significance Statement 93 words; main text Introduction through Conclusion 4,861 words (4,954 including Significance Statement); 6 figures; 43 references — all within *STEM CELLS* limits. |

---

## Verification
- Number audit: `scripts/101_verify_manuscript_numbers.py` now defaults to the STEM CELLS manuscript and includes new animal-level checks; **39/39 PASS**.
- New primary analysis: `scripts/105_m15_animal_level_primary.py` -> `results/m15_animal_level_primary.csv` and `results/m15_animal_level_primary_summary.txt`.
- Figures: revised `new_main_fig1/2/3/5.png` regenerated; all 6 main figures embedded in `STEMCELLS_submission.docx`.
- Supplement: title updated to the new manuscript title; full methods retained; citations renumbered to the 45-reference list; old dataset/companion-manuscript citations removed.

---

## Second-round report (Minor–Major Revision)

We thank the reviewer again. All remaining items were addressed; the most important was the human PFC figure/text inconsistency, which arose because the old figure printed donor×cell-type row counts as if they were independent donors and the sentence over-generalized a cohort-specific signal.

### 1. Fig. 5a contradicted the text (423 donors vs legend 113/386/33; "homeostatic microglia")
**Response:** Corrected at the source. The atlas has 423 unique donors (H 97, M 302, R 24); 396 donors have ≥20 cells per type (H 90, M 283, R 23). The old legend counted donor×cell-type rows (113/386/33). We wrote `scripts/107_stemcells_fig5a.py`, which re-aggregates the cached cell-level scores to unique-donor means before computing within-cohort Spearman correlations, and regenerated Fig. 5a. The figure and text now state: the donor-level age association is carried by the M cohort (microglia ρ = 0.27, p = 5.2×10⁻⁶; all myeloid ρ = 0.30), H is null (microglia ρ = 0.06, p = 0.55) and R is null (ρ = −0.02, p = 0.92); the cross-cohort Stouffer test (z = 2.93, p = 3.4×10⁻³) is accordingly described as M-driven. Within M, the association is not specific to homeostatic-class microglia (ρ = 0.25; adaptive 0.18, PVM 0.16), and this over-claim was removed. The supplement now also records the 423/396 donor accounting.

### 2. Safety-window definition conflicted between main text and supplement
**Response:** Unified. The operational window is now defined in Methods as a descriptive cell-level A-axis young shift (no cell-level significance requirement) with identity cost < 0.5 SD; the 7/11 count is explicitly descriptive. Inferential claims are confined to the mouse-level primary analysis (8/12 estimable types youngward; 1 FDR-significant). The supplementary definition was changed from "significant A-axis young-shift" to the same descriptive wording and points to `scripts/105_m15_animal_level_primary.py`.

### 3. Figure layout and residual data artifacts
- **Fig. 2:** the heart bar denominator was subsequently changed in round 4 to unique types (4/4; 6/6 estimable dataset–type combinations in parentheses), superseding the earlier 6-row denominator; panel titles were shortened and top margin increased to remove the suptitle/panel-b overlap. Fig. 2d remains 12 M×A gene-set pairs per tissue, not 12 datasets.
- **Fig. 4:** panel b labels the bound as "20% of iPSC M-coordinate"; panel d plots `−shift_to_young` so the negative axis label matches the data; panel e is retitled "Intervention summary table" and the SVZ row now states the mouse-level primary result plus the descriptive 7/11 window; panel f was redrawn directly from `results/gse193093_parabiosis_celltype_summary.csv` with clean labels and explicit tissue-level (Endothelial z = 1.80, p = 0.036; n = 8 tissues) versus pooled cell-level (p = 0.44) statistics.
- **Fig. 5:** panel a uses the rebuilt donor-level figure; panel b no longer has an out-of-axes text block, shows the D125 GFP-versus-OSK IFN inset (Δ = −2.13 SD, p = 2.9×10⁻⁶, n = 2 vs 2), and states the non-significant MHC-II/target changes; panel c/d titles shortened to avoid collision.
- **Fig. 6:** increased row spacing/top margin, shortened and reduced panel titles, and adjusted label offsets; Fig. 6a now shows only concise gene labels.
- **Fig. 3b:** added per-label offsets and leader lines for neuroblast/proliferating/aNSC_NPC.
- **Fig. 1c:** boxed M-subspace rows now drawn in orange with heavier line width and labelled in the panel title.

### 4. Data Availability Statement, references and residual wording
- DAS now also lists GSE122706, GSE328206 and GSE155740.
- Ref. 13 title corrected to "Optimal-transport analysis of single-cell gene expression identifies developmental trajectories in reprogramming".
- Supplement: "ED Fig. 3a" → "Supplementary Fig. 3a"; Note 4 and its "companion manuscript/paper" wording rewritten as a separate preregistered maturity-plateau audit.
- Introduction "replicate it in liver and heart" → "test for a consistent cross-organ pattern"; Results heading "replicated across organs" → "cross-organ support and limits"; Abstract adds "by construction" for the rising A axis; Methods "three prespecified criteria" → "three operational criteria"; efficiency defined in the main text.
- Remaining placeholders: author name, affiliation and corresponding e-mail cannot be invented by us and must be supplied by the authors before submission; the date placeholder was updated.

### Verification after round 2
- Word count (regex excluding abstract, references and figure legends): body 4,861; with Significance Statement 4,954 (≤ 5,000); abstract 217 words.
- 6 main figures, 43 references; all regenerated figures embedded in `STEMCELLS_submission.docx`.
- Number audit rerun against the final manuscript (see `results/m11_manuscript_number_audit.txt`).

---

## Third-round report (Minor Revision)

We thank the reviewer for the careful check. All minor points were addressed; no scientific claims or primary numbers changed.

### 1. H / M / R cohort codes defined; single-cohort limitation added
**Response:** H, M and R are now defined at first occurrence in Results, in the Fig. 5 caption, and in the supplement. They are the three donor-source strata supplied in the release's `Source` metadata for the neurotypical adult subset (disease = normal, age ≥18): 423 donors = H 97, M 302, R 24 (median ages 40, 75, 79 y); 396 donors have ≥20 cells per type (H 90, M 283, R 23). Because the release provides only these single-letter codes (not brain-bank names), we retain the release labels and state this explicitly rather than guessing expansions; the contrast between H (younger, median 40 y) and M/R (older, 75–79 y) is now made explicit. In the Discussion, under "Human transfer is single-cohort", we now state that the human PFC association is carried only by stratum M (283 donors), with H and R null, that cohort/batch or diagnostic composition cannot be separated from aging, and that the signal has not been reproduced in an independent source.

### 2. Three-part SM criterion in Results
**Response:** Results now lists all three operational criteria exactly as in Methods: the 12-week stage lies in the predefined sexual-maturity window; the post-12-week slope is <0.5 of the 3-to-12-week slope; and the anchor-state score changes <0.25 within-type SD between 12 and 52 weeks.

### 3. "Prespecified" wording for the animal-level endpoint
**Response:** Corrected. Because the animal-level endpoint was added during revision, Results now calls it "the animal-level analysis specified for this revision … (post hoc re-analysis, scripts/105_m15_animal_level_primary.py; not part of the original registration)", Methods states "an animal-level re-analysis specified during revision (post hoc, specified during revision; …)", the supplement carries the same wording, and the response summary no longer calls it prespecified. The original registration is only claimed for the genuinely pre-registered analyses (e.g. the whole-body blind test and prediction cards).

### 4. GEO-only references 20 and 37
**Response:** Both dataset entries (GSE299228, Khoddam et al., 2026; GSE328206, Sarker et al., 2026) have now been moved out of the numbered reference list into the Data Availability Statement alongside the other GEO accessions. References were renumbered from 45 to 43, and all in-text citation markers were updated consistently.

### 5. Author placeholders
**Response:** Completed. The title page now lists **Lianqing Huang, Independent Researcher, Changzhi, China; ORCID 0009-0001-7723-066X; Correspondence: ihwork@163.com**; the cover letter is dated 1 January 2027. The manuscript is not intended as an anonymized version.

### 6. Optional figure details
- **Fig. 5a right panel:** each bar label now includes its donor count, e.g. "PVM | R (n=10)", and the panel title states "n = donors"; the caption notes that bar numbers are donor counts.
- **Fig. 4f:** the bottom annotation was moved to the lower-right inside the axes with a white background box, away from the Mesenchymal bar/label; bars are sorted ascending so this corner is empty.
- **Fig. 3b:** offsets for neuroblast, aNSC_NPC and endothelial were increased and leader lines added.
- **Fig. 5b inset:** a dashed line at −0.758 now marks the D20 GFP baseline, matching the caption sentence.
- **Fig. 6/page height and small-font panels:** Fig. 6 retains its 4-row layout for legibility of the original panels; the DOCX embeds it at full resolution, and we accept that on a 9.5-in page it scales down. Fig. 5c and Fig. 4g are unchanged.

### Verification after round 3
- Word count (regex excluding abstract, references and figure legends): body 4,861; with Significance Statement 4,954 (≤ 5,000); abstract 217 words.
- 6 main figures, 43 references; regenerated figures embedded in `STEMCELLS_submission.docx`.
- Number audit rerun against the final manuscript (`results/m11_manuscript_number_audit.txt`).

---

## Fourth-round desk review (Major Revision points)

We thank the reviewer for the detailed methodological critique. Below we separate changes made from points where we respectfully maintain the original design, with reasons.

### Changes made

1. **Kidney atlas citation (M11.1).** Results now cites GSE252772[7] (E16.5–92 weeks) for the scVI training atlas and states that Tabula Muris Senis[6] supplied the adult aging reference and held-out validation. The Methods and Results data-source descriptions now agree.

2. **Liver and heart SM criteria (M11.3).** Because the last liver sample is P56 (≈8 weeks), the 12-week SM window cannot be assessed in liver. We removed the "full three-part criterion" wording for liver and now report: 6/6 meet the slope-ratio criterion and 5/6 meet the two assessable criteria; the 12-week window is marked "not assessable". Heart is now reported as 4/4 unique types (6/6 dataset–type combinations). Methods, Results, Fig. 2c and its legend, and Supplementary Methods were updated.

3. **IMR90 n = 2 vs 2 p-values (M11.9).** We agree that a Welch p = 2.9×10⁻⁶ from 2 vs 2 samples is not interpretable. The p-value was removed from Results, Fig. 5b inset and legend; the statement now reports Δ = −2.13 SD with n = 2 vs 2 as descriptive and underpowered, and MHC-II/target changes as directional without statistical support.

4. **A-axis overshoot (M4).** We added the overshoot table (`results/m16_overshoot_sensitivity.csv`; script 108). Three types move beyond the young median: aNSC_NPC (+2.10 SD), proliferating (+2.91 SD) and qNSC (+3.61 SD). qNSC is already outside the window (identity cost 1.05); treating overshoot as unsafe reduces the safe window from 7/11 to 5/11. This is now stated in Results and the Fig. 3 legend. (We note that the +3.6 SD overshoot belongs to qNSC, whose efficiency is lowest, not highest; the reviewer's attribution to high-efficiency progenitors was slightly imprecise, but the failure mode is real and is now explicit.)

5. **0.5-SD "natural gap" (M5).** The cross-cohort "natural gap" statement (SVZ 0.43 vs 4F 0.85) was removed. Results now states that identity cost is standardised within each cohort, 3/11 SVZ types already exceed 0.5 SD at baseline, and 0.5 SD is a descriptive tolerance rather than a natural boundary. The "integer [original]" formatting in Methods was also simplified.

6. **Perturb-seq validated-TF ranking/AUROC (M6).** We added ranks and discrimination for the four validated TFs: 22nd, 28th, 39th and 56th of 371 by A-axis shift alone (AUROC 0.91, p = 0.005); removing the four leaves 38 safe calls among 367 perturbations. These values are in Results (`results/m16_perturb_validated_rank.csv`). We continue to state that 4/4 is same-study validation, not external.

7. **Scope wording and p-value cap (M10, M11.8).** Significance now says "proposes a candidate reporting template" rather than "offers a reporting standard"; Discussion says "candidate preclinical reporting template". Extreme cell-level p-values (p < 10⁻⁴⁹, p = 3.8×10⁻²⁹, 4.6×10⁻¹⁷, 1.6×10⁻²⁰, 7.5×10⁻²², 1.3×10⁻²⁴) were capped at p < 10⁻¹⁶ in the main text.

8. **QC cell count (M11.2).** The 151,632 figure is explicitly labelled "QC-passed paired multiome cells"; the raw public cell count differs because of QC, and the downstream tables use the QC-passed set consistently.

### Points not changed, with reasons

1. **M1 new cross-perturbation experiments (DNMT3A KO, HGPS, pure developmental perturbation).** These require new experiments outside a public-data reanalysis. We agree with the semantic point: the title says "proposes a measurement framework", the Abstract and Results state that orthogonality is construction-based, and Discussion says the decomposition is a coordinate system. We will not claim more than this; a new experimental test belongs to a follow-up study.

2. **M3 mixed-effects model with lane random effect.** When condition is fully nested in lane, condition and lane are collinear; adding lane as a random effect does not make the condition effect identifiable and cannot remove the confounding. A mixed model would therefore give uninterpretable condition estimates. We instead report the nested design openly, keep mouse-level inference primary, and state the limits; we have not added a model that would create a false appearance of separation. The requested unmatched-cell distribution and matching-rate sensitivity are legitimate follow-up analyses; the raw MULTI-seq demultiplexing table needed for a full type × group × lane breakdown is not in the frozen per-cell summary and would require re-running demultiplexing.

3. **M8 "OSKM-responsiveness filter explains the whole-body negative".** This conflates two different objects. The 176→10 filter defines candidate target genes (Fig. 3d/5/6c); the pre-registered whole-body blind test used the frozen brain aging signature (TMS brain top 200), not the candidate-target list. Removing OSKM-responsive genes from the candidate targets cannot make the blind-test signature blind to OSKM. We agree the candidate-target selection is exploratory and should be validated in an independent OSKM dataset; we do not accept the causal claim that this filter explains the negative whole-body result.

4. **M11.5 "no embedded figures / hash on page 25".** The submitted `STEMCELLS_submission.docx` contains 6 embedded main figures (verified media entries); the main markdown contains no such hash. This appears to be an artifact of the reviewer's PDF/markdown conversion pipeline. We will supply high-resolution TIFF/EPS figure files and source data with the final submission.

5. **M11.4 Fig. 2d pseudoreplication.** Fig. 2d reports only median and range of the 12 M×A gene-set pairs per organ; it does not compute a p-value with n = 12. Its legend and axis label already state "not independent datasets or age groups". We agree that these 12 values are not 12 independent replicates and will not present them as such.

6. **Refs 20 and 37 (GEO-only).** Both dataset entries (GSE299228, Khoddam et al., 2026; GSE328206, Sarker et al., 2026) were subsequently moved into the Data Availability Statement; references were renumbered 45 to 43 and all citation markers updated.

7. **M11.6 GitHub accounts / DOI / license.** The author has confirmed there is a single GitHub account: `inewme` (repository `github.com/inewme/repro`). `williamhlq` is the author's Kaggle username for hosted kernels, not a second GitHub account. No separate repository licence has been asserted; the code is provided for inspection and reuse of the public-data analyses.

8. **M10 functional endpoints and M7 perturbation-magnitude test.** No new wet-lab or functional endpoints can be produced from public data; we state the framework is retrospective and hypothesis-generating. The perturbation-magnitude/TF-expression analysis (C10) requires re-extracting raw Perturb-seq count matrices; we agree it is a priority follow-up, but it is not a quick text fix and is not claimed in the current manuscript.

### Verification after round 4
- Word count (regex excluding abstract, references and figure legends): body 4,861; with Significance Statement 4,954 (≤ 5,000); abstract 217 words.
- 6 main figures, 43 references; regenerated figures embedded in `STEMCELLS_submission.docx`.
- Number audit: `scripts/101_verify_manuscript_numbers.py` passes; new overshoot check added (`results/m16_overshoot_summary.txt`; `results/m16_perturb_validated_rank.txt`).

---

## Fifth-round desk review (second report): figure-text synchronization and remaining analyses

We thank the reviewer for inspecting the actual image content and for withdrawing the two earlier misreads. We verified every reported residual against the plotting scripts and fixed them at source.

### Figure-text synchronization (all fixed and regenerated)

- **Fig. 4e:** removed the stale `p=2.9e-6` and `p=7.5e-22` strings; IMR90 now reads "day 125 Δ=−2.1 SD (n=2 vs 2, descriptive)" and the plasma row reads "MHC-II/antigen presentation z=9.5 p<1e-16". Panel labels verified as "endothelial" and "OSKM" in the source script; figure titles standardized to "Fig. 4 |".
- **Fig. 1d:** title changed to "GO programmes of the four axis gene sets"; "functionally distinct" removed; figure title standardized to "Fig. 1 |".
- **Fig. 6:**
  - panel g title now reads "Prospective prediction cards P18–P21 (frozen before testing; P23 post hoc, not shown)";
  - panel a/b and the section heading are now explicitly labelled "exploratory"; the figure suptitle reads "Exploratory blinded Perturb-seq scoring...";
  - Fig. 6b legend corrected: **all four** bootstrap 95% CIs exclude zero (CRISPRi STAT3 −0.19 SD, 95% CI −0.35 to −0.03). The reviewer's visual reading of CRA-E2F3 upper bound as +0.02 is not supported by the source table (`boot_hi = −0.098`); see also §Corrections below.
- **Fig. 2 / Fig. 5:** titles standardized to "Fig. 2 |" and "Fig. 5 |"; Fig. 2 labels verified as "validation" and "SM window (12 wk; not sampled)" in the source script (the reported "validatlon/SM windou" is a font/OCR artifact).
- **Fig. 4 title/typos:** "endothelial" and "OSKM" were already correct in the script; "MHC-II B2M" was relabelled "MHC-II/antigen presentation".
- **Response letter:** the stale round-2 sentence claiming heart bar = 6-row denominator was replaced with the round-4 unique-type denominator (4/4; 6/6 dataset–type combinations), and the old "three of four CIs" statement corrected to four of four.

### Corrections of two further misreads

- **Abstract and 7/11:** the previous abstract did not report 7/11 at all; it reported the mouse-level 8 estimable types / 1 FDR-significant. The abstract now reports the cell-level descriptive window (7/11 types); the 5/11 overshoot sensitivity is given in Results and the Fig. 3 legend.
- **Fig. 4c:** hepatocyte identity cost in `gse144600_liver_validation.csv` is 2.861, so the text "0.85–2.86 SD" is the correct rounding; the bar height is 2.861 and the apparent 2.89 is visual reading error.

### Remaining substantive points

- **C10 (perturbation-magnitude confounding):** we accept the point and have taken option (ii): the abstract, Results section heading/text, Fig. 6 title, panel a title and legend now label the Perturb-seq screen **exploratory** and state explicitly that A-axis shift was not corrected for perturbation magnitude or TF expression change, so generic perturbation-response coupling remains possible. We no longer present 42/371 or 4/4 validated as an unqualified positive in the abstract.
- **M2 (composition):** we added a limitation sentence: bulk-tissue A shifts remain composition-sensitive; within-type SVZ and clonal Perturb-seq calls are not affected by tissue cell-type composition, but GTEx and plasma lack matched cell composition and cannot be fully decomposed. We already report the TMS composition η² comparison (0.31 vs 0.45) and the restricted TMS-only variant (ρ = 0.33, η² = 0.018). We do not claim the A signature is composition-independent. A full cross-cohort composition-adjusted table is not estimable because GTEx/plasma do not carry matched single-cell composition; we treat this as an explicit limitation rather than fitting an arbitrary deconvolution.
- **C9 (cross-source A identity):** the abstract now states that A-axis portability was limited to the conserved immune/IFN core and that full signatures were source-dependent; the Fig. 6 title now says "cross-species generalization of the immune core" rather than of the whole A axis. Cross-source correlations remain disclosed.
- **C10 full test** still requires re-extracting raw Perturb-seq count matrices and per-TF expression; we agree it is the priority next analysis and flag it as not done in this revision.

### Verification after round 5

- Figure-text synchronization fixed at source: `scripts/28_main_fig1_decoupling.py`, `29_main_fig2_sm_anchor.py`, `33_main_fig6_human_validation.py`, `70_main_fig_restructure.py`; all six figures regenerated and re-embedded.
- Word count (regex excluding abstract, references and figure legends): body 4,861; with Significance Statement 4,954 (≤ 5,000); abstract 217 words (≤ 250).
- Number audit rerun; all checks pass.

---

## Sixth-round desk review (third report): consistency, terminology and figure readability

The reviewer's third report was constructive and accepted our C9/C10 responses. We fixed every concrete inconsistency it identified.

### Changes made

1. **P22 inconsistency (N1).** The source matrix contains exactly P1–P21; P22 never existed. Results now reads "Of the 21 frozen cards (P1–P21), P18–P21 preceded testing; P23 was post hoc and is excluded from the 21 and from independent validation." Statistics now reads "The 21-card matrix (P1–P21) was frozen before testing; P23 was post hoc and excluded." Fig. 6g title was shortened to "Prospective cards P18–P21 (P23 post hoc, not shown)" and Fig. 6 caption already states P23 post hoc and not counted among the 21.

2. **Macaque 30 vs 32 (N2).** Results now says "Macaque (30 source tissues = 32 analyzed units, 17 females)[41]", reports "26/32 units positive"; Methods and the Fig. 6f legend use "32 macaque tissue/region units". The 30 source tissues are the dataset label; the 32 units are the tissue/region rows in `results/task47_tissue_rhos.csv`.

3. **√-shaped residual (N3).** Fig. 1b in-image title and the Fig. 1b legend both now read "two-phase life course".

4. **Reset/shift terminology (N4).** All definitional uses were unified: Fig. 1a schematic, Fig. 1a/Fig. 3b/Fig. 4f legends and the two Introduction definitional sentences now say "youngward A-axis shift"; "A-axis reset" was removed from the manuscript. Remaining uses of "reset" are ordinary verbs in result descriptions (e.g., "could not reset"), not the operational definition.

5. **Figure overlaps (N5).**
   - Fig. 6g title shortened so it no longer collides with panel h; Fig. 6 suptitle now matches the legend ("Exploratory blinded Perturb-seq scoring and cross-species generalization of the immune core"). Fig. 5 suptitle now matches its legend ("A conserved interferon/MHC-II drift axis and human cell validation").
   - Fig. 5b: the bottom annotation block that collided with the inset/x-axis was removed; the same information (MHC-II and target directional changes, n=2 vs 2, IFN above D20 baseline) is retained in the legend. (The numbers quoted by the reviewer, −0.25/−0.23 and n=1, do not appear in our source or figure; our values are −0.87 and −0.55, n=2 vs 2.)
   - Fig. 6e/f: y-axis labels were reduced (GTEx 3.4 pt, macaque 4.0 pt) to eliminate the double-printed/overlapping tissue labels.
   - All six main figures (including Fig. 3, script 106) were regenerated in this round; the earlier statement that all six were regenerated in round 5 was inaccurate because Fig. 3 was unchanged then.

6. **SVZ signature sensitivity (C9 addendum).** The requested sentence was already present in the SVZ Results paragraph: "across brain-derived signatures, direction was preserved (4–9 significant youngward types of 12; ρ = 0.965 top200–top500), whereas a kidney A-500 reference gave 7/12 significant youngward types, ρ = 0.105 and reversed neurons." We did not duplicate it.

7. **Word count.** Kept within 5,000 words after these consistency edits: body 4,861; with Significance Statement 4,954; abstract 217 words.

### Points not changed, with reasons

1. **M2 within-cell-type age correlation in TMS single-cell and liver GSE328206.** We accept the methodological point and have added the limitation in the GTEx/macaque Discussion, but did not add a new within-cell-type table in this revision. TMS single-cell and GSE328206 are large matrices whose within-cell-type A-signature scoring would require re-processing raw expression (the frozen GSE328206 output currently in `results/` is a donor-level external-test summary, not a per-cell-type age-correlation table). The existing evidence already bounds composition: TMS η² = 0.45 versus M-only 0.31 and restricted TMS-only ρ = 0.33, η² = 0.018, and SVZ is already within-type. We have not claimed composition independence for bulk GTEx/plasma; we prefer to state the limit rather than introduce a post hoc cell-composition analysis whose extraction is not part of the frozen pipeline.

2. **Optional chromatin identity-peak validation.** We agree this would be a useful construct-validity analysis (kidney 373 / liver 955 identity peaks versus transcriptomic identity cost), but it is optional and not required for the axis definitions; it is left for a follow-up.

3. **Refs 20/37 and DOIs.** Both GEO dataset entries were moved into Data Availability (GSE299228, Khoddam et al., 2026; GSE328206, Sarker et al., 2026); references were renumbered from 45 to 43 and all citation markers updated. DOI/volume checks are appropriate at proof stage; we have not altered citation metadata without the publisher's cross-reference feed.

4. **Supplementary Table 9 commit hashes.** The 21-card "What would have to be true" table is available as `results/prediction_matrix.csv`. A freeze timestamp or git commit hash column is not present in the frozen table; we will not invent values. If the editor requires this as a supplementary CSV, we can export the 21 rows with the repository tag only if the author supplies the archived version/tag.

5. **Author details, GitHub account ownership/licence, ISSCR statement.** Author name, affiliation, ORCID and correspondence email are now supplied (Lianqing Huang, Independent Researcher, Changzhi, China; ORCID 0009-0001-7723-066X; ihwork@163.com). There is one GitHub account (`inewme`); `williamhlq` is the Kaggle handle. The ISSCR statement and any repository licence remain author decisions.

### Verification after round 6
- Number audit: 39/39 PASS.
- Word count: body 4,861; with Significance 4,954 (≤5,000); abstract 217 (≤250).
- All six main figures regenerated and embedded in `STEMCELLS_submission.docx`; DOCX files rebuilt.

---

## Seventh round (accept-stage one-line fixes)

We thank the reviewer for the careful final check and for the formal retractions. All accept-stage items were applied:

- **R-1 (Fig. 3c p labels).** `scripts/106_stemcells_fig3.py` now formats any p < 1e-16 as `p<1e-16`; the two bars that previously showed `p=4.6e-17` and `p=1.6e-20` now read `p<1e-16`; Fig. 3 regenerated.
- **R-2 (Fig. 4g duplicate of Fig. 5c).** Fig. 4 panel g was removed from `scripts/70_main_fig_restructure.py`; Fig. 4 now has six panels (a–f), and the legend cross-references Fig. 5c (plasma proteome) and Fig. 5d (clock benchmark). Fig. 4 regenerated.
- **R-3 (title).** The title now reads "An operationally separable maturation–aging decomposition of the single-cell transcriptome proposes a measurement framework for partial reprogramming" in the manuscript, supplement, cover letter and response letter; the Fig. 1 legend and Results heading were aligned.
- **R-4 (positive "reset" verbs).** Results now reads "lifelong rapamycin + acarbose in females shifts liver A youngward" and "lifelong caloric restriction shifts HSC A youngward"; the frozen P19 card wording is retained verbatim, and negative statements are unchanged.
- **M2 wording.** The Discussion limitation now states explicitly: "in TMS, cell-type composition explains η² = 0.45 of A-signature age variance (vs 0.31 for the ElasticNet clock), SVZ is within-type and Perturb-seq clonal, and GTEx/plasma lack matched composition." No new analysis was added beyond this already-frozen number.
- **E1 (figure provenance manifest).** Added `docs/submission_STEMCELLS/figure_manifest.csv` mapping each figure to script, git HEAD (`a15bfa2`, working tree modified), output PNG and SHA-256; all six figures were regenerated in this round.
- **E2 (machine audit of plotting literals).** Added `scripts/109_figure_string_audit.py`, which scans the five plotting scripts for `√`, `A-axis reset`, `MHC-II B2M`/`B2M`, and literal `p=` values below 1e-16; output `results/figure_string_audit.txt` reports `TOTAL_HITS=0`.
- **E3 (font advisory).** The 3.4/4.0 pt labels in Fig. 6e/f are retained at source size with the figure supplied at full resolution; production can enlarge if the final print column is narrower than the canvas.
- **E4 (submission prerequisites).** Author name, affiliation, ORCID and email are now filled on the title page and cover letter (Lianqing Huang, Independent Researcher, Changzhi, China; ORCID 0009-0001-7723-066X; ihwork@163.com). There is one GitHub account (`inewme`); `williamhlq` is the Kaggle handle. The ISSCR statement and repository licence remain author decisions; refs 20/37 (GSE299228, GSE328206) have now been moved to Data Availability, leaving 43 references.

### Verification after round 7
- Number audit: 39/39 PASS; figure literal audit: 0 hits.
- Word count: body 4,861; with Significance Statement 4,954 (≤5,000); abstract 217 words.
- Six regenerated figures and manifest in `docs/submission_STEMCELLS/`; all DOCX rebuilt.

---

## Eighth round (final consistency pass before submission)

A final cross-document consistency check was run across the manuscript, supplement, cover letter, response letter and DOCX files. No scientific conclusions changed; the following consistency and factual corrections were applied:

- **Figure-legend citation numbers.** Fig. 1d Enrichr citation corrected from [35] to [34]; Fig. 2b scArches citation corrected from [32] to [31], matching the reference list and Supplementary Methods.
- **Title wording.** The title now reads "An operationally separable maturation–aging decomposition of the single-cell transcriptome proposes a measurement framework for partial reprogramming" (removing the repeated "operational" while retaining the construction-based "operationally separable" qualifier, and matching the Significance Statement).
- **Kidney anchor sentence.** Clause order clarified so that "12 weeks is an upper-bound anchor" refers to the 7/12 types that still declined from 3 to 12 weeks; the remaining 5 plateaued earlier.
- **Discussion enrichment statistics and limitation.** Benjamini–Hochberg q values added for the MHC-II/antigen-presentation (8/14, p = 1.7×10⁻⁷, q = 2.4×10⁻⁵) and complement (4/7, p = 2.8×10⁻⁴, q = 0.017) enrichments across the 280 set–pathway tests (`scripts/111_stemcell_enrichment_q.py`; `results/m18_stemcell_enrichment_q.csv`); Discussion now states explicitly that perturbation-magnitude confounding is uncontrolled.
- **Word counts and script range.** Recounted: Abstract 217 words; Significance Statement 93 words; main text 4,861 words (4,954 including Significance Statement); scripts listed as 01–111. All values synchronized across the cover letter, this response and the manuscript.
- **Final read-through corrections.** Methods clarified that the 0.213 ± 0.135 A-axis estimate comes from held-out-mouse nested selection (not a kidney-to-liver extrapolation) and that 0.78 is a permutation-based precision lower bound; Discussion corrected the liver criterion wording to "two assessable criteria", attributed the composition η² of 0.31 to the ElasticNet clock (not "M-only"), and replaced "31/46 GTEx units null" with "26/46 GTEx units are non-significant" (15 positive- and 5 negative-significant at q < 0.05). Results clarified that the GSE155740 kidney-signature estimates come from the frozen endpoint model versus the post-freeze common-framework re-analysis; the Data Availability Statement and cover letter cite the concept DOI (10.5281/zenodo.25792845; this submission archived as v1.3-submission) so the archived and submitted text are identical.

### Verification after round 8
- Number audit: 39/39 PASS; figure literal audit: 0 hits; 6 figures embedded; 43 references.
- Word count: body 4,861; with Significance Statement 4,954 (≤5,000); abstract 217 words.
- Manuscript, supplement, cover letter, response letter and all four DOCX files synced.
