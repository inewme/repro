# Result — pre-registered GSE276656 external test (frozen 2026-12-30)

Executed on Kaggle (kernel `williamhlq/task52-gse276656`, v2) because local NCBI transfer was ~10 KB/s; Kaggle runtime ~70 s for all 7 AD-GFP/AD-OSK RNA h5 files (495 MB). Criteria: `results/preregistered_gse276656_engram_osk.md` (frozen before any expression/A_sig value).

## Inputs / QC
- 7 samples, Gene Expression only; n_raw 2,463–5,328 nuclei/sample; QC: nCount 500–30,000, nFeature 200–9,000, mt<2%.
- Viral features present and used: WPRE, CW3SL (and GFP); up/dn signature genes present: 190/200 up, 179/200 down.
- Infected cells per mouse: AD_GFP 304/1348/314; AD_OSK 279/243/613/541.

## Primary result (infected cells, per-mouse median A_sig; effect = AD_GFP − AD_OSK, >0 = youngward)
| group | mouse | n infected | median A_sig |
|---|---|---:|---:|
| AD_GFP | 21452 | 304 | 0.3269 |
| AD_GFP | 21556 | 1348 | 0.2694 |
| AD_GFP | 21561 | 314 | 0.2193 |
| AD_OSK | 21467 | 279 | 0.2727 |
| AD_OSK | 21479 | 243 | 0.2650 |
| AD_OSK | 21559 | 613 | 0.3502 |
| AD_OSK | 21635 | 541 | 0.3655 |

- effect = **−0.0415** (OSK slightly *higher* A_sig, i.e. oldward direction)
- exact permutation one-sided p = **0.1714** (min possible 0.0286); two-sided p = 0.3429
- Welch two-sided p = 0.3586
- cell-level MWU two-sided p = 1.37×10⁻¹⁵⁵ (pseudoreplicated, descriptive only)

## Secondary (infected excitatory: Slc17a7/Slc17a6>0, Gad1/Gad2=0)
- effect = **−0.0408**; exact permutation one-sided p = 0.2000, two-sided 0.4000; Welch p = 0.3814; cell-level MWU 1.21×10⁻¹²³.
- BH-FDR q (primary+secondary) = 0.2000 / 0.2000.

## Verdict
**PRIMARY SUPPORT: NO.** Under the frozen directional criterion (per-mouse median A_sig, AD_OSK vs AD_GFP, one-sided permutation p<0.05 and effect>0), GSE276656 does not support a youngward shift of the frozen brain A signature in targeted mPFC engram OSK cells; the point estimate is slightly opposite and well within permutation noise. This does not retest the SVZ lane-nested claim (different region, APP/PS1 disease model, 3-factor OSK, nuclear RNA) and cannot be used as positive external validation.
