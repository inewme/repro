# Cover Letter — bioRxiv posting

Manuscript title: **A dual-axis framework separates maturation from aging and
reads reprogramming, intervention and species transfer**

Posting category: Developmental Biology (secondary: Genetics; Systems Biology)

## Cover letter text

Dear bioRxiv Editors,

We post for review our study establishing a **dual-axis framework** that
separates postnatal maturation from aging in mammalian organs. The framework
derives two orthogonal, quantitative coordinates from kidney single-cell
data — an M axis (maturation, an scVI latent subspace spanned by
developmental stages) and an A axis (aging, a supervised signature
explicitly constrained to exclude identity-linked variation) — and validates
their behavior across the life course, across organs, across interventions,
and across species, with every confirmatory claim pre-registered.

The paper's main contributions are:

1. **A state anchor (SM anchor)**: maturation progresses through development,
   plateaus at sexual maturity, and remains frozen during aging, while aging
   programs rise — demonstrated in kidney, replicated in liver and heart
   (the latter under a fully pre-registered protocol with two sequencing
   modalities), and visible in whole-lifespan bulk data across four tissues.
2. **A plasticity threshold for axis reset**: transient OSKM pulses reset the
   A axis in 8/9 cell types and approach full M-axis escape, while
   OSK, rapamycin/CR, single-TF CRISPRa and heterochronic parabiosis do not
   — yielding a reproducible intervention ladder in which "extends lifespan"
   and "resets the aging axis" are separable. A pre-registered blind test of
   whole-body OSKM cohorts is reported honestly as negative, and a new
   pre-registered bulk test of transient OSKM in aged pancreas (GSE155740)
   is positive (permutation p = 0.021), locating the bulk-tier failure to
   intervention intensity rather than measurement resolution.
3. **A compartment-dependency map for cross-species transfer**: the
   kidney-derived A signature transfers to human brain and retina (donor
   level, pre-registered), fails in two human kidney cohorts (with evidence
   that disease-state composition confounds the harmonized atlas), and is
   directionally opposed in ultra-aged mouse liver resident-macrophage and
   endothelial compartments (pre-registered) — an honest map showing the A
   axis is not a universal aging programme.

All confirmatory endpoints were frozen in six pre-registrations stored in
the repository (results/preregistered_*.md), including all revisions made
before outcome data were touched; negative and reversed results are reported
alongside positives. The full computational pipeline (80 numbered scripts),
number provenance table (results/paper_core_numbers.md), and a reproduction
guide (REPRODUCING.md) accompany the manuscript; datasets are public (GEO /
CellxGene / figshare), and the one rate-limited 27.9 GB dataset was relayed
through a documented Kaggle pipeline with dual-side sha256 verification.

The work has not been posted or published elsewhere, and all authors approve
this posting.

Sincerely,
The Authors
