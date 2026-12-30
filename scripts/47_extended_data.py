"""Extended Data 图 1-10 拼装 + 主结论稳健性汇总表。

- ED 图：把既有单面板 PNG（主图未占用的）按主题组合为 ED1-10，
  PIL 拼接（统一面板高度 + 白底 + a/b/c 面板字母 + 顶部标题条）。
- 稳健性表：主结论逐行汇总（数据集/n/检验/效应量/置换或CI/敏感性），
  全部溯源 paper_core_numbers.md 与 results/ CSV。

输出: figures/ED_fig1-10.png + results/robustness_summary.csv
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")  # noqa: F401
from PIL import Image, ImageDraw, ImageFont

DIR = r"D:\code\bioinformatics\repro"
FIG = rf"{DIR}\figures"
RES = rf"{DIR}\results"

PANEL_H = 1000          # 统一面板高度 px
GAP = 36                # 面板间距
TITLE_H = 110           # 顶部标题条
FONT_SIZE_PANEL = 44
FONT_SIZE_TITLE = 40


def _font(size: int, bold: bool = True):
    for name in (["arialbd.ttf", "arial.ttf"] if bold else ["arial.ttf"]):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def assemble(ed_num: int, title: str, panels: list[tuple[str, str]]):
    """panels: [(filename_without_png_or_full, panel_letter_label)]"""
    imgs = []
    for name, _ in panels:
        p = name if name.endswith(".png") else rf"{FIG}\{name}.png"
        im = Image.open(p).convert("RGB")
        w = round(im.width * PANEL_H / im.height)
        imgs.append(im.resize((w, PANEL_H), Image.LANCZOS))

    W = sum(im.width for im in imgs) + GAP * (len(imgs) + 1)
    H = TITLE_H + PANEL_H + GAP
    canvas = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(canvas)
    d.text((GAP, 18), f"Extended Data Fig. {ed_num} | {title}",
           fill="black", font=_font(FONT_SIZE_TITLE))
    x = GAP
    for im, (_, letter) in zip(imgs, panels):
        canvas.paste(im, (x, TITLE_H))
        # 面板字母：白底黑字，压在面板左上角
        d.rectangle([x, TITLE_H, x + 66, TITLE_H + 66], fill="white")
        d.text((x + 12, TITLE_H + 4), letter, fill="black",
               font=_font(FONT_SIZE_PANEL))
        x += im.width + GAP
    out = rf"{FIG}\ED_fig{ed_num}.png"
    canvas.save(out)
    print("saved", out, f"{W}x{H}")


# ------------------------------------------------------------------
# ED 1-10（主图已占用面板不复用）
# ------------------------------------------------------------------
EDS = [
    (1, "GSE224438 cohort QC and cell-type signature overview", [
        ("GSE224438_qc_umap", "a"),
        ("GSE224438_signature_bars", "b"),
    ]),
    (2, "M/A axis construction internals and age tracking", [
        ("fig_ma_corr_heatmap_v3", "a"),
        ("fig_a1_age_v3", "b"),
    ]),
    (3, "scATAC regulatory layer: LSI age trajectory and motif composition", [
        ("fig_atac_lsi_age", "a"),
        ("fig_atac_motif", "b"),
    ]),
    (4, "Cross-tissue constraint and safety-window threshold sensitivity", [
        ("fig_crosstissue_brain_v1", "a"),
        ("fig_threshold_sensitivity", "b"),
    ]),
    (5, "Bulk-tier interventions I: p16-OSK mouse tissues and EZH2 CRISPRa liver", [
        ("fig_intervention_gse201710", "a"),
        ("fig_ezh2_liver_validation", "b"),
    ]),
    (6, "Sustained 4F liver validation and the unified cross-intervention map", [
        ("fig_gse144600_validation", "a"),
        ("ED_crossinterv_quant_map", "b"),
    ]),
    (7, "Population-tier interventions: CR/rapamycin ladder and heterochronic parabiosis", [
        ("fig_cr_rapamycin", "a"),
        ("fig_parabiosis_dualaxis", "b"),
    ]),
    (8, "Human post-mortem brain snRNA-seq: mouse brain aging signature tracks donor age", [
        ("fig_gse291605_wholebrain_aging", "a"),
    ]),
    (9, "Signature benchmark against published aging/senescence sets and the methylation register", [
        ("fig_signature_benchmark", "a"),
        ("fig_methylation_pairing", "b"),
    ]),
    (10, "Perturb-seq causal layer: framework map, permutation statistics and axis loop", [
        ("fig_perturbseq_framework_map", "a"),
        ("fig_perturbseq_stats", "b"),
        ("fig_perturbseq_axis_loop", "c"),
    ]),
]

# ------------------------------------------------------------------
# 稳健性汇总表（主结论；全部溯源 results/*.csv 与 paper_core_numbers.md）
# ------------------------------------------------------------------
ROBUSTNESS = [
    # (结论, 数据集, n, 检验, 效应量, 不确定性/置换/CI, 敏感性/备注, 溯源CSV)
    ("M axis tracks development (kidney)", "GSE252772 multiome scRNA + TMS kidney",
     "kidney atlas, developmental + lifespan", "Spearman (latent dim vs stage)",
     "rho = -0.56 (best PC 0.48, naive prior 0.11)", "-",
     "supervised > unsupervised baseline", "m_axis_kidney_v2.csv"),
    ("M/A axes orthogonal by construction", "same",
     "M-subspace 5 dims x A1-A10", "linear correlation",
     "~1e-16; max non-M cross-corr 0.31", "-",
     "construction-level, exact", "axis_independence_kidney_v3.csv"),
    ("A axis tracks age (held-out)", "TMS kidney; GSE167665 bulk 4 tissues",
     "21647 cells; 63 bulk samples 2-904d", "stratum-weighted Spearman; bulk Spearman",
     "sc +0.30; bulk muscle 0.75 / liver 0.50 / cortex 0.30 / lung -0.15",
     "GroupShuffleSplit by mouse.id, 4 folds (0.232+-0.208)",
     "lung negative = bulk composition caveat", "a_axis_stratified_v3.csv; gse167665_bulk_dualaxis.csv"),
    ("Regulatory decoupling (identity vs age peaks)", "GSE252772 multiome",
     "151632 cells, 60605 peaks; 373 identity peaks in detectable universe "
     "(kidney drift-peak set withdrawn: estimator audit)",
     "Fisher exact (identity vs detectable-peak universe)",
     "cCRE depletion 93.3% (348/373) vs 99.5% universe, Fisher p=3.8e-29 "
     "(avg-tie re-audit)",
     "-",
     "functional (not spatial) segregation",
     "m2_identity_ccre_fisher.csv; atac_ccre_independence.csv"),
    ("SM anchor in kidney, replicated in liver", "GSE252772/TMS; GSE171993 liver dev",
     "19465 anchor cells; 65891 liver cells", "3-part plateau criterion",
     "kidney 4/10 types pass; liver 5/6 pass", "-",
     "immunocytes borderline in both organs", "sm_anchor_kidney_v1.csv; gse171993_liver_mcoord.csv"),
    ("OSKM pulses reset A axis (SVZ)", "GSE224438 targeted cohort",
     "11 ct, n_rp 96-1549 per ct", "Mann-Whitney U per ct",
     "8/9 ct significant; microglia p=1.2e-15, shift 0.35",
     "qNSC overshoot 3.61 (dedifferentiation flag)",
     "neuron reverse (-3.66) reported as-is", "reprogram_a_axis_brain_v1.csv"),
    ("Safe window 7/11 ct, threshold robust", "same",
     "identity cost max 0.429 (safe) vs min 0.850 (4F)", "identity cost < 0.5 SD + A reset",
     "natural gap (0.43, 0.85) - any threshold in gap identical",
     "null one-sided p=0.31 (engineering line, not significance line)",
     "threshold scan 0.3-1.0 SD", "threshold_sensitivity_v1.csv; score_system_v1.csv"),
    ("Sustained 4F = identity break", "GSE144600 liver +-Dox",
     "4 ct, 4337 cells post-QC", "MWU + identity cost (SD)",
     "4/4 identity_break; cost 0.85-2.86, A-shift +0.86..+1.71",
     "MWU p <= 1.3e-21", "hepatocyte depletion +Dox consistent", "gse144600_liver_validation.csv"),
    ("M-escape calibration (full reprogramming)", "GSE106340 MEF->iPSC",
     "68319 cells, 10 time points", "L2 escape vs D0 centroid",
     "D8 peak 3.63 > iPSC 3.35; 20%-rule threshold 0.67 z",
     "-", "D0 baseline dispersion 1.41", "m_escape_gse106340.csv"),
    ("A-axis readout transfers to human brain", "CXG PFC myeloid (832k cells); GSE291605",
     "423 donors / 78555 nuclei; 31 donors / 80393 nuclei",
     "donor-level Spearman, Source-stratified Stouffer",
     "microglia rho 0.267 (M cohort), Stouffer z=2.93 p=3.4e-3; GSE291605 rho 0.727 p=2.8e-4",
     "Source stratification removes cohort confound",
     "signal in Homeo microglia; neurons ns", "gse291605human_pfc_myeloid_aging.csv; gse291605_wholebrain_ct_aging.csv"),
    ("Perturb-seq blind call reproduces validated TFs", "Sengstack IMR90 400-TF CRISPRa/i",
     "34262 cells, 371 perturbations", "permutation (1000x) + MWU + bootstrap CI + BH",
     "4/4 validated TFs nominal & validation-family; discovery-family 3/4 (q 0.022-0.065)",
     "bootstrap 95% CI exclude 0; threshold grid t=0.4-1.0 stable (Jaccard 0.86-1.0)",
     "CRI_STAT3 q=0.065 borderline (n=92)", "perturbseq_tf_framework_stats.csv"),
    ("Population tier: partial, schedule-dependent reset", "GSE292884 ITP; GSE284988 HSC; GSE299228",
     "17 compounds x 2 sex; CR n=4v4; 8-week n=3-6",
     "Welch t / Stouffer, tissue-matched MACA signatures",
     "R+A lifelong F delta=-0.64 p=0.025 (rf 0.78); HSC CR -0.29 p=0.005; 15/17 compounds ns; all 8-week ns",
     "cross-dataset Stouffer rapamycin p=0.131 (honest)",
     "batch caveat: ITP young controls independent batch", "cr_rapamycin_validation.csv"),
    ("Methylome and A axis are strongly coupled across the cohort "
     "(P9 reversed after positional-misalignment fix)",
     "GSE295416 + GSE295587 paired liver",
     "18 mice (8 young / 10 old), 142041 annotated CpGs",
     "Welch t; index-aligned cross-modal Spearman + Lu2023 formal clocks (task52)",
     "methylation p=1.8e-7; A axis p=3.7e-5; aligned cross-modal rho=0.831 p=2e-5; "
     "formal clock1 rho=0.827 / clock2 0.860 / clock3 0.839",
     "-",
     "post-clamp sampling; two age groups only (between-group separation dominates rho); "
     "array coverage limited (clock features 61-69%)",
     "methylation_pairing_gse295416_corrected.csv + clock_bridge_tests.csv"),
    ("MHC-II axis validated in human plasma proteome", "Oh 2023 Nature SomaScan (5 cohorts)",
     "n=5676, 4980 proteins", "module Stouffer (up direction)",
     "z=9.54, p=7.5e-22; 5/5 proteins q<0.05",
     "z truncated at p/2=1e-16 (conservative)",
     "SomaScan coverage 5/20 MHC-II genes", "plasma_proteome_axis_summary.csv"),
]


def main():
    for num, title, panels in EDS:
        assemble(num, title, panels)

    import pandas as pd
    df = pd.DataFrame(ROBUSTNESS, columns=[
        "conclusion", "dataset", "n", "test", "effect_size",
        "uncertainty_permutation_ci", "sensitivity_notes", "source_csv"])
    df.to_csv(rf"{RES}\robustness_summary.csv", index=False)
    print("saved robustness_summary.csv", df.shape)


if __name__ == "__main__":
    main()
