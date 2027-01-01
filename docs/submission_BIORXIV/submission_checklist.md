# bioRxiv 提交核对单（配合 submit.biorxiv.org 表单逐项粘贴）

## 0. 准备
- 注册账号（submit.biorxiv.org），用 ihwork@163.com，查收验证邮件（人工步骤）。
- 注意：审核只在工作日进行，周五晚/周末提交会顺延到下一个工作日。

## 1. Submission 类型
- Article type: **New Results**
- Category: **Cell Biology**

## 2. 标题（直接粘贴）
An operationally separable maturation–aging decomposition of the single-cell transcriptome proposes a measurement framework for partial reprogramming

## 3. 作者
- Author: Lianqing Huang
- Affiliation: Independent Researcher, Changzhi, China
- Corresponding author: 是
- Email: ihwork@163.com
- ORCID: 0009-0001-7723-066X

## 4. 摘要（直接粘贴，217 词，bioRxiv 上限 300）
Partial reprogramming can reverse age-associated transcriptional changes, but it can also erode cell identity, and the field lacks a quantitative, dataset-grounded way to tell the two apart. Using a kidney developmental-to-lifespan atlas, we decompose the single-cell transcriptome into two constructed axes: a maturation (M) coordinate supervised by developmental gradients, stabilized by a shared maturation anchor that plateaus near sexual maturity (kidney 4/10, liver 5/6, heart 6/6 dataset–type combinations), and a post-maturation aging (A) axis defined as the M-residualized age correlation (held-out rho 0.213 +/- 0.135). In a targeted OSKM subventricular-zone cohort, the prespecified mouse-level primary analysis is the basis of inference: 8/12 cell types were estimable, all 8 shifted youngward, but only 1 survived FDR. Sustained four-factor induction broke identity (4/4), and two independent whole-body OSKM cohorts showed no certifiable reset. A conserved interferon/MHC-II axis transferred across mouse, macaque and human cohorts. In a transcription-factor Perturb-seq screen scored under procedural blinding, 42 of 371 perturbations fell in the window (29 after FDR), including all 4 experimentally validated TFs; magnitude confounding was uncontrolled. The cell-level descriptive window covers 7/11 SVZ types. We propose an operational safety window: youngward A-axis shift plus identity cost <0.5 SD, a post-hoc criterion that preserved 10/11 verdicts under animal-level analysis, ranked known unsafe cases as unsafe, and classified extended-youthful KLF1 as safe. We present this as a measurement framework, not a clinical safety margin.

## 5. Keywords（建议 5 个）
partial reprogramming; cellular aging; single-cell transcriptomics; cell identity; maturation

## 6. 文件上传
- Manuscript（主文件）: `docs/submission_STEMCELLS/STEMCELLS_submission.docx`（含 6 张内嵌图、图注、参考文献、DAS）
- Supplementary: `docs/submission_BIORXIV/SupplementaryFiles_biorxiv.zip`（补充材料 docx + 10 张补充图 + 8 张补充表）

## 7. 声明类字段
- Funding statement: None / This work received no external funding.
- Competing interests: The author declares no competing interests.
- Ethics: Not applicable（全部为公开数据的回顾性重分析，无人类/动物新实验）。
- Data availability: 已写入正文 Data Availability Statement（GEO/ArrayExpress 登录号 + GitHub + Zenodo）。
- Code availability: github.com/inewme/repro（tag v1.4-submission）；Zenodo concept DOI 10.5281/zenodo.25792845。
- Referees: 建议选 "No preferred reviewers"（独立研究者，不点名审稿人）。

## 8. License
- 推荐: **CC BY-NC-ND 4.0**（禁止商业使用与演绎修改，对框架类单作者稿件保护最强）。
- 若希望被最大范围引用/复用可改选 CC BY 4.0，但允许他人改写演绎。

## 9. 与期刊关系
- bioRxiv 表单问 "manuscript status / previously posted": 选 **No**（Zenodo 是数据/代码仓库，不算 preprint server）。
- Cover letter 中已写明 "ahead of submission to STEM CELLS"（用 `biorxiv_cover_letter.md` 的文本粘贴）。

## 10. 提交后
- 上线后拿到 bioRxiv DOI（如 10.1101/2027.01.xx.xxxxxx）。
- 把 DOI 记录下来；STEM CELLS 投稿系统的 preprint 一栏填该 DOI。
- 主稿/cover letter **无需**再补引该 DOI（DAS 已引 Zenodo；期刊不要求预印本自引）。如日后审稿人要求补引，再走 v1.4 流程。
