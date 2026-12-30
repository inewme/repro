# Extended Data 重整映射与图注清单（二轮审稿接受条件）：14 幅 → 10 幅

生成日期：2026-12-11　|　执行脚本：`scripts/75_ed_restructure.py`（可重复运行：`python scripts/75_ed_restructure.py`；无随机数，全部新面板由冻结 CSV 重绘/逐点复刻原脚本口径）
输出目录：`figures_restructure/`（new_ED_fig1–10.png；重绘面板中间产物在 `figures_restructure/panels/`）
范围：只做图与映射文件。`figures/`、`submission_NatureAging/`、docs 正文、`scripts/make_docx.js` 均零改动；未 git commit。

---

## 1. 审稿条款与实施要点

- **M11 后半条 / Remaining item 1（ED consolidation）**：ED 由 14 幅压缩至 ≤10 幅，图注同步重编号 → 实际产出 **10 幅**，编号连续 1–10。
- **Remaining item 3（ED Fig. 3 / ED Fig. 12 panel redraws）**：承载撤回内容的面板重绘，**撤回结果不得以任何视觉形式残留在任何 ED 图中**：
  - 撤回内容 A：肾脏 **closing-peak motif scan**（原 ED3 b 面板；closing 峰集已随 argsort 平局秩审计整体撤回）→ **整面板移除**，以肾 identity-peak cCRE 分析替换（M2 重审计后存活的 identity 元内容）。
  - 撤回内容 B：**撤回的肾脏 drift-peak 构建**（原 ED12 a 面板中的肾对照注释 "kidney: 314.7 vs 1,082.8 kb, z = −7.0"，属基于已撤回肾 drift 峰集的距离构建）→ **注释移除**；GSE328206 **肝** ATAC 预注册阴性本身有效，肝面板全部保留；ED12 d 面板的肾参照为 **identity-peak** 口径（M2 重审计确认稳定，Jaccard 0.997），保留并把 p 值更新为平均秩重审计值（4.1e-29 → 3.8e-29）。
- 合并以内容相关性为准（审稿建议方向不强制）：
  - **new ED2 = 旧 ED2 + 旧 ED3（重绘版）**——同为"构建内部 + 肾 scATAC 调控层"；
  - **new ED4 = 旧 ED5 + 旧 ED6**——同为 bulk/细胞层干预验证 + 统一 cross-intervention 图；
  - **new ED8 = 旧 ED10 + 旧 ED11**——Perturb-seq 因果层 + 预注册全身盲测（审稿人建议的合并方向）；
  - **new ED10 = 旧 ED13 + 旧 ED14**——两者出自同一预注册（pan-organ 组成分解，`preregistered_panorgan_deconv_gtex_macaque.md`）且同属 M7 组成主导性/诚实补丁响应；GTEx 46 单元 rho 主图已在新主图 Fig 6e，**不重复收录**；
  - **new ED7 = 旧 ED9 + `fig_clock_bridge.png`**——顺带完成 fig_mapping.md §8 记录的"clock bridge 并入 ED9"待办。
- **修订扩展（2026-12-13，register 扩展轮）**：new ED7 增补 d/e 两面板（重编程时程 devAge + 双钟平面三情形示意），数据源为 axis2 独立预注册审计报告（`final_harvest.md`，tag v1.0-harvest）的冻结逐字转写 CSV（`results/register_extension/`，中文注释在 CSV 头部与脚本内），只重渲染 new_ED_fig7（`python scripts/75_ed_restructure.py 7`），其余 9 幅不重渲染；引用一律注明「独立预注册审计，独立代码库」。
- 旧 ED1/4/7/8/12 面板不变，但编号烧在图内标题条（47 脚本风格），**必须整图重渲染**改名，无法字节复制。

## 2. 旧 → 新映射表（14 → 10）

| 旧成品（submission_NatureAging/） | 新图（figures_restructure/） | 处理方式 |
|---|---|---|
| ED_fig1.png | **new_ED_fig1**（a–b） | 面板原样，整图重渲染改编号 |
| ED_fig2.png | **new_ED_fig2**（a–b） | 与旧 ED3 合并；a/b 原样 |
| ED_fig3.png | **new_ED_fig2**（c–d） | **b 面板（closing-peak motif scan）整体撤除**；LSI 面板保留为 c；新增 d = 肾 identity-peak cCRE 替换面板 |
| ED_fig4.png | **new_ED_fig3**（a–b） | 面板原样，编号前移 |
| ED_fig5.png | **new_ED_fig4**（a–b） | 与旧 ED6 合并；a/b 原样 |
| ED_fig6.png | **new_ED_fig4**（c–d） | 与旧 ED5 合并；c/d 原样 |
| ED_fig7.png | **new_ED_fig5**（a–b） | 面板原样，编号前移 |
| ED_fig8.png | **new_ED_fig6**（a） | 面板原样，编号前移 |
| ED_fig9.png | **new_ED_fig7**（a–b） | 与 clock bridge 合并（§8 待办）；methylation 面板取 `figures/` 已修正版（coupling rho=0.83） |
| ED_fig10.png | **new_ED_fig8**（a–c） | 与旧 ED11 合并；a–c 原样 |
| fig_blindtest_wholebody.png（=旧 ED11） | **new_ED_fig8**（d） | 与旧 ED10 合并 |
| ED_fig12.png | **new_ED_fig9**（a–d） | **a 面板去肾 drift-peak 注释重绘**；**d 面板肾参照更新为 M2 平均秩重审计值**；b/c 面板原样复用 |
| ED_fig13_deconv_macaque.png | **new_ED_fig10**（d–e） | 与旧 ED14 合并；两面板自冻结 CSV（`macaque_deconv_summary.csv`）逐点重渲染（原宽幅双联图拆分，suptitle 信息移入面板注释） |
| （旧 ED14 从未拼装，仅 CSV 齐备） | **new_ED_fig10**（a–c） | 首次组装：GTEx batch-audit 新面板 + GTEx deconv 两面板（自 `gtex_deconv_summary.csv` 重渲染）；46 单元 rho 主图不收录（已在新 Fig 6e） |
| graphical_abstract.png | —（不动） | 不在本次范围 |

## 3. 每幅新图的面板构成（含来源）

拼装方式：复用 `scripts/47_extended_data.py` 的装配风格（PIL、白底、统一面板高 1000 px、36 px 间距、110 px 标题条、面板字母白框黑字），扩展为**多行布局**（行内等高、行间堆叠、字母 a,b,c,… 按行优先自动编号）；≤2 面板时与 47 单行输出一致。

| 新图 | 面板 | 内容 | 来源 |
|---|---|---|---|
| new_ED_fig1（9172×1182） | a | SVZ 队列 QC UMAP（条件/细胞类型） | `figures/GSE224438_qc_umap.png` |
| | b | 冻结脑老化签名与通路模块得分 | `figures/GSE224438_signature_bars.png` |
| new_ED_fig2（3518×2218） | a | M-subspace × A 组分相关矩阵 | `figures/fig_ma_corr_heatmap_v3.png` |
| | b | A1 全寿命轨迹（肾训练队列） | `figures/fig_a1_age_v3.png` |
| | c | 肾 scATAC LSI 按发育阶段 | `figures/fig_atac_lsi_age.png` |
| | d | **肾 identity-peak cCRE 分析（替换撤回的 motif scan）** | **新绘** `panels/kidney_identity_ccre.png`（`m2_identity_ccre_fisher.csv` + `atac_ccre_independence.csv` + `m2_identity_by_ct.csv` + `m2_identity_peak_set_metrics.csv`） |
| new_ED_fig3（4438×1182） | a | 肾签名不天向转移至脑类型 | `figures/fig_crosstissue_brain_v1.png` |
| | b | 安全窗阈值扫描 0.3–1.0 SD | `figures/fig_threshold_sensitivity.png` |
| new_ED_fig4（5647×2218） | a | p16-OSK 老鼠组织（GSE201710）+ IMR90 ±P16OSK 时程 | `figures/fig_intervention_gse201710.png` |
| | b | EZH2 CRISPRa 老鼠肝（三读出） | `figures/fig_ezh2_liver_validation.png` |
| | c | 持续 4F 肝判别（GSE144600） | `figures/fig_gse144600_validation.png` |
| | d | 统一 cross-intervention 定量图 + 群体层剂量阶梯 | `figures/ED_crossinterv_quant_map.png` |
| new_ED_fig5（4147×1182） | a | ITP 17 干预阶梯 + GSE29228 肝 CR/rapa/metformin/TM5441 + GSE284988 HSC 终身 CR | `figures/fig_cr_rapamycin.png` |
| | b | 异体共生双轴响应 | `figures/fig_parabiosis_dualaxis.png` |
| new_ED_fig6（2957×1182） | a | GSE291605 全脑：小鼠签名 × 供体年龄（逐类型 Stouffer） | `figures/fig_gse291605_wholebrain_aging.png` |
| new_ED_fig7（3367×5326） | a | 签名基准（79 组已发表集） | `figures/fig_signature_benchmark.png` |
| | b | 配对肝甲基化-转录组（coupling rho=0.83，已修正版） | `figures/fig_methylation_pairing.png` |
| | c | Lu 2023 pan-mammalian clock 桥接（Welch p=3.3e-4；cross-modal rho=0.83） | `figures/fig_clock_bridge.png`（首次并入 ED） |
| | d | **甲基化 register 扩展：重编程时程 devAge（D-2 GSE54848，30 样本；co-reset 25/30）** | **新绘** `panels/register_devage_timecourse.png`（`results/register_extension/f5_gse54848_devage_timecourse.csv` 冻结转写，内置 assert） |
| | e | **甲基化 register 扩展：双钟平面三情形示意（co-reset / 整体交换 / 病理性贴龄 + 目标象限缺席）** | **新绘** `panels/register_dualclock_plane.png`（`results/register_extension/f5_dualclock_scenarios.csv` 冻结转写，内置 assert） |
| new_ED_fig8（3749×2218） | a | Perturb-seq 371 TF 框架图 | `figures/fig_perturbseq_framework_map.png` |
| | b | 置换统计 + 阈值网格稳健性 | `figures/fig_perturbseq_stats.png` |
| | c | 轴级响应闭环（IFN/MHC-II/target） | `figures/fig_perturbseq_axis_loop.png` |
| | d | 预注册全身 OSKM 盲测（诚实阴性，3 子图） | `submission_NatureAging/fig_blindtest_wholebody.png` |
| new_ED_fig9（2662×2218） | a | 肝基因组划分置换检验（**已去肾注释**） | **重绘** `panels/liver_atac_ed12_a_v2.png`（口径同 scripts/56） |
| | b | 方向富集森林点（肝） | `figures/liver_atac_ed12_b.png`（原样） |
| | c | 逐类型身份峰（肝，n=955） | `figures/liver_atac_ed12_c.png`（原样） |
| | d | cCRE 重叠肝/肾对照（**肾 p 更新 3.8e-29 + 覆盖度 caveat**） | **重绘** `panels/liver_atac_ed12_d_v2.png`（`liver_atac_ccre_overlap.csv` + `m2_identity_ccre_fisher.csv` + `atac_ccre_independence.csv`） |
| new_ED_fig10（3816×2218） | a | **GTEx 阳性单位批次残差化审计（新绘 dumbbell）** | **新绘** `panels/gtex_batch_audit.png`（`m7_gtex_positive_units_batch_audit.csv`，24 行冻结值经 assert 校验：15→12 存活/15 方向保持/GI 5→2/新阳性 4） |
| | b | GTEx NNLS 组成分解散点（冻结门 NOT IDENTIFIABLE） | **重渲染** `panels/gtex_deconv_scatter.png`（`gtex_deconv_summary.csv`，逐点复刻 scripts/66 A 图） |
| | c | GTEx 免疫占比漂移（Brain 5/11 上、GI 3/4 下） | **重渲染** `panels/gtex_deconv_immune.png`（同上 B 图） |
| | d | 猴 A 轴观测 vs 组成拟合（ratio 0.65，同号 27/32） | **重渲染** `panels/macaque_deconv_scatter.png`（`macaque_deconv_summary.csv`，复刻 scripts/65 A 图） |
| | e | 猴免疫占比漂移（24/32 正，binomial p=0.007，与 scripts/65 硬编码值一致） | **重渲染** `panels/macaque_deconv_immune.png`（同上 B 图） |

## 4. 撤回内容处理说明（逐处核查记录）

1. **原 ED3 b 面板（肾脏 closing-peak motif scan）——整体移除。** 该面板左右两半均以已撤回的肾 closing 峰集为分子（左：closing vs identity 的 TF 家族富集；右：closing 家族 × Perturb-seq TF 成员交联），无法只撤一半，整面板删除。全仓库检查确认 `fig_atac_motif.png` 不再出现在任何新 ED 图中。**替换面板**（new ED2 d）全部为 identity-peak 内容：cCRE 覆盖率（identity 348/373 = 93.3% vs identity 同数随机对照 99.8% vs 可测峰全集 5607/5633 = 99.5%；Fisher OR=0.0026，p=3.79e-29，**平均秩重审计口径**）+ 逐类型集合构成（531 行/373 唯一峰/13 类型；unique-peak Jaccard 0.997）。这些数值与 response letter M2 引用一致，属于审计后存活内容；图注措辞已按 M3 降级口径书写（只描述 identity 元性质，不提 drift–identity partition/功能分离）。
2. **原 ED12 a 面板的肾 drift-peak 对照注释——移除。** "kidney: 314.7 vs 1,082.8 kb, z = −7.0" 基于已撤回的肾 drift 峰集（drift→identity 距离构建），重绘后该面板仅保留肝观测 358.3 kb vs 置换 413.4 kb、one-sided p=0.885（预注册肝阴性，有效内容）。肝 opening/closing/drift 峰相关面板（a/b/c）全部保留（GSE328206 肝 ATAC 有效，仅撤肾 drift-peak 判定）。
3. **原 ED12 d 面板的肾参照——保留并更新。** 肾 cCRE 参照为 identity-peak 口径（M2 重审计确认稳定），且两器官 cRE 符号相反对照已被 M3 提升为框架 formal boundary，属必须保留的内容；肾条形值更新为平均秩重审计（93.3%/99.5%，视觉不变），注释 p 由 4.1e-29 更新为 3.8e-29（avg-tie re-audit），并加注背景覆盖率差异（94.7% vs 99.5%）的横比 caveat。
4. **其余 12 幅旧 ED 图逐面板排查**：无任何以肾 closing/drift 峰集为输入的视觉内容（ED1/2 为转录组构建与 QC；ED4–ED8 为干预与人类验证；ED10/11 为 Perturb-seq/盲测；ED13/14 为组成分解）。
5. **连带发现（如实记录）**：旧 ED9 图注（`scripts/make_docx.js` edCaptions）写 "uncorrelated at the sample level (rho = 0.046, p = 0.86)"，该结论已被 P9 判定为位置错位伪象并撤回；而图内面板本身（`fig_methylation_pairing.png`、`fig_clock_bridge.png`）已是修正后的 coupling rho=0.83。new ED7 图注按面板实际内容书写修正值；**make_docx.js 的旧图注字符串需在 docx 更新时同步**（本次未改正文/scripts）。

## 5. 新 ED 图注（英文，供直接粘贴进 Figure titles 块 Extended Data 部分）

> Extended Data Fig. 1 | GSE224438 cohort QC and cell-type signature overview. **a**, Quality-controlled cells of the SVZ reprogramming cohort, coloured by condition (left) and cell type (right). **b**, Frozen brain aging-signature and pathway-module scores by condition (cognition, inflammation, MHC-II, neurotransmission, cation/ferroptosis, proliferation).

> Extended Data Fig. 2 | M/A axis construction internals and the kidney scATAC identity-element layer. **a**, Linear correlation matrix between M-subspace latent dimensions (M0–M14) and A-axis components (A1–A10): the two axes are orthogonal by construction, and the residual maximum cross-correlation (0.31) is disclosed in Methods. **b**, A-axis component 1 (A1) trajectory across age in the kidney training cohort (1–30 months). **c**, Latent semantic indexing (LSI) embedding of kidney scATAC profiles coloured by developmental stage (embryo E16.5 to aged 92 weeks). **d**, Kidney identity peaks are depleted for ENCODE mm10 cCREs relative to an identity-size random control and the detectable-peak universe (93.3% (348/373) vs 99.8% and 99.5%; Fisher OR = 0.0026, p = 3.8 × 10⁻²⁹, average-tie re-audit), with the set composition shown per cell type (531 rows / 373 unique peaks across 13 cell types; unique-peak Jaccard 0.997 against the pre-audit set).

> Extended Data Fig. 3 | Cross-tissue constraint and safety-window threshold sensitivity. **a**, The kidney A signature does not transfer naïvely to brain cell types (myeloid +0.07, glial/endothelial reverse), motivating organ-matched signatures. **b**, Safety-window threshold scan 0.3–1.0 SD: window membership is stable across any threshold in the natural gap (0.43, 0.85 SD), and the chosen 0.5 SD operational criterion (response-letter M9) separates OSKM-safe from 4F identity-breaking types.

> Extended Data Fig. 4 | Bulk-tier interventions: p16-OSK tissues, EZH2 CRISPRa liver, sustained hepatic 4F and the unified cross-intervention map. **a**, p16-driven OSK in aged mouse bulk tissues (GSE201710): no A-signature reset in any tissue; the adjacent IMR90 replicative-senescence ± P16OSK passage time course supplies the intervention-validation signature. **b**, EZH2 CRISPRa in aged liver (Sengstack et al. 2026): gene-pattern reversal (A_5ig, MHC-II and candidate axes) without axis-level reset (R_rej = −0.206 vs +0.34 z, old direction) — the two-readout dissociation. **c**, Sustained hepatic 4F induction (GSE144600): all four assessable liver cell types are classified identity-breaking (identity cost 0.85–2.86 SD) with paradoxical oldward A-axis shifts. **d**, Unified quantitative map across all interventions: identity cost (SD, dataset-internal reference) vs A-axis shift (SD, negative = reset); single-cell interventions occupy the safe/reset quadrant, sustained 4F the identity-break quadrant, and population-level interventions (right) form an ordered reset dose ladder, with the OSKM per-cell-type reset range shown for reference.

> Extended Data Fig. 5 | Population-tier interventions. **a**, ITP 17-compound ladder in aged liver, GSE29228 liver CR/rapamycin/metformin/TM5441 arms and GSE284988 lifelong CR (+refeeding) HSCs, scored against tissue-matched MACA signatures; the only significant reset is lifelong rapamycin + acarbose in females. **b**, Heterochronic parabiosis (GSE193093): A-axis shift per tissue (10/14 organs rejuvenation-direction, 4/14 aging-direction), resolved to endothelial youngward reset at cell-type resolution in the main text.

> Extended Data Fig. 6 | Human post-mortem brain snRNA-seq: mouse brain aging signature tracks donor age. **a**, GSE291605 whole-brain cohort (31 donors; MFG 18–39 y, VLPFC 36–94 y): per-cell-type region-stratified Stouffer statistics of the mouse brain signature against donor age; the main-text donor-level estimates are microglia rho = 0.73 (p = 2.8 × 10⁻⁴) and astrocytes rho = 0.59 (p = 4.6 × 10⁻³); the young-adult-only region shows the expected developmental-range effect, not aging drift.

> Extended Data Fig. 7 | Signature benchmark, the methylation register, the pan-mammalian clock bridge and the dual-clock plane. **a**, Head-to-head comparison against published aging/senescence signatures (SenMayo, MA_RAT_AGING, MACA, Fridman-SENESCENCE, elastic net and others) in kidney single cells, brain myeloid and bulk organs. **b**, Paired liver methylome–transcriptome (GSE295416 + GSE295587, same 18 mice; both ages sampled after an identical hyperinsulinemic–euglycemic clamp): age DMPs (BH < 0.05, 3,562), RNA A axis separates age (p = 3.7 × 10⁻⁵), and the two registers are strongly coupled at the sample level (rho = 0.83, p = 2 × 10⁻⁵); the two-age-group design does not test register independence. **c**, Official Lu et al. pan-mammalian clock (clock1) on the same 18 mice: young vs old Welch p = 3.3 × 10⁻⁴, and clock age tracks the transcriptomic A axis (cross-modal rho = 0.83, p = 2.3 × 10⁻⁵) — the external clock reads the same coupling. **d**, Reprogramming time course on the dual-clock plane (GSE54848, HDF→iPSC, 450K, 30 samples; independent preregistered audit, independent codebase): the developmental (Bohlin) clock falls from 24.71 to 16.27 gestational-week equivalents across days 0–28 (floor ≈16 wk; iPSC passages 16.19–16.68; iPSC 201B7 16.41), converging to the hESC H9 anchor (17.58 wk), while the Horvath clock falls 54.17 → −0.46 years (total −54.6 y) — a developmental co-reset (25/30 samples), not selective functional rejuvenation; devAge readings are relative displacements in clock units (GA clocks extrapolate post-natally). **e**, Schematic of the three behaviours the dual-clock plane separates, with frozen audit values: developmental co-reset (reprogramming, D-2), whole-age exchange (heterochronic parabiosis, D-4: OldHet −0.29, p = 0.032; YoungHet +0.18, p = 0.008; midpoint invariant), and pathological on-target ageing (HGPS, D-1: acceleration median +0.5 vs +0.4, no separation); the selective functional-rejuvenation quadrant (eAge down, devAge flat) is absent in all audited data. Panels d–e are transcribed verbatim from the audit's final harvest report (Supplementary Note 1).

> Extended Data Fig. 8 | Perturb-seq causal layer and the pre-registered whole-body OSKM blind test. **a**, Framework map of 371 transcription-factor perturbations (A-axis shift vs identity cost with safety calls; experimentally validated TFs labelled). **b**, Label-permutation versus Mann-Whitney U p-values across all 371 perturbations (left) and safe-window robustness across the identity-cost threshold grid 0.3–1.0 SD (right; bar labels give validated TFs inside the window; nominal p < 0.05 vs BH-FDR q < 0.05). **c**, Mechanism loop: safe (rejuvenating) TF perturbations suppress the interferon and framework-nominated target axes relative to non-resetting TFs; the MHC-II axis is not TF-differentiated. **d**, Pre-registered blind test in two independent whole-body OSKM cohorts: no cell type reaches the reset criterion (all two-sided Mann-Whitney p ≥ 0.069; median reprogrammed − old-control differences ≤ 0.02 SD); cohort-2 young-versus-old reference separation is near zero in every type (all young cells derive from a single 2020 sequencing lane — age and batch confounded, shift_to_young uninterpretable); identity costs stay below the 0.5 SD window in every cohort-2 type — the blind failure sits on the reset leg, not the identity leg.

> Extended Data Fig. 9 | Pre-registered liver ATAC replication test of the regulatory partition (negative result). **a**, Genome partition in liver (GSE328206): median drift→identity peak distance, observed 358 kb versus matched-permutation null 413 kb (one-sided p = 0.885, 1,000 permutations, seed 0). **b**, Directional enrichment of marker-defined accessibility sets × A-axis direction: Fisher odds ratios 0.61–1.00, all p ≥ 0.61 (0/4 significant). **c**, Identity peaks per liver cell type (top 300 per type, |rho_age| ≤ 0.3; n = 955). **d**, Post-hoc cCRE overlap: liver identity peaks are enriched (98.1% vs background 94.7%, Fisher p = 1.7 × 10⁻⁷) whereas kidney identity peaks are depleted (93.3% vs 99.5%, p = 3.8 × 10⁻²⁹, average-tie re-audit) — opposite-sign behaviour between the two organs; background coverage differs (94.7% vs 99.5%), so the contrast is read as sign, not magnitude.

> Extended Data Fig. 10 | Cross-species bulk composition decomposition and GTEx honesty patches. **a**, Symmetric batch-residualization audit (SMNABTCH) of the 15 positive-significant GTEx units and the 5 GI negative units: 12/15 positive units retain significance, 15/15 keep positive direction, 4 batch-masked positives emerge, GI negatives fall 5 → 2; the P18 verdict grid is unchanged (SUPPORTED, patch verdict ROBUST). **b**, GTEx single-sample NNLS composition decomposition (46 units, TMS pan-organ reference): the pre-registered identifiability gate returns NOT IDENTIFIABLE (z-space relative residuals 0.94–0.99), so the panels are descriptive/post-hoc — composition-fitted versus observed A-axis rho per unit, with the embedded frozen v4 rhos passing the hard control. **c**, Immune-fraction drift versus age across the 46 units (Brain immune-up significant 5/11; GI immune-down 3/4; coloured = BH q < 0.05). **d**, Macaque (32 tissues × 17 monkeys): composition-fitted versus observed A-axis rho; median fitted/observed ratio 0.65, same-sign 27/32 (reference-covered tissues filled). **e**, Macaque immune-fraction drift versus age: positive in 24/32 tissues (binomial p = 0.007) — the formally supported cross-species composition layer.

## 6. 规格与复现

- 新图尺寸：ED1 9172×1182（与旧 ED1 同宽，沿用 47 单行口径）；ED2/ED4/ED8/ED9/ED10 为两行布局（2218 高）；ED7 五行（5326 高；register 扩展 d/e 面板自 `results/register_extension/` 冻结转写 CSV 重绘，2026-12-13 修订扩展，仅重渲染 ED7，其余 9 幅未动）；ED3/ED5/ED6 单行（1182 高）。行内面板统一高度 1000 px，白底 RGB PNG。
- 装配函数：`scripts/75_ed_restructure.py::assemble_rows`（47 脚本风格的多行扩展：标题条 110 px、字号 40/44、面板字母白框黑字按行优先 a,b,c,…）。
- 重绘/重渲染面板（`figures_restructure/panels/`）全部来自冻结 CSV，无随机数；GTEx/猴面板逐点复刻 scripts/65/66 的绘图口径（含图内注释文字，仅把 suptitle 中的冻结判定信息移入面板内）。`render_gtex_batch_audit()` 内置冻结值 assert（15/12/15/5/2/4），数值漂移即报错停止。
- 可重复运行：`python scripts/75_ed_restructure.py`（约 1 分钟；先重渲染 8 个面板，再拼 10 幅成品）。

## 7. 后续同步提醒（本次范围外，未改动）

1. `scripts/make_docx.js`：edFiles/edCaptions 数组需替换为上列 10 幅清单与新图注；旧 ED9 图注中 "uncorrelated (rho = 0.046, p = 0.86)" 为 P9 已撤回表述，须随 docx 更新一并替换（面板本身已是修正值 rho=0.83）。
2. Supplementary Table 1（`results/robustness_summary.csv`，由 scripts/47 生成）中 "Regulatory decoupling" 行引用 `atac_motif_family_enrichment.csv` 与 "533 identity / 500 closing"——closing 峰集已撤回，该行在表格更新时需改写（仅保留 identity-peak cCRE 与平均秩重审计口径）。
3. `docs/paper_nc_draft.md` 的 ED1–14 规划表与新正文引用编号需同步到本映射（正文改动不在本次范围）。
4. 正式投稿前如需 300 dpi 印刷版，可在同一脚本上按期刊 double-column（183 mm）重设字号重出。
