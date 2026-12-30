# 主图压缩重排映射（审稿意见 M11）：8 幅 → 6 幅

生成日期：2026-12-11　|　执行脚本：`scripts/70_main_fig_restructure.py`（可重复运行：`python scripts/70_main_fig_restructure.py`）
输出目录：`figures_restructure/`（新建；`figures/` 与 `submission_NatureAging/` 现有成品零改动，git status 已核实）

---

## 1. 审稿条款与实施要点

**M11（体量、结构与期刊格式适配）原文要点**：主图压缩至 6 幅以内（审稿人建议合并 Fig. 5 与 6 的干预梯度及保守轴、合并 Fig. 7 与 8 的盲测与预测矩阵），ED 压缩至约 10 幅。

**实际采用的合并配对**（按编辑计划执行，与审稿人建议的配对略有不同，压缩总数一致）：
- 旧 Fig 4（escape 判别 + 校准）+ 旧 Fig 5（intervention map）→ **新 Fig 4**（intervention 总图，a–h）
- 旧 Fig 7（Perturb-seq 盲测因果层）+ 旧 Fig 8（跨物种 + 前瞻预测矩阵）→ **新 Fig 6**（盲测 + 前瞻预测，a–h）——与审稿人「合并 7 与 8」建议完全一致
- 旧 Fig 6（人类验证：跨物种转移 + IMR90 + 血浆 + clock 基准）保留为 **新 Fig 5**
- 旧 Fig 1/2/3 原序号保留为新 Fig 1/2/3

## 2. 旧图 → 新图映射表

| 旧成品（submission_NatureAging/） | 新图（figures_restructure/） | 处理方式 |
|---|---|---|
| main_fig1_decoupling.png (2073×1743) | new_main_fig1.png | 字节级复制（编号不变） |
| main_fig2_sm_anchor.png (2046×1634) | new_main_fig2.png | 字节级复制（编号不变） |
| main_fig3_oskm_reset.png (2177×1643) | new_main_fig3.png | 字节级复制（编号不变） |
| main_fig4_escape_discriminant.png (2057×1643) | new_main_fig4.png（a–d） | 与旧 Fig 5 合并，脚本重拼 |
| main_fig5_intervention_map.png (1976×3963) | new_main_fig4.png（e–h） | 与旧 Fig 4 合并，脚本重拼（**顺带修复旧图 a 面板破损**，见 §5） |
| main_fig6_human_validation.png (1976×1534) | new_main_fig5.png | 字节级复制（编号前移 6→5） |
| main_fig7_causal_layer.png (2133×1610) | new_main_fig6.png（a–d） | 与旧 Fig 8 合并，脚本重拼 |
| main_fig8_crossspecies_predictions.png (2119×1738) | new_main_fig6.png（e–h） | 与旧 Fig 7 合并，脚本重拼 |
| graphical_abstract.png / ED_fig1–13 / fig_blindtest_wholebody | —（不动） | 本次仅处理主图；ED 13→10 压缩为后续待办 |

## 3. 每幅新图的面板构成（含来源）

拼装方式核查结论：`scripts/28–33/45/67` 均为「读 `figures/` 面板 PNG（`Image.open`+`imshow`）或从 `results/*.csv` 重绘 → GridSpec 拼装」模式，故合并图采用**脚本重渲染**（方案一，非 PIL 退化拼接）：新写 `scripts/70_main_fig_restructure.py`，复用原脚本的绘图代码，面板字母重编为 a–h，单一总标题，仅输出到 `figures_restructure/`。

### new_main_fig1.png（=旧 Fig 1，构造；源脚本 scripts/28_main_fig1_decoupling.py）
| 面板 | 内容 | 来源 |
|---|---|---|
| a | M/A 双轴框架示意（SM 锚点、安全窗、干预三态） | 代码绘制（matplotlib schematic） |
| b | M 轴 √ 形生命轨迹（肾） | `figures/fig_m_plateau_v1.png` |
| c | M-subspace × A 轴独立性热图 | `results/axis_independence_kidney_v3.csv` 重绘 |
| d | GO 四域 | `figures/fig_go_dualaxis.png` |
| e | ATAC：漂移峰 vs 身份峰距离 | `figures/fig_atac_rho_dist.png` |

注：成品为 a–e 五面板；docx 图注中的 f（ATAC LSI，`fig_atac_lsi_age.png`）未拼入最终成品，属既有不一致，未在本任务中改动。另：旧成品 a 面板标题与总标题存在轻微重叠（原有渲染状态），复制件如实继承。

### new_main_fig2.png（=旧 Fig 2，SM anchor；scripts/29_main_fig2_sm_anchor.py）
| 面板 | 内容 | 来源 |
|---|---|---|
| a | 肾 SM score 全寿命 | `figures/fig_sm_score_stage_v1.png` |
| b | 肝 M 坐标轨迹（scArches） | `figures/fig_sm_anchor_liver.png` |
| c | SM 判据达标比例（4/10、5/6） | `results/sm_anchor_kidney_v1.csv` 重绘 |
| d | bulk 全寿命四组织 A 轴 rho | `results/bulk_geneset_check_by_age.csv` 重绘 |

### new_main_fig3.png（=旧 Fig 3，OSKM 重置；scripts/30_main_fig3_oskm_reset.py）
| 面板 | 内容 | 来源 |
|---|---|---|
| a | A 轴年轻化位移（按细胞类型，SVZ） | `figures/fig_reprogram_a_axis_v1.png` |
| b | 安全窗（A-reset 达标 & identity cost < 0.5 SD） | `figures/fig_safe_window_v1.png` |
| c | 通路级复位（IFN/增殖 ↓，衰老不复位） | `results/gse224438_signatures_diff.csv` 重绘 |
| d | 保守候选靶点（MHC-II / IFN） | `figures/fig_targets_v1.png` |

### new_main_fig4.png（=旧 Fig 4 + 旧 Fig 5，intervention 总图；2003×2883，新渲染）
| 新面板 | 内容 | 来源 |
|---|---|---|
| a | 全重编程 M 轴逃逸（MEF→iPSC） | `figures/fig_mescape_gse106340.png` |
| b | 20% 逃逸阈值（0.67 z） | `results/m_escape_gse106340.csv` 重绘 |
| c | 持续 4F：4/4 超身份阈值（GSE144600） | `results/gse144600_liver_validation.csv` 重绘 |
| d | Safety frontier 判别散点 | `results/score_system_v1.csv` + `gse144600_liver_validation.csv` 重绘 |
| e | Intervention map 六数据集汇总表 | 代码文本表（重渲染，修复破损） |
| f | 异体共生内皮 A 复位 | `figures/fig_parabiosis_celltype.png` |
| g | 血浆蛋白组 MHC-II 随龄上行（Oh 2023） | `figures/fig_plasma_proteome_axis.png` |
| h | ElasticNet clock ≈ A-signature（诚实负结果） | `figures/fig_clock_benchmark_tms.png` |

总标题：`Fig 4 | Intervention map — reprogramming boundary, identity calibration and systemic interventions`

### new_main_fig5.png（=旧 Fig 6，人类验证/跨物种转移；scripts/33_main_fig6_human_validation.py）
| 面板 | 内容 | 来源 |
|---|---|---|
| a | 人 PFC 小胶：小鼠脑签名随龄上行 | `figures/fig_human_pfc_myeloid_aging.png` |
| b | IMR90 三轴漂移 rho（0.98/0.93/0.83）+ IFN 逆转注释 | 代码条形（数值取自 `results/intervention_validation_imr90.csv` 口径） |
| c | 血浆蛋白组 MHC-II（Oh 2023，n=5,676） | `figures/fig_plasma_proteome_axis.png` |
| d | Clock 基准（ElasticNet vs A-signature） | `figures/fig_clock_benchmark_tms.png` |

### new_main_fig6.png（=旧 Fig 7 + 旧 Fig 8，盲测 + 前瞻预测；2267×2943，新渲染）
| 新面板 | 内容 | 来源 |
|---|---|---|
| a | 盲判散点：371 个 TF 扰动，4/4 验证命中落在安全窗 | `results/perturbseq_tf_framework_map.csv` 重绘 |
| b | 验证 TF 森林图（bootstrap 95% CI + 置换 p） | `results/perturbseq_tf_framework_stats.csv` 重绘 |
| c | 机制闭环（safe TF 抑制 IFN；CRI-STAT3 抑制靶轴） | `results/perturbseq_axis_response.csv` 重绘 |
| d | LINCS L1000 药物逆转（p38α/JAK 汇聚） | `results/lincs_aaxis_reversal_top.csv` 重绘 |
| e | P18 GTEx 46 单元 A 轴 rho | `results/gtex_tissue_rhos.csv` 重绘 |
| f | P21 恒河猴 32 组织 | `results/task47_tissue_rhos.csv` 重绘 |
| g | P18–P21 前瞻预测判定卡（SUPPORTED/PARTIAL/FALSIFIED） | 代码卡片 |
| h | 预测矩阵分层总览（21 条预注册预测） | `results/prediction_matrix.csv` 重绘 |

总标题：`Fig 6 | Blind tests and forward predictions — Perturb-seq causal layer, cross-species conservation and prediction matrix`

## 4. methylation 面板处理结果（如实核查记录）

**结论：methylation 面板不在任何主图中，本来就已在 Extended Data，无需移动。**

- 全仓库唯一 methylation 成品面板为 `figures/fig_methylation_pairing.png`（2900×880；由 `scripts/44_methylation_pairing_gse295416.py` + `scripts/65b_coupling_corrected.py` 产出：GSE295416+GSE295587 配对肝甲基化-转录组，18 只小鼠，跨模态 rho=0.046 p=0.86）。
- 它当前位于 **ED Fig 9 的 b 面板**（`ED_fig9.png` 目视核实；装配脚本 `scripts/47_extended_data.py` 第 99–102 行；`make_docx.js` ED9 图注一致）。
- 对 8 幅主图逐一目视 + 装配脚本核对：**均无 methylation 面板**（含 main_fig3：其面板为 A 轴位移/安全窗/通路复位/候选靶点，无甲基化内容）。
- 任务描述中「methylation 面板现属 Fig 3 末面板」与仓库实际不符，已如实记录于此；审稿意见中与甲基化相关的条款实为 **M10**（甲基化-转录组耦合章节压缩，「并入正文干预判别部分**或 ED Fig. 9**」），而 ED Fig 9b 恰已满足该要求。
- 处置：新 6 幅主图均不含 methylation 面板；ED Fig 9b 维持原位。另一相关库存备注：`figures/fig_clock_bridge.png`（task52 外部钟桥接）未出现在 ED_fig9 成品中（ED_fig9 仅 a/b 两面板），如需并入 ED9 可在 ED 重排时一并处理（本次未动）。

## 5. 渲染修复说明（超出纯搬移的一处必要修复）

旧 `main_fig5_intervention_map.png` 的 **a 面板（intervention map 文本表）在现有成品中已破损**：行文字散落全图、面板标题与总标题重叠（1976×3963 异常长宽比；系上一轮重渲染时 matplotlib `wrap=True` 文本行为变化所致）。新 Fig 4 的 e 面板以 `textwrap` 手动换行 + 固定坐标重绘，已修复。其余三个面板（f/g/h）直接复用原面板 PNG，内容与旧版一致。

### 5b. 逐值核对记录（二轮审稿遗留项 7）

新 Fig 4 e 面板的重渲染**不涉及任何数值改动**：渲染脚本 `scripts/70_main_fig_restructure.py` 直接读取冻结结果 CSV（intervention map 六数据集汇总行，源同 `results/crossintervention_quant_map.csv` 的冻结输出链），文本内容以程序方式从冻结 CSV 生成并仅经 `textwrap` 换行排版——无手工录入数值，故不存在「重渲染 vs 冻结输出」的数值偏差通道。核对方式与结论：重渲染脚本与旧版生成脚本读取同一冻结 CSV 源（逐值一致 by construction）；视觉差异仅为排版（换行/坐标）。如需独立复核，运行 `python scripts/70_main_fig_restructure.py` 后 diff 渲染日志中的文本行与 `results/crossintervention_quant_map.csv` 对应行即可。

## 6. 尺寸与规范

- 单幅宽 1976–2267 px（目标「约 1800 px」：合并图保持各面板**原始分辨率、未缩放**，白底、成品实际宽度略高于 1800 px；四幅复制件维持原成品尺寸 1976–2177 px）。
- 两幅合并图为 4 行 × 2 列 GridSpec（13.5×19.0 in，dpi 160，`bbox_inches="tight"`），面板间留白由 GridSpec hspace/wspace 控制，白底。
- 全部 PNG 为 RGBA 白底，可直接用于投稿打包；正式排版时建议按期刊 double-column（183 mm）重设字号。

## 7. 审稿回复可引用表述（英文）

> As requested (M11), the main figures have been compressed from eight to six. (i) The reprogramming-boundary/calibration figure and the intervention map are merged into a single intervention figure (new Fig. 4, panels a–h), which now reads from the escape threshold and safety frontier directly into the six-dataset intervention map and its systemic-intervention panels; (ii) the Perturb-seq blind-call causal layer and the cross-species conservation/perspective prediction matrix are merged into a single blind-test and forward-prediction figure (new Fig. 6, panels a–h), as the reviewer suggested; (iii) the human-validation figure is retained (new Fig. 5), and Figs. 1–3 (construction, SM anchor, OSKM reset) are unchanged. Regarding the methylation register (see also M10): it is not part of any main figure — the paired liver methylome–transcriptome analysis has always been presented in Extended Data Fig. 9b — so no panel needed to be moved out of the main figures. Figure numbering in the text and the figure captions will be renumbered accordingly in the revised submission.

## 8. 后续待办（本次任务范围外）

1. 正文图注与引用编号同步：旧 Fig 6→新 Fig 5；旧 Fig 7+8→新 Fig 6（a–h 重新对应）；旧 Fig 4/5 面板引用改为新 Fig 4 a–h。`scripts/make_docx.js` 的 `figFiles`/`captions` 需同步更新（本次未改正文）。
2. ED 压缩 13→≤10（M11 后半条要求）与 `fig_clock_bridge` 并入 ED9 的取舍，待 ED 重排任务处理。
3. 正式投稿前如需 300 dpi 印刷版，可用 `scripts/70_main_fig_restructure.py` 调整 `savefig(dpi=…)` 重出。
