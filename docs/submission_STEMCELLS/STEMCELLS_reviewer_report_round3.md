# 复审意见（第三轮） / Third-Round Reviewer Report

**Manuscript:** A separable maturation–aging decomposition of the single-cell transcriptome proposes an operational framework for partial reprogramming

**Journal:** *STEM CELLS* (Original Research Article)

**Round:** 3（针对 2026-12-31 21:35 修订版）

**Recommendation:** **Minor Revision（基本通过，小修后即可投稿）**

---

## 一、总体判断

第二轮提出的 6 类问题已 **全部落实**，且落实情况与回复信基本一致。逐项核验结果如下：

| 第二轮问题 | 核验结果 |
|---|---|
| Fig 5a 与正文 microglia/423 donors 矛盾 | **已解决**：重做 donor-level 汇总（423 donors；396 有 ≥20 cells/type：H 90、M 283、R 23）；正文改为“信号由 M cohort 驱动（microglia ρ=0.27，p=5.2×10⁻⁶；all myeloid ρ=0.30），H、R 为 null；Stouffer z=2.93 由 M 驱动；非 homeostatic 特异”；图注同步。 |
| 安全窗口定义主文/补充冲突 | **已解决**：主文与补充统一为“descriptive cell-level A-axis young shift（不要求显著性）+ identity cost < 0.5 SD”；推断限于 mouse-level primary。 |
| 图表排版/数据残留 | **基本解决**：Fig 2 标题不再重叠，Heart 6/6 柱高现为 1.0；Fig 4e 更新为 mouse-level 表述；Fig 4f 重绘、标签干净；Fig 5b 加入 D125 GFP/OSK 内嵌图；Fig 5d 浮动文字已去除；Fig 6 标题不再相撞；Fig 1c 橙框标注 M 子空间；Fig 3b 加 leader line。 |
| DAS、占位符、补充残留、Ref 13 | **大部分解决**：DAS 已加入 GSE122706/GSE328206/GSE155740；补充材料 “ED Fig. 3a” 与 “companion manuscript” 已清除；Ref 13 标题已改为 “Optimal-transport analysis…”；正文/cover letter 日期已更新（作者名与邮箱仍为占位符，需作者自行填写）。 |
| 旧口径措辞 | **已解决**：Introduction 改为 “test for a consistent cross-organ pattern”；Results 小标题改为 “cross-organ support and limits”；摘要加 “by construction”；Methods 改为 “three operational criteria”；“efficiency” 已在主文定义。 |
| 其他核验 | 正文数字与图一致（373/531、3.8×10⁻²⁹、1,975/3,562、0.67 z、ρ 0.39/0.67、η² 0.31/0.45 等）；图 2c、2d、3、4e、5、6 已重新生成并嵌入 docx。 |

**结论：** 核心科学问题与统计口径在第一、二轮已解决；本轮不需要再做大修。剩余仅为少量清晰性、措辞与排版问题（见下）。建议 **Minor Revision**。

---

## 二、仍建议修改的少量问题（Minor）

### 1. H / M / R 三个队列缩写始终未定义，而人类年龄关联完全由 M 队列驱动

正文、Fig 5 图注、补充材料中均只写 “H 90, M 283, R 23 / M cohort”，从未说明 H、M、R 各指什么（若为三个脑库/来源，例如 HBTRC、MSSM、ROSMAP，请直接写明）。由于：

- 人类 PFC 髓系的年龄关联 **只在 M 队列显著**（microglia ρ = 0.27），H 与 R 均为 null；
- “neurotypical adult subset” 与 “M cohort” 的关系未交代；

读者无法判断 M 是“某一脑库/批次”还是“某种诊断亚组”，也无法评估是否由单一队列/批次驱动。**建议：** 在正文首次出现处与 Fig 5 图注中定义 H/M/R；在 Discussion 明确“人类信号由单一队列（M）驱动，存在 cohort/batch 或诊断构成的混杂，尚未在 H、R 中复现”，并将此列为 human transfer 的主要限制。

### 2. Results 中 “three-part SM criterion” 仍只列出两项

Methods 已改为三项 operational criteria（12 周落在 sexual-maturity window；post-12w slope ratio < 0.5；anchor-state score 12→52 周变化 < 0.25 within-type SD），但 Results 第 2 节仍写：

> “satisfy a three-part SM criterion: plateau within the 12-week window (post-12w slope ratio < 0.5), and stable anchor-state score (SD < 0.25)”

只列了两项。请补齐第三项，或把 “three-part” 与 Methods 的表述完全对齐。

### 3. “prespecified primary analysis” 的措辞需要与时间线一致

Results 第 3 节写 “the **prespecified** primary analysis used the mouse as the unit”，Methods 亦说 “with the mouse as primary unit”。但回复信说明该 animal-level primary endpoint 是**本次修订新增**（`scripts/105_m15_animal_level_primary.py`，new script）。若该 primary endpoint 不在原 pre-registration 文档中（有 git 时间戳），请**不要称其为 “prespecified”**，改为 “primary analysis specified for this revision / post hoc animal-level re-analysis”，或在 Methods 中给出该 endpoint 的冻结时间与文件路径，以证明其确在查看结果前已写入。这是审稿人/编辑最敏感的一点，措辞必须准确。

### 4. 参考文献 20、37 仍为 GEO-only 数据集条目

- Ref 20：Khoddam, A., Weidemann, B., Eren, M. & Wilsbacher, L. *GEO Series GSE299228* (2026)
- Ref 37：Sarker, N., Yang, N. & Sen, P. *GEO Series GSE328206* (2026)

其他数据集已并入正式论文（如 Ref 13、15、28）。建议统一：若已有正式论文，改引论文；若暂无，则在参考文献格式上统一标注为 “GEO Dataset”，与其余 43 条 article 区分。

### 5. 作者信息占位符

正文标题页与 cover letter 仍为 `[Author name]`、`[email address]`（日期已更新为 31 December 2026）。回复信已说明无法代填，投稿前请务必补全；若为匿名审稿版本，请确认期刊是否接受。

### 6. 少量图面细节（可选修）

- **Fig 5a 右 panel**：PVM|R 的 ρ ≈ 0.44 是最高柱，但 R 队列仅 23 名 donor、PVM 子集更少；建议在每根柱上标 n（或注明 n<10 不作为解读），避免读者误以为 R 队列有明显信号。
- **Fig 4f**：底部注释文字压在 “Mesenchymal” 标签/柱上，建议上移或移到 panel 外。
- **Fig 3b**：aNSC_NPC / neuroblast / endothelial 三个标签仍略拥挤。
- **Fig 5b 内嵌图**：图注称 “IFN remains above the day 20 baseline”，但内嵌图未画出 day 20 baseline 线；可加一条虚线或删去该句。
- **Fig 6 高度 9.50 in**（docx 中）：请确认排版后未超出正文页高被自动缩放，导致小字不可读。
- Fig 5c、4g 字号较小，建议确认印刷分辨率下可读。

---

## 三、投稿前 checklist

1. 定义 H / M / R 队列；在 Discussion 明确 “人类信号由 M 单一队列驱动” 的限制。
2. Results 的 “three-part SM criterion” 补齐三项或与 Methods 对齐。
3. 核实 “prespecified primary analysis” 的措辞与时间戳；若为修订新增，改为 “post hoc / analysis specified in this revision”。
4. Ref 20、37 统一格式；补全 `[Author name]`、`[email address]`。
5. 可选：修 Fig 5a 柱 n、Fig 4f 注释重叠、Fig 3b 标签、Fig 5b baseline 线、确认 Fig 6 页面高度。

---

## 四、结论

第三版已把前两轮的核心问题全部处理到位：操作性框架定位清晰、统计推断层级正确、阴性结果与边界条件充分披露、图表与文字基本自洽。剩余问题均为小修级别，不影响科学结论。**建议 Minor Revision；完成上述 1–4 项后可接受。**
