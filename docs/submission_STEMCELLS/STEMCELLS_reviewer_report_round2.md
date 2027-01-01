# 复审意见（第二轮） / Second-Round Reviewer Report

**Manuscript:** A separable maturation–aging decomposition of the single-cell transcriptome proposes an operational framework for partial reprogramming

**Journal:** *STEM CELLS* (Original Research Article)

**Round:** 2（针对 2026-12-31 20:32 修订版）

**Recommendation:** **Minor–Major Revision（再修一轮后投稿）**

---

## 一、总体判断

这一版修订质量很高，上一轮提出的主要问题已大部分实质性解决：摘要、标题、统计层级、阴性结果呈现、参考文献和图 3 均有明显改善。但仍有 **1 处实质性图文矛盾、1 处核心定义冲突**，以及一批新引入的图表排版/数据错误。当前版本 **尚未达到可投稿状态**，建议完成下列修改后再提交。

---

## 二、已解决或基本解决（认可）

- 标题改为 “proposes an operational framework”；摘要明确写入 “construction-based orthogonality”“post-hoc criterion”“mouse-level primary analysis”“condition fully nested in lane”“no robust M-frozen safe subspace established”，核心 overclaim 已撤回。
- SVZ 主分析已改为 mouse-level（8/12 estimable，全部 youngward，仅 microglia q = 0.018 显著；qNSC q = 0.095，仅为 nominal）；细胞数 16,291 vs 22,632、71.7% 匹配、lane ratio 0.16–3.29 均已交代。
- N8.2、N9.2、甲基化阴性、P23 post hoc 已写入正文/讨论。
- 0.67 z 的算术问题已承认并改为 “20% of iPSC coordinate；D0 baseline already exceeds it；order-of-magnitude anchor”。
- 图 1a、1c、3、5d、6b、2d、4f 图例均有对应修正；参考文献 5 已改正、3 已替换、重复条目已合并；正文数字（373/531、3.8×10⁻²⁹、1,975/3,562 等）已对齐。

---

## 三、仍需解决的主要问题

### 1. Fig 5a 与正文关键论断直接矛盾（最重要）

正文写：

> *“the mouse brain signature tracks age in a prefrontal myeloid atlas (423 donors; z = 2.93, p = 3.4×10⁻³; homeostatic microglia)”*

但 Fig 5a：

- **B. microglia, per cohort**：H (n=113) **ρ = −0.06, p = 0.53**；R (n=366) **ρ = −0.02, p = 0.92**；
- **A. all cells pooled**：H ρ = 0.21, p = 5.5×10⁻⁴；R ρ = −0.02, p = 0.92；
- 图标题写 “Human microglia: mouse brain signature tracks age”，但 microglia 两个 cohort 都是零效应；
- H + R = 479，与正文的 423 donors 也对不上。

**处理建议：** 说明 z = 2.93 具体来自哪个亚群/检验，并把它画出来；否则把正文 “tracks age … homeostatic microglia” 降级或删除。该点直接影响 “conserved across human” 的结论。

### 2. 安全窗口定义在主文与补充材料间仍冲突

补充材料 Methods 仍写：

> *“Safety window: significant A-axis young-shift AND identity_cost < 0.5 SD”*

但主文现在的 primary 是 mouse-level：8 个 estimable 类型中仅 **1 个** FDR 显著（qNSC 也只是 nominal），却仍写 “7/11 types fell within the operational 0.5-SD window”。

**处理建议：** 统一口径——要么按 mouse-level 重新定义窗口并重算 7/11，要么在正文和补充中明确窗口使用 cell-level 描述性 A-shift（并说明这不构成推断）。这是摘要 “operational safety window” 的核心定义，不能含糊。

### 3. 图表排版/数据残留问题（编辑一眼会看到）

- **Fig 2**：总标题与 panel b 标题重叠；**Fig 2c 的 “Heart combinations (6/6)” 柱高是 0.833（即 5/6），与标签 6/6 不符**，请核对数据或标签。
- **Fig 4e**：仍写 “GSE224438 OSKM SVZ: 8/12 tested types youngward (9/12 p<0.05), 7/11 safe”——旧的 cell-level 口径，与新的 mouse-level primary 不一致，需更新。
- **Fig 4f**：endothelial 条上仍标 “pooled p=0.442”，x 轴标签仍是乱码式 “(HA-<IA rejuvenation)”，y 轴 “Mesenchymal/?” 重叠；图注虽有解释，但图本身仍自相矛盾。
- **Fig 5b/5d**：panel d 顶部有来自 panel b 的浮动画字 “Δ = −2.13 SD (p = 2.9e-6)…” 盖住 panel d 标题；panel b 标题写 “partial OSK reversal”，但 panel 本身只有三根 age-correlation 柱，day-125 OSK vs GFP 数据只出现在图注里，没有画出来。请补 before/after panel 或改标题。
- **Fig 6**：总标题与 panel b 标题重叠；panel c 与 panel d 标题相撞（“axis d LINCS…”）；Fig 6a 的部分标签（CRA-E2F3/CRI-STAT3 等）压住数据点。
- **Fig 3b**：neuroblast / progenitor / aNSC_NPC 三个标签重叠。
- **Fig 1c**：图注称 “boxed rows = 5-dim M subspace”，但图上几乎看不出 boxed，建议加强或改文字说明。

### 4. 仍有未补的 accession、占位符和补充材料残留

- **DAS 仍缺** 正文实际引用的 **GSE122706**（heart）、**GSE328206**（liver ATAC）和 **GSE155740**（pancreatic OSKM RNA）。回复信称 GSE122706 已加入 DAS，但 DAS 那一行没有它。
- 正文标题页与 cover letter 仍为 `[Author name]`、`[email address]`、`[Date]` 占位符（若不是有意匿名，请补全；STEM CELLS 非双盲）。
- 补充材料仍出现 **“ED Fig. 3a”**（Nature 系列用语）和 **“companion locatability manuscript (reproduced verbatim)”**（Note 4）——回复信称已移除 companion-manuscript citation，但补充材料里仍在。
- **Ref 13 标题改错了**：Schiebinger et al. *Cell* 176, 928–943 (2019) 的正确题目是 “Optimal-transport analysis of single-cell gene expression identifies developmental trajectories in reprogramming”（https://www.cell.com/cell/fulltext/S0092-8674(19)30039-X），现在写的是 “Reconstruction of developmental landscapes by single-cell RNA-seq”。
- Ref 20、37 仍为 GEO-only 条目（可接受，但建议统一为 article 或明确标注 dataset）。

### 5. 措辞上还有几处“旧口径”残留

- Introduction：*“replicate it in liver and heart”*；Results 小标题 *“A sexual-maturity steady-state anchor, replicated across organs”* ——建议改为 “test for a consistent cross-organ pattern” / “supported across organs”，与正文 “retrain-sensitive, comparison-only” 的表述一致。
- 摘要 *“the A axis continues to rise”*：A 轴基因是按 post-maturity age correlation 选出的，建议加 “by construction” 或限定 “in kidney”。
- Methods：*“three prespecified criteria”* ——若没有真正 preregistration 记录，建议改称 “three operational criteria”，否则需给出冻结时间证据。
- Results 第 3 节 “efficiency was highest for proliferating cells … (8.8, 5.9) … (3.4)”：main text 中 “efficiency” 没有定义（补充材料有定义），请在主文加一句定义或删去具体数字。

---

## 四、投稿前最小 checklist

1. 修 Fig 5a 与正文的 microglia/423 donors 矛盾（最优先）。
2. 统一 safety window 定义（是否要求 significant；按 mouse-level 还是 cell-level 描述）。
3. 重出 Fig 2、4e/f、5b/d、6 的排版与数据标签；核对 Heart 6/6 柱高；更新 Fig 4e 的 SVZ 行。
4. 补齐 DAS 的 GSE122706、GSE328206、GSE155740；填 `[Author name]` / `[email address]` / `[Date]`。
5. 删补充材料 “ED Fig. 3a” 和 “companion manuscript” 文字；改正 Ref 13 标题。
6. 全文搜索 “replicate/replicated”“prespecified”“efficiency”，统一为修订后的口径。

---

## 五、结论

修订方向正确，技术性硬伤已基本解决；剩余问题以“图文一致性 + 定义统一 + 排版”为主，另有一处 Fig 5a 的实质性矛盾必须处理。处理完以上 6 项后，可作为 *STEM CELLS* 的 methodological framework 论文送审；若期刊要求实验验证，仍是编辑层面的风险点。
