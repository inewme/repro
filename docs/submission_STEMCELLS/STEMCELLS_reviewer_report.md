# Reviewer Report

**Manuscript:** Separable maturation and aging axes of the single-cell transcriptome define an operational safety window for partial reprogramming

**Journal:** *STEM CELLS* (Original Research Article)

**Recommendation:** **Major Revision**（若编辑要求实验验证，则倾向拒稿）

---

## 一、总体评价

本文用公共单细胞数据构建 maturation（M）与 aging（A）两条轴，提出 sexual-maturity（SM）anchor 与 0.5 SD identity cost 的“operation safety window”，并对约 20 个公共干预数据集与 Perturb-seq 进行回溯/前瞻打分。概念有野心、透明度高，但目前把“操作性分析框架”写成了“已确立的生物学发现”，核心阳性结论在统计推断单位、可识别性与定义自洽性上存在硬伤，需要实质性重写与重分析，而非文字修改。

**值得肯定之处：**

- 用 M/A 两轴 + SM anchor + identity cost 统一打分公共干预数据的想法有概念价值；interferon/MHC-II 跨物种保守性的观察有趣。
- 对阴性结果、失败预测（P19、P20）、方法学撤回（kidney ATAC drift peaks）和 errata 做了罕见程度的披露，代码/数据可及性总体良好。
- 对多个公共数据集做了系统梳理，Supplementary Table 7 的 reporting checklist 有实用价值。

---

## 二、主要问题（Major）

### 1. “M/A 正交”是构造性结果，被当作生物学发现；可分离性检验存在循环

A 轴基因定义为“M 残差化后与年龄相关”的基因，因此 A 与 M 正交是构造性的；Methods 也承认 *"orthogonal by construction in linear projection"*。但摘要和 Discussion 写成 *"statistically orthogonal, functionally distinct"*、*"This rejects aging as development reversed"*。既然先用 M 回归掉发育信号再找年龄残余，就无法用同一分析“拒绝 aging = development reversed”。此外 Fig 1c 仍显示 ~0.3 的交叉相关块（如 M11–A1、M9–A5），与“orthogonal”叙述不符。

**建议：** 结论改为“operational decomposition”；删除“statistically orthogonal / rejects”等因果断言；用不依赖残差化的独立方法（竞争模型、独立数据、非 M 残差化的年龄轴）检验可分离性。

### 2. M 轴不稳定，肝、心“replication”不是同一轴的复制

- scVI 重训仅 2/5–3/5 维重合，跨重训 M 坐标相关 −0.10~0.25。
- projected liver plateau 在不同重训间从 1/6 到 6/6 波动。
- 肝/心投影 kNN label fidelity 仅 0.09–0.26。
- 所谓 liver/heart replication 实际是用 organ-intrinsic gradient 的另一套评分，正文没有给出其数学定义。
- Fig 2c 的 liver 5/6 与 Methods 的 6/6 intrinsic 不一致。

**建议：** 将 cross-organ 结果降级为“consistent cross-organ pattern”；主文披露 4/10、retrain overlap、1/6–6/6 等不稳定数字；明确定义 organ-intrinsic gradient 及其与 scVI M 坐标的关系。

### 3. SM anchor 定义循环，图表与文字不一致

SM anchor 是“M 坐标在 12 周后斜率 <0.5 + anchor-state score SD <0.25”，即用 M 定义 plateau，再宣称 M 在性成熟处 plateau。Fig 2a 中 SM 功能评分在 12 周后多数类型反而下降；“three-part criterion”正文只列出了两项；“anchor-state score”未定义。Fig 2b 中 6–12 周窗口被标为 SM window，但数据只到 8 周；DCT、lymphocyte 在 3–8 周仍上升，视觉上不像 plateau。

**建议：** 给出正式定义、预注册标准与完整三项判据；解释“plateau”与“SM score 下降”的矛盾。

### 4. 核心阳性结论（SVZ OSKM reset）的统计单位错误，且 condition 与 lane 完全不可分

- 17 只小鼠（5/6/6），但主结果基于 cell-level Mann–Whitney，p 低至 1.2×10⁻¹⁵（数万细胞）——典型 pseudoreplication。
- 作者自己的 per-mouse 重分析：6/9 类型方向一致，仅 microglia（p=0.0022，q=0.015）和 qNSC（p=0.032，q=0.069，未过 FDR）显著。
- condition 完全嵌套在 6 条 lane 中（lane/condition ratio 0.15–3.3，正文只写 ≤0.49）；“within-lane”仍不能分离 lane 效应。
- 细胞数 16,291（正文 Methods）vs 22,632（补充 N6.2/N7.2/N10）；仅 71.7% 细胞匹配到小鼠，selection 问题未讨论。
- 摘要把 “8 of 12 tested types (9 significant; neurons oldward)” 写在一起，容易读成 9 个 youngward 显著。

**建议：** 以 mouse 为推断单位做主要终点（pseudobulk / mixed model / exact permutation），cell-level 只作描述性；修正细胞数；摘要中写明“animal-level 仅 1–2 个类型显著”；把“condition 完全嵌套于 lane”写进摘要和主要局限，而不只是“cohort-internal”。

### 5. 阈值和判据是 post hoc 校准的，“robustness”是循环的

- 0.5 SD、0.67 z、0.432 z 都是在用于展示分离的同一批数据（SVZ vs sustained 4F）上校准；自然衰老本身 3/11 类型已超过 0.5 SD；0.3–1.0 SD “robust”只因 0.43–0.85 之间存在 gap。
- 算术问题：正文写 “20% of the iPSC displacement, 0.67 z”，但 D0 1.41、iPSC 3.35，20% 位移应为 0.2×(3.35−1.41)=0.39；0.67=0.2×3.35。0.432 z 同理（0.2×2.159=0.432，而非 0.2×(2.159−0.935)）。
- identity cost 的 marker panel、基因数、SD 参考（Methods 写 old-control SD，Fig 3b 标 “young SD”）未固定。

**建议：** 统一“20%”定义并说明 D0 基线为何高于阈值；固定 identity cost 的 marker 集与 SD 参考；报告真正意义上的阈值敏感性，并在独立数据上校准。

### 6. 补充材料中关键的负面/矛盾结果没有进入正文，且与摘要直接冲突

- **Supplementary Note 8.2（最严重）**：IMR90 A youngward shift 与 immature M shift 正相关（ρ=+0.498，p=1.3×10⁻²⁴），说明 IMR90 aging signature 部分沿去分化方向；四个 validated TFs 仅由 IMR90 signature 支持，A_pan/A_kid 不同向；*"a robust TF-level 'A-movable, M-frozen' safe subspace is not established"*；Tier1 候选是 SOX10、PGR、TLX2、FOXP2、FOXA3、BSX，而正文 “new candidates” 写的是 CRISPRa STAT3、PPARGC1A、RXRB——两者对不上。
- **N9.2**：GSE155740 RNA 重新打分：pan-organ A oldward（+0.20，p=0.43），A_kid −0.49（p=0.078），无 youngward transcriptional A reset；正文却仍写 “paired RNA could not be scored”。
- **N9.2/N9.4**：CpG 层无 A 特异性 promoter 富集，M_immature promoter 同样随龄漂移，不支持 A-drift/M-frozen partition。
- **P19/P20 falsified**、**P23 是 post hoc 冻结**：正文只用一句话带过。
- 正文 Fig 5d 与正文/补充矛盾：图右 panel 显示 elastic net 0.31、A-axis（identity-filtered）0.45，而正文称 A signature “near-zero identity leakage（η²_ct=0.018）”；正文 A signature ρ 写 0.39，补充写 0.331；elastic net 0.67 vs 0.686。

**建议：** 上述内容必须写入 Results/Discussion 正文，并据此重写摘要：把 “framework blindly identified safe perturbations” 改为 “procedurally blinded re-scoring，precision 估计 9.5–19%”；删除“separating rejuvenation from dedifferentiation”在 Perturb-seq 层的强断言；说明 validated TFs 只是 Tier3、仅单一 signature 支持。

### 7. 多重比较、探索性分析与“garden of forking paths”

103 个脚本、10 个补充 Note、6 类 signature、多种 top-N（100/200/500）、多个阈值、21 个 prediction cards；P23 明确是看到数据后冻结；SVZ 12 个 cell type 的检验未做多重校正；“BH where indicated” 未说明具体 family。

**建议：** 严格区分 confirmatory（P18–P21、预注册 blind test）与 exploratory；主文摘要只报告预注册的独立验证结果；对每个 family 给出完整检验清单与 FDR 控制；补充“所有分析及其探索/确证属性”的总表。

### 8. 主 Methods 定义严重不足、可重复性链条需要补强

M subspace 的选择规则（为何是 [0,3,10,8,1]）、A1–A10 是什么、anchor-state score、identity cost 的 marker 集、Mmat、escape、R_SM 等关键定义只在补充材料，主文无法独立阅读。errata Note 5 中多项是致命 bug（ATAC argsort tie、P9 样本对齐 ρ 0.046→0.831、GTEx intercept、8-peak identity set），需要说明：是否所有分析都改为 average-tie？是否有其他 argsort/位置对齐隐患？核心数字能否从 raw 数据全流程重跑？“pre-registration with git timestamps” 只是自我存档，不是第三方注册；建议做时间戳/日期对照表。

### 9. 参考文献与投稿材料问题

- Ref 5 应为 Lu et al., *Nature* 588:124–129 (2020)，现写成 Nat Aging 1:918–931 (2021)。
- Ref 3 作者、题目、期刊拼合有误，与 Ref 39（Chondronasiou, *Aging Cell* 2022）及 Ref 46（Gill, *eLife* 2022）重复；Ref 30 与 31 为同一篇文献重复列出；Ref 13、23 是 “Dataset” 式条目；Ref 47 为 unpublished companion manuscript，却被用来支撑 SM anchor 的定位——审稿人无法评估，建议把方法完整放入本稿或删除依赖。
- 正文引用 Sengstack et al. *PNAS* 2026，但你的 A-axis 打分与该文验证（EZH2 肝脏 rejuvenation）方向相反（你报 Δ=+0.34 z oldward），需要更正面讨论。
- Data Availability 漏列补充材料使用的多个 accession：GSE153562、GSE104323、GSE155740、GSE156557、GSE231658、GSE245385、GSE246954、GSE176206、GSE297233、GSE89275、GSE33233。
- Cover letter 与标题页的 [Author name]、[email address]、[Date] 仍为占位符。

### 10. 期刊契合度与结构

*STEM CELLS* 以实验性干细胞/再生研究为主；本文全为公共数据再分析，无新实验验证。正文 4,388 词塞入大量补充级数字，读起来像内部审计报告而非期刊论文；摘要 ~20 个数字，重点被淹没。

**建议：** 拆成两篇（概念/方法篇 + 干预评分篇），或主文只保留 3–4 个核心 claim、6 图精简、其余进补充；标题中 “define a safety window” 改为 “propose an operational framework”；摘要中明确 “no new experiments, retrospective public-data reanalysis”。

---

## 三、具体图表/数字勘误

| # | 位置 | 问题 | 建议 |
|---|------|------|------|
| 1 | Fig 1a | 示意图多处文字重叠不可读（“operational window (A-reset & identity-cost <0.5 SD)” 被曲线和标签压住） | 重绘 |
| 2 | Fig 1c | 标 “M-subspace latent dimensions (M0–M14)” 但 M subspace 只有 5 维；A1–A10 未定义；图中多个 \|r\|≈0.3 的块与“orthogonal”表述冲突 | 改为 5 个 M 维；定义 A1–A10；说明残差相关 |
| 3 | Fig 2c / 2b | liver 5/6（图）vs 6/6 intrinsic（Methods）；panel b 仅 6 个 harmonized lineage，hepatocyte→PT 命名应注明；数据止于 8 周但 SM window 阴影到 12 周；DCT/lymphocyte 仍上升 | 统一口径；标注映射；调整窗口；说明斜率判据 |
| 4 | Fig 2d | 图例说 n 是 “datasets”，实际 n=12 是 MACA 每个器官的 age groups | 改图例或图 |
| 5 | Fig 3a | 只显示 12 个类型中的 6 个，且字号过小 | 说明选择标准或补齐 12 个 |
| 6 | Fig 3b | x 轴 “young SD” vs Methods “old-control SD”；Fig 3b 纵轴 “shift toward young” 为正，Fig 4d 横轴又写 “negative = younger” | 统一 SD 参考与全部符号约定 |
| 7 | Fig 3c | 正向绿色 bar 标为 reset，但 Methods 说 “toward young = negative”；“sig_heterochromatin”“sig_nfkb_ap1” 等与正文仅提 IFN/proliferation 不对应 | 明确符号约定与模块定义 |
| 8 | Fig 4e | “Intervention map (6 datasets)” 实际只是 6 条文字列表，没有坐标/点 | 重画为真正的 map 或改标题为 legend |
| 9 | Fig 4f | endothelial 条标注 “pooled p=0.442”，与正文 “z=1.80, p=0.036” 冲突；x 轴标签 “(HA-cIA rejuvenation)” 像占位符；y 轴标签重叠 | 核对统计口径；修正标签 |
| 10 | Fig 4g / Fig 5a / Fig 5c | 字号过小、坐标轴无法阅读；Fig 5b 标题 “drift and partial reversal” 但 panel 只有 age correlation 三根柱，reversal 只放在浮动文本框 | 放大重绘；5b 改为 before/after 图 |
| 11 | Fig 5d | 右 panel 与正文 “near-zero identity leakage” 矛盾（见 Major 6）；左轴 “elastic net predicted age (DOF)” 的 DOF 含义不明 | 修正数据/标签；定义 DOF |
| 12 | Fig 6b | 正文写 A-shift −0.19 至 −0.28，图中 CRISPRi-STAT3 是 −0.18 | 统一或说明四舍五入 |
| 13 | Fig 6d | LINCS 富集需给出 273 个化合物的背景中 kinase inhibitor 的基础比例，否则 p=2.2×10⁻⁶ 的“富集”可能只是库组成 | 补充背景比例与超几何 universe 说明 |
| 14 | 正文/补充 | kidney identity peaks 533（正文）vs 531 rows/373 unique（Fig S2d）；p=4.1×10⁻²⁹（正文）vs 3.8×10⁻²⁹（补充/图）；GSE295416 age-DMPs 3,562（Fig S7b）vs 1,975（N9.2）；“methylation age” 实际是 in-sample 选 top 1,000 age-hyper DMP 的平均 β，不是外部时钟 | 逐项核对；改名为 methylation score |
| 15 | 正文 | “20% of the iPSC displacement, 0.67 z” 算术不符（见 Major 5）；0.432 z 同样 | 核对并统一 20% 定义 |
| 16 | 正文 | “all 21 framework predictions were frozen before testing” 与 P23 是数据后冻结、且图中只展示 P18–P21 不符 | 列出 21 条 prediction 完整编号、冻结日期与数据接触日期 |
| 17 | 摘要 | “9 significant; neurons oldward” 语义不清 | 改为 “8 个类型显著 youngward，neuron 显著 oldward，3 个不显著” |
| 18 | 摘要 | “identity-element analyses do not support a drift-versus-identity chromatin partition in kidney” 会误导——kidney drift-peak 分析已撤回 | 改为 “kidney analysis withdrawn；only pre-registered liver analysis is negative” |
| 19 | 补充材料 | “ED Fig. 3a” 为 Nature 系列用语 | 改为 Supplementary Fig. 3a |
| 20 | 正文 | GSE144600 immune 0.85 与 “0.85–2.86” 一致，但建议核对 “lowest identity-breaking cost in sustained 4F (immune, 0.85)” 与 Fig 4c 的一致性 | 保留并核对 |

---

## 四、给作者的优先级修改清单（Top 6）

1. **重做核心 SVZ 推断**：animal-level 主终点、per-mouse effect + 95% CI + permutation p；修正 22,632/16,291 与 71.7% 匹配；摘要明确 lane–condition 完全嵌套与 animal-level 仅 1–2 型显著。
2. **把 N8.2、N9.2、N9.4、P19/P20、P23 post hoc 写进正文/摘要/Discussion**；撤回或大幅弱化 “blindly identified safe perturbations”“separating rejuvenation from dedifferentiation”“rejects aging as development reversed”“epigenetically bounded”。
3. **修正 Fig 5d、4f、2c、1c、1a、3a/c、4e、5b 及全部 sign convention/SD 参考**；核对 0.67/0.432 z 算术、533/531、4.1e-29/3.8e-29、3,562/1,975。
4. **补全主 Methods 定义**（M subspace 选择规则、A1–A10、anchor-state score、identity cost marker panel、SD 参考、Mmat/escape/R_SM），并给出 retrain 与 projected-coordinate 稳定性的主文披露。
5. **修正参考文献与投稿材料**：Ref 5、Ref 3 与 Ref 39 重复、Ref 30/31 重复、Ref 47 unpublished、DAS 补全 accession、删除占位符。
6. **大幅精简结构**：摘要与正文只保留 confirmatory/预注册结果，其余移入补充或拆分为两篇；图题与正文数字逐项对照。

---

## 五、结论

这项工作的概念价值和透明度值得肯定，但当前版本的核心问题不是“实验做得不够多”，而是“把操作性框架当作已确立的生物学发现来写，且最关键的阳性结论在统计单位、lane–condition 可识别性和定义自洽性上不足以支撑其强度”。按上述意见做实质性重写与重分析后，可考虑重新送审；否则建议拒稿或转投方法/资源类期刊。
