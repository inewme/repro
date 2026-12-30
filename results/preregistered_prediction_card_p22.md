# 预注册：前瞻性预测卡 P22（task102）——7 个月循环 4F 部分重编程（Browder et al. 2022, GSE190983）

冻结时间：2026-12-19（判据与预测逐数字冻结于任何表达值被读取之前；此前仅做
GEO 元数据/schema 审计：series matrix 头、样本标题、计数文件名）。

## 背景

P19（DR）、P20（人 MPTR）、P21（恒河猴）把框架推入前瞻区后，本卡再测一个
**未被本稿触碰过**的部分重编程队列：Browder et al. 2022 *Nature Aging* 的
长程循环 4F 部分重编程（GSE190986 SuperSeries 下的 GSE190983 7 个月臂为主，
GSE190984 1 个月臂与 GSE190985 10 个月臂为时程探索臂）。与 Hishida 持续
4F 肝诱导（GSE144600，身份破坏 + A 轴 paradoxically oldward）不同，这是
**间歇循环**给药（Dox 2 天 / 停 5 天，每周循环）——框架预期：间歇循环的
部分重编程应复位 A 轴（youngward），与持续 4F 的 oldward 不同。

## 数据（仅元数据审计）

- **GSE190983（主臂，7 个月）**：4F 小鼠（OSKM 多顺反子 + rtTA，C57BL/6），
  Dox 1 mg/ml 饮水 2 天 on / 5 天 off 每周循环，15→22 月龄；对照 = 未处理
  C57BL/6 22 月龄。60 样本 = 6 组织（kidney, liver, lung, skeletal muscle,
  skin, spleen）×（4F, Control）× 5。计数文件 `GSE190983_count.tsv.gz`。
- **GSE190984（1 个月臂，探索）**：Dox 25→26 月龄；60 样本 = 6 组织 ×
  （old dox-treated 3, old non-dox 3, young 3 月龄 4）。
- **GSE190985（10 个月臂，探索）**：Dox 12→22 月龄；60 样本 = 6 组织 ×
  （4F dox 3, 4F non-dox 3, B6 dox 2, B6 non-dox 2）。
- SuperSeries GSE190986；引用 Browder et al., *Nat Aging* 2022
  (doi:10.1038/s43587-022-00183-2)。数据此前未被本项目分析（稿件中无
  Browder / GSE190665 / GSE190986）。

## 冻结分析口径

1. 单元 = 组织（6 个）。逐组织：合并该组织全部 4F+Control 样本（各 5）→
   raw counts → log1p(CPM)（CPM = counts/library*1e6）→ 组织内逐基因 z
   （跨全部 10 样本统一基准）→ A_sig = mean(z_up) − mean(z_dn) 逐样本。
2. 签名 = **pan-organ bulk core**（up 363 / dn 227；鼠 symbol 大写直配）。
   命中率前置条件：core 基因对计数矩阵 symbol 命中率 <60% → NOT-TESTABLE。
3. 组间比较逐组织：Δ_t = mean(4F) − mean(Control)；单侧 Welch t 检验
   （备择 Δ<0）；组织间合并用单侧 Stouffer（6 组织）。
4. 时程臂（探索，不进主判据）：GSE190984 用 old dox-treated − old non-dox
   （1 月）；GSE190985 用 4F dox − 4F non-dox（10 月）；同口径逐组织 Δ 与
   Stouffer。

## 冻结预测

- **预测 1（A 轴复位）**：Δ_t < 0 于 ≥4/6 组织，且合并单侧 Stouffer
  z < −1.96（p<0.05）。
- **预测 2（探索性，不进判据）**：免疫-炎症占比高的组织（spleen/liver/lung）
  复位深度 |Δ| 大于 muscle/skin。
- **预测 3（时程，探索性）**：1 个月臂复位弱于 7 个月臂（Δ<0 组织数更少或
  |Δ| 更小）；10 个月臂方向一致（Δ<0）。
- **预测 4（探索性）**：间歇循环 4F 呈 youngward A 轴复位——与持续 4F 肝
  （Hishida，oldward + 身份破坏）相反，体现「给药方案决定方向」。

## 判据（冻结）

- **SUPPORTED**：预测 1 成立。
- **PARTIAL**：Δ 方向负于 ≥4/6 组织但 Stouffer 不显著（0.05 < 单侧 p < 0.5）。
- **NOT SUPPORTED**：Δ 方向正或无效应。
- **NOT-TESTABLE**：签名命中率 <60% 或数据不可及。

## 诚实约定

- 冻结后不改判据；逐组织 Δ、p、n、命中基因数全部如实报告；任何非机械性
  口径偏差显式 post-hoc 标注。
- 本预注册、审计记录、执行脚本与结果同分支入档（task102 预注册；
  task103 执行结果）。
