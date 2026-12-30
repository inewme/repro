# 预注册：task40——AD 临床锚点（人 snRNA：同龄错位 + 病理分期）

冻结时间：2026-12-07（kernel 推送之前冻结；此前仅查看 GEO 系列元数据与
covariates/h5 结构（阶段1 kernel task40-stage1 v1-v4），未做任何 A 轴
打分或生物学结论）。

## 数据

- **主锚点 GSE174367**（额叶+小脑 snRNA）：61,770 细胞（10x h5，
  58,721 基因）× cell_meta 61,472 行（Barcode 交集后分析）。列：
  Diagnosis（AD 38,676 / Control 22,796）、Cell.Type（ODC 37,138 /
  EX 6,376 / INH 5,984 / ASC 4,787 / MG 4,126 / OPC 2,745 /
  PER.END 467）、Age（79-90 共 8 档）、Sex、Batch（3）、PMI、RIN、
  Tangle.Stage（1/2/5/6）、Plaque.Stage（A/B/C）。
- **次锚点 GSE138852**（内嗅皮层 scRNA）：counts 基因×细胞
  13,215 列（条码含 _AD5_AD6 式样本后缀，人源），covariates
  13,214 细胞（batchCond AD 6,673 / ct 6,541，8 类细胞含 oligo/
  astro/OPC/neuron/endo/unID 等，**无年龄列**——同龄性引用论文
  声明，如实披露）。
- 年龄梯度（A 轴随年龄升）不在本任务重算——引用已有结论
  （补强① CXG 人 PFC 髓系 832,505 细胞 423 供体；task35④）。

## 预测来源

框架预测：A 轴随年龄升、且与 AD 病理部分解耦/错位（AD 不是
"A 轴的更极端"——同一供体年龄段内 AD 状态对 A 轴的效应
方向不确定，三向判读如实）。

## 冻结分析口径

1. **签名**（两套，同 task36/37 口径）：
   - primary = panorgan bulk core（`results/panorgan_core.csv`
     status=="core"，up 363 / dn 227），A_sig_core；
   - secondary = 脑签名 up top500 / dn top500
     （`results/brain_aging_signature.csv`），A_sig_brain。
   - 人源数据 = 鼠签名基因 .upper() 直配（task36 59b 口径），
     重叠数如实打印。log1p CPM；打分 = panel 内基因 z 均值
     （up 均值 − dn 均值）。
2. **主检验（GSE174367，逐细胞）**：每个细胞类型（≥300 细胞
   的 7 类全用）AD vs Control 的 A_sig_core 中位差 Δ + MWU
   双侧。**三向判读（预注册）**：
   - 若 ≥4/7 类型 Δ>0 且 p<0.05 → "AD 叠加升 A 轴"；
   - 若 ≥4/7 类型 Δ<0 且 p<0.05 → "AD 内 A 轴反向错位"
     （支持解耦/错位预测）；
   - 其余 → "解耦：AD 状态不系统改变 A 轴"（部分支持）。
   A_sig_brain 同口径报告为次级，不参与判据。
3. **供体层**：逐供体 A_sig_core 中位数，AD vs Control Welch
   （供体数如实打印）；逐供体年龄/诊断/批次表如实输出。
4. **病理分期（AD 供体内）**：供体 A_sig vs Tangle.Stage、
   Plaque.Stage 的 Spearman（病理分级与 A 轴的关系，错位
   检验的病理侧证据）。
5. **年龄对照**：Control 供体内 A_sig vs Age Spearman（79-90
   窄带内梯度验证，弱预期，如实）。
6. **混淆披露**：3 批次的诊断/供体构成如实打印（若诊断与
   批次混杂，主检验标注局限性）；细胞类型构成 AD vs ct
   比例差（组成混淆提示，不影响逐类型判据）。
7. **次锚点 GSE138852**：同口径逐细胞类型 AD vs ct（8 类全
   报告）；无年龄列的限制如实标注；不参与主判据。
8. **已知局限（冻结即披露）**：单数据集供体数有限；
   批次/PMI/RIN 未建模（仅披露构成）；签名跨物种大写映射
   重叠有限；PER.END 467 细胞功效低。

## 诚实约定

三向判读无论落哪格都入 paper_core_numbers.md；kernel 全部
输出存 results/ 留档；本预注册与结果同 commit；schema 适配
仅限机械性（条码对齐、基因大小写、矩阵方向）。

## 结果记录（2026-12-08，kernel task40-frozen v8 收官）

- 签名重叠（人源大写映射）：core up 293/363、dn 208/227；
  brain up 313/500、dn 409/500。基因名去重 1,588（机械性）。
- **主检验：DECOUPLED（解耦，pos_sig=2/7 neg_sig=2/7）**。逐细胞
  类型 AD vs Control（A_core）：ASC −0.0143 p=2e-7、EX +0.0067
  p=4e-4、INH +0.0032 ns、MG +0.0036 p=0.816、ODC −0.0121
  p=1.1e-74、OPC +0.0056 p=0.026、PER.END +0.0538 p=0.085（n 小）。
  正负显著并存，AD 状态不系统移动 A 轴。
- 供体层（AD 11 v Control 7）：Δ=−0.0086 p(welch)=0.111，与
  细胞层一致。
- 年龄对照（框架预测确认）：Control 供体内 A_sig vs Age
  **rho=0.777 p=0.040（n=7）**——79-90 窄带内 A 轴年龄梯度存在。
- 病理错位（框架预测方向证据）：AD 供体 A_sig vs Tangle.Stage
  **rho=−0.581 p=0.061（n=11，边缘）**——病理越重 A 轴读数越低
  （负向错位）；Plaque.Stage AD 全部 Stage C 无方差 → not-testable。
- 混淆披露：批次×诊断均衡（AD 2/4/5 vs CT 2/2/3）；组成
  frac_AD 0.60-0.74 无类型偏倚。
- 次锚点 GSE138852（EC，13,214 细胞，条码 13,214/13,214 匹配；
  签名重叠 up 138/363、dn 125/227 较低，如实）：方向与主锚点
  一致——oligo −0.0239 p=1.7e-21、astro −0.0131 p=0.032、
  unID −0.0230 p=0.008、doublet −0.0659 p=0.0013 显著负向；
  neuron +0.0253 p=0.098、mg +0.0016 p=0.396、OPC/endo ns。
  无年龄列限制如实（同龄性仅凭论文声明）。
- 执行记录：v1 挂载路径缺省（glob 空）、v2 基因名重复未去重、
  v3/v4 donor 表缺 Tangle/Plaque 列、v6 病理分期字符串未数值化、
  v7 covariates 列名 oupSample. 前缀——均为机械 bug，冻结口径
  未动，v8 收官。
- 判读边界（诚实）：主判据"解耦"落格 = 框架"AD 与 A 轴部分
  解耦/错位"预测的支持证据；Tangle 负向错位为边缘显著的方向
  观察，非冻结判据达标；Plaque 不可检验如实。
