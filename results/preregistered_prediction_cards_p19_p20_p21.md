# 预注册：前瞻性预测卡 P19/P20/P21（task45/46/47）

冻结时间：2026-12-09（全部 kernel 推送前；此前仅做过元数据与
schema 审计——GEO 页面、文件头、figshare Readme——未做任何
生物学分析）。本文件为**前瞻性预测**：三个数据集均未被本项目
触碰过，预测在运行前逐数字冻结。

## 背景

P1-P18 已入档（12 支持/4 部分/2 证伪）。三张新卡把框架推入
**真前瞻区**：预测先于计算冻结，判据不可事后调整。签名 =
panorgan bulk core（up 363 / dn 227，鼠源大写直配——GTEx task44
已验证人源大写直配可行）。A_sig = mean(z_up) − mean(z_dn)。

---

## P19（task45）：热量限制复位小鼠多组织 A 轴

**数据**：GSE162802（Rasa et al.，eLife 2022 inflammaging/DR）。
雌性 C57BL/6J，8 组织（blood/brain/heart/kidney/liver/lung/
muscle/skin）bulk RNA-seq htseq-count（GEO FTP 逐 GSM 直下，
mm9 symbol）。4 组：Young（4 月龄 AL）/ Old（22 月龄 AL）/
LTDR（4 月龄起 DR 至 22 月龄）/ STDR（末 2 个月 DR）。
审计确认：symbol 列直配（如 0610005C13Rik），首行 "." 与
htseq 尾部统计行（__no_feature 等）须剔除。

**冻结分析口径**：
1. 单元 = 组织（8 个）。逐组织合并该组织全部组样本 → log1p(CPM)
   → 组织内逐基因 z（跨 4 组统一基准）→ A_sig 逐样本。
2. 组间比较逐组织：Δ_OY = Old − Young；Δ_LT = LTDR − Old；
   Δ_ST = STDR − Old。组织间合并用单侧 Stouffer（8 组织）。
3. 排除：某组织某组样本数 <2 则该组织该比较降级为"如实记录"
   不入主判据；命中数逐文件如实报告。

**冻结预测**：
- **预测 1（衰老复刻）**：Δ_OY > 0 于 ≥5/8 组织。
- **预测 2（DR 复位）**：Δ_LT 合并 Stouffer 单侧 z < −1.96
  （p<0.05）；STDR 同向（Δ_ST 合并 < 0）；且复位深度
  |Δ_LT| ≥ |Δ_ST|（长程 ≥ 短程）。
- **预测 3（探索性，不进判据）**：免疫-炎症占比高的组织
  （blood/liver）复位更深。

**判据（冻结）**：
- **SUPPORTED**：预测 1 ∧ 预测 2 全部成立。
- **PARTIAL**：预测 1 成立，DR 方向负但 Stouffer 不显著
  （0.05<p 单侧<0.5）。
- **NOT SUPPORTED**：预测 1 不成立，或 DR 方向正/无效应。

## P20（task46）：人类 MPTR 复刻"复位≠全重编程"

**数据**：GSE165177（Gill/Parry/Reik et al., eLife 2022 MPTR）。
3 名中老年供体（O1/O2/O3）真皮成纤维细胞 bulk RNA-seq，
Log2 RPM 矩阵（HGNC symbol，审计确认）。组：O*_Fib（未处理
基线）/ negative_control（Sendai 空载，10-17d）/ failed_to_
transiently_reprogram / **transiently_reprogrammed（MPTR 成功，
ex1 13-17d，ex2 10-17d）** / intermediate 变体 / iPSC_13、iPSC_21
端点。两个矩阵（exp1 3.2MB + part2 12.1MB）按 Probe symbol join。

**冻结分析口径**：
1. **主队列 = part2（ex2，含全部 Fib 基线 + 10-17d 时程 +
   iPSC 端点）；exp1 作独立复刻队列**。同 symbol 多行取均值
   （log2 RPM 不可加）。
2. 打分：逐矩阵内 log2 RPM 直接 z（已 log 化，不再 log1p）→
   A_sig 逐样本。两矩阵分别基准（不合并 z）。
3. 主要比较（配对供体设计）：Δ_MPTR = transiently_reprogrammed
   − 同供体 Fib；Δ_NC = negative_control − Fib；
   Δ_fail = failed − Fib；Δ_iPSC = iPSC − Fib。
4. 相应既往冻结锚点：IMR90 OSK 时程 IFN 轴复位带
   Δ∈[−2.13, −0.34] SD（task35①，GSE201710）；GSE106340 全重
   编程 A 轴 |Δ|≤0.05 z（P1）。

**冻结预测**：
- **预测 1（MPTR 复位）**：Δ_MPTR < 0，≥2/3 供体逐供体单侧
  Welch t p<0.05，且合并幅度 |mean Δ| ∈ [0.3, 2.2] z
  （IMR90 带内插）。
- **预测 2（对照不动）**：|Δ_NC| 与 |Δ_fail| ≤ 0.15 z
  （对照 P13 无移动带宽）。
- **预测 3（复位≠全重编程）**：|Δ_iPSC| ≤ 0.5 z，即 iPSC 全
  重编程不复位 A 轴，而 MPTR 复位——两条件同时成立时构成
  P1/P2 框架的前瞻复刻。
- exp1 复刻队列预测 1 方向复现（幅度如实，不作硬判据）。

**判据（冻结）**：
- **SUPPORTED**：预测 1 ∧ 2 ∧ 3 全部成立。
- **PARTIAL**：预测 1 成立但 2 或 3 任一跌出（如实定位哪条）。
- **NOT SUPPORTED**：MPTR 不复位（Δ_MPTR ≥ 0）。

## P21（task47）：恒河猴 30 组织年龄梯度——第三物种外推

**数据**：Li/Kong et al., Nature Methods 2025（figshare 26963386，
MIT）。17 只雌性恒河猴 3-27 岁 × 30 组织 transcriptome raw counts
（rnaData.Rdata）+ 恒河猴基因注释
（Macaca_mulatta.Mmul_10.99.ensemble_symbol_biotype.txt，含
symbol 列）。

**前置条件（冻结）**：
- figshare 走 AWS WAF（本地 curl 202 challenge）——审计 kernel
  在 Kaggle 出口尝试下载；**不可达则如实判 NOT-TESTABLE**
  （task43 先例），预测不作废、如实入档。
- **映射 GO/NO-GO（冻结阈值）**：core 签名（人源大写）对恒河猴
  symbol 表命中率 ≥60%（up 或 dn 任一 ≥60% 且两方向均 ≥50%）
  → GO；否则 NOT-TESTABLE。

**冻结分析口径**：
1. 单元 = 组织（30 个）。逐组织 counts → log1p(CPM) → 组织内
   逐基因 z → A_sig 逐样本 vs 实际年龄（岁，连续）Spearman。
2. BH FDR 跨 30 组织。逐组织命中数如实报告。

**冻结预测**：
- **预测 1（组织层级结构复刻）**：正方向组织 ≥ 15/30（50%，
  对齐 GTEx task44 观测带 26/46=57%）。
- **预测 2（神经-内分泌保守）**：脑区组织多数正方向，且至少
  1 个脑区正显著（q<0.05）。
- **预测 3（探索性，不进判据）**：GI 高更新组织负向或减弱
  （GTEx GI 负向的跨物种对照）。

**判据（冻结）**：
- **SUPPORTED**：预测 1 ∧ 2 成立。
- **PARTIAL**：正方向 ≥ 8/30 但预测 1 或 2 未全过。
- **NOT SUPPORTED**：正方向 < 8/30。
- **NOT TESTABLE**：前置条件失败（可及性 / 命中率）。

---

## 诚实约定

- 三卡判读（含证伪与 NOT-TESTABLE）全部入 paper_core_numbers.md
  与预测矩阵（P19/P20/P21 行）；kernel 输出存 results/ 留档；
  本预注册、审计与冻结 kernel、结果同分支入档；机械 bug 链如实。
- 任何 schema 适配仅限机械性（文件格式、symbol 列定位、RData
  读取）；非机械性偏差显式 post-hoc 标注。
- 冻结后不改判据；如数据迫使口径调整（如某组织样本不足），
  按"降级如实"处理而非改判据。

## 审计执行记录（冻结前，仅 schema）

- P19 GSE162802：GSM4960171 Kidney_Old_rep1 头部确认 mm9
  symbol + htseq-count 格式（35,012 行，首行 "."，尾部 htseq
  统计行待剔除）；组名嵌入文件名（Kidney_Old_rep1）。
- P20 GSE165177：matrix1 头部确认列 = Probe(symbol)/.../样本列
  （35,806 行，log2 RPM，HGNC symbol 直配）；95 样本组名覆盖
  Fib/NC/failed/MPTR/iPSC。
- P21 figshare：Readme（GitHub 仓库镜像）确认 rnaData.Rdata =
  30 组织 raw counts + Mmul_10.99 ensemble/symbol/biotype 注释
  表；本地直链被 AWS WAF challenge（202），Kaggle 出口可及性
  待审计 kernel 验证。

## 执行记录（2026-12-09，全部三卡收官）

### P19（task45，task45-dr-frozen）：NOT SUPPORTED（前瞻证伪）

- 数据链：审计发现该系列文件逐 GSM 上传（series suppl/ 目录为空）→
  冻结 kernel 改从 SOFT family 解析 !Sample_title 与
  !Sample_supplementary_file_1（86 样本，https 直链）。
- 结果：衰老复刻 Δ_OY **8/8 组织全正**（+0.04~+0.93）——A 轴跨
  数据集衰老复刻本身极强；**DR 复位证伪**——LTDR merged z=-0.554
  （mean_d=+0.017≈0），STDR mean_d=+0.208 **反老向**（8 组织全正
  +0.05~+0.41，短程热限反使 A 轴更老向）。
- 判读（诚实）：热量限制不复位 panorgan bulk core A 轴。与 P5
  「复位需要足够干预强度/漂移底物」框架自洽——温和代谢干预不
  动组成敏感的 bulk core。前瞻证伪如实入档。
- 输出：task45_tissue_deltas.csv / task45_hit_log.csv /
  task45_verdict.txt / kaggle_task45_dr_frozen.log。

### P20（task46，task46-mptr-frozen v2）：NOT SUPPORTED（前瞻证伪）

- 数据链：审计确认 part2 主队列 71 样本（Fib 3/NC 12/failed 12/
  MPTR 7/iPSC 2/intermediate 35 如实排除）与 exp1 复刻队列 24 样本
  （**无 Fib**——复刻队列改 NC 参考锚）；82 重复 symbol 按预注册
  「多行取均值」处理。
- v1 bug 链（如实）：part2 的 Fib 名为空格分隔（"O1 Fib"）→
  供体键切分不齐、逐供体配对行缺失；v2 修复
  （re.split[\s_]+）。
- 结构性降级（如实）：part2 每供体 Fib 仅 1 例 → 逐供体 Welch p
  NOT-TESTABLE，按预注册降级规则改方向计数。
- 结果：pred1 **证伪**——MPTR pooled d=-0.045（冻结带 [-2.2,-0.3]
  远未兑现；供体负向 1/3）；pred2 对照组平 ✓（NC +0.020 /
  failed -0.025）；pred3 iPSC 不复位 ✓（+0.166 ≤0.5）——
  **P1「全重编程不复位 A 轴」获独立数据前瞻复刻**。exp1 复刻队列
  MPTR vs NC=-0.195（3/3 供体负向，弱）。
- 判读（诚实）：panorgan bulk core（组成敏感轴）在人短程瞬时
  重编程中几乎不动，而 task35① 的 IFN 专用轴在 IMR90 OSK 复位
  -2.13——**两轴可复位性分离被前瞻性区分**；bulk core 复位预测
  的失败本身是框架信息。
- 输出：task46_deltas.csv / task46_pooled.csv / task46_verdict.txt /
  kaggle_task46_mptr_frozen_v2.log。

### P21（task47，task47-macaque-frozen）：PARTIAL

- 数据链：figshare 从 Kaggle 可达（ndownloader.figshare.com 200，
  331MB 嵌套 zip——外层含内层 zip + Readme 双条目，审计 v2 解包
  条件漏判、v3 修复如实）；pyreadr 读不出 S4（只返回 headers）→
  Kaggle R kernel 已弃用 → 纯 Python rdata 包成功：
  rawCounts.whole（xarray DataArray 22,507 ENSMMUG × 500 样本）+
  rawCounts.whole.info（Samplename/age/tissues/batch）。
- **本地冒烟如实**：冻结 kernel 推送前在本地运行了与冻结 kernel
  相同的代码路径（同数据同判据；判据推送前已冻结）——冒烟揪出
  脑区关键词分类 bug（漏 Frontal_pole/Hypothalamus/颞上回/缘上回）
  并改为显式名单；官方 Kaggle 运行与冒烟**逐位一致**。
- GO/NO-GO：映射 up 272/363（75%）/ dn 198/227（87%）→ GO。
- 结果：32/32 组织可测（论文称 30 组织、数据实际 32 个分区名，
  如实）；**正方向 26/32（81%）**、正显著 14（Adrenal +0.908、
  Uterus +0.851、Fallopian +0.833、Thyroid +0.790、Adipose +0.763、
  Abdominal aorta +0.753 等）→ pred1 成立；脑区 5 区中仅
  Hippocampus +0.132 正方向（Frontal_pole -0.376 / Hypothalamus
  -0.048 / 颞上回 -0.063 / 缘上回 -0.374，全 ns）→ pred2 证伪
  → **PARTIAL**。
- 判读（诚实）：A 轴随龄正漂移在第三物种（恒河猴）**跨物种复刻
  成立**（26/32 正方向，与 GTEx 26/46 对照），但**组织层级结构
  不保守**——与 GTEx 脑 11 区全正（9 显著）、GI 一致负相反，
  恒河猴脑区不复刻正漂移、GI（回盲部/十二指肠 +0.38~0.42）亦
  反向。衰老 A 轴的跨物种保守是「泛组织漂移」层面而非
  「组织特异方向」层面。
- 输出：task47_tissue_rhos.csv / task47_verdict.txt /
  kaggle_task47_macaque_frozen.log。

### 三卡总判读

| 卡 | 预测 | 判定 |
|---|---|---|
| P19 | DR 复位小鼠 A 轴 | **证伪**（衰老复刻 8/8 全正但 DR 不复位） |
| P20 | 人 MPTR 复位 A 轴落入 OSK 带 | **证伪**（iPSC 不复位 ✓ 前瞻复刻 P1） |
| P21 | 恒河猴 30 组织正漂移 + 脑区正 | **部分**（泛组织正漂移 26/32 ✓；脑区不复刻 ✗） |

三张前瞻卡全部在「判据先冻结 → 判据运行 → 正反如实入档」的
口径下完成；1 项前瞻复刻（P1 全重编程不复位 A 轴）+ 2 项证伪
（DR、MPTR 复位）+ 1 项部分（第三物种泛组织漂移成立、组织
结构不保守）。
