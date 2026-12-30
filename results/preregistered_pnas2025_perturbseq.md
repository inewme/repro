# 预注册：task36——PNAS 2025 单 TF Perturb-seq 因果验证（两阶段）

冻结时间：2026-12-05（kernel 推送之前冻结；此前未下载/未查看该数据，
本地 figshare WAF 403 仅能确认 article id 存在性路线）。

## 数据

figshare 30898748（单 TF perturb-seq 筛选）与 30899018（in vivo 肝），
对应 PNAS 2025 "Systematic identification of single TF perturbations
that drive cellular and tissue rejuvenation"（独立组）。schema 未知：
文件数/格式/物种/条件标签在阶段 1 发现。

## 两阶段纪律

- **阶段 1（schema 发现，机械性）**：kernel 打印 figshare 标题与文件
  清单、逐文件格式解析结果、obs/列结构与取值分布、guide/TF 命名、
  基因命名大小写（物种推断）、每 guide 细胞数。不做任何生物学结论。
- **阶段 2（冻结分析）**：按下面冻结逻辑执行；schema 适配仅限机械性
  （矩阵方向、条码对齐、基因大小写、guide 列识别），任何非机械性
  偏差在结果区显式标注 post-hoc。

## 冻结分析逻辑（阶段 2）

1. **签名**：本地 `results/brain_aging_signature.csv` up top500 /
   dn top500。物种适配：人源数据 = 鼠基因大写直配（59b 口径），
   重叠数如实报告；鼠源数据 = 直配。打分仅用重叠基因，
   A_sig = score(up∩panel) − score(dn∩panel)，log1p 空间。
2. **逐 TF 打分**：每 TF 扰动细胞 A_sig 中位数减 non-targeting
   control 细胞 A_sig 中位数 = ΔA_sig(TF)。细胞数 <50 的 TF 标
   低功效（不剔除，如实标注）。
3. **主检验**：论文声明的 rejuvenation hits（来源优先级：
   (a) 数据内 hits/类别列；(b) guide 名与论文名单可对应——kernel
   阶段 1 打印后人工核对名单再定，属机械性映射）vs 屏幕全体其余 TF
   的 ΔA_sig 分布，MWU 单侧 less。判据：hit 集 median ΔA_sig<0
   且 p<0.05 → "A 轴可被单 TF 因果重置"（支持）；否则不支持。
   若 hits 完全不可识别 → 全 TF ΔA_sig 排名照常输出，主检验标
   not-testable，不做 post-hoc 重释。
4. **次级（冻结）**：MHC2 轴（HUMAN_MHC2 集）与 IFN 轴
   （HUMAN_IFN 集）在 hits vs non-targeting 的响应方向；候选靶点
   同源（LGALS3/GCH1/RGS1/TSPAN33/TAP1/LTB）逐个报告 TF 特异性
   变化 top3。
5. **30899018（in vivo 肝）**：若为同一签名可打分的体量数据 →
   按 3-4 同口径在肝逐细胞类型重复；若 schema 不适用 → 阶段 1
   记录后标 not-testable。
6. **已知局限（冻结即披露）**：论文筛选的 rejuvenation 读出与我们的
   A_sig 不同；guides 可能含多 guide 聚合；重叠基因数可能有限。
   结果无论正负都报告重叠数与效应量。

## 结果记录

### 阶段 1（2026-12-05，kernel task36-perturb-discovery，schema 发现）

- 30898748 = `exp3_merged_not_normalized.h5ad`：36,514 细胞 × 36,601
  基因（人源；obs TF 符号全大写）。obs：PD14/PD26/PD32（复制性
  衰老时点布尔，SampleName 同口径）、CRI/CRA 0/1（两套筛选；
  WT=1 未扰动细胞 6,809 = PD 时点对照，WT=0 筛选细胞 29,705，
  其中 CRA=1 14,333 / CRI=1 15,372）、~370 个 guide UMI 列
  （每 TF 2 guides × CRA/CRI）、NT_1..NT_6（non-targeting）、
  WT、SampleName。
- 30899018 = 小鼠肝 bulk RNAseq raw counts（基因×样本）+
  sample_name 映射表（young/aged × GFP/EZH2 四组）。
- 论文（Sengstack et al., PNAS 2025, doi 10.1073/pnas.2515183123）
  声明的 validated rejuvenation hits = **E2F3、EZH2（CRA 过表达）；
  STAT3、ZFX（CRI 抑制）**。

### 阶段 2 冻结口径（schema 确认后、kernel 推送前冻结；适配均为机械性）

1. guide 分配：每细胞取全部 guide 列（TF_*_{CRA,CRI}[12] + NT_1..6）
   UMI argmax（max=0 → unassigned）。TF 组 = 同 TF 同 arm 的
   guide1/2 合并（标签 TF@CRA / TF@CRI）；NT 对照 = NT_ 列 argmax
   命中的细胞，按所在 arm（CRI/CRA=1）分层。
2. 签名：脑签名 up500/dn500，签名基因 .upper() 与 var_names 匹配
   （人源直配，59b 口径），重叠数如实；log1p CPM，z 均值打分。
3. 主检验：ΔA_sig(TF 组) = median(A_sig|TF) − median(A_sig|同 arm NT)。
   hits = {E2F3@CRA, EZH2@CRA, STAT3@CRI, ZFX@CRI}（4 组）；
   MWU 单侧 less：hits 的 ΔA_sig < 其余 TF 组的 ΔA_sig。
   判据：hits median Δ<0 且 p<0.05 → "A 轴可被单 TF 因果重置"
   （支持）；否则不支持。细胞数<50 的 TF 组标低功效（不剔除）。
4. 次级（冻结）：MHC2 轴（HUMAN_MHC2）/ IFN 轴（HUMAN_IFN）在
   hits vs 同 arm NT 的逐细胞 MWU + 中位数差；候选靶点同源
   （LGALS3/GCH1/RGS1/TSPAN33/TAP1/LTB）逐 hit 报告 Δlog1pCPM。
5. PD 漂移参照：WT=1 未扰动细胞 A_sig 按 PD14/26/32（趋势参照）。
6. 肝 bulk（30899018）：CPM log1p 逐样本，签名基因直配 + uppercase
   兜底；A_sig 逐样本；aged_EZH2 vs aged_GFP Welch p（主）+
   young 两组参照；MHC2/IFN 轴逐样本均值。n≈4/组，只报效应与 p。
7. 若 guide 分配后某 hit 组 <50 细胞 → 该组标低功效；若 hits 全部
   不可分配 → 主检验标 not-testable，全 TF 排名照常输出。

### 结果记录（2026-12-05，kernel task36-perturb-frozen-v2）

- 签名重叠（大写匹配）：up 313/500、dn 408/500（脑签名→人源）；
  轴重叠 MHC2 15/15、IFN 12/12。
- guide 分配正常：389 个 TF 组（n≥10），NT 对照 CRA 747 / CRI 1771。
- **主检验：NOT SUPPORTED**。hits ΔA_sig = E2F3@CRA +0.008
  （rank 299/389, p=0.263）、EZH2@CRA −0.0006（182, p=0.238）、
  STAT3@CRI −0.0093（76, p=0.788）、ZFX@CRI −0.0055（116, p=0.430）；
  hits median −0.003，vs 其余 TF 组 MWU 单侧 less p=0.323。
- 尺度参照：全屏 dA 分布 IQR −0.007~+0.008、极差 −0.044~+0.059
  （34/389 组 p<0.05，最大负向 NKX1-1@CRI −0.045 n=43 低功效；
  最大正向 PPARGC1B@CRA +0.059 p=3e-18、JUN@CRA +0.059）——
  屏幕有检出功效，hits 确实居中无 A 轴重置信号。
  WT 未扰动 PD14→PD32 A_sig 0.002→0.020（spearman 0.131，
  p=2e-27）：本筛选内 A 轴老化漂移本身较小。
- 次级（如实，属方向观察非冻结判据）：E2F3@CRA MHC2 −0.049 vs
  +0.022 p=0.027、ZFX@CRI IFN −0.102 vs −0.058 p=0.032——方向与
  IMR90 OSK 重置口径一致（轴下降）；候选靶点同源变化均小
  （最大 STAT3@CRI LGALS3 −0.26 log1pCPM）。
- 解读边界（诚实）：论文 hits 用其自身 rejuvenation readout 定义；
  冻结主判据下"单 TF 因果重置 A 轴"**不成立**。这一负结果与
  task35①② 的"多因子完整程序才重置 A 轴"框架相容（解释性
  framing，非预注册结论）。
- ⑥ 肝 bulk（30899018）：kernel 内 0/500 匹配——基因为 Ensembl ID
  （ENSMUSG*.version）；本地 Ensembl REST（/lookup/symbol/mus_musculus，
  仅查签名所需 1995 基因→883 个 id）反向映射为 MGI symbol 后按
  冻结口径打分（机械适配）。结果（results/liver_bulk_ezh2_asig.csv，
  16 样本 aged 7 / young 9）：签名重叠 up 253/500 dn 337/500；
  **主口径 A_sig aged_EZH2 vs aged_GFP Δ=−0.017，Welch p=0.977**
  （n=4v3，n=4v3）——in vivo EZH2 不重置 A 轴；IFN 轴 −0.315 vs
  +0.348 p=0.042（显著下降，方向与年轻化一致，如实标注仅 10/12
  基因重叠且 n 小）；MHC2 轴 0.061 vs 1.011 p=0.119（重叠仅
  5/15 基因，直接同源比较不完整）。post-hoc 参考：young_EZH2
  A_sig 中位 0.202 vs young_GFP 0.009（年轻肝 EZH2 无下降）。

### 冻结 kernel 执行记录

- v1（task36-perturb-frozen）：机械 bug——签名基因 uppercase 匹配
  判断正确但 get_indexer 用了原始鼠名 → up 0 / dn 1 基因 →
  A_sig 全 NaN，全表无效（无生物学泄漏：打分不可用）。guide
  分配本身正常（组大小：E2F3@CRA 146、ZFX@CRI 169、NT 对照
  CRA 747 / CRI 1771）。
- v2（task36-perturb-frozen-v2）：仅修 uppercase 索引（机械性），
  冻结口径不变。

## 诚实约定

正反均入 paper_core_numbers.md；kernel 全部输出存 results/ 留档；
本预注册与结果同 commit；阶段 1 发现若导致冻结逻辑不可执行，
如实标 not-testable 并保留原始 schema 记录。
