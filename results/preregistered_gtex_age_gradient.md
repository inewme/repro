# 预注册：task44——GTEx V8 人体多组织年龄梯度验证 A 轴保守性（B 项收官检验）

冻结时间：2026-12-08（冻结 kernel 推送前；此前仅审计元数据 schema 与
文件头结构——注释交叉表、gct 维度行/样本 ID 格式——未做任何
生物学分析）。

## 数据

GTEx V8（2017-06-05 release，gtexportal.org 官方公开 GCS bucket
`adult-gtex`，无需凭据，审计 kernel task44-gtex-audit 确认）：

- **表达**：逐组织 gene TPM gct（`bulk-gex/v8/rna-seq/tpms-by-tissue/`，
  54 个 SMTSD 文件，每文件 = 一个细分组织，gct v1.2 头 2 行维度 +
  Name(Ensembl versioned)/Description(symbol) 两列 + 样本列）。
  样本 ID 与注释 SAMPID 直配（审计确认）。
- **注释**：SampleAttributesDS（SAMPID/SMTS/SMTSD/SMNABTCH 批次，
  22951 行）× SubjectPhenotypesDS（980 供体，SUBJID/SEX/AGE/DTHHRDY）。
  SAMPID 前两段 join 供体表；审计确认 **0 样本缺年龄**。
- **年龄梯度**：6 档（20-29/30-39/40-49/50-59/60-69/70-79）。
- 无 AD 诊断（DTHHRDY 硬死因 1-4 仅作弱参照）；主检验为健康人体
  衰老年龄梯度，非干预数据——本任务是 A 轴的**跨物种人体保守性**
  外推检验，不涉重编程判读。

## 预测（框架级，P18）

鼠源 panorgan bulk core 签名（up 363 / dn 227）在**人体**多组织
bulk 转录组中随年龄**正向**漂移（A_sig 随年龄上升）——即 A 轴
跨物种保守。已知人源大写直配命中率健康（core UP 293/363、
DN 208/227），如实报告 GTEx 内实际命中。

## 冻结分析口径

1. **分析单元 = SMTSD（逐 gct 文件）**。gct 内打分基准统一
   （文件内逐基因 z），避免 SMTS 级跨文件合并的基准混淆。
2. **签名打分**：Description 列 symbol 大写直配 core 签名
   （up/dn 各自集合）；log1p(TPM) → 文件内逐基因 z →
   A_sig = mean(z_up) − mean(z_dn)。A_sig 高 = 年老。命中数
   逐文件如实报告。
3. **组织准入（机械规则）**：SMTSD 总样本 ≥100 且 6 年龄档中
   ≥5 档每档 ≥5。不达标单元排除并如实列出（审计预示 Bone
   Marrow / Bladder / Cervix / Fallopian / Kidney(70-79 档=4)
   等被排除）。
4. **主检验**：每个准入单元 A_sig vs 年龄档序数 Spearman。
   **判据（冻结）**：
   - 可测单元 N_t < 10 → 检验降级（如实，最高 PARTIAL）。
   - **SUPPORTED**：N_t ≥ 10 且正显著单元（rho>0 且 BH q<0.05）
     ≥ 6，且正显著数 > 负显著数。
   - **PARTIAL**：N_t ≥ 10 且正显著 3-5 单元（或正显著 ≥6 但
     负显著同样多——方向混乱如实判）。
   - **NOT SUPPORTED**：正显著 ≤ 2。
5. **次检验（冻结）**：
   a. SMTS 级汇总：各 SMTS 内部单元 rho 的 Stouffer 合并
      （方向一致性参照，不进主判据）。
   b. 性别分层：两性均有足量样本（每性别每单元 ≥30）的单元内
      分性别 rho 一致性（同向且均正 / 仅一侧显著）。
   c. 脑区专项：Brain 的 SMTSD 亚区逐区 rho（对照 P16 AD 数据
      的 Control 内 Age rho=0.777）。
   d. 批次警示：SMNABTCH 与年龄档关联（Spearman，单元内），
      如实报告不作残差化（GTEx 批次与年龄采集无强先验关联，
      主口径不调整）。
   e. DTHHRDY 弱参照：单元内 A_sig vs 硬死因 1-4 方向记录。
6. **schema 适配仅限机械性**（gct 头 2 行维度行、symbol 列
   大写、SAMPID 前缀 join）；非机械性偏差显式 post-hoc 标注。
7. **已知局限（冻结即披露）**：bulk 组成敏感（panorgan bulk
   core 已定位为"组成敏感的泛器官免疫-炎症轴"，task35③）——
   人体年龄梯度上的组成漂移与固有漂移不可分（本检验不宣称
   分解）；年龄档为 10 年粗档（序数秩相关）；死亡供体组织
   与临床活检人群差异；7 个单性组织性别分层不适用。

## 诚实约定

正反均入 paper_core_numbers.md 与预测矩阵（P18：GTEx 人体
年龄梯度保守性）；kernel 全部输出存 results/ 留档；本预注册
与结果同 commit；机械 bug 链如实记录。

## 执行记录

- 审计 v1：AGE/SEX/DTHHRDY 不在 SampleAttributes（ValueError）；
  v2 改 SAMPID 前缀 join SubjectPhenotypes → 交叉表完整。
- 数据源链：Kaggle 镜像稀缺（检索无合适 V8 bulk 全组织镜像）→
  GTEx Portal 官方 GCS bucket 直链（旧 gtex_analysis_v8 路径 403，
  经 portal API 文件树 + bucket listing 定位真实路径
  `adult-gtex/annotations/v8/metadata-files/` 与
  `adult-gtex/bulk-gex/v8/rna-seq/`，HEAD 200 确认）。
- 审计交叉表（SMTS 级）：31 组织全可映射年龄；Brain 3326 /
  Blood 3480 / Skin 2014 / Esophagus 1582 / Blood Vessel 1473 /
  Adipose 1327 / Heart 1141 / Muscle 1132 / Lung 867 / Colon 821 /
  Thyroid 812 / Nerve 722 等 n 充足；Kidney 仅 104。

## 结果记录（2026-12-08/09，kernel task44-gtex-frozen v4；v1-v3 bug 链如实）

**主检验：SUPPORTED（冻结判据全部通过）**——N_t=46（47 候选中
Brain-Spinal cord 因表达文件侧仅 4 档达 ≥5 在终审被机械排除），
正显著（rho>0 且 BH q<0.05）**15**，负显著 5，正方向 26/46；
判据"≥10 可测 且 ≥6 正显著 且 正>负"满足。

| 层级 | 读数 |
|---|---|
| 正显著 15 | 脑 9/11 区（Amygdala .333 / Cerebellum .332 / Hypothalamus .361 / CerebellarHemi .285 / Caudate .245 / Putamen .251 / NAcc .186 / Hippocampus .198 / SubstNigra .208；Cortex +.075 ns、BA9 +.129 ns 方向仍正）+ Artery-Tibial .242 (q=6e-9) + Adrenal .233 + Nerve-Tibial .171 + Pituitary .164 + Testis .173 + Adipose-Subcut .094 |
| 负显著 5 | Esoph-Mucosa -.295 (q=6e-11) / Colon-Trans -.225 / Colon-Sigmoid -.165 / SmallIntestine -.205 / Cells-Fibroblasts -.107 |
| SMTS Stouffer | Brain **z=10.65**（11 单元）> Nerve 4.12 > Blood Vessel 3.90 > Adrenal 3.60 > Testis 3.10 > Pituitary 2.52；负向 Colon z=-5.25 / Esoph -4.70 / Skin -3.02 / SmallIntestine -2.58 |

- **脑区专项（次检验 c）**：11 区全正方向、9 区显著——与 P16
  GSE138852 Control 内 Age rho=0.777、GSE174367 Control 内
  rho=0.777 同向；人体脑衰老 A 轴保守性最强。
- **性别分层（次检验 b）**：46 两性单元中 19 个双性别同正；
  脑区两性普遍同向（女性多数区更强）；GI 负向主要由男性驱动
  （Colon-Trans 男 -.313 / 女 -.064）。
- **DTHHRDY 弱参照（次检验 e）**：正显著单元死亡硬因 rho 多正
  （脑 8 区 +.07~+.33、Artery-Tibial +.22、Heart-LV +.34、
  Muscle +.19）——慢死供体（DTHHRDY 4）在这些组织 A_sig 更高，
  与"衰老时间更长"一致；Liver -.25 / Lung -.24 / Pancreas -.37
  / Whole Blood -.17 反向，弱参照结构性与主检验同向。
- **批次警示（次检验 d，如实）**：全部 46 单元 rho(batch, age)
  一致负（-.05~-.24，多数 p<0.01）——GTEx 批次号与年龄强关联
  （老年供体集中于早期批次）。主判读按预注册不残差化。解读：
  全局批次技术效应无法单独解释"GI 负 / 脑正"的组织特异对比
  （两群的 batch-age 关联强度相近），但批次混杂不能排除，如实
  作为局限写入论文；per-sample 批次内残差化敏感性已由补丁
  kernel 补做（见下方补丁预注册/结果节：ROBUST，正显著 15→16，
  判定格不变）。
- **诚实限定**：pos_dir 仅 26/46（57%）——跨物种保守呈
  **组织层级结构**：神经-内分泌-心血管轴组织一致正、胃肠
  高更新组织一致负（可能反映 core 签名的免疫/组成成分在
  高更新组织的随龄动态反向，bulk 口径下组成与固有不可分，
  task35③ 已定位 bulk core 为组成敏感轴）。P18 判"支持"
  按冻结判据（15 正显著 vs 5 负显著），组织结构异质性如实。
- **机械 bug 链（如实）**：v1 NameError（循环变量 smsd vs
  调用 smtsd）+ gct v1.3 逐组织文件多一列 id（symbol 在第 3
  列而非第 2 列，本地冒烟发现）；v2 批次号 BP-43693 非数字
  int() 炸；v3 CSV 字段名 rho vs rho_batch_age 错位 + EBV
  特例 key 写错（规范化为 transformed）；**v4 收官**（46/47
  单元 + 全部次检验落盘）。

## 补丁预注册（P18s1 批次敏感性 + P18s2 GI 组成分解，2026-12-09 冻结）

冻结时间：2026-12-09（补丁 kernel task44-gtex-patch 推送前）。
**性质如实声明**：主检验结果已见——本节不是新假设检验，而是对
已知结果的**敏感性分析判据冻结**（防"调到满意为止"）。

### P18s1 批次残差化敏感性

- **动机**：v4 次检验 d 显示全部 46 单元 rho(batch, age) 一致负
  （-.05~-.24）——GTEx 批次与年龄强关联（老年供体集中早期批次），
  批次混杂不能排除。v4 未保存逐样本 A_sig，本补丁重跑打分补齐。
- **方法（冻结）**：逐单元 A_sig 对批次 SMNABTCH **类别均值中心化**
  （A_resid = A_sig − 该样本所属批次的单元内 A_sig 均值），重算
  Spearman(A_resid, 年龄档序数)，BH FDR 与主检验同一单元集。
- **判读（冻结）**：正显著单元数相对主检验变化 ≤±3 **且**
  SUPPORTED/PARTIAL/NOT-SUPPORTED 判定格不变 → 批次稳健；
  任一跌出 → 如实降级（P18 措辞改为"支持但批次敏感性
  降级/部分稳健"）。

### P18s2 GI 负向组织组成分解

- **动机**：5 个负显著单元（Colon-Transverse / Colon-Sigmoid /
  Esophagus-Mucosa / Small Intestine-Terminal Ileum /
  Cells-Fibroblasts）集中于高更新/组成敏感组织；bulk core 已定位
  为组成敏感轴（task35③），需检验负向是否由细胞组成随龄漂移驱动。
- **marker 组（冻结，大写直配，log1p TPM 文件内逐基因 z 取组均值）**：
  immune: PTPRC/CD3E/CD68/MS4A1；epithelial: EPCAM/KRT8/KRT18/KRT19；
  proliferation: MKI67/TOP2A/PCNA；stroma: COL1A1/VIM/FAP；
  goblet: MUC2/TFF3。组内命中 0 基因的组如实跳过。
- **方法（冻结）**：逐单元 (a) 组成得分 vs 年龄档 Spearman；
  (b) A_sig vs 年龄的**偏 Spearman（控制组成得分）**：三变量均
  秩变换后用 Pearson 偏相关公式（逐 marker 组分别控制）。
- **判读（冻结，逐单元逐组）**：控制后 |rho_age| 下降 ≥50% 或
  变不显著（p≥0.05）→ 该单元负向判"组成主导"；下降 <30% →
  "固有成分存在"；30–50% → "混合"。

### 输出与归档

- kernel 输出：`gtex_unit_scores.csv.gz`（逐样本 smtsd/sampid/
  a_sig_raw/a_sig_resid/age/sex/batch/各组成得分）、
  `gtex_patch_batch_sensitivity.csv`、`gtex_patch_gi_comp_age.csv`、
  `gtex_patch_gi_partial.csv`；全存 results/。
- 打分路径与 v4 完全一致（同流式过滤 + 同 z 基准）；先打印
  逐单元 rho 与 v4 主表逐位对照（任何不一致即为 bug，如实记录）。
- 判读入 paper_core_numbers.md task44 节补丁段；P18 行如需修订
  则改 gen_prediction_matrix.py 重生成；本预注册、结果与修订
  同 commit。

### 执行记录（补丁 bug 链，如实）

- v1（ERROR，FATAL 机制生效）：marker 捕获表用 dict 直接赋值，
  4 个 core 签名基因（up: CD3E/CD68/PTPRC，dn: COL1A1）被
  marker 角色覆盖 → up_hit 291→288 / dn_hit 208→207，全部 46
  单元 rho 与 v4 漂移（第 3 位小数），嵌入的 v4 硬对照逐位检查
  触发 FATAL 停止判读——硬对照设计按预期拦截。
- v2 修复：捕获表改 [sig_role, mk_group] 双角色并存（重叠基因
  同时计入签名与 marker 组），重推。

### 补丁结果（2026-12-09，task44-gtex-patch v2 COMPLETE）

- **打分路径核对**：v4 rho 硬对照 mismatch NONE（46 单元逐位一致）。
- **P18s1 批次敏感性：ROBUST（冻结判据通过）**——正显著
  15→16（delta +1 ≤±3），SUPPORTED 判定格不变；负显著 5→2
  （Colon-Trans -.225→-.124、Esoph-Mucosa -.295→-.106 仍显著；
  Colon-Sigmoid/SmallIntestine/Fibroblasts 转 ns）。解读：主判定
  对批次稳健，但 GI 负向幅度含批次贡献（批次内残差化显著削弱
  GI 负），如实入档。
- **P18s2 GI 组成分解：组成-固有混合**——控制 marker 组后偏
  rho 全负（固有负漂移普遍）；逐单元：Colon-Transverse 组成为主
  （epithelial/prolif/stroma/goblet drop 52-77%）、Esoph-Mucosa
  固有最强（drop -1~14%，偏 rho -.25~-.30 仍显著）、Colon-Sigmoid
  固有为主（drop 8-33%）、SmallIntestine 免疫组成主导（90%）+
  其余组固有、Fibroblasts 增殖组成主导（72%→ns）。
- 输出归档 results/：gtex_patch_batch_sensitivity.csv、
  gtex_patch_gi_comp_age.csv、gtex_patch_gi_partial.csv、
  gtex_unit_scores.csv.gz（16,909 样本）、kaggle_task44_patch_v2.log。
- 判读入 paper_core_numbers.md 补丁段；P18 判定格不变（支持），
  证据列补注补丁结果，prediction_matrix 已重生成（12 支持/
  4 部分/2 证伪不变）。
