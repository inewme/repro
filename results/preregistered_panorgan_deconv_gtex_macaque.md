# 预注册：GTEx/恒河猴 bulk A 轴信号「组成 vs 固有」正式反卷积（task51）

冻结时间：2026-12-09（在任何反卷积计算之前冻结；此前仅完成元数据/
schema 机械审计——猴 info 表组织×年龄×批次、TMS droplet obs 结构，
未做任何生物学分析）。

## 背景与定位

task44 主检验（P18 SUPPORTED：46 单元 15 正显著/5 负显著）+ 补丁
P18s2（GI 负向 5 组 marker 粗分解：组成-固有混合）已完成。本任务把
5 组 marker 粗分解升级为**单细胞参考正式反卷积**，A 轴得分分解为
组成项 + 固有项，作为论文正文级主图。同一分解并行用于：
- **GTEx（人，主图）**：46 准入单元，逐样本 p̂ → 组合项/固有项。
- **恒河猴（跨物种确认，本地）**：32 组织 × 17 猴（3-27y，Li/Kong
  Nature Methods 2025），与 task47 P21 同数据。

已知结果如实声明：GTEx 主检验与猴 32 组织 rho 已见——本预注册不是
新假设检验，而是对**分解机制**的判据冻结（同 task44 补丁性质）。

## 数据（审计已完成）

- **单细胞参考（TMS，鼠）**：droplet 官方注释 Liver(7294/9 型) /
  Lung(24540/30 型) / Limb_Muscle(28867/9 型) / Kidney(21647/23 型) /
  Heart 10x(8613/10 型，cxg 版) + FACS Brain Myeloid(13417/2 型) /
  NonMyeloid(7249/17 型，含 neuron 484/interneuron 240/MSN 103)。
  全部本地 `data/raw/TMS/`。
- **GTEx V8**：逐组织 TPM gct（Kaggle kernel 端下载，task44 v4 同源
  路径）；46 准入单元清单 = task44 v4 主表。
- **猴 bulk**：`%TEMP%\rnaData.Rdata`（rawCounts.whole 22507 ENSMMUG
  × 500 样本 + headers gene_id→gene_name + info: id/age/type/tissues/
  batch；17 猴 × 32 组织，age 3/7/8/14/23/25/27y，batch1/2）。

## 方法（冻结口径）

### R1 参考谱构建（脚本 63，判据冻结先于构建）

1. **young 锚**：droplet（liver/lung/muscle/kidney/heart）= 1m∪3m
   （task34② 修订3 同款）；FACS brain = 3m（该文件最年轻采样）。
2. **类型保留**：young 锚内细胞数 ≥150 的 (source, cell_ontology_class)
   列；heart 文件 free_annotation 为 nan 的细胞剔除；若某 source
   保留下 <4 类型，MIN_CELLS 降至 100 并披露（脑 NonMyeloid young
   子集小，预期触发）。
3. **类型谱矩阵 S**：young 锚细胞 CP10k 线性化（counts/1e4）→
   log1p → 逐 (source,type) 列均值 → **跨类型逐基因 z**（S_z，
   主口径空间）。
4. **逐类型 A 分 Ā_k**：每 source 文件内 sc.tl.score_genes
   （panorgan bulk core up363/dn227，大写鼠源直配鼠参考）同 23 脚本
   参数（CP10k log1p）→ young 锚内逐类型均值 Ā_k。同型异源列
   （如 liver-B vs lung-B）各自保留。
5. **marker 子集（嵌入用）**：逐类型 CP10k-log1p 特异性
   log2(本型均值/其余型均值+eps) top120，取并集（预期 ~2-4k 基因）；
   S_z、Ā_k 只在并集基因上输出为嵌入 CSV（gzip+base64 进 kernel
   脚本）。线性空间稳健性另存全基因 S（不嵌入）。
6. **免疫组定义（冻结）**：列名正则命中
   `(macrophage|monocyte|microglia|NK cell|T cell|B cell|neutrophil|
   dendritic|plasmacytoid|plasma cell|leukocyte|lymphocyte|myeloid|
   mast cell)` 的列为 immune 组；构建脚本打印逐列归组供人工复核，
   归组表随输出存档（复核发生在任何 GTEx/猴终点计算之前）。

### R2 组成估计（跨物种口径，与 58 的差异显式声明）

- **主口径 = 逐基因 z 空间 NNLS**。理由（冻结前声明）：鼠参考→人/猴
  bulk 跨物种表达量级不可比，58 的线性 CPM 口径（鼠-鼠）在此不可用。
  bulk 侧：GTEx 逐 gct 文件内 log1p(TPM) 逐基因 z（与 v4 A_sig 基准
  同一计算，共享）；猴逐组织内 log1p(CPM) 逐基因 z（与 task47 同一
  计算）。参考侧 = S_z。`scipy.optimize.nnls`，p≥0 无截距，解归一
  Σp̂=1。
- 稳健性附表：线性空间（bulk CPM/TPM 不 log vs S 线性均值，58 口径）
  仅在 hit 基因上跑，作方向对照，不进判据。
- **可识别性分诊（预声明）**：GTEx 脑=FACS 参考（FACS 分选组成偏倚，
  task34② 先例）、心=心房心肌弱覆盖、GI/adipose/腺体/生殖腺无组织
  主导上皮或脂肪参考 → 判定按"拟合合格单元集"执行（见 D 判据），
  coverage-limited 单元结果按**下限**解读并逐单元披露
  （脑/心/GI/adipose/腺体/生殖 tag）。肝/肺/肌/血管/神经为参考
  覆盖良好单元。猴 32 组织同 tag 规则。

### R3 终点（GTEx 主、猴次）

GTEx（kernel task51-gtex-deconv，单元=n≥5 且 6 档≥5 的 46 单元）：
- **E1 组成漂移**：逐单元 immune 组合并占比 p̂_immune vs 年龄档序数
  Spearman（BH q 跨 46 单元）+ 逐类型 p̂_k 全表。
- **E2 A 分解**：A_obs = v4 同口径逐样本重算（**硬对照：嵌入 46 冻结
  rho，任何 mismatch → FATAL 停判**）；A_pred = Σ p̂_k Ā_k；单元内
  OLS(A_obs ~ A_pred) → 组合项=fitted、固有项=resid；报告
  rho(age, A_obs)/rho(age, fitted)/rho(age, resid)/R²(A_obs~A_pred)。
- **E3 拟合诊断**：z 空间相对残差 ‖b−S_z p‖/‖b‖ 逐单元中位数；
  A_pred 退化判据 = SD(A_pred) < 0.1×SD(A_obs)。

猴（本地脚本 64，与 task47 同打分链）：
- **M-E1 组成漂移**：逐 (tissue, immune组) p̂_immune vs age Spearman
  （n=17-32）+ **符号检验**（正:负 组织数，二项）+ Stouffer 合并。
- **M-E2 A 分解**：A_obs 重算（**硬对照：task47_tissue_rhos.csv
  逐位一致**）；同 R3 OLS 分解逐组织；n=17 功效限制按 task49 教训
  如实披露（需 rho≥0.75-0.81 才 80% 功效）。
- **M-E3 逐类型**：p̂_k vs age 全表（探索性）。

## 冻结判据

- **P-D1（GTEx 组成项可复现年龄信号）**：拟合合格单元（E3 相对残差
  ≤0.5 且 A_pred 非退化）为判定集。判定集内同号且
  |rho(age,fitted)| ≥ 0.5×|rho(age,A_obs)| 的单元 ≥ 1/3 →
  SUPPORTED；3/8-1/3 → PARTIAL；<3/8 → NOT SUPPORTED。
  判定集 <10 单元 → 最高 PARTIAL 并如实降级说明。
- **P-D2（组成项主体=免疫/基质隔室漂移）**：判定集中 p̂_immune-age
  正相关单元占比 >50%（符号二项 p<0.05）→ SUPPORTED；40-50% →
  PARTIAL；<40% → NOT SUPPORTED。
- **P-D3（固有项存留）**：判定集中 |rho(age,resid)| ≥ 0.4 的单元
  ≥3 → 固有漂移可检出（措辞"可检出"非"普遍"）；<3 → 如实判
  "未检出"。
- **M-D1（猴组成漂移跨物种方向）**：免疫占比正漂移组织数 > 负漂移
  （二项 p<0.05）→ SUPPORTED；否则如实判。
- **M-D2（猴 A 分解）**：无冻结阈值（n=17 功效不足，task49 教训），
  描述性报告 rho 比率分布 + 方向一致率，不进主判定。
- 阴性可能（预注册即承认）：参考-bulk 跨物种失配 / FACS 脑偏倚 /
  NNLS 把主导隔室信号就近分配 → 解释量虚高或失真；若 z 空间相对
  残差普遍 >0.5 或 p̂ 集中于单一列（主成分占比>90% 且无生物学对应），
  判"不可识别"而非"组成主导"，如实报告。

## 输出与归档

- `results/deconv_ref_profiles.csv` / `deconv_ref_typescore.csv` /
  `deconv_ref_immunegroup.csv`（脚本 63）
- `results/macaque_deconv_composition.csv` / `macaque_deconv_summary.csv`
  （脚本 64）+ `figures/ED_fig13_deconv_macaque.png`
- kernel 输出 → `results/gtex_deconv_composition.csv.gz` /
  `gtex_deconv_summary.csv` + `figures/fig_deconv_gtex.png`（主图）
- paper_core_numbers.md task51 节 + prediction_matrix 如需修订由
  gen_prediction_matrix.py 重生成；预注册、结果同 commit。
- 预注册外分析显式标注 post-hoc；正反均如实写入。

## 执行记录

（运行后补：bug 链如实）

- 2026-12-09（参考构建期，任何 GTEx/猴终点计算之前，机械修订）：
  1. TMS 全部 7 文件 X 已是 log 空间（max=10.00）→ 机械 expm1 回线性
     后再 CP10k（R1.3 归一化链前置步骤，量级诊断驱动）。
  2. Heart cxg 文件 var_names 重复 2 行 → 保留首次出现（机械去重）。
  3. **R1.4 打分机制修订**：sc.tl.score_genes（scanpy 1.11.5）在本
     数据输出量级异常（逐细胞 sd~1e-4，与未 z 化的原始均值差同量级；
     调试脚本 tmp51_debug_ascore2 隔离证实），弃用；改为**与 bulk
     A_sig 完全相同的手动打分链**（log1p CP10k → 签名基因逐基因 z
     → mean(z_up)−mean(z_dn)）。手动打分生物学合理（liver young 锚：
     Kupffer +0.232 / myeloid +0.272 / hepatocyte -0.114 / stellate
     -0.371，与 core_up=MHC2/免疫富集一致）。修订动机=机制失效 +
     跨空间可比性（bulk/kernel 同一泛型），与结局方向无关。
  4. 免疫归组复核（R1.6 预留条款）：Kupffer cell（肝巨噬细胞）
     命中正则"macrophage"失败 → 正则补 `kupffer`，归组修正发生在
     任何终点计算之前。
  5. young 锚类型保留实况（R1.2 机械执行 + 披露）：Liver 4 /
     Lung 4 / Muscle 7 / Kidney 4 / Heart 2（K<4 → MIN_CELLS 降 100，
     心房心肌/白细胞 young<100 弃）/ Brain_Myeloid 1（K<4 降 100，
     仅 microglial cell 4488）/ Brain_NonMyeloid 6。弃置类型逐文件
     打印存 log。免疫列合计 9（Kupffer 修正后）。
- 2026-12-09（猴端首跑硬对照 FATAL → 机械口径澄清，GTEx 判读前）：
  task47 冻结链的 CPM 实为**签名空间 CPM**（lib = 470 签名基因子集
  和，kernel 代码 as-implemented；T1 审计逐位复现的即此口径）。
  64 首版用全基因 lib → 30/30 rho 漂移（最大 0.25），硬对照按设计
  拦截。修正：a_obs 精确复刻 task47 链（签名空间 CPM）；NNLS 的
  marker z 用 **marker 空间 CPM**（lib = 1798 marker 基因和，同一
  约定族）。R2 冻结文本"猴逐组织内 log1p(CPM) 逐基因 z（与 task47
  同一计算）"的实义随之澄清为签名/marker 空间 CPM。GTEx 端无此
  问题（TPM 已归一，v4 z 直接 log1p 后逐基因跨样本 z，kernel 同链）。
