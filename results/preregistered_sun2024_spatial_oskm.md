# 预注册：task35②-空间——Sun 2024 spatial MERFISH reprogramming 阳性复现
（云端 Kaggle kernel 执行；本地带宽不足以取回 3GB 原始数据）

冻结时间：2026-12-05（kernel 推送之前冻结；此前未下载/未查看该数据）。

## 数据

Zenodo 10.5281/zenodo.13883177 的 reprogramming.h5ad（3,177,749,082 字节，
md5 c2add110cdf718f6156a2a59c2051a1d）。独立组（Sun/Zou/Brunet，Stanford），
in vivo 全身 partial reprogramming 干预 + 对照，MERFISH 300 基因 panel。

## 两阶段纪律

- **阶段 1（schema 发现，机械性）**：kernel 打印 obs 列、候选条件/年龄/
  细胞类型列的取值分布、var_names 数量、与签名的 panel 重叠度。
  不做任何生物学结论。
- **阶段 2（冻结分析）**：按下面冻结口径执行。

## 冻结分析口径（阶段 2）

1. **签名**：本地 `results/brain_aging_signature.csv`（TMS 脑 sc，
   ct/批次残差化 Spearman，12 脚本）up top500 / dn top500。
   panel 内实际重叠基因数如实报告；打分仅用重叠基因
   （A_sig = score(up∩panel) − score(dn∩panel)，log1p 空间，
   scanpy score_genes 口径同 12 脚本）。
2. **A 重置检验**：分组 = 阶段 1 确认的（条件 × 细胞类型）。
   主检验：reprogrammed vs age-matched control 的 A_sig
   Mann-Whitney 双侧 + shift-to-young = (med_reprog − med_ctrl)/
   (med_young − med_ctrl)（如数据含年轻对照）。主要细胞类型逐个报告，
   不做跨类型合并主终点（panel 小，各型分开诚实呈现）。
3. **身份代价**：（a）各条件下细胞类型组成（比例）差异；
   （b）身份 marker 打分（qNSC/astro/NB/neuron/oligo/endo/microglia
   经典集，panel 内重叠子集）按条件的均值变化。
   判读：若重编程细胞组成/身份打分系统性漂移（如 qNSC↑、神经胶质↓），
   如实报告为"身份代价"信号。
4. **已知局限（冻结即披露）**：300 基因 panel 非 全转录组——签名重叠
   可能 <20%，得分噪声大；结果无论正负都报告重叠数与效应量。
5. 阳性判据（预注册）：≥2 个主要细胞类型 reprog<control 方向且
   p<0.05，且无细胞类型身份打分灾难性漂移（|Δz|>2 的类型数 ≤2）。

## 诚实约定

正反均入 paper_core；kernel 输出（schema、逐型表）全部存
results/ 下留档；本预注册与结果同 commit。

## 结果记录（2026-12-05，kernel v3 schema 发现 + v2 冻结分析完成）

- 阶段 1（schema）：cohort 列 = old_notreatment/old_treatment/
  young_notreatment（各 4 鼠）；celltype 15 类；X=counts→log1p；
  panel 重叠 up 25/500 dn 9/500。
- 阶段 2（冻结口径）：主检验细胞层面 MWU——主要 8 类型 toward_rejuv
  6/8、p<0.05 6/8，预注册阳性判据（≥2）**通过**。
- post-hoc（如实标注，非预注册）：小鼠层面 n=4v4 Welch 仅
  Neuron-Excitatory p=0.026 显著；方向多数一致（鼠均中位数向年轻移动
  约 30-50% 的 ctrl→young 距离）；n 小功效不足。
- 身份代价判据通过：组成与 marker 打分无系统性漂移。
- 局限：签名探针仅 34 个 panel 基因；shift_to_young 比值在
  young≈ctrl 类型不可靠（报告以鼠均中位数为补充）。
