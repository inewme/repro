# 预注册：task41——GSE176206 老年底物 SOKM 2×2（老年 vs 年轻底物 A 轴重置对照）

冻结时间：2026-12-07（kernel 推送之前冻结；此前仅 stage1 h5py 结构
探查（task41-stage1），未做任何 A 轴打分或生物学结论）。

## 数据

GSE176206（"Partial reprogramming restores youthful gene expression
through transient suppression of cell identity"），小鼠，scRNA h5ad：

- **adipo_sokm.h5ad**：32,002 细胞 × 22,435 基因。age_treatment
  2×2 完整：Young Tg- 7,689 / Young Tg+ 8,113 / Aged Tg- 7,322 /
  Aged Tg+ 8,878；state：adipogenic 13,442 / reprogramming 14,267 /
  secretory 4,293。**每条件 n=1 样本（batch 与 sample 完全混淆，
  如实披露——主判据逐细胞 MWU 的独立性被高估，判读降权）**。
- **msc_sokm.h5ad**：20,661 细胞。同 2×2：Young_NegCtrl 2,556 /
  Young_Tg_Dox 6,836 / Aged_NegCtrl 3,038 / Aged_Tg_Dox 8,231；
  animal 列（1: 14,080, 2: 2,939, 3: 1,667, unknown: 1,975，
  严重不均衡，只报告不检验）；state 含 reprogramming /
  reprogramming intermediate / baseline 等 7 态。
- 层：`layers/log1p_cpm`（作者预处理，直接使用，机械性）。

## 预测来源

task37（年轻胰腺）：年轻底物 OSKM 不重置 A 轴（部分支持，年轻端
对照）。推论（②核心预测）：**老年/漂移底物** OSKM/SOKM 应重置
A 轴（Δ 老年下降），且同一数据内年轻底物对照不重置——完整支持
"复位需要漂移底物"。

## 冻结分析口径

1. **签名**：primary = panorgan core（up 363 / dn 227，
   `results/panorgan_core_shell.csv` status=="core"）→ A_sig_core；
   secondary = 脑签名 up500/dn500 → A_sig_brain。数据为小鼠，基因
   直配 + 大写兜底（机械性），重叠数如实。打分：log1p_cpm 子集上
   逐基因全数据集 z 均值，A_sig = mean_z(up) − mean_z(dn)。
2. **主检验（逐谱系）**：Δ_ad = A_sig(Aged Tg+) − A_sig(Aged Tg-)，
   逐细胞 MWU 双侧：
   - Δ_ad<0 且 p<0.05 且 |Δ|≥0.05 → RESET（老年底物 A 轴重置）
   - Δ_ad<0 且 p<0.05 且 |Δ|<0.05 → WEAK-RESET（部分）
   - 其余 → NO-RESET（不支持）
3. **配对年轻对照**：Δ_young = A_sig(Young Tg+) − A_sig(Young Tg-)
   同口径报告。**复合判读**：RESET 且 Δ_young 无显著下降 →
   "重置需要漂移底物"完整支持；RESET 但 Δ_young 也显著下降 →
   底物无关普遍效应（如实降级表述）；NO-RESET 在两谱系一致 →
   与 task37 一致的年轻端负结果平行（老年端也负，如实）。
4. **重编程亚群**：state=="reprogramming"（或含 reprogramming 前缀）
   vs 同底物 baseline 亚群（adipo: adipogenic；msc: baseline 态）
   的 A_sig 同口径对比（缓解 Tg 群内未重编程细胞稀释）。
5. **身份代价**：adipogenic/间质 marker（Adipoq/Plin1/Lpl/Pparg/
   Cebpa/Msc/Hoxc10）log1p_cpm 条件均值差（Tg+ vs Tg-，分老年/
   年轻）——论文声称"瞬时抑制细胞身份"，抑制程度如实报告。
6. **已知局限（冻结即披露）**：adipo n=1 样本/条件（batch 混淆）；
   msc animal 不均衡；作者预归一化层；签名跨数据集（胰腺 bulk core
   用于脂肪谱系——同小鼠异组织，A_sig_brain 并行报告）。

## 诚实约定

复合判读无论落哪格都入 paper_core_numbers.md；kernel 全部输出存
results/ 留档；本预注册与结果同 commit；schema 适配仅限机械性
（基因大小写、层选择、分组列映射），任何非机械性偏差显式标注
post-hoc。

## 结果记录（2026-12-08，kernel task41-frozen v6 收官）

- 执行记录：v1 copyfileobj 缺参数、v2 h5ad 无根级 shape、v3/v4
  msc 文件 obs 索引键非 _index（实为普通列 barcode）、v5 修复
  （idx_key 探测 _index/index/barcode）——均机械 bug，冻结口径
  未动。
- 签名重叠：adipo core up 325/363、dn 206/227；msc core up
  346/363、dn 210/227（brain 391/466、420/466）。
- **adipo 谱系（32,002 细胞）**：Aged Tg+ vs Tg- Δ=+0.0514（老向）
  p=7.6e-181 → NO-RESET；Young Tg+ vs Tg- +0.0390 p=4.8e-80 同向；
  reprogramming 亚群 vs baseline +0.1088 p≈0（重编程态 A 轴更高，
  应激/去分化方向）。**局限如实：每条件 n=1 样本，batch 与条件
  完全混淆，判读降权。**
- **msc 谱系（20,661 细胞）**：Aged Tg_Dox vs NegCtrl Δ=**+0.1554**
  （老向）p≈0 → NO-RESET；Young +0.1354 p≈0 同向；rep vs baseline
  +0.1487 p≈0；animal 层中位 +0.032/−0.008/−0.107/−0.092
  （严重不均衡 14080/2939/1667/1975，只报告不检验）。
- **冻结复合判读（两谱系一致）：NO-RESET-AGED（与 task37 平行，
  如实）**。
- 判读边界（诚实）：框架"老年底物 OSKM→A 轴重置"的泛化预测
  **证伪**——SOKM 短程诱导在 A 轴（panorgan core 口径）上产生
  应激性老向移动而非年轻化，且两谱系、两年龄端方向一致；
  reprogramming 亚群更高说明不是稀释问题。与 SVZ sc 8/9 复位
  （task35②④）对比 → 复位条件边界（组织/底物/诱导方式依赖，
  framing 如实）。四路一致链：task35①（衰老 MEF 全重编程平）+
  task36（单 TF）+ task37（年轻胰腺老向）+ task41（老年脂肪/MSC
  老向）。
