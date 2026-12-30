# 预注册：GSE224438 全身体 iOSKM 队列盲测（外部数据冻结框架检验）

> 写于运行盲测分析之前（2026-12-02）。本文件固化全部分析参数后再触碰
> whole-body 队列的结局数据。框架参数来自已冻结的脚本 12/17（靶向队列），
> 此前从未用于 whole-body 队列（GSM7022367-7022370，load_gse224438.py 中标记
> whole_body_mixed，全部分析跳过）。

## 数据

- Xu et al. 2024 Nat Aging（PMID 38553564）作者发布的 processed Seurat objects，
  Zenodo doi:10.5281/zenodo.10626910：
  - `svz_iOSKM_cohort1_toshare.rds`（94 MB）
  - `svz_iOSKM_cohort2_toshare.rds`（200 MB）
- 条件标签使用作者 MULTI-seq 去多路分解后的 metadata（标签≠结局调参）。
- 靶向队列（svz_ciOSKM）已在论文主体使用，不进入盲测。

## 冻结参数（与 12/17 脚本完全一致，逐条可溯源）

1. A 轴读数：脑衰老签名 = TMS 脑（nonmyeloid+myeloid）残差化-年龄 Spearman
   top200 up / top200 dn（`results/brain_aging_signature.csv`，12 脚本 Part A）。
2. 打分：log1p 归一化表达，sc.tl.score_genes 控制基因校正，
   sig_score = score(up) - score(dn)。
3. 参照与效应：shift_to_young = (median_rp − median_oc) / (median_yc − median_oc)；
   A_reset_ok = shift_to_young > 0 且 MWU 双侧 p < 0.05。
4. 身份代价：identity_cost = max(own_loss, prog_gain)，参照 old_control 的
   young_control SD；阈值 0.5 SD（17 脚本）。
5. 安全窗：A 重置达标 且 identity_cost < 0.5。
6. 置换检验：每细胞类型内随机重排条件标签 1000 次 → A 位移单侧经验 p。
7. 最小细胞数：每类型 rp≥20 且 oc≥20 进入检验（12 脚本 MIN_CT_N 宽松版）。

## 预注册预测（盲判口径）

- P1：old_reprogrammed 相对 old_control 在多数 SVZ 类型呈 A 轴向年轻复位，
  髓系/IFN-MHC-II 轴最强（靶向队列 8/9 显著）。
- P2：≥7/11 类型 identity_cost < 0.5 SD（靶向队列 7/11 入窗）。
- P3：neuron 复制靶向队列的反向例外（A 复位缺失/反向）。
- P4：qNSC / 增殖群出现"复位过冲 + 身份扰动升高"的去分化信号。

## 预先声明的局限

- cohort1 为 10x v3.0.2（HiSeq X）、cohort2 为 v3.1（NovaSeq），与靶向队列
  存在化学/测序平台差异；主分析在 cohort 内部对照（oc/yc 同队列）下进行。
- 使用作者细胞类型注释（避免再注释引入的自由度）。
- 若作者 metadata 未提供逐细胞条件标签，则如实报告不可行，不做任何
  替代性条件拆分（不使用转基因 reads 拆条件——已验证 2A 肽零捕获）。

## 结果记录

- 输出：`results/blindtest_wholebody_v1.csv`、
  `figures/fig_blindtest_wholebody.png`、结果摘要追加于本文件末尾。
- 无论结果支持或反驳预测，均如实写入论文（诚实口径）。

## 补记（2026-12-03，运行分析前冻结）：作者标签映射

48a 导出作者 metadata 后、尚未触碰任何结局数据（未算任何条件间比较）时，
固化以下机械映射。这些是标签对应关系的核对，非参数调优：

1. 条件列（GEO SOFT 与作者 metadata 联合确认）：
   - cohort1（GSM7022367，SOFT 声明 old_control_and_old_reprogrammed）：
     `Treatment` 列，untr→old_control（550 细胞）、2Dox0→old_reprogrammed
     （644 细胞）；**无 young 对照** → shift_to_young / A_reset_ok / 安全窗
     不可计算，如实留空；该批仅 MWU（rp vs oc）+ 置换 p + identity_cost
     （old_control SD 参照，不需要 young）。
   - cohort2（GSM7022368-70）：`Age_Treatment` 列，young_untr→young_control
     （1871）、old_untr→old_control（1254）、old_2Dox0→old_reprogrammed（732）。
   - `2Dox5` 标签在两批 LMO 去多路分解后均为 0 个 Singlet（hash 拆分仅
     secondID 可见），映射外自动丢弃——作者 processed 对象本身即如此。
2. 细胞类型列 = 作者 `Celltype`（两批同列名）。
3. 主谱系得分映射（机械 token 对应，非再注释）：Microglia→score_microglia、
   Oligodendrocyte→score_oligodendrocyte、Astrocyte_qNSC→score_astrocyte、
   Endothelial/Mural/Ependymal/OPC/Neuroblast/aNSC_NPC 同名对应；
   Macrophage 与数字聚类（27/28/29/30）无对应主谱系键 → 仅 prog_gain 计
   identity_cost（同 17 脚本 prim 缺失分支）。
4. PROGENITOR_CTS 豁免 = 作者标签精确匹配（aNSC_NPC 命中；Astrocyte_qNSC
   不豁免——标签主体为 astrocyte，qNSC 含量正是 prog_gain 所测）。
5. identity_cost 与置换检验不依赖 young（17 脚本公式中 SD 参照为
   old_control），故 cohort1 可计算；shift 归一化与安全窗严格按冻结定义
   仅在 yc≥20 时输出。

## 结果记录（2026-12-03）

**方法披露（必须先读）**：置换检验初版实现把单侧方向写反（统计了 oldward
侧），首次运行结果出来后、写入结论前修正为预注册预测 P1 的年轻复位方向。
修正仅影响 perm_p 一列的符号取向，不影响 MWU、中位数、shift、identity_cost
的任何数值。本节结论同时报告双侧 MWU p（无方向假设、未受影响）作为主确认
统计量，置换 p 仅作方向性参考——两种口径结论一致。

### cohort1（n=1,194；无 young 对照 → shift/安全窗不可计算）

| 类型 | n_old/n_rp | MWU p | med oc→rp | perm p(youngward) | identity_cost |
|---|---|---|---|---|---|
| Microglia | 220/263 | 0.069 | -0.075→-0.081 | 0.082 | -0.047 |
| Oligodendrocyte | 154/169 | 0.123 | 0.002→-0.004 | 0.098 | 0.141 |
| Astrocyte_qNSC | 72/69 | 0.251 | 0.256→0.275 | 0.910 | 0.352 |
| Endothelial | 38/53 | 0.512 | 0.022→0.024 | 0.623 | 0.185 |
| Neuroblast | 27/42 | 0.830 | 0.137→0.124 | 0.251 | 0.653 |

### cohort2（n=3,829；young_untr 1871 / old_untr 1254 / old_2Dox0 732）

| 类型 | n_old/n_rp | MWU p | med oc→rp | perm p(youngward) | identity_cost | shift* |
|---|---|---|---|---|---|---|
| Microglia | 411/235 | 0.194 | -0.077→-0.084 | 0.059 | 0.086 | -0.42 |
| Mural | 24/20 | 0.273 | 0.064→0.044 | 0.084 | 0.147 | -2.69 |
| Neuroblast | 77/77 | 0.147 | 0.157→0.145 | 0.100 | -0.016 | 0.75 |
| Astrocyte_qNSC | 157/89 | 0.301 | 0.281→0.287 | 0.675 | 0.040 | 2.32 |
| Endothelial | 89/47 | 0.217 | 0.037→0.044 | 0.831 | -0.020 | -1.31 |
| aNSC_NPC | 75/43 | 0.797 | 0.041→0.041 | 0.550 | -0.369 | 0.08 |
| Oligodendrocyte | 338/196 | 0.892 | -0.018→-0.016 | 0.796 | -0.059 | 3.70 |
| 数字聚类 27-30 | 各<20 | — | — | — | — | 未入检验 |

*shift 不可解释：cohort2 的 young 细胞全部来自单一测序 lane（2020 年，
I/J 两个样本恰为 1871 细胞），old 来自 2018 年 lane1/2——age 与批次完全
混淆；且 8 类型 young-vs-old 中位差仅 0.002-0.037，签名动态范围近零，
分母趋零使 shift 数值爆炸（如 Astrocyte_qNSC 2.32、Oligodendrocyte 3.70
实为噪声放大）。安全窗判读以同批次 rp-vs-oc 对比为准。

### 预测判定（盲判口径）

- **P1（多数类型 A 轴年轻复位，髓系最强）：未复制（falsified）**。
  0/5（cohort1）与 0/8（cohort2）类型达 A_reset_ok（MWU 双侧 p<0.05 且
  方向为正）。方向上，microglia 在两批均呈名义年轻位移且是最接近显著的
  类型（perm p 0.082 / 0.059；MWU 双侧 0.069 / 0.194）——"髓系最强"的
  方向次序与靶向队列一致，但效应量极小（中位差 ≤0.007）且不显著。
- **P2（≥7/11 类型入安全窗）：无法判定为达成**。identity_cost 腿一致
  （cohort2 全部 8 类型 < 0.5 SD），但 A 重置腿 0/8 达标 → 0 类型入窗。
- **P3（neuron 复制反向例外）：不可检验**。作者注释无 neuron 类型
  （数字聚类 27-30 每条件 <20 细胞，未入检验）；如实记录。
- **P4（qNSC/增殖群复位过冲 + 身份扰动）：不支持**。Astrocyte_qNSC 与
  aNSC_NPC 无显著位移；cohort2 aNSC_NPC own_loss = -0.369（rp 自身身份
  得分反而高于 oc，无去分化）。

### 解释与边界（诚实口径）

1. 同批次内 rp-vs-oc 对比（cohort1 全批单 lane 池化，hashing 拆分，无
   批次混淆）是最干净的检验——5 类型全部 ns，中位差 ≤0.019。
2. cohort2 的 young/old 与测序 lane 完全混淆，shift 与安全窗判读不可信；
   可解释的同 lane 对比同样全 ns。
3. 结论：冻结框架的 A 复位效应**未能在 whole-body 队列盲测中复制**。
   与主文靶向队列（SVZ 内 targeted 递送 + 长程诱导）相比，whole-body
   诱导在 SVZ 的实际重编程暴露可能不足——框架对"无效干预不签名"的
   判别行为与主文一致（它不为所有 OSKM 背书），但这是对主文复位效应
   外推性的一次诚实失败复制，论文必须如实报告。

## 事后稳健性扫描（2026-12-03，post-hoc，非预注册内容）

49 脚本对 QC（mt≤10/20%、基因数 ≥100/≤8000）与签名宽度（top100/300/500）
做变体扫描（base 变体与冻结结果逐字一致，rng 种子 0）：
`results/blindtest_robustness.csv`。诚实结论：

1. **QC 稳健**：四个 QC 变体下整体结论与冻结版逐字相同——0 类型显著、
   0 安全窗、中位差 ≤0.020。
2. **签名宽度依赖的髓系弱信号（事后发现，必须如实报告）**：top300/
   top500 下 microglia 在两批均达 MWU 名义显著（c1 p=0.012–0.124，
   c2 p=0.011–0.028；top500 置换 p=0.032/0.037），cohort1 另有 1-2 类型
   名义显著。解读：预注册 top200 宽度下这些效应未达阈值；更宽签名纳入
   更多弱漂移基因后髓系弱复位可见——**方向上与 P1"髓系最强"一致**，
   效应量仍极小（中位差 ≤0.025），且 cohort2 的安全窗判读仍受 age-lane
   混淆限制。预注册口径的阴性结论不变；此节为事后探索，论文中明确
   标注 post-hoc。
