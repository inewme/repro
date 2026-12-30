# 预注册：task37——GSE188819 年轻底物预测验证（年轻胰腺 OSKM doxy 7d）

冻结时间：2026-12-05（kernel 推送之前冻结；此前仅查看 GEO 系列元数据
（SOFT 文件：样本标题/特征/补充文件清单），未下载、未查看任何表达数据）。

## 数据

GSE188819（PMID 35420133，"Deciphering in vivo reprogramming using single
cell RNA sequencing in the pancreas"）。C57BL/6，2 月龄（年轻）胰腺 scRNA，
doxycycline 7d 短程诱导：

- i4F-B（OSKM 诱导）+ doxy：n = 3（GSM5690484-86）
- WT + doxy：n = 2（GSM5690480-81）
- WT + cerulein（损伤-再生对照）：n = 2（GSM5690482-83）

补充文件：分条件的 counts.txt.gz + metadata.txt.gz（GEO 元数据层面确认；
counts 矩阵方向/条码对齐/基因命名等 schema 细节在 kernel 内机械适配并打印）。

## 预测来源（预注册的假设）

- task35①（GSE106340）：年轻 MEF 全重编程 M 轴逃逸动而 A 轴平
  （|Δ|≤0.05）；A 轴衰老需要漂移底物。
- 推论（年轻底物预测）：**年轻**个体的 OSKM 短程诱导不应重置 A 轴——
  A_sig(OSKM young) ≈ A_sig(WT young)，无向"更年轻"的显著移动。

## 冻结分析口径

1. **签名**：
   - primary = panorgan bulk core（`results/panorgan_core_shell.csv`
     status=="core"，K=3 口径，up 363 / dn 227），
     A_sig_core = score(core_up) − score(core_dn)；
   - secondary = 脑签名 up top500 / dn top500
     （`results/brain_aging_signature.csv`），A_sig_brain。
   - 空间：log1p CPM；打分 = scanpy score_genes 口径（panel 内基因
     z 均值），重叠数如实打印。
2. **主检验**：OSKM vs WT 逐细胞 A_sig_core，MWU 双侧 + 中位数差
   |Δ|。判据（预注册）：|Δ|≤0.05 且 p≥0.05 → 预测支持；
   0.05<|Δ|≤0.15 → 部分支持；|Δ|>0.15（任一方向）→ 预测证伪。
   A_sig_brain 同口径报告为次级，不参与判据。
3. **次级（冻结）**：OSKM 中 Pou5f1/Oct4>0 的细胞（转基因表达标记的
   重编程子群）vs WT 同口径比较——缓解 OSKM 动物内未重编程细胞稀释。
   counts 中若无 Pou5f1/Oct4 字样基因（含可能的后缀标记）→
   该检验标 not-testable。
4. **参考（非预注册判断，如实报告）**：cerulein 组 A_sig_core/brain
   均值——损伤-再生对照，用于说明炎症再生不等同于 A 轴重置。
5. **小鼠层面**：逐鼠 A_sig 中位数均值（n=3 v 2）只报告不检验
   （功效不足，诚实披露）。
6. **身份**：
   - 组成：metadata 中聚类标签列（列名含 cluster/res. 的首个类别列，
     若无则组成检验标 not-testable）各条件比例；
   - 成熟/去分化 marker 打分（条件级均值）：acinar
     （Amy2a/Ptf1a/Prss1/Cela1/Rbpjl）、ductal（Krt19/Sox9/Krt8/Hnf1b）、
     endocrine（Ins1/Ins2/Gcg/Chga/Chgb）、增殖（Mki67/Pcna）。
     判读：若 OSKM 出现 acinar marker 系统性下降 + Sox9/Krt19 上升
     = 去分化/身份代价信号，如实报告。
7. **已知局限（冻结即披露）**：n=3 v 2 小样本；OSKM 全细胞比较含
   大量未重编程细胞（次级 3 缓解）；metadata 聚类标签为作者聚类
   （非独立验证）。

## 结果记录（2026-12-05，kernel v1 机械失败 + v2 修复）

- v1（task37-young-pancreas）：counts 实际为 cells×genes（条码在行
  索引），v1 假定条码在列 → 条码匹配失败，主检验输出 NaN，
  "FALSIFIED" 打印无效（NaN 触发，非生物学结果）。
- schema 确认（机械性）：WT 10,653 / OSKM 25,643 / CER 22,177 细胞；
  metadata 列 = Cell_ID/nCount/nFeature/Sample/percent.mt/ribo/
  SCT/annotated_clusters；Sample = 7 个动物 ID（鼠层面可行）；
  annotated_clusters = 聚类标签（组成可行）。无 Pou5f1/Oct4 列名
  待 v2 在基因层面确认。
- v2（task37-young-pancreas-v2）：仅修条码方向匹配（机械性），
  冻结口径不变。

- v2（task37-young-pancreas-v2）：WT/CER 两条件正常（A_core 重叠
  351/363 与 225/227；CER 中位 0.122 vs WT −0.009，损伤-再生对照
  A 升高，方向符合"炎症再生≠年轻化"预期），但 i4F metadata 的
  Cell_ID 与 counts 条码格式不一致 → OSKM 0 细胞，主检验 NaN。
  counts 中无 Pou5f1/Oct4/Oct3 字样基因 → 次级 Pou5f1+ 子群按
  预注册标 not-testable。
- v3（task37-young-pancreas-v3）：条码匹配改多策略鲁棒版
  （exact / strip 后缀 / 前 16 字符 / 大写），诊断打印，冻结口径
  不变（机械性）。

- v3（task37-young-pancreas-v3）：诊断到位——counts 条码含样本前缀
  （`X_i4F_37_` + 16-mer），i4F metadata Cell_ID 前缀不一致
  （exact 仅 0.297）；WT/CER 恰好前后缀一致（exact 1.000）。
- v4（task37-young-pancreas-v4）：条码双侧归一化取末 16 位核心
  （机械性），冻结口径不变。
- v4（task37-young-pancreas-v4）：**仍是机械失败**——匹配策略选择器
  打印 chosen=last16 frac=1.000，但归一化只应用到 metadata 索引，
  counts 索引未同步（i4F 条码仍带 `X_i4F_37_` 前缀）→ OSKM 0 细胞、
  主检验 NaN；打印 "FALSIFIED" 由 NaN 触发，非生物学结果，无效。
  WT（exact 1.000，10,653 细胞）/ CER（exact 1.000，22,177 细胞）
  正常：A_core CER 中位 0.122 vs WT −0.009（损伤-再生对照 A 升高，
  与 v2 一致）；A_brain CER −0.008 vs WT +0.014。组成：CER 出现
  Acinar 归零、Activated_Pancreatic_Stellate 0.258（WT 0）
  ——导管/腺泡结构破坏，定性符合 cerulein 损伤；marker 打分
  （acinar/ductal/endocrine/proliferation）两组均值 |Δ|≈0（z 域
  内参照漂移，非组间检验）。Pou5f1/Oct4 panel 依旧无 → 次级
  not-testable 维持。
- v5（task37-young-pancreas-v5）：修唯一机械点——counts 索引随
  metadata 同步取末 16 位核心（chosen=last16 时双侧一致），
  冻结口径不变。已推送。

### v5 结果（2026-12-06，主检验出数）

- 匹配：WT exact 1.000（10,653 细胞）；OSKM exact 0.297 → last16
  1.000（25,765 细胞）；CER exact 1.000（22,177 细胞）。签名重叠
  A_core 358/363 与 225/227、A_brain 386/500 与 455/500。
- **主检验 A_core：OSKM 中位 0.0827 vs WT −0.0093，Δ=+0.0920，
  MWU 双侧 p=5.75e-76** → 冻结判据 0.05<|Δ|≤0.15 → **部分支持
  （PARTIAL）**。方向为**老向移动**（无任何年轻化移动）。
- 次级 A_brain：Δ=−0.0015，p=0.341（平，与 WT 无差）。
- 鼠级中位数（n=3 v 2，只报告不检验）：OSKM I4F_37 0.0076 /
  I4F_38 0.0950 / I4F_39 0.0985；WT WT_36 0.0230 / WT_88 −0.0328；
  参照 CER CER_89 0.1218 / CER_90 0.0786（pooled 0.1218）。
  I4F_37 与 WT 小鼠重叠、I4F_38/39 高于两只 WT——非均一反应。
- 梯度判读（冻结参照项，如实）：WT（−0.009）< OSKM（0.083）<
  CER（0.122）——panorgan core 签名（task35③ 口径下为组成敏感的
  泛器官免疫-炎症轴）随扰动严重度上行：doxy+转基因应激（OSKM）
  与损伤-再生（CER）同向，**炎症再生 ≠ A 轴年轻化**，且年轻底物
  的 OSKM 短程诱导同样不产生年轻化。
- 双签名分离（如实）：A_brain（sc 口径）OSKM 与 WT 平（−0.0015），
  A_core（bulk 组成敏感轴）上移——bulk 组成敏感轴动、sc 固有轴
  不动，与 task35③ "组成敏感轴 vs 去组成共识"区分一致。
- 次级 Pou5f1+ 子群：counts 面板无 Pou5f1/Oct4/Oct3 字样基因 →
  按预注册标 **not-testable**。
- 组成：聚类标签为分条件作者聚类（标签集不同不可直接横比，
  如实）；OSKM 条件出现 Acinar_1/2、Activated_PSC_1/2 等子标签，
  WT 以 Acinar/Ductal/静息星状为主——与"部分去分化/应激"定性
  相容但不做跨条件比例检验（post-hoc 不重释）。
- 执行记录（透明）：kernel 内存结果自洽（pooled 与鼠级中位数
  复核一致）；本地下载 task37_cell_level.csv 于 3.4MB 处传输截断
  （WT 段完整、OSKM 段部分、CER 段缺失），截断文件已删除，
  不作为结果依据；冻结判定以 kernel 日志为准。

**冻结判定：PARTIAL（部分支持）**——预测核心（"年轻底物 OSKM
短程诱导不应重置 A 轴/无年轻化移动"）方向上成立（移动是老向的，
无任何向年轻重置），但 Δ=+0.092 超出 |Δ|≤0.05 支持带宽 → 部分
支持。与 task35①（年轻 MEF in vitro 全重编程 A 轴 |Δ|≤0.05 平）
并列如实呈现：in vivo doxy 诱导组织应激与 in vitro 培养基扰动
的底物/方式差异为候选解释（framing，非预注册结论）。

## 诚实约定

正反均入 paper_core_numbers.md；kernel 全部输出（schema、逐表）存
results/ 留档；本预注册与结果同 commit。schema 适配仅限机械性
（矩阵方向、条码对齐、基因大小写），任何非机械性偏差在结果区显式
标注 post-hoc。
