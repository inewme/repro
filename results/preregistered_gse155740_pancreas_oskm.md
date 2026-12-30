# 预注册：任务①——老年胰腺瞬时 OSKM 激活的 A 轴复位 bulk 检验（GSE155740）

冻结时间：2026-12-04（在计算任何签名得分/结局统计之前冻结；此前仅探查
矩阵结构（表头/前两行）与 GEO series matrix 样本设计元数据）

## 目的

在第三个体内 OSKM 数据集（老年小鼠胰腺 bulk RNA-seq，Chondronasiou et al.
2022 Nat Aging，PMID 35235716）上检验冻结的 A 轴衰老签名（a_axis_signature_v3）
能否读出瞬时 OSKM 激活的年轻化位移。与 task22（GSE224438 全身 OSKM 单细胞
盲测，诚实阴性）和 task④（GSE201710 p16-OSK bulk，诚实阴性）构成
"重编程强度 × 模态"梯度上的第三点：OSKM 四因子（含 M）× 胰腺 bulk。

## 数据

- GSE155740 Estimated RPKM matrix（casper 聚合，行 = Entrez ID，13 样本）：
  - young_untreated（13 周）n=4：JCX1155, JCX1163, JCX1158, JCX1164
  - old_untreated（55 周）n=5：JCX1000, JCX1001, JCX1002, JCX1051, JCX1003
  - old_OSKM.treated（55+1+2=58 周）n=4：JCX1025, JCX1027, JXC384, JCX1011
- 条件标签机械映射自 Sample_title 文本（"OSKM treated"→old_reprogrammed；
  "untreated...13 weeks"→young_control；"untreated...55 weeks"→old_control），
  样本列名（JCXxxx）与 Sample_title 前缀一一对应。
- 已知局限（冻结声明）：处理组年龄 58w vs 对照组 55w，差 3 周（~0.7%），
  年龄混淆可忽略；bulk 分辨率下细胞组成变化无法排除。

## 方法（冻结口径）

1. **基因映射**：BioMart jun2026 归档小鼠 Entrez→external_gene_name
   （biomart_mouse_entrez_to_symbol.tsv，28,583 对；一脚本多 Entrez 时取
   逐一映射，冲突 Entrez 取首个 symbol；矩阵内同 symbol 多 Entrez 行
   取均值——同 23 脚本 GSE167665 Part B 口径）。
2. **尺度判定（机械规则，运行时执行）**：打印矩阵 min/max；若 max>100
   判为线性 RPKM → log2(x+1)；否则视为已 log 尺度直接使用。判定结果
   如实写入输出。
3. **A 轴得分**：a_axis_signature_v3 top500 up/dn（23 脚本 bulk 口径
   N_TOP=500）；每基因跨全部 13 样本 z 标准化；
   A_score = mean(z_up 命中) − mean(z_dn 命中)。命中数写入输出。
4. **主终点**：old_reprogrammed vs old_control A_score 中位数差方向 +
   shift_to_young = (median_rp − median_oc) / (median_yc − median_oc)
   （17/48 脚本公式，正值 = 向年轻复位）。
5. **显著性**：MWU 双侧 p（rp vs oc）+ 置换检验（rp/oc 标签随机重排
   1000 次，种子 0，单侧经验 p，方向 = 年轻复位）。n=4 vs 5 的置换
   分布离散（C(9,4)=126 种拆分），最小可达 p ≈ 0.016，如实披露。
6. **阳性对照门（gating）**：young_control vs old_control 的 A_score 差
   须为老向（old>young）。若该门失败，主终点不可解释，只报告门失败
   本身（与 43 脚本 CR 验证的 gating 惯例一致）。
7. **不测项（诚实声明）**：bulk 分辨率下无法评估身份代价（identity cost）
   与 M 轴复位；本文不做去卷积 post-hoc 以外的身份推断。M 轴逃逸参照
   已由模块 4a（GSE106340 全重编程）承担。

## 主要预测（冻结）

- P1（门）：old_control 的 A_score 高于 young_control（跨组织签名在
  胰腺 bulk 可检出衰老）。
- P2：old_OSKM 的 A_score 向年轻位移（shift_to_young > 0），
  置换 p<0.05 判为阳性。
- P3：鉴于 task22/task④ 的诚实阴性先例与 bulk 灵敏度局限，方向性
  位移即使 p>0.05 也作为"方向一致但不足以判别"的中间结果如实报告；
  无论正反均进入论文。

## 事后（post-hoc）约定

预注册外分析（如自有 DE 胰腺衰老签名的循环性检验、去卷积身份推断）
显式标注 "post-hoc"，结果无论正反均如实写入论文与 paper_core_numbers.md。

## 结果（2026-12-04，脚本 53）

- 尺度判定：矩阵 min=-6.275 / max=11.109 → 已 log 尺度，直接使用
  （含负值，判为 log2 已归一化产物；机械规则按冻结执行）。
- 签名命中：up 483/500，dn 477/500（Entrez→symbol 后 22,343 基因）。
- 门（P1）：old_control − young_control 中位差 = +0.203（方向正确、通过），
  但 MWU p=0.286（n=4 vs 5，功效不足）——门的显著性未达，方向性通过，
  主终点幅度解读需谨慎（已在论文披露）。
- 主终点（P2）：**阳性**。shift_to_young = 2.001（超过 1，即 OSKM 组中位
  越过 young 组中位），MWU 双侧 p=0.0317，置换单侧 p=0.0210（1000 次，
  种子 0；置换分布离散最小 p≈0.016）。
- 样本异质性：OSKM 组 4 样本中 3 个低于 old 中位，1 个（JCX1027, +0.036）
  与 old 范围重叠——bulk 反应非均一。
- 诚实局限（进论文）：bulk 分辨率下细胞组成变化无法排除（OSKM 改变
  增殖/组成可贡献 A_score 位移）；shift>1 的幅度解读依赖一个不显著的
  年轻参照分离（门 p=0.286），幅度不稳定、方向为预注册主结论。
- 与梯度叙事的关系：OSK×bulk（GSE201710，阴性）< OSKM×全身 sc
  （GSE224438，阴性）< **OSKM×胰腺 bulk（本检验，阳性）**——第三点
  支持"A 轴复位需要 OSKM 级可塑性强度"，但 bulk 模态的组成混杂
  使该阳性不能定位到细胞类型水平（与 task22 的单细胞阴性张力如实
  并列呈现）。
