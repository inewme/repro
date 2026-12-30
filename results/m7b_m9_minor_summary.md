# Minor 第 7 条（m7b）与第 9 条（m9）敏感性分析总结

**审稿原文**
- m7："另请核实 Methods 中引用的 Entrez→symbol 映射（BioMart jun2026 archive）
  对签名基因的映射率并给出未匹配清单。"
- m9："LINCS 分析中 44/400 签名基因落于 landmark 基因（约 4.4%），
  '药理空间收敛于 p38α/JAK' 基于该小子集，请做 landmark 子集抽样敏感性。"

**产物**
- 冻结脚本：`scripts/74_m7b_ortholog_mapping_rates.py`、
  `scripts/75_m9_landmark_sampling_sensitivity.py`（注释中文，seed 冻结）
- 结果：`results/m7b_ortholog_mapping_rates.csv`（64 行）+
  `results/m7b_unmatched_genes.csv`（8,997 行未匹配全名单）、
  `results/m9_sampling_sensitivity.csv`（1,145 行逐次重抽）+
  `results/m9_landmark_anchor_summary.csv`（锚点汇总）
- 本文件不改正文，仅作为审稿回应的补充材料底稿。

---

## 一、m7b：映射率清单

### 1. 映射表来源（全部本地冻结文件）

| 表 | 文件 | 内容 | 冻结用法 |
|---|---|---|---|
| A | `data/raw/GSE155740/biomart_mouse_entrez_to_symbol.tsv` | BioMart **jun2026 归档**，鼠 Entrez→symbol（28,583 行） | scripts/53 GSE155740 胰腺 OSKM（A-500 top500） |
| B | `data/raw/human/biomart_human_mouse_orthologs.tsv` | BioMart **jun2026 归档**，one2one 鼠→人（17,063 鼠基因） | scripts/54 kidney/retina 人验证（A-500 top200）、预注册 GSE328206 肝 |
| C | `data/raw/GSE70138_gene_info.txt.gz` | LINCS L1000 gene_info，pr_gene_id=Entrez，交 978 landmark 矩阵行 | scripts/40 LINCS（IMR90 签名） |
| 直配 | 无本地映射表文件 | kernel 运行时"鼠 symbol 大写直配"目标数据行 | GTEx P18 / 猕猴 P21 / MPTR（诚实降级：转录冻结日志数值） |

### 2. 主数字（签名 × 映射表，`all` 方向行；逐方向见 CSV）

| 签名 | n | 表 A Entrez | 表 B one2one | 冻结 kernel 直配（运行时） |
|---|---|---|---|---|
| **A-500 top500**（53 冻结用法） | 1,000 | **960（96.0%）** | 840（84.0%） | — |
| **A-500 top200**（54 冻结用法） | 400 | 388（97.0%） | **338（84.5%）** | — |
| **pan-organ bulk core** | 590 | 541（91.7%） | 471（79.8%；up 271/363=74.7%，dn 200/227=88.1%） | GTEx P18：up 291/363（80.2%）、dn 208/227（91.6%）；猕猴 P21：up 272/363（75%）、dn 198/227（87%）；MPTR：up 282/363、dn 201/227 |
| 脑签名 Brain200 | 400 | — | 327（81.8%；up 177/200=88.5%，dn 150/200=75.0%） | —（48/27 等为直配） |
| MACA 脑签名 | 400 | — | 305（76.3%） | — |
| MACA 泛器官 300 并集 | 6,603 | — | 5,099（77.2%） | — |
| MACA 4 组织 | 737 | — | 556（75.4%） | — |
| MouseIFN9（鼠 SVZ IFN 读出） | 9 | 8（88.9%） | **5（55.6%）**，缺 Ifit1/Ifit3/Mx1/Oas1a | 鼠内读出，无需映射 |
| MouseTarget10 | 10 | 10（100%） | **6（60%）**，缺 H2-Aa/H2-Ab1/H2-Eb1/Ms4a6c | 硬编码 HUMAN_TARGET_HOMOLOG 与 one2one **6/6 完全一致**（复核通过） |
| **IMR90_200 → LINCS landmark**（表 C） | 400 | — | — | **44/400 = 11.0%（24 up / 20 dn）**，与论文 Methods 逐字一致；占 landmark 空间 44/978=4.5% |

人源轴 IFN12/MHC13/Target6 在人类数据集内直接打分，不涉及跨物种映射
（登记行见 CSV，映射率留空）。

### 3. 未匹配基因清单

全名单在 `results/m7b_unmatched_genes.csv`（签名 × 方向 × 映射表逐基因）。
特征：A-500 top500 对表 A 未匹配 80 个，几乎全部为 Rik/Gm/Hist1h4h 等
低注释基因；CoreBulk up 侧对表 B 未匹配 92/363，主要为 Rik 与鼠特异旁系
（Abca8a、Akr1b8、Apol10b 等）；IMR90 签名含 20 个 Ensembl ID 行
（设计上无法按 symbol 映射，计入未匹配）。

### 4. 映射率低是否影响结论方向（如实评估）

1. **A-500 → 表 A（GSE155740 胰腺终点，96.0%）**：未匹配 80 个多为
   Rik/Gm，映射率健康，不影响"old_reprogrammed 向 young 复位"的
   预注册结论方向。
2. **A-500 top200 → 表 B（kidney/retina 人验证，84.5%）**：方向平衡检验——
   未映射基因的 rho 均值 up 0.172 / dn −0.247，与已映射基因
   （up 0.179 / dn −0.253）几乎一致，即映射缺失**不偏斜 A_score 方向**；
   且 54 脚本本身在打分前剔除未映射基因（gene_pool=命中 ortholog），
   属已冻结口径而非隐藏损失。
3. **CoreBulk → 表 B（79.8%）vs 冻结 kernel 直配（GTEx 80.2%/91.6%、
   猕猴 75%/87%）**：bulk core 的跨物种主张依据的是转移 rho 判据
   （GTEx P18 SUPPORTED、猕猴 P21 PARTIAL），未匹配基因集中在 Rik 与
   鼠特异旁系，GTEx 侧 dn 方向命中率 91.6% 健康；直配命中本身就随
   kernel 日志披露。**需注意**：直配命中率高于 one2one 表（符号同名含
   many-to-many 同源），两口径数字都在，行文引用时注明口径。
4. **MouseIFN9 → one2one 55.6%**：缺的 4 基因（Ifit1/Ifit3/Mx1/Oas1a）
   均为鼠特异干扰素基因；该 9 基因集只用于**鼠内** SVZ 读出，人侧
   IFN12 为硬编码人基因，跨物种主张不经此映射，无结论影响。
5. **MouseTarget10 → one2one 60%**：6 个可映射者与冻结硬编码 Target6
   逐字一致，独立复核通过；H2-*/Ms4a6c 本就设计上排除（MHC many-to-many）。

---

## 二、m9：LINCS landmark 子集（44/400）抽样敏感性

### 1. baseline 复算（镜像 scripts/40，逐位核对）

- landmark 命中 up 24/200 + dn 20/200 = **44/400**（占 landmark 44/978=4.5%；
  审稿人称"约 4.4%"即 44/978 口径）。
- 复算与冻结 `lincs_aaxis_reversal_top.csv` **完全一致**（锚点 rank 逐位相同，
  max|Δconn| = 0.00e+00）：SB-203580 #1、doramapimod #5、TAK-715 #8、
  SB-239063 #12（**4/4 in top12**，超几何 p = 2.19e-6 ≈ 论文 2.2e-6）、
  ruxolitinib #4、rapalogs 负对照 #209/#218、273 化合物。

### 2. 四类敏感性（plate 内 vehicle z 不变，仅动签名基因集合）

| 分析 | 设置 | P(4/4 in top12) | P(≥3/4) | 超几何 p 中位 | P(p≤0.05) | 化合物排名 Spearman 中位 |
|---|---|---|---|---|---|---|
| subsample80 | 无放回保留 80%（19 up/16 dn），B=300 | **0.607** | **0.947** | **2.19e-6**（=观测） | **0.987** | 0.989 |
| bootstrap | 有放回重抽（有效基因缩至 ~28/44：up 15.5/dn 12.9），B=500 | 0.364 | 0.684 | 2.56e-4 | 0.888 | 0.966 |
| jackknife | 44 基因逐一留一（44 次） | 锚点 rank 漂移 1–16（SB-203580 1–3，ruxolitinib 2–9）；rapalogs 稳定 205–228 | — | — | — | — |
| 随机零假设 | 从 978 landmark 随机抽 24+20，B=300 | top12 中 p38α 均值 **0.06**/4（最大 2/300 次） | P(≥2/4)=0.67% | **P(null p ≤ 2.19e-6) = 0/300** | — | — |

锚点排名区间（`m9_landmark_anchor_summary.csv`）：SB-203580 中位 3
（80% 子抽样 2.5–97.5 分位 1–11；bootstrap 1–21.5）；TAK-715 中位 4
（1–13.5）；doramapimod 中位 5（1–19）；SB-239063 中位 9（2–23）；
ruxolitinib 中位 6（1–21）；rapalogs 中位 211/217（aging 方向稳定）。

### 3. 结论（对应审稿关切）

1. **收敛不是这 44 个基因的抽取伪影**：随机 44 基因集 300 次无一达到
   观测富集水平（0/300），top12 中 p38α 期望计数 0.06 vs 观测 4/4；
   80% 子抽样下超几何 p 中位与观测相同（2.19e-6），98.7% 重复保持
   家族级显著（p≤0.05），化合物全局排名几乎不动（Spearman 0.989）。
2. **但"4/4 in top12、p=2.2e-6"是点估计的最优情形**：无放回子抽样下
   4/4 全保留概率 60.7%（≥3/4 为 94.7%）；更严苛的有放回重抽
   （有效基因数缩至 ~28）下 p 中位弱化到 2.6e-4、88.8% 重复仍 p≤0.05。
   回应审稿时建议：主张保持**家族级**（"药理空间收敛于 p38α/JAK 家族
   抗炎激酶抑制剂"），"4/4 in top12" 附抽样区间报告而非作为精确点声明。
3. **如实标注**：论文 Fig7 的"8/13 MAPK/JAK family"家族构成未冻结在
   脚本中（仅 45/70 脚本图注引用），本分析聚焦预注册 p38α 4 化合物集合
   （scripts/45 冻结）+ ruxolitinib 锚点 + rapalogs 负对照；
   评估宇宙固定为 baseline 的 273 化合物集合（重抽不改变实例数，
   化合物分组不变）。

---

## 三、限制与缺失（如实）

1. m7 只做"签名基因 × 映射表"的覆盖率与未匹配清单，未重跑任何下游
   检验（方向影响依据未映射基因的 rho 分布与冻结判据结构推断）。
2. GTEx/猕猴/MPTR 的直配命中率为 kernel 冻结日志转录值
   （`results/kaggle_task44_frozen_v4.log`、`kaggle_task47_macaque_frozen.log`、
   `kaggle_task46_mptr_frozen_v2.log`），本地无对应映射表文件可复算；
   预注册 md 中"UP 293/363"为预注册预估，冻结 kernel 实测 291/363，
   以日志为准。
3. 表 B（one2one）与直配口径命中率不同属预期（直配含 many-to-many
   同名同源），两套数字并列披露，未做合并。
4. m9 的 bootstrap 有放回设计使有效基因数缩至 ~28/44，属压力测试下界；
   "入选哪些基因"的自然敏感性由 subsample80 与 jackknife 承担。
