# 签名谱系表（M7 审稿要求 2）：终结"interferon/MHC-II axis / A 签名"一词多用

**审稿意见 M7 要求 (2)**：interferon/MHC-II axis 一词在单细胞 A 签名、bulk core、
IMR90 传代程序三个不同对象间混用；本表盘点论文全部签名对象的构造数据、
选择规则、用途与两两重叠，配套文件：

- 长表（两两 120 对）：`results/m7_signature_lineage.csv`
  （signature_a, signature_b, overlap_n, jaccard, 方向匹配重叠, 跨物种标注, 共享基因, 备注）
- 主表（每签名一行）：`results/m7_signature_lineage_main.csv`
- 匹配约定：全部大写基因符号（仓库既有约定：鼠符号大写 = 人 1:1 直配同源，
  见 `results/signature_release/README.md`）；跨物种对已在 cross_species 列注明。

## 一、一词多用的三个"签名"对象辨析（审稿核心关切）

| 对象 | 构造 | 规模 | 语义 | 数据/文件 |
|---|---|---|---|---|
| **A-500 单细胞签名** | TMS kidney 单细胞，M/ct/src 残差化后 age Spearman，top500 up/dn | 1,000 基因（up 500 + dn 500） | 单细胞 A 轴读出（A 轴构建、held-out 验证、retrain 稳定性、盲测探索性重打分；SVZ 主分析用脑衰老签名 top200，非本对象） | `a_axis_signature_v3.csv` |
| **pan-organ bulk core** | MACA bulk 17 器官 top300 → K=3 无反向规则 | 590 基因（up 363 / dn 227） | 组成敏感的 bulk 跨物种探针（GTEx P18 / 猕猴 P21 / CR 等预注册终点） | `panorgan_core_shell.csv` |
| **IMR90 传代程序** | GSE201710 IMR90 GFP 时程 D20–125，passage Spearman top200 | 400 基因（up 200 + dn 200） | 人复制性衰老读出（Perturb-seq R_rej、LINCS） | `imr90_aging_signature.csv` |

三者是完全不同的对象，重叠极低（数字均见长表）：

- A-500 ∩ bulk core = **104** 基因（不同组织、不同模态、不同构造）；
- A-500 ∩ IMR90 = **13**（mouse×human 跨物种大写匹配）；
- bulk core ∩ IMR90 = **20**（同上）。
- 附加辨析：A-500 与脑衰老签名也是**两个不同对象**（kidney vs brain 单细胞），
  重叠 33；脑签名 ∩ IMR90 = 8。
- bulk core vs 去组成单细胞 core（ScCore，exploratory）：总重叠 1
  （up 侧方向匹配 0/16、dn 侧 1/11）——即审稿人指出的
  "几乎无重叠"（sc core up 15/16 为 17000xx-Rik 检出伪影，已在论文披露）。

**结论**：GTEx P18 / 猕猴 P21 批次敏感性与保守性主张使用的是 bulk core
（组成敏感），SVZ 主分析使用的是脑衰老签名（TMS brain，top200；见 Brain200 行），
IMR90 使用的是传代程序——三个对象互不替代，后续行文与图注须按本表命名。

## 二、轴基因集的多个冻结版本（一词多用的另一来源）

| 轴 | 鼠 SVZ 通路版（marepro.py） | Perturb-seq 版（42/70 脚本 = 论文 Methods 口径） | IMR90 干预版（20/59b 脚本 = Fig 6b） |
|---|---|---|---|
| 干扰素轴 | 9 基因（Ifit1, Ifit3, Isg15, Irf7, Stat1, Mx1, Oas1a, Cxcl10, Ifnb1） | 12 基因（ISG15, IFIT1–3, MX1, MX2, OAS1, OASL, IFI6, IFI44, RSAD2, XAF1） | 12 基因（ISG15, IFIT1–3, MX1, OAS1, OAS2, CXCL10, IFI27, RSAD2, IFI6, IFITM1） |
| MHC-II 轴 | —（SVZ 侧由候选靶点轴承载） | 13 基因（HLA-DRA/DRB1/DRB5/DPA1/DPB1/DQA1/DQA2/DQB1, B2M, TAP1/2, CD74, CIITA） | 15 基因（上列去 DQA2、加 HLA-A/B/C） |
| target 轴 | 10 基因（candidate_targets_v1 passes，鼠） | 6 基因（人 1:1 同源） | 同左 |

- 人 Perturb-seq 版 vs IMR90 干预版重叠：IFN **8/12**、
  MHC **12/13**——同概念不同实现，行文引用须注明版本
  （建议统一到 Perturb-seq 版 12/13/6 口径，IMR90 干预处标注变体）。
- 脑 SVZ 的"IFN 漂移"读出是**鼠 9 基因通路集**（sig_inflammation_ifn），
  与人 12 基因轴、IMR90 干预版均不同对象（三者两两重叠见长表）。
- MHC-II 轴 ∩ target 轴 = 1（TAP1 共享，论文已注明）。
- 血浆蛋白验证（26 脚本）使用的 IFN/MHC 模块为两者的超集（SomaScan
  可测蛋白另成模块），不属于 12/13 口径。

## 三、MACA bulk 签名家族（数据同源、选择规则不同的三个对象）

| 对象 | 范围 | 规模 | 用途 |
|---|---|---|---|
| MacaOrgan300 | 17 器官 × top300 up/dn | 10,200 行 | core/shell 原料 |
| MacaTissue4 | liver/skin/spleen/bone_marrow × top200 | 1,600 行 | GSE201710/EZH2/CR/甲基化配对读出 |
| MacaBrain200 | Brain × top200 | 400 行 | 人微胶 PFC（fig 6a）/GSE291605 人全脑 |

- bulk core ⊂ MacaOrgan300（定义性嵌套，重叠 590）；shell 与 core
  为同一 K=3 分解的互补层（core ≥3 器官 / shell 恰 1 器官且方向显著）。
- **如实标注**：论文 Methods 写"16 organs"，冻结文件 `panorgan_bulk_signatures.csv`
  实为 **17 器官**（Bone, Brain, Brown_Fat, Gonadal_Fat, Heart, Kidney,
  Limb_Muscle, Liver, Lung, Marrow, Mesenteric_Fat, Pancreas, Skin,
  Small_Intestine, Spleen, Subcutaneous_Fat, White_Blood_Cells），
  正文口径与冻结文件需择一统一（谱系表以冻结文件为准）。

## 四、跨物种与轴-签名关系的关键重叠（如实呈现）

- bulk core（mouse）∩ MHC13（human）= 4、∩ IFN12（human）= 3：
  鼠 H2-*/Rik 等符号无法与人 HLA-* 大写直配，跨物种轴重叠仅限 TAP1/B2M 等
  同名基因——"bulk core 上调集 MHC-II 主导"是**鼠内**富集结论
  （panorgan_pathway_enrichment.csv：8/14, p=1.7e-7），跨物种主张依据的是
  GTEx/猕猴转移 rho，不是符号直配，两者不可混写。
- **IMR90 passage 签名与两版 IFN 轴零重叠**（∩IFN12 = 0，
  ∩IFN12v2 = 0）：IMR90 的 IFN 轴漂移（rho=0.98）读出的是
  12 基因**平均表达**的漂移，评分对象是轴集合，不是 IMR90 top200 签名
  本身——两个对象都真实存在、互不替代，行文须区分"IMR90 签名"
  （Perturb-seq R_rej / LINCS 用）与"IMR90 轴得分"（Fig 6b 漂移/逆转用）。
- 脑衰老签名 ∩ IFN12（human）= 0、∩ MouseIFN9（鼠 SVZ 版）
  = 0：脑内"IFN 漂移重置"的读出基因集是 MouseIFN9（05 脚本
  sig_inflammation_ifn），不是脑签名本身——Abstract 中 "notably
  interferon/MHC-II drift" 指的是轴得分重置，行文须写明读出对象。
- 鼠内对照：bulk core ∩ MouseTarget10 = 4（target 轴鼠侧）；
  Target6 为其 1:1 人同源子集（6/10 直配）。

## 五、缺失与不确定性（如实标注）

1. MACA 器官覆盖：17 器官列表完整存在（无缺失）；但论文正文写 16，
   需统一口径（见上）。
2. IFN/MHC/target 轴无独立 CSV 文件，冻结于脚本硬编码
   （42/70 = 人 12/13/6；20/59b = 人 IMR90 变体；marepro = 鼠 SVZ 9 基因），
   本表已逐字登记成员；建议后续把轴列表落成 results CSV 以消除
   "脚本即定义"。
3. A-500 文件存全量 4,022 基因 rho_resid_age，"500" 是打分口径而非文件
   内容；不同下游用了 top500（23/53）与 top200（54）两档。**重叠数对截断
   档敏感**：A-500∩bulk core 在 top500 口径为 104，top200 口径降为 16。
   本表按 top500 主口径登记；引用重叠数字时必须注明档位。
4. ScCore 为 exploratory（论文已披露 Rik 伪影），重叠数字仅供辨析，
   不参与任何主检验。

## 六、审稿回应要点（对应 M7-2）

1. Supplementary 收录 `m7_signature_lineage.csv`（120 对两两重叠）+
   `m7_signature_lineage_main.csv`（对象主表）即可满足"构造数据、选择规则、
   用途、两两重叠"四要素。
2. 正文与图注统一命名建议：`A-500 signature`（单细胞读出）、
   `pan-organ bulk core`（bulk 组成敏感探针）、`IMR90 passage signature`
   （人复制性衰老读出）、`interferon axis (12-gene, Perturb-seq panel)` /
   `MHC-II axis (13-gene, Perturb-seq panel)`（并注明 IMR90 干预变体）。
3. 摘要/Discussion 中"conserved"限定为 bulk core 的转移 rho 主张，
   不再以同一词指代三个对象。
