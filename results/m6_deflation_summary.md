# M6：Perturb-seq 盲测「去 IFN / MHC-II / target 轴重叠基因」敏感性分析

- 执行脚本：`scripts/70_m6_deflation_sensitivity.py`（冻结口径复算，仅改签名基因集一个自由度）
- 日期：2026-12-11
- 输出：`results/m6_deflation_per_perturbation.csv`（371 扰动新旧对照，26 列）+ 本文件
- 输入（全部为 git 冻结文件，`git status` 核实无未提交改动）：
  - 签名：`results/imr90_aging_signature.csv`（37 脚本输出，IMR90 GFP 时程 D20–125
    基因-时间 Spearman top200 up/dn，最后改动 commit 98f5bbf）
  - 打分脚本口径：`scripts/37_perturbseq_framework_map.py`（QC、guide UMI argmax、
    log1p-CPM、A_sig = mean(up)−mean(dn)）、统计加固 `scripts/38_perturbseq_stats_hardening.py`
    （置换 p 1000 次 / seed 20261202 / BH-FDR / bootstrap 1000 次）
  - 旧结果：`results/perturbseq_tf_framework_map.csv`（名义判定）、
    `results/perturbseq_tf_framework_stats.csv`（FDR 判定）、
    `results/perturbseq_axis_response.csv`（42 脚本轴位移）
  - 数据：`data/raw/perturbseq_rejuvenation.h5ad`（figshare 30898748，
    exp3_merged_not_normalized.h5ad，36,514 细胞 × 36,601 基因；本地已在，
    1,426,871,504 字节，md5 `BFCCAA94A916C22E4B0793913A04128B`，无需重新下载）

## 1. 去重叠口径：三轴与签名的实际重叠

三轴清单与 42 脚本逐字一致：IFN 12 基因（ISG15, IFIT1-3, MX1, MX2, OAS1, OASL,
IFI6, IFI44, RSAD2, XAF1）、MHC-II 13 基因（HLA-DRA/DRB1/DRB5/DPA1/DPB1/DQA1/
DQA2/DQB1, B2M, TAP1, TAP2, CD74, CIITA）、target 轴 6 基因（LGALS3, GCH1, RGS1,
TSPAN33, TAP1, LTB）。TAP1 双轴计一次，**并集 30 基因**。

与 IMR90 top200 签名的重叠（逐方向计数）：

| 方向 | 签名基因数 | 剔除 | 剔除基因 | 去重叠后 |
|---|---|---|---|---|
| up | 200 | **3** | TAP1, TAP2, B2M（均为 MHC-II/抗原呈递轴；TAP1 兼属 target 轴） | 197 |
| dn | 200 | **0** | — | 200 |

（h5ad var_names 直接命中口径：原签名 up 182/200、dn 171/200；去重叠 up 179、
dn 171——未命中者为注释差异基因，新旧两口径同规则处理，不影响可比性。）

**前提量化（审稿前提在本签名中的真实权重）**：按 37 脚本同一公式重建 IMR90 全排名
（13,547 基因过 mean log2TPM>1 过滤）后：

- **IFN 轴 12 基因无一进入 top200**——全部位于 up 侧但最佳为 RSAD2（up 端第 286
  位），其后 IFI6 287 / IFI44 289 / IFIT3 306 … ISG15 970 / MX2 1213。即盲测 A_sig
  中 IFN 成分权重为零，"STAT3 是 IFN 中枢 → IFN 基因驱动 4/4" 的担忧在本签名
  口径下不成立。
- **MHC-II 轴仅 3/13 进入 top200 up**（B2M 第 55、TAP2 第 125、TAP1 第 126 位）；
  其余 10 个（HLA-DRA/DRB1/DRB5/DPA1/DPB1/DQA1/DQA2/DQB1, CD74, CIITA）在 IMR90
  bulk 时程中基本不表达（mean log2TPM 0.00–0.17，低于冻结 mean>1 过滤，根本不在
  排名池中）。
- **target 轴仅 TAP1** 入选（与 MHC-II 共享）；GCH1 恰好排在 up 端第 245 位
  （top200 之外），LGALS3 居中（up 端第 6353 位），RGS1/TSPAN33/LTB 不在排名池
  （mean log2TPM 0.05–0.22）。

## 2. 机械正确性校验（原口径逐位复现）

同一遍流式重扫 h5ad 同时重算原口径与去重叠口径 per-cell 得分：

- QC 判定与 37 脚本 cellmeta 完全一致（34,262/36,514 细胞通过）；guide→扰动分配
  371+对照组完全一致；
- 原口径 A_sig / own / prog 逐细胞 **max|Δ| = 0.00e+00**（位级一致，证实复算口径与
  冻结管线相同）；
- identity_cost 输入（own/prog）不依赖签名，371 个扰动新旧**全部一致**（0 个不一致）。

## 3. 4 个原文验证阳性：去重叠前后对照

| 扰动 | n | A_shift 旧 | A_shift 去重叠 | Δ | MWU p 旧→新 | 置换 p 旧→新 | q(perm) 旧→新 | bootstrap 95% CI（新） | id_cost | 判定（名义）旧→新 | 判定（FDR）旧→新 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CRI_ZFX | 160 | −0.2791 | **−0.2800** | −0.0009 | 4.0e-6 → 3.0e-6 | 0.001 → 0.001 | 0.0218 → 0.0218 | [−0.397, −0.152] | 0.301 | safe → **safe** | safe → **safe** |
| CRA_E2F3 | 143 | −0.2528 | **−0.2519** | +0.0009 | 6.0e-4 → 7.0e-4 | 0.002 → 0.002 | 0.0322 → 0.0309 | [−0.382, −0.097] | 0.248 | safe → **safe** | safe → **safe** |
| CRA_EZH2 | 121 | −0.2244 | **−0.2269** | −0.0025 | 2.7e-3 → 2.4e-3 | 0.001 → 0.001 | 0.0218 → 0.0218 | [−0.366, −0.084] | 0.307 | safe → **safe** | safe → **safe** |
| CRI_STAT3 | 92 | −0.1866 | **−0.1886** | −0.0020 | 0.027 → 0.025 | 0.006 → 0.006 | 0.0654 → 0.0654 | [−0.356, −0.036] | 0.416 | safe → **safe** | no_reset → no_reset（旧口径即如此，论文 §⑦b 已按"发现式 3/4 / 验证式 4/4"分层披露） |

**判定：4/4 全部保持 safe（名义口径），归属 0 个改变**；去重叠后 A-shift 仍全负、
bootstrap 95% CI 全部不含 0、identity cost 全部 < 0.5。置换 p 在配对 null（同 seed、
同随机数消费顺序）下逐位不变。FDR 口径下 CRI_STAT3 维持旧口径的 no_reset（q=0.065，
n=92 功效所致）——这是冻结加固时已如实披露的既知事实，非本次去重叠引入。

## 4. 全体 371 扰动：判定分布与稳定性

| 口径 | 旧（safe / identity_break / no_reset） | 新（去重叠） | 变化 |
|---|---|---|---|
| 名义（MWU p<0.05 + shift<0 + id<0.5） | 42 / 6 / 323 | **42 / 6 / 323** | **0 个扰动改判** |
| FDR（q_perm<0.05 + shift<0 + id<0.5） | 29 / 6 / 336 | **30 / 6 / 335** | 1 个：CRI_VEZF1 no_reset → safe（q 0.0579 → 0.0397，A_shift −0.2214 → −0.2233，id 0.444，n=91；q 恰跨 0.05 阈值的边界扰动，去重叠轻微改善其显著性，方向不变） |

- 逐扰动 |ΔA_shift| 最大 **0.008**（全场），新旧 A_shift 相关性 Pearson **r=0.99991**、
  Spearman **0.99984**——去重叠（仅 3/182 个 up 基因）对打分的扰动可忽略。

## 5. 组级结论（safe vs no_reset 的轴差异）在去重叠口径下是否保持

轴位移（42 脚本口径）直接测轴基因 log1p-CPM 表达、与 A 签名无关，去重叠只改
"谁算 safe" 的分组。MWU 单侧（safe vs no_reset）：

| 轴 | FDR 分组 旧 p | FDR 分组 新 p | safe 均值 旧→新 | no_reset 均值 旧→新 | 结论保持？ |
|---|---|---|---|---|---|
| IFN | 3.82e-4（safe −0.0176 vs +0.0115） | **4.07e-4**（safe −0.0172 vs +0.0116） | 几乎不变 | 几乎不变 | **保持**（p 同量级） |
| MHC-II | 0.469 | 0.469 | +0.0128 → +0.0126 | +0.0059 → +0.0059 | 保持（本来即不分化，论文如实表述） |
| target | 0.207 | 0.276 | −0.0327 → −0.0307 | −0.0103 → −0.0104 | 保持（本来即不显著） |

名义分组（42 safe）下三轴新旧**逐位不变**（IFN p=2.5e-5、MHC-II p=0.843、
target p=0.026）。核心组级结论——**年轻化（safe）扰动显著压低 IFN 轴、
MHC-II 轴不做 TF 水平区分——在去重叠口径下完整保持**。

## 6. 时间戳披露（M6-1）

| 事项 | 时间（git log / PNAS 官网取证） |
|---|---|
| IMR90 签名构建 + Perturb-seq 盲打分脚本（37）及签名结果文件 | commit 98f5bbf，**2026-12-02 11:55:25 +0800** |
| 统计加固（置换/FDR/安全窗网格，38） | commit b764c04，**2026-12-02 12:23:34 +0800** |
| IFN/MHC2/target 轴响应闭环（42） | commit c36bd75，**2026-12-02 16:27:41 +0800** |
| Sengstack et al., PNAS 123(2) e2515183123 —— received / accepted / **published** | 2025-06-11 / 2025-12-11 / **2026-01-09** |
| 签名源数据（GSE201710 IMR90 时程，Sahu et al. Sci Transl Med 2024） | 数据产生与发表早于 Sengstack 投稿（2025-06） |

**如实口径**：打分管线冻结（2026-12-02）晚于 Sengstack 正刊发表（2026-01-09）约
10.7 个月，"blind" 不是时间意义上的预注册盲测。其准确含义是：签名与打分/判定
规则完全构建自独立数据源（GSE201710 IMR90 复制性衰老时程），打分时不使用原文
validated TF 名单、表型读出或任何来自该论文的表达数据，原文 4 个 hit 仅作为
事后评测标签（`paper_validated` 列）。审稿回复中建议将措辞明确为
"标签无关（label-independent）盲打分"并附上本时间戳披露；是否由 "blind
concordance" 改为其他措辞属正文编辑决定，本分析不改正文。

## 7. 结论

1. **去重叠口径下 4/4 原文验证阳性全部保持 safe**（名义口径判定 0 改变；A-shift
   −0.28~−0.19 且全负、置换 p 0.001–0.006、identity cost 0.25–0.42，均与旧口径
   一致或几乎相同；bootstrap CI 全负）。
2. **组级结论保持**：safe vs no_reset 的 IFN 轴差异 p=3.8e-4 → 4.1e-4；MHC-II 轴
   不分化、target 轴不显著的原样保持。
3. **审稿前提量化结果**：IFN 轴 12 基因与 target 轴 6 基因在 IMR90 top200 签名中
   占比为 **0**（最近者 RSAD2 在 up 端第 286 位），MHC-II 轴仅 3 个（B2M/TAP1/
   TAP2）。剔除后全场 |ΔA_shift| ≤ 0.008（Pearson r=0.99991）。因此审稿人担心的
   "IFN/MHC-II/target 轴存活基因驱动 4/4" 在本盲测签名口径下**不成立**。
4. **措辞判定：无需将 "4/4 blind concordance" 降级为 "4/4 方向一致"**——去重叠后
   不仅方向一致，效应量、显著性、安全窗归属全部保持。建议在正文/回复信中加一句
   稳健性注记（去三轴重叠基因后 4/4 不变，ΔA_shift≤0.008）并按 §6 披露时间戳。
   唯一需要如实保留的分层表述仍是既有的"发现式 FDR 口径 3/4（CRI_STAT3 q=0.065）/
   验证式 4/4"，与本次去重叠无关。
