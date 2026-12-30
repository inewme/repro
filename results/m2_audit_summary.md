# M2 审稿意见重审计：average-tie（平均并列）秩下的身份峰判据与 A 轴签名排序

执行日期：2026-12-10。脚本：`scripts/68_m2_identity_average_tie_audit.py`（编号顺延：
66/67 已被图脚本占用，沿用仓库编号习惯取 68/68b）、`scripts/68b_m2_asig_average_tie_audit.py`。
本审计只做分析与结果文件，不修改论文正文；对应审稿意见 M2（57 系列的 argsort 并列秩
审计未覆盖 (a) 身份峰 |ρ_age|<0.3 年龄稳定性判据、(b) A 轴签名基因 top500 排序）。

## 口径

- **修正估计量（M2 要求）**：`scipy.stats.rankdata` 平均并列秩（表达列与年龄均正确
  处理并列）+ 协变量 [细胞类型哑变量 + log1p(检出峰数)]，与 57 系列池化 corr 口径一致。
- **旧口径复刻（验证用）**：14 脚本池化残差化（argsort 秩 + 仅 ct 哑变量）与 09 脚本
  签名 rho（argsort 秩）逐位复刻；M 坐标复用 09 冻结产物
  `data/processed/aging_kidney_dualaxis.h5ad`（不重训 scVI，仅改秩实现）。
- 复刻验证全部通过（见下），因此新旧差异可完全归因于秩实现与协变量口径。

## 1. 身份峰年龄稳定性判据（`results/atac_identity_peaks.csv`，3900 DA 候选行）

### 1.1 复刻验证（逐位）

| 对比 | 结果 |
|---|---|
| 旧口径复刻（argsort）vs `atac_age_drift_peaks.csv`（5633 可测峰） | **r=1.000000，max\|diff\|=0.0（逐位一致）** |
| 可测峰全集（检出≥5%） | 5633 峰，与旧表完全一致 |

### 1.2 新发现：14 脚本 `rho_by_pos` 错位 bug（如实披露）

14 脚本在给 DA 候选赋 `rho_age` 时，`rho_by_pos = Series(df_rho[已按 |rho| 降序重排],
index=pk_idx[未重排的位置升序])`——**值与索引错位**：每个 DA 峰拿到的是「|rho| 排名 =
该峰位置排名」的另一峰的 rho。本脚本按此规则重构错位值并与 CSV 逐行对比：
**max|diff|=0.0（逐位证实）**。

影响评估：错位后的 rho_age 值全体 |rho|<0.3（max 0.287），故 |rho|<0.3 筛选**从未真正
约束**集合——published 的 533 行身份峰 = 全部检出≥5% 的 DA 峰，集合成员未因错位改变；
受影响的只是 rho_age 数值列本身（及任何引用该列数值的叙述）。

### 1.3 集合层面对比（主结果）

| 集合 | 行数（ct×峰） | 唯一峰数 | 说明 |
|---|---|---|---|
| published（错位 rho_age，\|rho\|<0.3） | 533 | 374 | `atac_identity_peaks.csv` |
| 正确映射 argsort 口径（\|rho\|<0.3） | 529 | 373 | 4 行（chr17 一峰×4 类型）本应被剔除 |
| **average-tie + 协变量（M2 修正）** | **531** | **373** | `rho_avg_tie_cov_new` |

| 对比 | Jaccard（行） | Jaccard（唯一峰） | 峰级一致率（533 有效行） |
|---|---|---|---|
| 新 vs published | **0.996** | **0.997** | **99.6%** |
| 新 vs 正确映射 argsort | 0.989 | 0.995 | — |

- 逐类型：13 类型中 **11 个完全不变**（J=1.0），仅 pt_s1 −1 行、talm −1 行（同一峰）。
- 具体变化：唯一被剔除峰 **chr2:32712731-32713653**（argsort 复刻 0.062 → average-tie
  **+0.314**，≥0.3，pt_s1/talm 两行）；反向地，**chr17:39843043-39843774**（4 行）在
  argsort 正确映射下 |rho|=0.305 本应剔除，average-tie 下 |rho|=0.124 恢复稳定。
- |rho| 分布（533 有效行）：median 0.090 → 0.084；max 0.305 → 0.314；
  ≥0.3 计数 4 行（argsort 正确映射）→ 2 行（average-tie）。
- 新旧 rho 相关：DA 候选行 r=0.72；全部 5633 可测峰 r=0.40（低检出峰并列伪影更重，
  与 57d 一致——身份峰候选检出率高，故受影响小）。

### 1.4 cCRE 富集方向（ENCODE mm10 cCRE，universe/age 计数复用旧表）

| 集合 | universe 内峰数 | cCRE overlap | overlap 率 | OR | Fisher p |
|---|---|---|---|---|---|
| 身份峰（旧，374 唯一峰） | 374 | 349 | 93.3% | 0.00266 | 4.06e-29（旧表逐位复现） |
| **身份峰（新，373 唯一峰）** | 373 | 348 | 93.3% | 0.00265 | **3.79e-29** |
| 衰老漂移显著峰（复用旧表） | 525 | 516 | 98.3% | 0.191 | 3.63e-04 |
| universe 背景（复算=旧表 5607/5633） | 5633 | 5607 | 99.5% | — | — |

**方向与量级均不变**：身份峰相对背景仍是 cCRE depletion（93.3% vs 99.5%），p≈3.8e-29。

### 1.5 小结（身份峰）

average-tie 重审计下身份峰集合**稳定**：Jaccard≈0.99，仅 1 个唯一峰变化且被 1 个
恢复峰抵消（唯一峰数 373 不变）；cCRE 富集方向与显著性不变。同时需在论文中披露：
(a) `rho_by_pos` 错位 bug（rho_age 数值列错配，集合成员未受影响）；
(b) |rho|<0.3 判据在旧口径下未真正起约束作用（533 = 全部检出≥5% DA 峰）。

## 2. A 轴签名 top500（`results/a_axis_signature_v3.csv`，panel 4022 基因）

### 2.1 复刻验证（逐位/近似逐位）

| 对比 | 结果 |
|---|---|
| argsort 口径复刻 rho vs CSV rho_resid_age（4022 基因） | **r=1.000000，max\|diff\|=8.9e-16（逐位一致）** |
| 签名得分复刻 vs 冻结 `sig_score` | max\|diff\|=2.3e-07（float32 存储精度） |
| A1 复刻 vs 冻结 `A1` | r=1.000000，max\|diff\|=2.4e-07 |
| TMS 分层加权 rho（sig_score） | 复刻 **0.2957** vs published **0.296** ✓ |
| TMS 分层加权 rho（A1） | 复刻 **0.2977** vs published **0.298** ✓ |
| GSE153562 分层加权 rho（sig_score） | 复刻 **0.0555** vs published **0.056** ✓ |
| 逐类型 rho | 全部 11 个 TMS 类型、7 个 GSE 类型与 published 逐位一致 |

### 2.2 集合层面（主结果）

| 指标 | 数值 |
|---|---|
| top500 重叠 | **460/500，Jaccard（合并）= 0.852** |
| up（rho>0）：旧 105 / 新 103 | 重叠 91，**Jaccard = 0.778** |
| down（rho<0）：旧 395 / 新 397 | 重叠 369，**Jaccard = 0.872** |
| 旧 top500 在新口径下的 sign flip | **0 个** |
| median \|rho\|（top500 内） | 0.211 → 0.212 |
| 新旧 rho 相关（全 panel） | r = 0.986，median \|Δ\| = 0.011 |

进出者全部集中在 **|rho|≈0.17 边界**（离开者 |rho_new| 0.157–0.173，进入者 0.174–0.217），
无核心成员变化；部分基因在 average-tie 下 |rho| 反而增大（如 Hist1h1d −0.157→−0.217、
Abcb10 +0.168→+0.211、Zfp12 +0.158→+0.201），即并列秩噪声移除后真实信号更突出。

### 2.3 年龄相关关键统计量（TMS 分层加权 ρ，逐类型 spearmanr 后按 n 加权）

| 统计量 | argsort 旧口径（published） | average-tie 新口径 |
|---|---|---|
| TMS sig_score 加权 ρ | **0.296** | **0.270** |
| TMS A1 加权 ρ | **0.298** | **0.289** |
| TMS 池化 Spearman（sig_score vs age） | 0.329 | 0.314 |
| GSE153562 held-out 加权 ρ（sig_score） | **0.056** | **−0.072** |
| GSE153562 held-out 加权 ρ（A1） | 0.041 | −0.079 |

TMS 内部逐类型全部保持既定方向（PT 0.486→0.469、endothelial 0.300→0.232、
podocyte 0.449→0.433、brush 0.447→0.407、TAL 0.372→0.306、macrophage 0.274→0.282、
lymphocyte −0.160→−0.141 等）；效应量整体轻微下降但同量级。

**GSE153562 held-out 方向翻转（+0.056 → −0.072）如实披露**：该队列仅 3 个年龄档
（12m/18m/24m，部分类型 18m 档仅 ~110-153 细胞），published 0.056 本就近噪声水平
（论文口径为「窄窗方向一致」）；翻转发生在 ±0.07 的弱信号区间内，不构成对 TMS 主
结果的反驳，但「held-out 方向一致」的表述应弱化。

## 3. 总结论（对应 M2）

1. **身份峰集合：稳定。** average-tie + [ct 哑变量 + log1p 检出复杂度] 修正估计量下
   533 行/374 唯一峰 → 531 行/373 唯一峰，Jaccard 0.996/0.997，仅 1 个唯一峰被剔除且
   由 1 个恢复峰抵消；cCRE depletion 方向与显著性不变（p=4.1e-29 → 3.8e-29）。
   但需披露 14 脚本 `rho_by_pos` 错位 bug（rho_age 数值列错配）与判据实际由检出率
   约束两个事实。
2. **A-500 签名：集合层面基本稳定。** 合并 Jaccard 0.852（up 0.778 / down 0.872），
   sign flip 0，边界重排为主；TMS 分层加权 ρ 0.296 → 0.270（−0.026），池化 0.329 →
   0.314；GSE153562 held-out 弱信号（0.056）翻转至 −0.072，应如实披露。
3. 总体上，M2 关切的并列秩伪影在**身份峰集合成员**与 **A 签名核心集合**上不改变
   结论；需要修正的是 rho_age 数值列的错位披露与 held-out 弱信号的表述强度。

## 输出文件

| 文件 | 内容 |
|---|---|
| `scripts/68_m2_identity_average_tie_audit.py` | 身份峰重审计（冻结脚本） |
| `scripts/68b_m2_asig_average_tie_audit.py` | A 签名重审计（冻结脚本） |
| `results/m2_identity_peak_audit.csv` | 3900 DA 候选逐峰：新旧 rho、稳定标记、cCRE overlap |
| `results/m2_identity_peak_set_metrics.csv` | 身份峰集合层面指标（含错位 bug 验证） |
| `results/m2_identity_by_ct.csv` | 逐类型集合对比 |
| `results/m2_identity_ccre_fisher.csv` | cCRE Fisher 新旧对比 |
| `results/m2_asig_average_tie_audit.csv` | 4022 panel 基因逐基因新旧 rho |
| `results/m2_asig_set_metrics.csv` | A 签名集合指标 + 分层加权 ρ 新旧 |
| `results/m2_asig_stratified.csv` | 分层加权 ρ 明细（sig_score/A1 × 旧/新 × TMS/GSE） |
| `data/processed/m2_identity_rho_cache.npz` | 可测峰 5633 峰两条 rho 向量缓存（重跑加速） |

数据可得性：GSE252772 multiome ATAC（`data/processed/GSE252772_atac.h5ad`）、TMS kidney
冻结产物（`data/processed/aging_kidney_dualaxis.h5ad`，含 09 脚本 M 坐标与 panel）、
MM10-cCREs.bed 均在本地，全部步骤可复算，无缺失。
