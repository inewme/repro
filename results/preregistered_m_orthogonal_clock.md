# 预注册：task35④——M-正交年龄时钟（去身份残差化 elastic net）

冻结时间：2026-12-05（在训练任何模型之前冻结）。

## 动机

23 脚本基线：elastic net 全基因时钟 OOF Spearman 0.668 / R² 0.471，但其预测
仍携带细胞类型成分（η²_ct = 0.306）——即监督时钟的年龄读出部分来自身份/
成熟（M）变异。本检验量化"与 M 子空间正交的年龄信息"有多少可被监督模型读出。

## 数据（冻结，全部本地）

`data/processed/aging_kidney_dualaxis.h5ad`（21068 细胞 × 16069 基因；
obs: m0/m3/m10/m8/m1 = M 坐标、ct、age、src、sig_score）。
- TMS_kidney 子集（12037）按 (age, bc16) 映回 raw Kidney 的 mouse.id；
  重复键（45 键）丢弃。
- GSE153562 子集（9031）按 obs 名内嵌 batch 号（AgeWord_N）分组。
- 分组 = mouse.id / batch，GroupShuffleSplit(4 folds, test 0.25, seed 0)。

## 方法（冻结口径）

1. X 归一化（normalize_total 1e4 + log1p）；检出率 ≥0.05 基因入模。
2. 三个模型（ElasticNet alpha=0.1, l1_ratio=0.3, max_iter=5000, seed 0）：
   - `en_all`：原始特征（基线）；
   - `en_ctresid`：特征对 ct one-hot 残差化（仅身份）；
   - `en_morth`：特征对 [m0,m3,m10,m8,m1] + ct one-hot 残差化（M-正交）。
3. 指标：OOF Spearman、OOF R²、η²_ct（23 脚本公式）、η²_M
   （预测值对 M 坐标线性回归的 R²）。
4. 参考行：dualaxis 内置 `sig_score`（A 签名得分，非监督）同口径
   Spearman + η²_ct。
5. 残差化使用全数据拟合（非折内）——诚实披露：折内残差化更严格，
   但 M/ct 坐标构造本身来自同一数据，主口径选全数据；折内残差化
   作为 post-hoc 敏感性。

## 主要预测（冻结）

- P1：η²_ct(en_morth) ≈ 0（构造上），η²_M(en_morth) ≈ 0；
- P2：Spearman(en_morth) 保持基线的实质部分（>0.5×基线）且 >
  sig_score 的 0.221 量级——即 A 子空间外的正交年龄信息可被监督读出；
- P3：若 en_morth 的 ρ 崩塌（<0.2），则说明监督时钟的年龄读出几乎
  完全来自 M/身份成分——正反均入论文。
- 局限披露：线性残差化；M 坐标本身由同一数据训练（08 脚本）；GSE153562
  batch ≠ 生物学 mouse（分组近似）。

## 输出

results/m_orthogonal_clock_benchmark.csv；更新 paper_core_numbers.md。

## 结果与修订（2026-12-05，脚本 62 完成后）

**主口径（dualaxis 全量，21020 有效细胞 / 23 组）**：
- en_all: rho=0.114, R²=-0.065, η²_ct=0.069, η²_M=0.105
- en_ctresid: rho=0.055
- en_morth: rho=0.247, η²_ct=0.091, η²_M=0.054
- A_sig_score: rho=0.244（η² 打印为 0.000/0.000——疑似常数或对齐问题，
  62b 诊断）

**基线复刻失败（如实）**：en_all rho=0.114 ≪ 23 脚本同超参基线 0.668。
首要疑因：dualaxis 混入 GSE153562（9031 细胞，跨平台批次），23 组中
GSE batch 与 TMS mouse 混合分组导致折间批次失配。
**反直觉观察**：en_morth(0.247) > en_all(0.114)——残差化 M+ct 反而
提升年龄预测。与"批次/身份噪声损害预测"一致，但该口径下"正交年龄
信息量"不可直接量化（基线过低）。
**修订行动（敏感性，非替代主口径）**：62b 限制 TMS_kidney 子集
（12037 细胞、(age,bc16)→mouse.id、同 23 平台）复跑三模型。
sc 端补充发现（61b）：sc core_up 16 基因中 15 个为 1700xx-Rik 基因
（疑似染色体位点/检出伪影），sc core 须谨慎解读（见 ③ 节）。

**62b 敏感性结果（TMS-only，11989 有效细胞 / 16 mouse 组 / 6 ages）**：
- en_all: **rho=0.686, R²=0.469**（复刻 23 基线 0.668/0.471 ✓，确认
  主口径失败 = GSE 批次混入所致）
- en_ctresid: rho=0.318（保留基线 46%）
- en_morth: rho=0.242（保留 35%），η²_M 0.183→0.135，η²_ct
  0.186→0.175（线性残差化不足以清空预测的 ct 结构——非线性身份
  信息仍在，如实披露）
- A_sig_score: **rho=0.331，η²_ct=0.018, η²_M=0.011**（近零身份泄漏；
  62 主口径该行 eta 打印 0.000 为脚本对齐 bug，以 62b 为准）
- 诊断：sig_score 非常数（n_unique=21067, 范围 -5.62~2.62）

**结论（正反如实）**：P1 未中（η² 未清零）、P2 未达冻结阈值（0.242 <
0.5×0.686=0.343）、P3 未触发。核心发现反而更强：**监督时钟 ~2/3 的
年龄读出来自身份/M 成分；去身份后监督回归（0.242）不优于非监督
A 轴签名（0.331，且身份泄漏 η²≈0.01-0.02）**——A 轴签名是身份
泄漏最小的年龄读出。
