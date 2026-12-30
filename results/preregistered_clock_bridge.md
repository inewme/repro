# 预注册：task52——正式外部哺乳动物钟 × A 轴跨模态桥接（GSE295416，Lu 2023 官方系数）

冻结时间：2026-12-09（冻结在任何 clock 得分计算之前；此前仅完成
机械盘点：系数表可得性、CpG 特征重叠计数、本地 β/注释/RNA 文件
schema，未做任何生物学分析）。

## 背景

第⑬节（44 脚本）结论：肝衰老转录-甲基化配对（GSE295416 芯片 β +
GSE295587 同批 RNA，18 鼠）中，样本内构造的 methylation-age score
（top1000 hyper-DMP 均值 β，**样本内选择、非正式时钟**）与 RNA A 轴
跨样本 Spearman ρ=0.046（p=0.86）。局限栏明记："无外部 clock 系数
（描述性 score 而非正式时钟）"。

本任务把该缺口升级为**外部正式时钟**检验：Lu et al. 2023
（Nature Aging，doi:10.1038/s43587-023-00462-6）pan-mammalian
universal clocks 官方系数，与本数据芯片
（HorvathMammalMethylChip320，GPL32543）同一平台——系数特征空间
即芯片探针空间，无跨平台映射问题。预期（框架级）：外部时钟同样与
A 轴跨模态独立 → 第⑬节结论从"描述性"升格为"正式时钟证据"；
若显著耦合 → 框架受挑战，如实判。

## 数据（盘点已完成）

- β 矩阵：本地 `data/raw/GSE295416_beta.txt.gz`，18 样本
  （M1-M18）× 286,663 列；列名 `cgID_变体后缀`（如 `_TC21/_BC11`），
  base ID 去重后 281,464。
- RNA A 轴冻结锚：`results/methylation_pairing_sample_scores.csv`
  （44 脚本输出，A_axis 列）；硬对照：读入后复算组均值 Old 0.424 /
  Young −0.530 与 paper_core_numbers §⑬ 一致，mismatch → FATAL。
- 时钟系数（官方 GitHub v2.0.0 ClockParameters，经 jsDelivr 镜像
  下载，GitHub 直连被环境阻断）：
  - clock1.csv：335 CpG + Intercept 1.431441164；公式（论文 +
    pyaging mammalian1 同款）：**DNAmAge = exp(Intercept +
    Σβ_g·β_g) − 2**（单位 = 年；论文 "MAE < 1 year"）。
  - clock2.csv：816 CpG + Intercept −1.911376417；相对年龄钟
    （线性输出 ∈ R，postprocess 经物种 maxAge/妊娠期换算为 0-1/
    年，pyaging mammalian2：x_rel→exp(−exp(−x_rel))×(maxAge+
    gestation)−gestation）。
  - clock3.csv：760 CpG（log-linear 钟，ASM+妊娠期）——若鼠常数
    可得则同 clock2 口径 tertiary，不可得则只报线性分（单调）。
- 特征重叠（盘点计数）：clock1 205/335、clock2 564/816、
  clock3 526/760。
- 物种常数（Mus musculus）：待 mydata_GitHub.Rds（下载中）→
  maxAge/妊娠期；若不可得，clock2 只报相对年龄线性分（对秩检验
  充分，换算缺失如实披露）。

## 冻结口径

### F1 β 列映射（机械）
- 列 base ID = `cgID.split("_")[0]`；同 base 多变体列 → **取均值**
  （机械去重，披露变体列计数）。
- 时钟特征缺失 → **贡献置 0**（与官方 mammalian2 reference 约定
  = 全 0 插补一致），即线性和对可用 CpG 求和、截距保留。
- 覆盖披露：特征命中数 + 系数质量命中比 Σ|β|_hit/Σ|β|_all（逐钟）。

### F2 终点
- **E1 时钟实现校验（正向）**：clock1 DNAmAge Young vs Old Welch
  双侧 + P(old>young)（Mann-Whitney U / 18 样本穷举）。
  判据：P(old>young) ≥ 0.95 → 时钟在本数据可实现年龄分离，E2
  可判读；否则 E2 判"时钟实现不可校验"，如实降级。
- **E2 主终点（跨模态）**：Spearman(clock1 DNAmAge, A_axis) 跨
  18 样本。判据：
  - ρ ≥ 0.4 且 p<0.05 → 强耦合（框架受挑战：A 轴是时钟影子）
  - 0.2 ≤ ρ < 0.4 → 部分耦合（如实判）
  - ρ < 0.2 → 独立注册升格成立（第⑬节结论获正式时钟证据）
- **E3 时钟级次终点**：clock2 相对年龄线性分 × A_axis Spearman；
  clock3 同口径（如可实现）。同一 E2 阈值，标注为一致性检验。
- **E4 与内构 score 一致性**：Spearman(clock1 DNAmAge,
  ⑬ meth_age_score)——预期高（两者都读年龄），作为双向校验；
  若 < 0.3 如实披露（说明部分覆盖损失大）。
- **E5 敏感性（冻结）**：缺失 CpG 改插补 β=0.35（保守中位值）重算
  clock1，E1/E2 结论是否翻转。主判读以 F1 口径为准。

### F3 冻结锚与硬对照
- A_axis 锚 = `methylation_pairing_sample_scores.csv`（44 脚本
  git 版本化输出）；组均值对照（0.424 / −0.530）mismatch → FATAL
  停判。
- RNA/β 原始数据不重算（44 脚本链已冻结入档）；本任务纯读入。
- 已知设计事实（冻结即披露）：18 鼠仅两个年龄点（Young 6.18 月 /
  Old 19.76 月），E2 相关由组间分离主导；两组均胰岛素钳夹后取材
  （44 脚本同款局限）；n=18、双侧检验。

### F4 输出
- `results/clock_bridge_sample_scores.csv`（逐样本 DNAmAge/线性分
  × 3 钟 + A_axis + group）
- `results/clock_bridge_tests.csv`（E1-E5 全表）
- `figures/fig_clock_bridge.png`（DNAmAge vs A_axis 散点 + 组分布）
- `results/paper_core_numbers.md` task52 节 + 本预注册同 commit。
- 预注册外分析显式标注 post-hoc；正反均如实。

### F5 已知局限（冻结即披露）
- 芯片探针覆盖 clock 特征 61-69%，缺失→0 为官方约定但仍是近似；
  Σ|β| 覆盖比逐钟披露，E5 敏感性兜底。
- 时钟系数训练含小鼠肝样本（无泄漏疑虑——本任务用系数只做预测，
  不训练）；本数据两年龄点、n=8v10，功效有限，与第⑬节同局限。
- jsDelivr 镜像 ≠ GitHub 直连（环境阻断）；系数文件 sha 与
  pyaging 截距值交叉核验（clock1 bias 1.4314 ✓ 已核对）作为真实性
  证据入执行记录。

## 执行记录

- 2026-12-09（计算前，机械盘点）：GitHub/raw 直连被环境阻断
  （WinError 10054）→ jsDelivr 镜像（fastly）成功；系数落
  data/raw/clock{1,2,3}.csv（sha256: clock1 54a01a11e7ada275 /
  clock2 650d3cdf43f10048 / clock3 3c193cf979efa1e2）；clock1 截距
  1.431441164 与 pyaging mammalian1 bias 1.4314 一致 ✓。
  mydata_GitHub.Rds（15MB）已下载，本地无 pyreadr，鼠常数暂缺 →
  clock2/3 报线性分（相对年龄单调，秩检验充分，换算缺失披露）。
- 首跑机械 bug：pandas 3 移除 groupby(axis=1) → 改 T.groupby(level=0)
  重跑成功；E5 插补逻辑首版误用缺失 CpG 的样本均值（缺失即 NaN）
  → 改 impute×Σ(缺失系数) 常数项（bug 链如实）。
- **结果：E1 gate PASS（frac old>young=1.00，Welch p=3.3e-4）；
  E2 主终点 ρ=0.827 p=2.3e-5 → STRONG-COUPLE（预注册判据 ≥0.4，
  框架受挑战分支如实触发）；E3 clock2 0.860 / clock3 0.839；E4
  clock1×内构 0.845；E5 插补 0.35 后 ρ=0.827 不变。**
- **连锁发现（诚实入档，超出本预注册范围的判定按 post-hoc）**：
  E4 高相关数学上与 44 脚本⑬的"内构 score×A_axis ρ=0.046"矛盾 →
  追查确认 **44 脚本 spearmanr 位置错位伪影**（meth_score 行序 =
  β 文件乱序 M14 开头 vs a_axis 列序 M1..M18；spearmanr 按位置
  不按索引）。对齐重算：内构×A_axis = **0.831 p=2e-5**（与 task52
  三角自洽）；受同一 bug 污染的基因级耦合 null（ρ=−0.003 p=0.13）
  重算 = 背景 +0.013（p=3.2e-5）、签名 up −0.053 p=0.034 /
  dn −0.042 p=0.009（弱负向显著）。44 脚本 CSV/散点图/组检验
  （不依赖样本序）不受影响。修正：65b 脚本 + corrected CSV；
  P9 判定改"证伪/不可判定"（gen_prediction_matrix.py 单源重生成）；
  paper_core_numbers §⑬、robustness_summary、论文初稿 §7 段同步
  改写。本项为伪影修正而非新假设检验，判定依据为预注册 F2 阈值
  与对齐后数据本身。
