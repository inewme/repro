# M8 / m3 / m6 审稿意见收尾审计总结

生成日期：2026-12-11。范围：仅补充分析与结果文件（scripts/73、73b、73c 与
results/m8_*、results/m3_*），不改论文正文，不做 git 提交。
对应审稿意见：M8(1) 平台期不依赖投影、M8(2)/m6 投影质量指标、m3 M-subspace
seed 稳定性（审稿意见报告见 submission_NatureAging/Nature_Aging_审稿意见报告.docx）。

## 0. 输入与口径总览

- 冻结模型：`models/m_axis_kidney_v2`（08 脚本训练；M-subspace latent 维度
  冻结 [0,3,10,8,1]）。
- 训练集逐位复刻（08 口径）：GSE252772 E16.5/P0/3w/12w + TMS kidney 1m/3m，
  粗类型调和、(dataset, stage, ct) CAP=400 rng(0) 下采样、counts 层 + HVG3000
  （cell_ranger）→ **22,770 细胞 × 3,000 基因**。缓存于
  `data/processed/trainset_08repro.h5ad`（73 首跑自动重建，此后复用）。
- 选择规则复核（73c）：用冻结模型重编码训练集，各维与 age_num 的 Pearson
  相关 |corr| top-5 = **[0, 3, 10, 8, 1]，与冻结集合完全一致**（08 的
  `results/m_axis_kidney_v2.csv`：0.557/0.430/0.390/0.283/0.232，显著高于第
  6 位 dim11 的 0.193），确认冻结维度集合确由"与发育年龄相关最强的 5 维"
  规则产生。
- liver 投影：22 脚本口径逐位复刻（QC 阈值、marker argmax 粗类型、metadata
  timepoint join、(stage, ct_rough) CAP=8000 rng(0) 下采样 → 52,800 细胞、
  dataset="TMS"、ct 调和映射）。注意：22 原口径的 counts 层在 normalize+log1p
  之后才生成（22 脚本 107 行），故其"counts"实为 log1p 后表达——本审计按原
  口径复刻，并另做伪 counts 敏感性（见 §1.4）。
- heart 投影：51 脚本口径逐位复刻（TMS Heart 10x 成年段 3–30m：7,667 细胞；
  SS2 3/18/24m：9,669 细胞；log1p CPM→expm1+round 伪 counts；GSE122706
  P1/P4/P7/P14 发育段）。

## 1. M8(2) / m6：投影质量指标（scripts/73_m8b_projection_quality.py）

### 1.1 指标定义（k=30）

1. **kNN 标签保真率（ref-only）**：query 细胞在参考（训练集）latent 中的
   30 近邻里，与其映射后 ct 相同的比例（标签迁移保真语义）。
2. **kNN（joint）**：ref+query 联合空间 30 近邻中"参考且同 ct"的比例
   （更严格：同时惩罚 query 自聚）。
3. **kNN（query 内部）**：投影后 query 内 30 近邻中同"器官原始标签"的比例
   （投影是否保持器官内类型结构）。
4. **kBET 风格批次混合**：同 (映射 ct, 年龄段) 池内，对每个 query 细胞取池内
   30 近邻，统计参考批次邻居数，对池组成期望占比做卡方（df=1），接受率 =
   p≥0.05 的近邻域比例（kBET 惯例：接受率高=混合好）；期望计数 <5 的池标 NA。
5. **投影 M 坐标–发育阶段相关**：Mmean = latent[:, [0,3,10,8,1]].mean(1)
   （同 22/51 冻结口径）。

### 1.2 kNN 标签保真率（results/m8_projection_quality_knn_fidelity.csv）

| 器官 | organ mean | 映射类型逐类（ref-only mean） |
|---|---|---|
| liver（n=52,800） | **0.381** | endothelial 0.68 / macrophage 0.63 / fibroblast 0.42 / lymphocyte 0.29 / **PT(hepatocyte→) 0.26 / DCT(cholangiocyte→) 0.08** |
| heart 10x（n=7,667） | **0.607** | fibroblast 0.82 / endothelial 0.69 / macrophage 0.67 / mesangial 0.54 / **PT(cardiomyocyte→) 0.16** / lymphocyte 0.19 |
| heart SS2（n=9,669） | **0.644** | mesangial 0.76 / macrophage 0.75 / endothelial 0.73 / fibroblast 0.71 / lymphocyte 0.43 / **PT(cardiomyocyte→) 0.09** |

- query 内部（同器官原始标签）：liver 0.762、heart 10x 0.914、SS2 0.899
  ——投影保持了器官内的类型结构。
- joint（参考且同 ct）：liver 0.0004、heart 10x 0.006、SS2 0.044——联合近邻
  几乎全部是同数据集细胞。

### 1.3 kBET 风格混合（results/m8_projection_quality_batch_mixing.csv）

可估池（期望计数≥5）的接受率 0.000–0.246（liver DCT/endothelial/fibroblast/
macrophage 0.00–0.005；heart 10x 0.000–0.056；heart SS2 0.012–0.246）；
观测参考邻居占比普遍远低于池组成期望（例：liver DCT 1–3m 期望 0.645、观测
0.0007）。另有 9 个池因期望计数<5 不可估（NA）——其原因是 query 细胞数量
远超同池参考细胞（例：liver PT 1–3m 期望参考占比仅 0.096）——本身即反映
近邻域被 query 主导。**结论：参考–查询在 latent 近邻域中近乎完全分离，
混合不合格。**

### 1.4 敏感性：liver 伪 counts 重投影
（results/m8_projection_quality_knn_fidelity_liver_pseudocounts.csv）

将 22 口径的 counts 层换成 expm1+round 伪 counts（51 heart 口径）后重投影：
organ mean 0.397（原口径 0.381）；PT 0.216（0.257）、DCT 0.015（0.085）、
lymphocyte 0.466（0.286）、其余相近。**保真率未因修正 counts 层而恢复——
低保真不是 22 的 counts 层实现差异所致，而是投影几何本身**（代谢上皮映射
类型在肾参考空间中没有以该标签为主的近邻域）。

### 1.5 投影 M 坐标–阶段相关（results/m8_projection_m_stage_corr.csv）

- liver：合并 Spearman(Mmean, stage_w) = **−0.428**（n=52,800，p≈0）；
  逐类型 −0.084（lymphocyte）至 −0.668（PT），方向全部符合"高=幼稚"约定。
- heart 发育段（GSE122706 伪 bulk 4 点）：Spearman = −0.40（n=4，p=0.6——
  方向一致但 4 点无法显著）。
- heart 成年段（漂移方向核对）：10x 合并 −0.051（ns）、SS2 合并 +0.126；
  PT(心肌) 10x +0.504（n=281，成年期 M 回升信号，样本量小）。

### 1.6 诚实结论（M8(2)/m6）

- **不合格项**：(a) kBET 混合在所有可估 (器官, 类型, 年龄段) 上接近零接受
  ——投影坐标不能解释为"query 与参考同类型细胞共定位"；(b) 承载平台期判读
  的代谢上皮映射类型保真率最低（hepatocyte→PT 0.26/0.22、cardiomyocyte→PT
  0.16/0.09、cholangiocyte→DCT 0.08），远低于免疫/内皮/成纤维（0.42–0.82）。
- **合格项**：投影保持器官内类型结构（query 内部同标签 0.76–0.91）与器官
  发育方向（肝 M–stage −0.43；心发育段方向一致）。
- 对回应的含义：M8 的疑虑（"平台期可能反映投影几何而非目标组织生物学"）
  在投影质量指标上得到部分证实——因此平台期结论必须由 §2 的器官自身梯度
  独立验证支撑，投影坐标只应作为"与肾 M 轴可比的读出"，不应作为唯一证据。

## 2. M8(1)：器官自身梯度重算平台期（scripts/73b_m8a_intrinsic_gradient.py）

### 2.1 方法（口径对齐 22/51 原判据，只换梯度来源）

- **liver（22 判据逐位复刻）**：同一 QC/下采样细胞集（22 口径复刻）；
  per-organ 线性回归——发育样本内逐基因 z-score 对
  [stage_w + 粗类型哑变量 + 截距] 回归（组成驱动被哑变量吸收），取 stage
  系数 |beta| top200 基因为"器官自身梯度"，得分 = beta 加权 z-score 均值。
  斜率公式、slope ratio<0.5 判据、5 点中位轨迹与 22 逐位一致。
- **heart（51 判据逐位复刻）**：梯度基因 = GSE122706 伪 bulk log1p CPM 对
  胚龄 Spearman |ρ|=1.0（4 点完全单调）且检出率≥20% 的基因，按
  |log2FC(P14/P1)| 取 top200，权重=ρ 符号；得分尺度统一用 TMS 10x 成年细胞
  逐基因 SD（dev 按 barcode 级计分后逐 stage 取中位——51 修订注记已确认
  genematrix 实为单细胞矩阵；成年段 10x/SS2 逐细胞计分），dev 月率 = 日斜率
  ×30/13（51 换算逐位一致），成年段斜率判据（≥100 细胞/类型×年龄、≥3 年龄
  组、linregress）同 51。
- **normalized inflection**（肝 5 点轨迹）：最早的发育时刻 t* 使 t*→D56 的
  前向斜率首次 <0.5×|sl_dev|；归一化 = t*/8w。heart 发育段仅 4 个快速点、
  平台起点在 P14 之后，**inflection 在窗内不可估（如实报告）**，平台判定
  沿用 ratio 判据。

### 2.2 liver 对照（results/m8_intrinsic_gradient_liver.csv、
m8_intrinsic_vs_scarches_comparison.csv）

| ct | slope_ratio scArches(22) | slope_ratio intrinsic | 绝对差 | plateau 两版 | inflection_norm scArches | intrinsic |
|---|---|---|---|---|---|---|
| DCT(cholangiocyte) | 0.131 | 0.241 | 0.110 | ✓/✓ | 0.054 | 0.375 |
| PT(hepatocyte) | 0.345 | 0.189 | 0.156 | ✓/✓ | 0.125 | 0.125 |
| endothelial(LSEC) | 0.056 | 0.431 | 0.375 | ✓/✓ | 0.054 | 0.375 |
| fibroblast(stellate) | 0.079 | 0.285 | 0.206 | ✓/✓ | 0.054 | 0.054 |
| lymphocyte(immune) | **0.540** | 0.295 | 0.245 | **✗/✓** | 0.054 | 0.125 |
| macrophage(kupffer) | 0.036 | 0.455 | 0.419 | ✓/✓ | 0.054 | 0.375 |
| 全器官合并 | — | 0.461 | — | —/✓ | — | 0.125 |

- **结论：平台期成立且不依赖 scArches**。两版梯度下全部类型 slope ratio
  均 <0.5（intrinsic 6/6；scArches 5/6）；唯一不一致处是 scArches 版淋巴系
  0.540 边界失败，而器官自身梯度下为 0.295 通过——即独立梯度不弱化、反而
  加强平台期结论。slope ratio 数值差 0.11–0.42、normalized inflection 差
  ≤0.32，但所有差值仍处于"深平台"区间（≪0.5）。
- 备注：intrinsic 得分的 D56 窗内 SD（z 尺度）0.156–0.578，其中 PT 0.578
  超过 0.25 参考阈值——该阈值是在肾 M 坐标尺度上校准的，跨打分尺度不可
  直接横比，此处仅作参考列（results/m8_intrinsic_gradient_liver.csv 的
  stable_ok 列），平台期判定以尺度无关的 slope ratio 与 inflection 为准。

### 2.3 heart 对照（results/m8_intrinsic_gradient_heart.csv、
m8_intrinsic_gradient_heart_dev_scores.csv、m8_intrinsic_vs_scarches_comparison.csv）

- 器官自身梯度发育轨迹（barcode 级中位，公共尺度=TMS 10x 成年细胞 SD）：
  P1 −328.4 → P4 −230.6 → P7 −57.6 → P14 +69.0（完全单调上升）；
  日斜率 30.87 → dev 月率 **71.24**。
- 成年段月斜率（同尺度）与 ratio：

| dataset / ct | slope_ratio scArches(51) | slope_ratio intrinsic | 绝对差 | plateau 两版 |
|---|---|---|---|---|
| 10x endothelial | 0.0185 | 0.0031 | 0.0155 | ✓/✓ |
| 10x fibroblast | 0.0440 | 0.0034 | 0.0406 | ✓/✓ |
| SS2 PT(心肌) | 0.0791 | 0.0072 | 0.0719 | ✓/✓ |
| SS2 endothelial | 0.0279 | 0.0029 | 0.0249 | ✓/✓ |
| SS2 fibroblast | 0.0380 | 0.0013 | 0.0367 | ✓/✓ |
| SS2 macrophage | 0.0264 | 0.0002 | 0.0263 | ✓/✓ |

- **结论：平台期成立且不依赖 scArches**。6/6 可估 (模态×类型) 两版全部
  plateau（ratio ≤0.079 vs 阈值 0.5，余量 ≥6 倍）；判定一致率 6/6。
  发育段方向（β 符号）在 fibroblast 成年段与 scArches 版存在符号差
  （intrinsic −0.240 vs scArches +0.0198/月），但两者相对发育速率均可忽略
  （|ratio| ≤0.044），不影响平台期判定。10x 心肌（PT 映射）两版均低于
  100 细胞/档阈值不可估（n=281 且 1 档 <100），与 51 冻结结论一致；
  SS2 心肌 intrinsic ratio 0.0072（scArches 0.079）。

### 2.4 M8(1) 总结论

器官自身发育梯度（不经肾 M-subspace）重算后，liver 6/6、heart 6/6 可估
类型满足 slope ratio<0.5 的平台期判据，与 scArches 版判定一致（肝唯一例外
是 scArches 版更严：淋巴系 0.540 边界失败）。**"平台期不依赖肾脏投影"成立**；
数值层面 slope ratio 差 0.02–0.42、normalized inflection 差 ≤0.32，均不改变
判定方向。结合 §1 的投影质量短板，回应 M8 时建议：平台期主张以器官自身
梯度为主证据、scArches 投影为跨器官可比读出（弱化"third organ replicated"
的表述属正文修改，不在本次范围）。

## 3. m3：M-subspace 维度选择稳定性（scripts/73c_m3_seed_stability.py）

### 3.1 降级说明（如实）

任务口径为 scVI seeds 0/1/2 全量重训（同 08/marepro.train_m_subspace 口径）。
实测：08 口径复刻训练集（22,770×3,000）scVI 单 epoch ≈25 s（8 核 CPU、无
GPU），200 epochs 估算 ≈82 min/seed；实际 seed=0 真重训（含验证开销与并行
任务争用）耗时 **141.8 min**，跑满 200 epochs——3 seeds ≈7 h，**远超
30 min/seed 预算**。按任务书预案降级为 latent 空间扰动稳定性方案；另附
1 个 seed=0 全量真重训作为实测参照（见 §3.4）。（2026-12-12 更新：seeds 1/2
全量真重训已补算完成——实测单 seed 76.3/72.5 min（均跑满 200 epochs；
seed0 的 141.8 min 含并行任务争用故偏慢），训练脚本已改为持久化模型，
A-500 跨 seed 重选随之补齐，详见 §3.4。）

### 3.2 选择规则与扰动稳定性（results/m3_seed_stability_selection.csv、
m3_seed_stability_dim_freq.csv、m3_seed_stability_mcoord_spearman.csv）

选择规则（§0 已复核）：训练 latent 各维与 age_num 的 Pearson |corr| top-5。
扰动三轴结果：

| 扰动 | 抽样数 | top-5 精确复现率 | Jaccard vs 冻结 | Mmean Spearman vs 原（中位 [min,max]） |
|---|---|---|---|---|
| cell bootstrap（有放回重采样） | 200 | **1.00** | 1.00 | —（坐标不变，不适用） |
| latent 噪声 σ=0.1×SD | 50 | **1.00** | 1.00 | 0.996 [0.996, 0.996] |
| latent 噪声 σ=0.25×SD | 50 | **1.00** | 1.00 | 0.977 [0.976, 0.977] |
| latent 噪声 σ=0.5×SD | 50 | **1.00** | 1.00 | 0.916 [0.913, 0.918] |
| 输入 dropout 10% | 30 | **1.00** | 1.00 | 0.990 [0.990, 0.990] |
| 输入 dropout 20% | 30 | **1.00** | 1.00 | 0.978 [0.977, 0.978] |

- 360 次扰动抽样中 top-5 集合 **全部精确复现 [0,3,10,8,1]**（dim 频率表
  同文件）；Mmean 一致性（"跨 seed M 坐标 Spearman"的扰动类比）0.916–0.996。
- 机制：第 5 维（dim1，|corr|=0.232）与第 6 维（dim11，0.193）的差距大于
  上述扰动的相关性扰动幅度，选择边界稳定。

### 3.3 A-500 签名分层加权 ρ 波动（results/m3_seed_stability_asig_rho.csv、
m3_seed_stability_asig_rho_summary.csv）

口径同 68b：M 坐标（冻结 dualaxis 对象 m0/m3/m10/m8/m1）→ 面板残差化
（M + ct/src 哑变量 + 截距）→ average-tie 秩逐基因 Spearman（TMS 内）→
|ρ| top500 → 签名得分 → 分层加权 ρ（11 脚本口径，TMS_kidney）。

| 条件 | 加权 ρ 中位 | 范围 [min, max] |
|---|---|---|
| 冻结 M 坐标（复核） | **0.2697** | —（68b 已发表 0.270，复刻一致 ✓） |
| M 坐标噪声 σ=0.1×SD（n=30） | 0.266 | [0.255, 0.276] |
| M 坐标噪声 σ=0.25×SD（n=30） | 0.251 | [0.236, 0.264] |
| M 坐标噪声 σ=0.5×SD（n=30） | 0.236 | [0.227, 0.249] |

- 冻结复核值与 68b 完全一致（0.2697 vs 0.270）。M 坐标扰动至半个维度标准差
  时，A-500 加权 ρ 仍保持 [0.227, 0.249]——相对冻结值最大降幅 0.034（≈12.6%），
  方向与量级（≈0.27 的 in-sample 上界）结论不变。
- 波动范围（冻结→σ=0.5×SD）：**0.27 → 0.23**。

### 3.4 全量真重训 seeds 0/1/2（results/m3_seed{0,1,2}_retrain_{dims,summary,metrics}.csv、
m3_retrain_all_seeds_summary.csv、m3_seed_stability_dims_all_seeds.csv、
m3_seed_stability_pairwise_seeds.csv、models/m3_retrain_seed{1,2}/）

逐位同 08/marepro 口径（setup: counts/dataset/ct，n_latent=15，max_epochs=200，
early_stopping=True，显式 scvi.settings.seed={0,1,2}）的全量真重训，三个 seed
均跑满 200 epochs（耗时 141.8/76.3/72.5 min——seed0 含并行任务争用故偏慢）。
seed1/2 于 2026-12-12 补算（scripts/73c_m3_seed_stability.py retrain-seed 已
改为训练后持久化模型；scripts/73d_m3_retrain_asig.py 复算跨口径指标与
A-500 跨 seed 重选）。结果（22,770 个共享训练细胞上对比，M 坐标给两口径）：

| 版本 | top-5 集合 | 与冻结重叠 | Jaccard | top-1 \|corr\| | Mmean ρ vs 冻结（A 口径：各自 top-5 均值） | Mmean ρ vs 冻结（B 口径：冻结维度索引均值） | A-500 加权 ρ |
|---|---|---|---|---|---|---|---|
| 冻结（seed0 VAE） | [0,3,10,8,1] | 5/5 | 1.00 | 0.557 | 1.00 | 1.00 | 0.2697 |
| 重训 seed0 | [14,7,10,3,4] | 2/5 | 0.25 | 0.562 | **0.545** | 0.352 | 缺省（模型未持久化） |
| 重训 seed1 | [2,4,10,3,1] | 3/5 | 0.43 | 0.641 | 0.240 | 0.316 | 0.2767 |
| 重训 seed2 | [3,4,1,9,6] | 2/5 | 0.25 | 0.555 | 0.304 | 0.355 | 0.2675 |

- 口径说明：A = Mmean(各自 top-5 维度均值、统一"正=幼稚"符号取向)——
  此前 seed0 单点报告的 0.545 即 A 口径（已用冻结 latent 缓存复核确认；
  其 B 口径为 0.352）；B = 冻结维度索引 [0,3,10,8,1] 在重训 latent 上的
  均值坐标。逐 seed 明细见 results/m3_seed{s}_retrain_metrics.csv。
- 维度集合：三个重训 seed 无一复现冻结 [0,3,10,8,1]（重叠 2/5、3/5、2/5）；
  重训两两重叠亦仅 2–3/5（seed0↔1 3/5、seed0↔2 2/5、seed1↔2 3/5，
  results/m3_seed_stability_pairwise_seeds.csv）——**维度索引层面的重训
  敏感性在第三个种子下成立，非 seed0 孤例**。
- 发育信号可复现：top-1 |corr| = 0.557（冻结）vs 0.562/0.641/0.555（重训
  三 seed）——每个 VAE 实例都存在一条与发育年龄强单调的 latent 轴
  （latent 维度身份在重训间天然置换，比较只能在集合/坐标层面进行）。
- M 坐标一致性（A 口径）跨 seed 不齐：0.545（seed0）偏高非典型，seed1/2
  为 0.240/0.304；重训两两 A 口径 ρ = 0.196/−0.096/0.246（近零）——
  **修订此前基于 seed0 单点的"M 坐标中等相关 0.545"表述：跨实例 M 坐标
  一致性总体为弱至中等**。B 口径跨三种子稳定在 0.316–0.355（冻结维度
  索引在每个新实例中仍承载一致的弱年龄信号）。
- A-500 签名（重训模型按 09 口径编码 dualaxis 21,068 肾细胞 → 重训 Mmean →
  68b 面板残差化 → |ρ| top500 → 分层加权 ρ，TMS_kidney）：seed1 0.2767、
  seed2 0.2675 vs 冻结 0.2697——**跨实例波动 <±0.005，签名层面结论完全
  可复现**。seed0 因当年未持久化模型，该项如实缺省（不可补算）。

（注：seed1/2 重训模型已持久化于 models/m3_retrain_seed{1,2}/；seed0 模型
未持久化，其 A-500 跨 seed ρ 为遗留缺口。）

### 3.5 诚实结论（m3，三种子更新）

- **选择规则**明确且对 latent 扰动高度稳健（360/360 精确复现，§3.2）；
  冻结维度集合可由规则从冻结模型完全复原（§0 复核一致）。
- **扰动稳定性≠重训稳定性，三种子一致确认**：seeds 0/1/2 全量真重训无一
  复现冻结 [0,3,10,8,1]（重叠 2/5、3/5、2/5；重训两两 2–3/5）——不同 VAE
  实例把发育信号分布到不同的维度上，维度索引层面的集合不稳定是真实的
  （latent 维度身份跨训练置换 + 信号在维度间的重新分配）。
- **"维度集重训敏感、发育信号可复现"模式在第三个种子下成立（seed1、
  seed2 双重确认）**：
  (a) 维度集：重训敏感 ✓（三种子均仅 2–3/5 重合，无复现）；
  (b) 发育信号：top-1 |corr| 0.562/0.641/0.555（冻结 0.557）——每实例都有
      强发育单调轴 ✓；A-500 分层加权 ρ 0.2767/0.2675（冻结 0.2697，
      波动 <±0.005）——签名层面完全可复现 ✓✓；
  (c) 但综合 M 坐标一致性（A 口径）比 seed0 单点显示的更弱：0.545/0.240/
      0.304（vs 冻结），重训两两 0.196/−0.096/0.246（近零）——不宜以
      "综合 M 坐标一致性"作为强稳定主判据；B 口径跨三种子 0.316–0.355。
- 对回应的含义：m3 不能答"维度选择跨 seed 完全稳定"。诚实的回复是：
  选择规则透明且对扰动稳健；维度集合跨 seed 不稳定（2–3/5 重合）是重训
  固有性质；而论文的生物学结论（存在强发育单调轴、A-500 签名加权 ρ≈0.27）
  在全部四个实例（冻结+3 重训）中稳定重现——**发育轴结论对 VAE 种子不
  敏感，敏感的只是承载它的维度索引**。
- 遗留缺口（如实）：seed0 模型未持久化，其 A-500 跨 seed ρ 缺省（seed1/2
  已补齐）；重训间 M 坐标近零（A 口径两两 −0.10~0.25）的几何机制未进一步
  归因。

## 4. 结果文件清单

| 文件 | 内容 |
|---|---|
| results/m8_projection_quality_knn_fidelity.csv | k=30 三种 kNN 保真率（肝/心，逐映射类型+器官均值） |
| results/m8_projection_quality_knn_fidelity_liver_pseudocounts.csv | liver 伪 counts 敏感性 |
| results/m8_projection_quality_batch_mixing.csv | kBET 风格混合（逐器官×类型×年龄段） |
| results/m8_projection_m_stage_corr.csv | 投影 M 坐标–阶段/年龄 Spearman |
| results/m8_projection_stage_medians.csv | 逐 (器官, ct, 阶段) 中位 Mmean（73b 对照用） |
| results/m8_intrinsic_gradient_liver.csv | 肝器官自身梯度逐类型判据（含 scArches 对照列同 comparison） |
| results/m8_intrinsic_gradient_liver_genes.csv | 肝梯度 top200 基因与回归系数 |
| results/m8_intrinsic_gradient_heart.csv | 心器官自身梯度成年段判据 |
| results/m8_intrinsic_gradient_heart_dev_scores.csv | 心发育段 4 点轨迹（barcode 级中位） |
| results/m8_intrinsic_gradient_heart_genes.csv | 心梯度 top200 单调基因 |
| results/m8_intrinsic_vs_scarches_comparison.csv | 两版梯度逐类型对照（slope ratio/plateau/inflection） |
| results/m3_seed_stability_selection.csv | 扰动下 top-5 选择稳定性汇总 |
| results/m3_seed_stability_dim_freq.csv | 逐维入选频率 |
| results/m3_seed_stability_mcoord_spearman.csv | 扰动 Mmean 一致性 |
| results/m3_seed_stability_asig_rho.csv / _summary.csv | A-500 加权 ρ 波动（含冻结复核） |
| results/m3_seed0_retrain_dims.csv / _summary.csv | seed=0 真重训参照 |
| results/m3_seed{1,2}_retrain_dims.csv / _summary.csv | seed1/2 真重训（73c retrain-seed，模型已持久化） |
| results/m3_seed{0,1,2}_retrain_metrics.csv | 逐 seed 同口径指标（重叠/Jaccard/top-1/两口径 Mmean ρ/A-500 ρ） |
| results/m3_retrain_all_seeds_summary.csv、m3_seed_stability_dims_all_seeds.csv | 冻结+三重训四行汇总表 |
| results/m3_seed_stability_pairwise_seeds.csv | 重训 seed 两两一致性（重叠/Jaccard/Mmean ρ） |
| models/m3_retrain_seed{1,2}/ | 持久化重训模型（A-500 跨 seed 编码用） |
| results/m3_seed{1,2}_retrain_train.log、m3_seed{1,2}_retrain_asig.log、m3_retrain_cache_frozen.log、m3_retrain_all_seeds.log | 训练/补算运行日志 |

缓存：data/processed/trainset_08repro.h5ad（08 训练集复刻，73/73c 复用）。
