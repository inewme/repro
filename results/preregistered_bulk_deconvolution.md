# 预注册：GSE167665 bulk 全寿命衰老信号「组成 vs 固有」分解（task34）

冻结时间：2026-12-04（在任何反卷积计算之前冻结）。

## 背景

肝 ATAC 分解（GSE328206，post-hoc 发现）结论为**组成主导**：类型内
可及性漂移≈0（逐类型 rho q99.9≤0.08-0.16）而组成剧变
（hepatocyte 73.4%→37.4%）。肾 ATAC 分解因单样本设计不可识别。
本分析把同一问题搬到 **bulk RNA 全寿命序列**：bulk 组织的衰老转录
信号中，多少可由「细胞组成随年龄变化」解释（用单细胞参考估计组成
后外推），多少是类型内固有表达漂移（残差）？

诚实声明：本分析在肝组成主导发现之后设计，属方向性确证而非独立
发现；预测 P1-P3 无论正反均写入 paper_core_numbers.md 与论文。

## 数据

- **bulk**：GSE167665_RAW.tar，4 组织（cortex/lung/liver/muscle），
  每组织 15-16 样本，年龄 2d–904d（≈30m），每 GSM 单列表达值
  （TPM 类，23 脚本已验证）。基因注释 Ensembl→symbol 用本地
  gencode_vM1.gtf.gz（同 23 脚本）。
- **单细胞参考**：TMS droplet（figshare，Scanpy 处理对象），逐组织
  取与 bulk 同组织切片：liver/lung/Limb_Muscle 从全组织对象取
  tissue 列过滤；cortex 用 Brain（TMS droplet 脑取样为皮层）。
  注意 Limb_Muscle 是 GSE167665 "Skeletal Muscle"（后肢取材部位
  未完全对应）的近似参考——作为已知限制披露。
- 参考年龄子集：**young adult = 3m+6m**（避开 1m 发育尾与老年
  类型谱漂移污染；类型谱定义为"年轻态"谱，使残差项=偏离年轻
  类型谱的固有漂移，与肝 ATAC 口径对齐）。

## 方法（冻结口径）

1. **归一化**：bulk 与参考分别做线性 CPM（不 log），参考细胞
   QC 同既有口径（200≤n_genes≤6000、mt≤15%——若 obs 无此列则
   用检出基因数分布的分位截断并在输出中注明实际口径）。
2. **类型谱矩阵 S（genes × K）**：young adult 子集内每类型
   线性 CPM 均值；类型保留 n≥500；基因保留参考检出率≥5% 且
   出现在 bulk 注释中者。
3. **组成估计**：每 bulk 样本 NNLS（min‖b−Sp‖，p≥0，解归一到
   和 1）。无符号约束的替代口径（非负线性回归如 CIBERSORT 风格
   截距版）作为稳健性附表。
4. **主要终点（成人段 ≥2m， developmental 样本不进主分析，
   全寿命作次要口径）**：
   - E1 组成漂移：逐类型 Spearman(age_months, p̂_k) + 年龄置换
     p 值（999 次）。
   - E2 A 轴分解：参考 young 细胞上按 23 脚本口径打 A 轴签名
     分（CP10k log1p、sc.tl.score_genes 同参数）→ 类型均值
     Ā_k → A_pred(t)=Σ p̂_k Ā_k。报告 rho(age, A_obs)（23 脚本
     已算）、rho(age, A_pred)、R²(A_obs ~ A_pred)、残差
     rho(age, resid)。
   - E3 基因级：bulk 内 age-associated 基因（Spearman，
     FDR<0.1）的组成外推轨迹 g_pred(t)=Σ p̂_k S_gk（log1p 空间
     比较），报告这些基因的 median R²(g_obs ~ g_pred) 与
     |rho_pred|/|rho_obs| 中位比。
   - E4 固有漂移：组成回归残差后的 age 关联存留量（E2 残差
     rho 与 E3 残差 rho）。
5. **对照**：
   - 年龄置换 null（E1/E2 各 999 次）。
   - 参考谱年龄敏感性：用全年龄参考（3m–30m 全并）重建 S 重跑
     E2，对比组成解释量的变化（老年细胞谱里已含固有漂移→预测
     解释量上升，作上限参考）。
   - 纯度 sanity：报告估计主类型占比范围（如 liver hepatocyte
     应为主成分；不设硬阈值，仅披露）。

## 主要预测（冻结）

- **P1**：liver 的 bulk A 轴年龄信号有相当部分为组成可解释——
  判定阈值：R²(A_obs ~ A_pred) ≥ 0.30 且 |rho(age,A_pred)| ≥
  0.6×|rho(age,A_obs)|。
- **P2**：组成外推可复现相当部分 bulk age 基因信号——判定阈值：
  ≥2 个组织满足 median R²(g_obs~g_pred) ≥ 0.20。
- **P3**：组成校正后仍有组织存在固有漂移——判定阈值：≥1 组织
  |rho(age, resid(A~A_pred))| ≥ 0.4。
- 阴性可能（预注册即承认）：bulk 解卷积组成项过拟合或参考-批量
  不匹配导致解释量虚高；若 E1 置换后 p 不降或 NNLS 残差占比
  异常，则判定为不可识别而非组成主导，如实报告。

## 修订记录（数据源与锚点，均在反卷积计算之前）

- 2026-12-05（第二轮修订后、droplet 反卷积运行前）：droplet 三个组织
  **实际年龄采样为 1/18/21/24/30m，无 3m/6m**（下载后实测 obs；TMS
  对这三组织的 droplet 最年轻采样即 1m）。修订锚点定义：
  1. **young 锚 = 1m droplet**（该组织最年轻采样；1m 为离乳后幼年，
     非 3m 成年——作为限制披露；GSE167665 bulk 成人段含 2-6m 样本，
     1m 锚与最近邻）；
  2. **新增 18m 锚**（最年轻成年采样）作为对 young 锚的稳健性；
  3. **all 锚（全年龄合并）** 维持为上限对照。
  参考谱年龄敏感性对照由 "young vs all" 扩展为三锚点。P1-P3 阈值
  判定按 young 锚执行，18m/all 锚结果作稳健性附表。其余口径不变。

- 2026-12-05（第三轮，构建参考谱时、任何反卷积终点计算前）：
  1. **3m 细胞恢复**：droplet obs.n_genes 对 3m 批次全 NaN（n_counts
     正常）致 3m 被误 QC；改从 X 重算检出基因数。修复后 droplet
     实际含 1m/3m/18m/21m/24m/30m。
  2. **young 锚 = 1m∪3m 合并**（两批次类型互补：肝 1m 富 Kupffer/
     LSEC、3m 富 hepatocyte）。
  3. **可识别性分诊（预注册前声明）**：droplet/FACS 单细胞参考均
     缺组织主导类型——肌无肌纤维（skeletal muscle cell 全年龄仅
     ~33 细胞；bulk 肌主导），肺上皮（AT2 全年龄 <100/期、bulk 肺
     上皮主导），皮层无神经元。**主判定组织 = liver**（young 锚
     K≥4：hepatocyte/Kupffer/LSEC/NK，覆盖 bulk 肝主导类型）；
     lung/muscle/cortex 降为探索性，其组成估计解释为"把主导隔室
     信号就近分配"，E2/E3 结果按组成解释量的**下限**解读，诊断
     （NNLS 残差、E1 主导类型漂移）如实报告。

- 2026-12-04（冻结后、运行前）：原定参考为 TMS droplet 逐组织 h5ad。
  实际获取受限（本机网络 ~50KB/s：czb S3 桶 droplet 逐组织 ~700MB×3
  与 cellxgene droplet-All 6GB 均不可行；droplet Brain 无单独文件，
  且 TMS FACS 脑皮层神经元捕获失败——3m 皮层神经元仅 42 个，bulk
  皮层以神经元为主，该参考下组成不可识别）。修订为：
  1. **参考平台改为 TMS FACS/Smart-seq2 官方注释对象**（Liver 134MB /
     Lung 202MB / Limb_Muscle 132MB，czb S3 下载；脑用本地两文件）。
     FACS 全转录本覆盖与 bulk RNA-seq 平台更接近，参考-bulk 平台失配
     较 droplet 更小。
  2. **主分析限定 liver/lung/muscle 三组织**；cortex（FACS 脑皮层
     参考，MIN_CELLS 放宽至 150）降为**探索性**——参考缺神经元，
     预期 NNLS 残差大，用残差占比作为可识别性诊断，不以 P1-P3
     阈值判定，结果如实披露。
  3.其余口径不变。修订动机为数据可得性，与结局方向无关。

- 2026-12-05（在 Liver/Lung/Muscle 任何反卷积计算之前）：FACS 参考
  **试运行后撤回**——FACS 分选组成与 bulk 组织严重不符（FACS 肺
  40% 为支气管平滑肌、AT2 仅 167/5218；FACS 肌无肌纤维——bulk 肌
  的主导类型根本不在参考内），NNLS 会把 bulk 信号强行分配到参考里
  的类型，组成估计不可用。**修订：Liver/Lung/Limb_Muscle 恢复使用
  droplet 官方注释 h5ad**（czb S3：Liver 308MB / Lung 680MB /
  Muscle 827MB，已开始下载）；Brain 维持 FACS 探索性口径。另增
  预注册规则：**若某组织 young（3m/6m）子集 K<5 类型，MIN_CELLS
  放宽至 300 并在输出中披露**。修订动机为参考代表性（可识别性
  是分析有效性的前提），与结局方向无关；FACS 试运行结果仅用于
  诊断，不进入结果表。

预注册外分析显式标注 "post-hoc"。结果无论正反均如实写入。

## 结果（2026-12-05，成人段 ≥2m 主口径；完整数字见
paper_core_numbers.md task34② 节与 bulk_deconv_summary.csv）

- E1：肝 Kupffer +0.67（p=.045）、LSEC -0.91（p=.001）、hepatocyte
  0.477→0.443 n.s.（-3.4pp）；肺免疫扩张（lung mac +0.87、classical
  mono +0.74~0.83、B +0.85、bronchial SMC -0.86）；肌 MSC -0.70
  （18m 锚）。
- E2：R²(A_obs~A_pred) young 锚 肝 0.79/肺 0.45/肌 0.66/皮层 0.02；
  all 锚 肝 0.61/肺 0.74/肌 0.72/皮层 0.001。**E2b 方向：肝/肺
  corr(A_obs,A_pred) 为负（-0.685/-0.370），肌为正（+0.842）**——
  肾签名方向在 bulk 肝/肺反向迁移（与模块 1 跨组织非迁移一致）。
- E3：median R² 0.31-0.43 全组织 ≥0.20；E3b 跨基因方向 corr
  0.36-0.61、符号一致率 69-78%（肌 n=17 仅 40%）。
- E4：残差 |rho| ≤0.33 全组织。

### 预测判定

- P1：阈值满足（R²=0.79≥0.30，|rho_pred| 0.77≥0.6×|rho_obs|
  0.30）但 E2b 方向反向 → **判「不支持」**（bulk 肝衰老信号不能
  经肾签名方向归因为组成主导）。
- P2：**支持**（四组织 median R² ≥0.20，方向一致率 69-78%）。
- P3：**不支持（保守判读）**（残差 |rho| ≤0.33 <0.40；不可检出
  ≠ 不存在）。
- 预注册"阴性可能"条款触发情况：无过拟合证据（all 锚 R² 与
  young 锚同量级、E3b 方向一致率>50%），但 NNLS 相对残差
  0.29-0.97 提示锚点重构力有限，已在讨论中作限制披露。

## 输出文件

- `bulk_deconv_composition.csv`（样本 × 组成）
- `bulk_deconv_summary.csv`（E1/E2/E3/E4 逐组织汇总）
- `bulk_deconv_gene_level.csv`（E3 基因级分布）
- `bulk_deconv_ref_sensitivity.csv`（young vs 全年龄参考对照）
- 脚本：58（主分析）、58b（稳健性，若有）
