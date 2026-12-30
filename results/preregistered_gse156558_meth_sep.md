# 预注册：task43——GSE156558 表观-转录层分离检验（自然老年底物单周期 OSKM）

冻结时间：2026-12-08（冻结 kernel 推送前；此前仅审计 SOFT 元数据与
cov 文件头结构，未做任何生物学分析）。

## 数据

GSE156558 超系列（PMID 35235716，"Multi-omic rejuvenation of
naturally aged tissues by a single cycle of transient reprogramming"，
Berenguer-Llergo / Parc Taulí）：

- **WGBS 45 样本**（GSE156557?，suppl RAW.tar）：组织 {pancreas,
  spleen, liver} × 条件 {Young_untreated: 13 周, Old_untreated:
  52-54 周, Old_OSKM.treated: 55 周龄 + dox 1 周 + 恢复 2 周}；
  逐组织 n = 5/5-6/5，全雌（无性别混杂）。
- **胰腺 RNA 13 样本**（GSE155740，同批动物）：条件同上，n 待
  kernel 阶段 1 schema 确认（suppl 结构未审计）。
- 诚实标注：52-54 周 ≈ 12 个月龄，为论文所称 "naturally aged"
  （自然老化、非早衰模型），但按小鼠寿边界径属中年偏老，非
  18-24 月真老年——判读与局限段如实。

## 预测（框架级）

- 甲基化层：单周期 OSKM 后表观年龄回落（文献预期，阳性方向）。
- 转录 A 轴（panorgan core 口径）：不动或应激性老向移动
  （task35①③⑥、36、37、41 四路一致的预测）。
- **分离判读（主）**：甲基化 age-axis 回落 + 转录 A 轴不回落
  = "复位读出依赖测量层"成立；两者均不回落 = 该数据集重置
  叙事全面失败（对框架同样有含金量）；A 轴显著回落 = 框架
  受挑战，如实报告。

## 冻结分析口径

1. **甲基化 age-axis（数据内构造，不依赖外来时钟系数）**：
   - 特征：全基因组 CpG methylation = meth/(meth+unmeth)（cov
     格式列序在阶段 1 机械确认）；过滤覆盖 <5 reads 的位点和
     共享 <40/45 样本的 CpG；缺失插补组均值。
   - 构造：逐 CpG 漂移向量 d_g = mean(meth|old_ctrl) −
     mean(meth|young_ctrl)（逐组织内部构造）；样本得分
     s_i = Σ_g (x_ig − mean_young_g)·d_g / Σ_g d_g² → young≈0、
     old≈1 天然归一。
   - 主检验：逐组织 Old_OSKM vs Old_untreated 的 s Welch 双侧 +
     回落幅度 R = (s_old − s_OSKM)/(s_old − s_young)。
     **判据：R ≥ 0.30 且 p < 0.05 → 该组织甲基化年龄重置**；
     ≥2/3 组织达标 → 甲基化重置成立（合并组织逐组织 Δ 报告）。
   - 次级（冻结）：R 的组织差异；CpG 子集分解（启动子/CGI vs
     远端，用 start 坐标 ± 简单规则——若无注释则只报全基因组）。
2. **转录 A 轴（GSE155740 同批动物）**：
   - 签名 = panorgan core（本地 up 363 / dn 227，鼠源直配）；
     log1p CPM，z 均值打分（task36 肝 bulk 口径）；重叠数如实。
   - 主检验：Old_OSKM vs Old_untreated 样本级 ΔA_sig，Welch
     双侧（n 小如实）。
   - **判据（与 task37/41 一致）**：|Δ| ≤ 0.05 → 不重置；
     0.05 < |Δ| ≤ 0.15 → 部分；|Δ| > 0.15 → 重置/老向按符号
     判读。显著向年轻（负向）且过阈 = A 轴重置（框架受挑战）。
3. **分离判读（预注册主结论）**：甲基化重置成立 + A 轴不重置
   （|Δ|≤0.15 且不显著负）→ "表观-转录层分离"支持；其余组合
   如实判读。
4. **schema 适配仅限机械性**（cov 列序、RNA counts 方向/条码、
   基因大小写）；非机械性偏差显式 post-hoc 标注。
5. **已知局限（冻结即披露）**：n=5/组小样本；52 周中年偏老；
   age-axis 为数据内监督构造（无独立验证集，ctrl 内 leave-one-out
   敏感性次级报告）；单周期短程方案与 SVZ/Sun 持续诱导不可比
   （判读边界）；RNA 侧仅胰腺（肝脾为甲基化-only 参照）。

## 诚实约定

正反均入 paper_core_numbers.md 与预测矩阵（P17）；kernel 全部
输出存 results/ 留档；本预注册与结果同 commit；机械 bug 链如实
记录。

## 执行记录

- 审计 v1（Range 跳读 tar header）：entries 解析 bug（fsize 偏移
  错位）→ 只见 1 entry；v2 直接下载 1GB tar 全列（45 members +
  命名结构）；v3 修 gzip.GzipFile(fileobj=)（gzip.open 不接受
  fileobj）→ SOFT 元数据确认 Old_OSKM.treated 条件、年龄、单
  周期方案；45 cov.gz 已落 kernel working（挂载 slug
  task43-meth-audit-v3）。cov 行级格式与 RNA suppl schema 在
  冻结 kernel 阶段 1 确认。
- 冻结 kernel v1-v4 机械 bug 链：v1 签名占位符未命中（NameError）、
  v2 kernel_sources 挂载路径未命中（改全树 glob + 公开 API 直链
  兜底）、v3 den_tot/denom_tot 拼写（全基因组流式解析已验证跑通
  21 染色体后死于汇总行）、**v4 收官**。另：pull 脚本 slug 未
  更新导致一次误判"云端旧代码"（乌龙，非 kernel 问题，如实记录）。
- RNA 侧机械失败链：RPKM 矩阵 index 为纯数字 ID——矩阵内无
  符号列（探测 hit=0）；Entrez 映射仅 9/590 签名命中（≈随机水平，
  打分无效）；Ensembl REST symbol lookup（syms 批量）v9-v11 持续
  400（参数/拼接多形式均失败）→ **RNA A 轴主检验 NOT-TESTABLE
  （签名映射工具失败，非生物学结果），如实披露**。

## 结果记录（2026-12-08，kernel task43-frozen v4 + v6/v8-v11 RNA 修复尝试）

- **甲基化 age-axis（主检验）：SUPPORTED（2/3 组织重置达标）**。
  数据内构造（young≈0/old≈1 归一，分半 CpG 敏感性 spearman
  0.9995，ctrl LOO 最大漂移 ≤1.06）：
  | 组织 | s_young | s_old | s_OSKM | R 回落 | p(welch) |
  |---|---|---|---|---|---|
  | 胰腺 | 0.290 | 0.932 | 0.763 | 26.3% | 0.195（方向一致，未显著） |
  | 脾 | 0.112 | 1.328 | 0.804 | **43.1%** | **0.011 ✓** |
  | 肝 | −0.402 | 0.741 | 0.247 | **43.2%** | **0.0003 ✓** |
  单周期 OSKM（dox 1 周 + 恢复 2 周）后表观年龄轴回落 40%+（脾/肝），
  胰腺同方向（n=5 功效不足）。
- **RNA A 轴：NOT-TESTABLE**（见执行记录——RPKM index ID 体系
  无法映射到签名符号，9/590 命中为无效打分；dA=0.341 p=0.24 的
  9 基因读数不作为判读依据）。
- **分离判读（预注册主结论）：单侧成立**——表观层"单周期 OSKM
  回落表观年龄"在自然老年（52-54 周）小鼠多组织确认（与文献
  一致）；转录 A 轴侧因数据 ID 体系不可映射无法检验。框架预测
  "甲基化重置 + 转录不重置 = 测量层分离"的**表观半边得到独立
  数据集支持**，转录半边记 not-testable。
- 局限（冻结即披露 + 如实）：52-54 周为中年偏老；age-axis 为
  ctrl 内监督构造（无外部钟验证）；R=43% 的回落幅度与文献时钟
  口径不可直接比较；RNA 侧仅胰腺且 RPKM 已归一（即使映射成功
  与 sc A 轴口径也有差异）。
- P17 判定：**部分**（表观半边支持、转录半边 not-testable）。
