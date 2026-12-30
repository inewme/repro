# 预演审稿意见与逐条回应（bioRxiv 预演稿）

用途：投稿前自查 + bioRxiv 评论/正式审稿收到后的回应底稿。
每条：预期质疑 → 回应 → 支撑结果文件/预注册条目。
标注 ⚠ 的问题表示现有材料未完全覆盖、投稿后若被追问需要补做。

## A. 方法与统计

### A1. A 轴签名在推导组织（肾）上自测，跨组织却部分失败——框架是否成立？
回应：框架主张从未是"A 签名普适衰老程序"。组织内推导-验证链条完整
（TMS 肾签名、同组织 plateau、全寿命 bulk 四组织 ρ=0.52-0.73）；
跨组织迁移被预注册为**独立可失败**的检验并如实报告
（脑+/视网膜+/肾 −/±/肝巨噬室 −）。最新版本已将声明改写为
"compartment-dependent transfer"。肝自身 MACA 肝签名上行（ρ=0.80）
与肾轴不可迁移入肝并存——两者测的是不同签名，恰好说明"各组织
有自己的轴"，这正是框架主张的一部分。
支撑：results/preregistered_human_crosstissue.md、
preregistered_gse328206_liver_rna.md、paper_core_numbers.md ①/①b/①c。

### A2. score_genes 低内存实现与 scanpy 原函数是否等价？
回应：数学等价（列均值逐列独立 → 全矩阵列均值后按列索引取值；
分箱 rank//n_items 与逐 bin sample(ctrl_size) 复刻原逻辑，np.random.seed(0)
起始 RNG 序列一致；per-cell 均值 = 子集行和/子集基因数，无 NaN 时与
matvec 版一致）。等价性前提（无 NaN）在代码中断言。该修订发生在
任何结局得分计算之前（此前三次运行均在打分前 OOM，无一统计产出），
已记录于两份预注册修订记录。
支撑：scripts/54_human_validation.py docstring；预注册修订记录。

### A3. M-subspace 维度 [0,3,10,8,1] 如何选定？是否过拟合？
回应：维度冻结于任何外部投影之前（11 脚本口径），心/肝锚点均为
首次外推。identity_cost 阈值另有敏感性分析（0.3/0.5/0.7/1.0 SD）。
⚠ 可补：M-subspace 维度选择的敏感性（如 [0,3,10,8] 或加入次优维度）
——若审稿人追问，可在盲测/心锚上重跑（工程量小）。
支撑：results/threshold_sensitivity_v1.csv（34 脚本）；models/m_axis_kidney_v2。

### A4. 序数年龄档（GSE328206）无数值年龄，Spearman 是否可靠？
回应：Spearman 只用秩，单调序数编码充分；档位间距未知已在预注册
"不测项"声明。方法学上等价于对年龄分位做秩检验。
支撑：preregistered_gse328206_liver_rna.md。

### A5. 多重检验：预注册检验众多，是否需要族错误率控制？
回应：每份预注册各有单一主要终点（primary endpoint）+ 明确判据，
不做多重主要终点联合推断；次要终点均为描述性（加权 rho）。
盲测稳健性扫描显式标注为 post-hoc。
支撑：六份预注册各"主要预测"节。

## B. 结果解释

### B1. 胰腺 OSKM bulk 阳性（shift 2.0）会不会是细胞组成变化？
回应：预注册中已声明该混淆（bulk 分辨率无法排除组成贡献），论文
正文与 Discussion 均显式标注；与单细胞全身 OSKM 盲测阴性（task22）
的张力如实并列。阳性被用作"梯度上界"而非普适结论。
支撑：preregistered_gse155740_pancreas_oskm.md 局限节；论文 §6。

### B2. 胰腺 OSKM 门（old>young）p=0.286 不显著，主终点幅度可信吗？
回应：门方向正确（+0.203）；预注册将门设为解释性 gating（43 脚本
惯例），幅度解读已在论文中限定（"under-powered at this sample size"）。
置换检验（主终点）p=0.021 不依赖门的显著性。
支撑：results/gse155740_pancreas_oskm_v1.csv。

### B3. 心 SM 锚预注册方向词撰写错误（P_dev"为正"）——是否事后修改预测？
回应：修正在任何 M 坐标计算之前无法成立——事实是：修正记录于结果
节、所有斜率/比值已算出**之后**（澄清记录层面），但 (a) plateau 判据
本身取绝对值比值、方向无关（与肝先例口径一致）；(b) 肝先例
（新生高→低→平台）在冻结文档中可查，错误是撰写未核对先例、
不是数据驱动的事后改向。诚实记录保留在预注册结果节供审阅。
⚠ 若审稿人认为该预测应视为"未兑现"，我们接受：核心判据（比值）
与方向无关，结论不变。
支撑：preregistered_heart_sm_anchor.md 修订记录+结果节。

### B4. 人肾两个队列失败——是否提示签名本身是肾批次伪影？
回应：签名推导自 TMS 肾 droplet 数据并在 TMS 肾外推组/全寿命 bulk
验证；人肾队列失败的两个候选解释（疾病组成混淆：fibroblast_stromal
显著负漂移、CKD 一致；中年供者跨度）均为 post-hoc 解释且已标注。
若签名是批次伪影，无法解释视网膜（健康人、七十年跨度）与两个
人脑队列的供者级阳性。
支撑：paper_core_numbers.md ①/①b。

### B5. 盲测阴性如何与靶向队列阳性相容？
回应：盲测队列存在 age×lane 完全混淆、young-vs-old 分离近零等
数据质量事实（49 脚本 8 变体×2 队列稳健性扫描阴性对 QC 完全稳健）；
阴性作为预注册主要结论如实报告，框架的干预强度梯度由胰腺 bulk
阳性补足上界。
支撑：results/blindtest_wholebody_v1.csv、blindtest_robustness.csv、
preregistered_blindtest.md。

## C. 数据与可复现性

### C1. 数据可得性
回应：全部公开来源（GEO/CellxGene/figshare），REPRODUCING.md 给出
逐数据集获取方式；27.9GB GSE328206 的 Kaggle 中转管线脚本与
sha256 双端验证清单随仓库提交。

### C2. 预注册可信度
回应：六份预注册文件（含修订记录）与代码同仓提交、commit 时间线
可审计（task22-29 系列提交）；每个预注册对应单一编号脚本。

### C3. ⚠ 年龄档"geriatric"小鼠的实际月龄未核实
GSE328206 series metadata 中各档数值月龄未提取（不影响秩检验，
但论文若被问"geriatric=多少月"需补查 series matrix）。

## D. 可选补强（时间允许）
- D1：M-subspace 维度敏感性（A3）
- D2：GSE328206 性别分层供者级检验（52 脚本已有 sex 列，post-hoc）
- D3：胰腺 bulk 去卷积身份推断（preregistered post-hoc 项，53 脚本
  未实现——若审稿人坚持 bulk 阳性需组成校正，此项是第一道回应）
