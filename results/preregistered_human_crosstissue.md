# 预注册：跨物种（小鼠→人）A 轴签名外测（增量 C）

冻结时间：2026-12-03（在下载完成、触碰任何结局数据之前冻结）

## 目的

鼠肾推导的 A 轴衰老签名（a_axis_signature_v3.csv，top500 |rho_resid_age|）经
one-to-one ortholog 映射到人类，检验签名得分是否随**人类供者年龄**上升。
这是"签名捕捉真实衰老程序而非小鼠数据集伪影"的最强证据类型。

## 数据（cellxgene curation API 直链，均含标准化 development_stage 年龄档）

| 数据集 | dataset_id | 细胞 | 供者 | 年龄跨度 | 组织 |
|---|---|---|---|---|---|
| Kidney（harmonized atlas） | f95d8919-1f2a-405f-8776-bfecc0ab0f3f | 194,504 | 62 | 29–76 | 肾 |
| Living donor kidney | 0bae7ebf-eb54-46a6-be9a-3461cecefa4c | 27,675 | 19 | 33–65 | 肾（健康活体供者） |
| scRNA-seq of human retina | be41a86a-b606-4b1c-8055-32f334898775 | 265,767 | 20 | 42–89 | 视网膜（神经+上皮） |

选择理由：肾 ×2 独立队列（in-domain 跨物种，签名推导组织）；视网膜
（out-of-domain 跨物种，平行于鼠脑跨组织检验）。

## 方法（口径与 11/39 脚本一致）

1. **Ortholog 映射**：MGI HMD_HumanMouse.rpt，仅取
   orthologtype="M"（人工审校）条目，mouse symbol → human symbol；
   一鼠多人的取全部对应（一票即计入）；签名基因未映射者剔除并记录数量。
2. **签名**：a_axis_signature_v3.csv 按 rho_resid_age 排序取 up/dn 各 top200
   （与 11/39 脚本 N_TOP=200 一致），映射后命中基因数写入结果。
3. **归一化**：log1p CPM（同鼠口径，10 万拷贝）。
4. **得分**：sc.tl.score_genes（ctrl_size=50, n_bins=25），
   sig_score = score(up) − score(dn)。人类基因名单独作参考基因集。
5. **年龄**：obs.development_stage 正则提取 "(\d+)-year-old"，缺失者剔除。
6. **细胞类群映射**：仅用人类官方 cell_type 宽类
   （epithelial/endothelial/fibroblast-stromal/immune；retina 用
   neuronal/non-neuronal 及主要类型），映射表在脚本中写死并随结果披露。

## 主要终点（primary endpoint）

- **供者水平**（per-donor）：每供者 sig_score 细胞均值
  （限供者 ≥200 细胞），per-dataset Spearman vs 年龄。
- 判定阳性：同方向且 p<0.05；两肾队列方向一致性单独报告。

## 次要终点（secondary endpoint）

- 细胞类型水平：每类型 ≥150 细胞时 Spearman vs 年龄；
  加权 rho（按类型细胞数加权，同 11 脚本口径）。
- 供者数 <10 的 dataset 不做供者水平主终点（retina n=20 仍可做）。

## 预测（冻结）

1. 两个独立人类肾队列 per-donor Spearman 均为正，至少一个 p<0.05。
2. 视网膜神经元类得分随年龄正相关（out-of-domain 平行于鼠脑结果）。
3. 类型水平模式：上皮/基质类型正相关；免疫系允许例外（与鼠先例一致）。

## 不测项（诚实声明）

- M 轴坐标：人类基因名向鼠 scVI 模型投影不可靠（输入空间正交），
  本增量仅测签名得分轴，不做 scArches 投影。
- 性别分层：人类供者性别与年龄在此样本量下混淆风险高，仅作探索性
  post-hoc（若有足够供者数），结果标注 post-hoc。

## 修订记录（仍在触碰结局数据之前）

- 2026-12-03：MGI HMD_HumanMouse.rpt 已从 MGI 官网下架
  （/downloads/reports/ 目录确认仅剩 HMD_HumanPhenotype.rpt）。
  替代源改为 **Ensembl BioMart（jun2026 归档，Ensembl 116）
  ortholog_one2one**（17,135 对），文件
  data/raw/human/biomart_human_mouse_orthologs.tsv。
  口径更严（严格 one-to-one），其余不变。
- 2026-12-04：实现层修订（8GB 内存约束，结局数据尚未计算——此前三次
  运行均在打分前 OOM 崩溃）：sc.tl.score_genes 内部 _sparse_nanmean 对
  gene_pool 子集做两次全量拷贝（NaN 检查），kidney_harmonized
  （194,504 细胞 × 15,314 ortholog pool ≈ 2.7 亿非零元）下超内存。
  改用逐位等价的低内存实现：利用列均值逐列独立性，在全矩阵上一次性
  计算列均值后按 pool 列索引取值（等价于对子集求均值）；基因分箱
  （rank//n_items）与控制基因抽样（np.random.seed(0) 起始的全局 RNG
  序列、逐 bin sample(ctrl_size)）复刻 scanpy _score_genes_bins 原逻辑；
  score = mean(gene_list) − mean(control) 的小集合列子集直接用 scipy。
  终点定义、ctrl_size=50、n_bins=25、per-donor/cell-type 聚合口径不变。

## 事后（post-hoc）分析约定

任何预注册外分析须显式标注 "post-hoc"。结果无论正反均如实写入论文。

## 结果（2026-12-04，脚本 54）

- 映射命中：签名 up 167-177/200、dn 154-161/200（各数据集 var 交集），
  ortholog pool 15,314-16,213。
- 数据过滤（如实）：harmonized 剔 20,018 无年龄细胞（57 donors 计入主终点）；
  livingdonor 无缺失（18 donors）；retina 剔 149,852 无年龄细胞
  （16 donors，42-89y）。
- **主要终点（per-donor Spearman）**：
  - kidney_harmonized：rho = **−0.243**，p = 0.068，n = 57（反向边缘）
  - kidney_livingdonor：rho = +0.324，p = 0.189，n = 18
  - retina：rho = **+0.580**，p = 0.019，n = 16
- 预测核对：
  - **P1 未兑现**：两肾方向不一致（−0.243 vs +0.324），均 p>0.05。
  - **P2 兑现**：retina 供者级 +0.58（p=0.019）；细胞级 neuronal_neuroecto
    +0.070（p=5.1e-101，n=91,710）与 other（非神经元）+0.115（p<1e-71）
    同向，weighted +0.080。
  - P3 部分反向：harmonized epithelial +0.077***、endothelial +0.105***
    符合预期，但 fibroblast_stromal **−0.097*** 反向**；livingdonor
    epithelial −0.028**、immune +0.223***。
- 诚实解读（post-hoc 解释，已标注）：两肾失败的候选来源——
  (a) harmonized 为多研究融合 atlas，含疾病状态；fibroblast_stromal
  显著负漂移与 CKD 纤维化驱动的细胞状态混淆一致（衰老与疾病
  在此队列不可分）；(b) 年龄跨度 29-76 含大量中年个体，而签名
  推导自老年（≥12m）小鼠肾；(c) livingdonor/retina 供者数 18/16
  功效有限。视网膜（健康供者、42-89y、跨组织外测）阳性支持签名
  捕捉真实衰老程序；肾 in-domain 不复制如实报告为部分兑现。
- 图：figures/fig_human_validation_v1.png（三面板供者级散点）。
