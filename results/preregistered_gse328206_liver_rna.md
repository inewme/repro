# 预注册：增量 A——人肝衰老（GSE328206）A 轴签名供者级外测

冻结时间：2026-12-04（在计算任何签名得分/结局统计之前冻结；此前仅探查
四个对象的 obs/var 元数据结构与年龄档分布）

## 目的

肾（鼠）推导 A 轴衰老签名（a_axis_signature_v3 top200 up/dn，54 脚本口径）
在人肝衰老单细胞数据上做供者级外测。与增量 C（肾×2 + 视网膜）构成
跨物种验证的第三组组织：肝 out-of-domain 跨组织 + 免疫亚型极丰富
（Kupffer/LSEC/MoMF/LAM/cDC/pDC/T/ILC/NK），并将年龄覆盖推进到
geriatric（≥80 岁档）——检验签名在最高龄人组织中的表现。

## 数据（Kaggle 中转提取，sha256 已验证）

| 对象 | 细胞 | 年龄档 | 亚型注释列 |
|---|---|---|---|
| Kupffer.h5ad | 28,246 | young/mid_age/old/pre_geriatric/geriatric | celltype_sub（Kupffer/LSEC-like/Kupffer cycling/LAM） |
| endothelial_Kupffer02.h5ad | 36,385 | 同上 | endo_subcluster（LSEC/MV portal/MV central/Kupffer-like/LSEC cycling） |
| myeloid.h5ad | 33,741 | 同上 | celltype_myeloid（Kupffer/MoMF/LAM/cDC1/Neutrophil/pDC/Kupffer cycling） |
| T_ILC.h5ad | 11,903 | 同上 | celltype_T（CD8T/CD4T/Treg/iNKT/ILC1/NK/gdT/neutrophil） |

- 年龄为**分档变量**（无数值年龄）：序数编码
  young=1 < mid_age=2 < old=3 < pre_geriatric=4 < geriatric=5
  （Spearman 只用秩，序数编码充分；档位间距未知如实披露）
- 供者 = sample（每对象内一人一档，如 geriatric_5）
- 两性均有（各对象 4,732-20,669 细胞/性别）

## 方法（口径与 54 脚本一致）

1. **Ortholog 映射**：BioMart jun2026 one2one（同 54），签名 up/dn
   各 top200 映射人类 ortholog，命中数写入结果。
2. **归一化**：对象 X 为 counts → log1p CPM（同鼠口径）。
3. **得分**：score_genes_lowmem（54 脚本同款低内存等价实现，
   ctrl_size=50, n_bins=25，gene_pool=全部命中 ortholog），
   sig_score = score(up) − score(dn)。
4. **QC**：仅剔除作者标记 doublet（predicted_doublets/is_doublet=True），
   其余沿用作者处理（已 QC），不额外过滤。
5. **主要终点**：per-donor（sample）sig_score 细胞均值（≥200 细胞）
   vs 年龄档序数的 Spearman，逐对象报告。
6. **次要终点**：作者亚型注释列逐亚型（≥150 细胞且覆盖 ≥3 档）
   Spearman + 按细胞数加权 rho（11/54 口径）。
7. **post-hoc 探索**：性别分层供者级 Spearman（两性供者数足够时），
   显式标注 post-hoc。

## 主要预测（冻结）

- P1：巨噬谱系对象（Kupffer 或 myeloid）per-donor 正相关
  （rho>0）且 p<0.05——增量 C 视网膜先例（+0.58, p=0.019）与
  框架"肝平台期 A 轴上行"（脚本 22 肝 bulk rho=0.804）的外推。
- P2：内皮（endothelial 对象，LSEC 为主）正相关。
- P3：T/ILC 允许例外（免疫成熟轨迹不锁定，鼠/人先例一致）。
- 诚实声明：增量 C 中两肾供者水平未兑现预测——本预注册预测若
  失败，无论正反均如实写入论文；肝免疫富集构成与肾/视网膜不同
  （Kupffer 为主），结果不可强行外推。

## 不测项（诚实声明）

- M 轴：人基因名向鼠 scVI 模型投影不可靠（同增量 C 的排除理由），
  本增量只测签名得分轴。
- ATAC（archR 28GB matrix / snATAC 70GB）：本地不落盘；如需
  13/14 脚本口径的人肝漂移峰分析，另行远程内核方案（增量 B，不在
  本预注册范围）。
- 数值年龄缺失：无法做连续年龄回归，序数档位为唯一口径。

## 修订记录（仍在触碰结局数据之前）

- 2026-12-04（冻结后、任何得分计算前）：**物种更正**。var_names 实测
  为小鼠基因符号（Xkr4/Gm1992/Gm37381，Gm=小鼠特有命名），GSE328206
  为**小鼠**肝脏衰老研究（年龄档 young→geriatric 为小鼠生命阶段，
  此前误判为人类供者）。修正：ortholog 映射步骤取消，签名直接以
  小鼠符号使用；gene_pool 改为全 var 基因宇宙（score_genes 标准口径，
  同 11/39 脚本）。主要终点/次要终点/QC/序数档位编码/预测方向全部
  不变；"out-of-domain 跨组织"属性不变（签名仍推导自鼠肾）。
  揭示此错误的运行（全部得分为 NaN 未产生任何统计）不计为结局数据。

## 事后（post-hoc）约定

预注册外分析显式标注 "post-hoc"，结果无论正反均如实写入论文与
paper_core_numbers.md。

## 结果（2026-12-04，脚本 52）

- 签名命中（鼠符号直用）：up 188-196/200，dn 184-196/200；
  doublet 剔除后 Kupffer 28,246 / endothelial 32,210 / myeloid 33,741 /
  T_ILC 11,903 细胞。
- **主要终点（per-donor Spearman vs 年龄档序数）**：

| 对象 | n donors | rho | p |
|---|---|---|---|
| kupffer | 38 | −0.288 | 0.080 |
| endothelial | 40 | **−0.395** | 0.012 |
| myeloid | 38 | **−0.449** | 0.005 |
| t_ilc | 14 | +0.313 | 0.275 |

- 预测核对：P1（巨噬谱系正相关且 p<0.05）**未兑现且反向**
  （myeloid 显著负、kupffer 边缘负）；P2（内皮正相关）**未兑现且
  反向**（−0.395, p=0.012）；P3（T/ILC 允许例外）方向性一致
  （+0.313 正但 ns）。
- 亚型水平（细胞级 Spearman）：负向集中于组织驻留巨噬/内皮
  （Kupffer −0.101***、LSEC −0.128***、Kupffer-like doublet −0.261***）；
  正向集中于 NK +0.204***、ILC1 +0.100***、MoMF +0.098***、gdT +0.101*。
- 诚实解读（post-hoc 解释）：鼠肝巨噬富集区室中肾推导 A 签名随年龄
  **下降**——跨组织迁移图谱就此完整：脑（+，27/35 脚本）、视网膜
  （+，54 脚本）、肾×2（供者级失败，疾病混淆）、肝巨噬/内皮
  （显著反向，本预注册）。结论：A 轴不是普适衰老程序，其跨组织
  可迁移性是**区室依赖**的——神经外胚层与上皮-基质区室可迁移，
  组织驻留巨噬/肝内皮区室与肾推导轴方向相反（提示肝驻留巨噬
  衰老程序与肾/神经差异显著，或该数据集的组成/批次效应贡献）。
  与脚本 22 的"肝平台期 MACA 肝签名 rho=0.804"并不矛盾：肝自身
  衰老签名上行 ≠ 肾推导轴在肝可迁移。两肾失败 + 肝反向纳入后，
  论文跨物种声明须限定为"区室依赖的部分迁移"。
- 局限：年龄仅序数档（无数值年龄）；本数据集富集分离（巨噬/T-ILC
  分对象）与整肝组成不同；geriatric 档测序深度与组成漂移无法排除。
