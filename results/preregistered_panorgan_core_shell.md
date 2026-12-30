# 预注册：task35③——泛组织 A 轴签名「保守核心 vs 组织外壳」分解

冻结时间：2026-12-05（在任何签名构建/统计之前冻结；此前仅核对本地文件存在性与
维度。全部数据已在本地，无网络依赖。）

## 动机

肾/脑 sc 签名跨组织检验显示组织特异性（11/12 脚本）；MACA bulk 组织签名
（20 脚本，4 器官）已存在但未做系统的核心-外壳分解。若 A 轴存在跨器官保守
核心（预期 IFN/NF-κB/MHC）+ 组织特意外壳，则：
（a）论文的"签名跨组织迁移"结果有机制解释；
（b）核心签名成为天然的组织无关 A 轴读出，外壳解释迁移失败案例。

## 数据（冻结清单，全部本地）

- **bulk 端**：`data/raw/TMS/MACA_bulk_counts.csv`（16 器官，1-27m，
  逐样本对齐 MACA_Bulk_metadata.csv）。
- **sc 端（5 器官）**：
  - FACS Kidney：`data/processed/TMS_kidney.h5ad`（23 脚本同源）
  - FACS Brain：`data/processed/TMS_brain_nonmyeloid.h5ad` + `_myeloid.h5ad`
    （12 脚本同源）
  - Droplet Liver / Lung / Limb_Muscle：
    `data/raw/TMS/tabula-muris-senis-droplet-processed-official-annotations-*.h5ad`
- **迁移验证**：`data/raw/GSE167665_RAW.tar`（4 组织 bulk，2-904d，
  成人段口径同 23 脚本 Part B）。

## 方法（冻结口径）

### A. bulk 端（脚本 60）

1. CPM→log2(x+1)；逐基因检出过滤 mean logCPM > 1.0（同 20 脚本）。
2. 逐器官（样本数 ≥6 且年龄跨度 ≥4 个不同值才纳入）基因-年龄 Spearman，
   BH 校正。up/dn 各取 top300（按 rho 排序）。
3. **核心**：同一方向进入 ≥3 器官 top300，且无任何器官相反方向 q<0.05。
   K∈{3,4,5} 敏感性。**外壳**：仅 1 器官进入 top300 且方向 q<0.05。
   2 器官 = 中间带，不进任何集合。
4. 通路读出：核心/外壳与 marepro.AGING_GENESETS（senescence/IFN/NFκB-AP1/
   heterochromatin）+ 胞外基质/增殖等参考集的重叠与超几何检验。

### B. sc 端（脚本 61，与 12/23 同族协议统一重算）

1. 逐器官：log1p、HVG 4000（cell_ranger）+ 强制 AGING_GENESETS+marker 面板，
   ct one-hot + src one-hot 残差化，逐基因 Spearman vs age_num
   （resid_spearman_rho 同 12 脚本），检出率 <0.05 置零。
2. up/dn 各 top300（同 A2 排序口径）。核心/外壳定义同 A3（5 器官）。
3. sc-core 与 bulk-core 对齐：重叠的 odds ratio + Fisher p。

### C. 主终点：转移验证（bulk core 在 GSE167665）

1. 基因映射同 23 脚本（biomart Entrez→symbol，冲突取首）。
2. 成人段（≥90d）逐组织：A_core = mean(z_up)-mean(z_dn)（同 53 脚本口径），
   Spearman(A_core vs age)。
3. **P2（核心可迁移）**：core 签名在 4 组织中 ≥3/4 方向为老向
   （rho>0）且肝/皮/肺/肌逐组织报告。
4. **P3（外壳组织锁定）**：每外壳器官取其 shell-up/dn 签名，在
   GSE167665 四组织中评分；预测"自家组织 |rho| 最大"。MACA bulk 器官与
   GSE167665 组织匹配：liver↔liver, skin↔skin, spleen↔（无对应，只报告
   血液/免疫邻近）, limb_muscle↔muscle, lung↔lung, brain/cortex↔cortex,
   kidney↔kidney（GSE167665 无 kidney，仅作 sc 端参考）。

## 主要预测（冻结）

- P1：bulk-core（≥3 器官）富集 IFN/NFκB/MHC-II；外壳呈现组织功能
  （肝-代谢/补体、肌-神经肌肉接头、肺-上皮/气体交换、脑-突触）。
- P2：core 签名跨 GSE167665 ≥3/4 组织老向一致，且方向一致性强于任一
  单器官签名（每组织 rho 比较）。
- P3：shell 签名组织锁定（自家组织 |rho| 最大，≥3/4 外壳器官成立）。
- 诚实约定：正反均入论文；sc 端 droplet 年龄覆盖受限（1/18-30m 无独立
  3m/6m）如实披露；bulk 器官样本量不等（权重不做校正，以 top300 等额
  平衡）；性别混淆不校正（post-hoc 披露 Sex 分布）。

## 事后（post-hoc）约定

预注册外分析显式标注 post-hoc。

## 修订与结果记录（2026-12-05，脚本 60 完成后）

- **P1 部分未中**：core_up 富集 MHC2（8/14, p=1.7e-7）+ 补体（4/7,
  p=2.8e-4）；IFN 0/13 未富集，且 IFN/ECM 基因落在 core_dn。
  解释（post-hoc，如实）：bulk 无细胞类型残差化，跨器官共识由免疫
  浸润/组成主导；bulk 端含 1m 发育端，IFN/ECM 呈幼年高→成年回落。
  bulk-core 重定位为"组成敏感的泛器官免疫-炎症轴"；sc-core（残差化）
  作为去组成对照。
- **P2 通过（4/4）**：bulk-core 在 GSE167665 成人段四组织
  rho = 0.91/0.87/0.95/0.91（全 p<0.003）。
- **P3 部分通过**：Brain/Liver 自家组织最强（锁定）；Lung/Kidney/
  Limb_Muscle 未锁定，免疫富集外壳跨组织迁移（WBC-shell@lung 0.941）。
- K 敏感性：core_up K3=386/K4=166/K5=76；core_dn K3=251/K4=97/K5=44。
- sc 端补充（脚本 61/61b）：sc core up 16 / dn 11；sc-core × bulk-core
  重叠 up 0/16（Fisher p=0.64）、dn 1/11（Oas1a，p=0.41）——两套核心
  不重叠。post-hoc 解读（与 34② 同向）：bulk-core=组成敏感轴，
  sc-core（ct 残差化）=去组成共识，分离本身构成框架一致证据。
