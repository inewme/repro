# 预注册：GSE325735（Plesa et al., Nat Aging 2026）人成纤维细胞 OSKM/SRSF1 与小鼠 AAV-SRSF1 阳性探索

冻结时间：2026-12-19（在看到表达矩阵之前；此前只查看了 GEO 样本元数据/样本标题）。

## 目的

在独立的人成纤维细胞 cDNA 过表达筛选（GSE325735）中，检验本框架的 A 轴/M 轴/identity 读数是否给出与已有结论一致的阳性：
1. OSKM 是否使 A 轴年轻向、同时是否出现 identity cost / M 向幼稚偏移；
2. SRSF1 是否使 A 轴年轻向且 identity/M 保持（安全窗）；
3. 小鼠体内 AAV8-SRSF1（同系列 32 样本）是否在肝/脑等组织显示 A 轴年轻向且 M 不越界。

所有结果（含阴性）如实报告；不因结果调整签名、阈值或亚组。

## 数据

- GSE325735：`GSE325735_human_raw_counts.txt.gz`（807 人样本）与 `GSE325735_mouse_raw_counts.txt.gz`（32 小鼠样本）；4 个 series matrix 用于样本元数据（library_name、donor age/passage、cell line、genotype、treatment、batch、tissue）。
- 人样本为多供体成纤维细胞（供体年龄 29–94 岁等），含 WT、mTagBFP2 对照、OSKM、SRSF1 及其他 cDNA 过表达臂；小鼠为老年 AAV8-GFP vs AAV8-SRSF1（Brain/Heart/Liver/Spleen，4 vs 4）。
- 基因 ID：Ensembl → symbol 使用 NCBI `Homo_sapiens.gene_info.gz` / `Mus_musculus.gene_info.gz` 的 dbXrefs 映射（去版本号）。

## 冻结签名（不重选、不换阈值）

- **A_pan**：`results/panorgan_core_shell.csv` status=core，up 363 / dn 227（鼠→人 upper 匹配）。
- **A_kid**：`results/a_axis_signature_v3.csv` `rho_resid_age` top500 up / top500 dn（鼠→人 upper 匹配）。
- **Mmat**：`results/m_axis_gene_corr.csv` top500 正=immature、负=mature；Mmat = mean(z_mature) − mean(z_immature)（高=更成熟）。
- **identity（人成纤维细胞）**：`FIBRO_OWN`（15 基因，own_loss）与 `PLURI+PROG_EXTRA`（14 基因，prog_gain），同 scripts/37 冻结定义。
- 打分：raw counts → CPM → log1p；模块分 = 命中基因的 mean(log1p CPM) 之差（A_pan/A_kid/Mmat）或均值（own/prog）。命中数如实报告；A 轴负值=年轻向，Mmat 负值=向幼稚/去分化方向。

## 预注册分析

### 人（GSE325735）
1. **供体年龄验证**：WT 成纤维细胞（genotype=WT、cell type=Fibroblast、treatment=NT）中，donor age 与 A_pan/A_kid 的 Spearman（期望正相关）。
2. **匹配对照**：每个 OSKM 或 SRSF1 样本按 cell line + treatment dose 匹配同线 mTagBFP2 对照（优先同 passage；若同 passage 无对照则用同线同 dose 全部 mTagBFP2 并如实标注）。逐线计算 Δ = treated mean − control mean。
3. **主读数**：A_pan、A_kid、Mmat、own、prog 的逐线 Δ；跨线 pooled mean、one-sample t 检验（对 0）、符号检验；identity_cost = max(own_loss, prog_gain)，own_loss = max(0, (ctrl_own_mean − treat_own_mean)/SD_ctrl_own)，prog_gain = max(0, (treat_prog_mean − ctrl_prog_mean)/SD_ctrl_prog)，SD 优先用同线同 dose 对照，若不足 2 个样本则用全部 mTagBFP2 对照的 SD。
4. **阳性判据（预注册）**：
   - A 轴年轻向：A_pan 或 A_kid 的跨线 pooled Δ < 0 且 one-sample t 检验 p < 0.05（或 ≥2 条线同向且符号检验 p < 0.10，作为弱阳性）；
   - 安全窗：identity_cost < 0.5 SD 且 Mmat 不显著向幼稚（ΔMmat ≥ 0 或 |ΔMmat| < 0.5 SD）；
   - 同时满足记为“safe-window A 年轻向”；只满足 A 记为“A 年轻向但安全窗不满足”；都不满足记为阴性。
5. **次要/探索性**：OSKM vs SRSF1 对比；time-course 臂（1d-ON、2d-ON、3d-ON/8d-OFF、3d-ON/16d-OFF）描述性；其他 transgene 臂只作探索性分布，不纳入主判据。

### 小鼠（GSE325735 mouse）
- 按 tissue 分层，比较 AAV8-SRSF1 vs AAV8-GFP（n=4 vs 4）的 A_pan、A_kid、Mmat；Welch t 检验，报告所有组织；阳性判据：≥2 个组织 A 年轻向且至少 1 个组织 p<0.05，且无组织 Mmat 显著向幼稚（ΔMmat < 0 且 p<0.05）。仅作探索性（SRSF1 非 OSKM，老年小鼠无 young 参照）。

## 输出

`results/gse325735_human_scores.csv`、`gse325735_human_line_contrasts.csv`、`gse325735_human_summary.txt`、`gse325735_mouse_scores.csv`、`gse325735_mouse_summary.txt`（Kaggle kernel 输出后回传）。
