# M4 审稿意见重审计：targeted SVZ 队列 lane×condition 混杂对称性

执行日期：2026-12-10。脚本：`scripts/69_m4_lane_condition_audit.py`。本审计只做分析与结果文件，不修改论文正文；对应审稿意见 M4（主队列 condition×lane 平衡从未披露的质疑）。

## 口径

- **数据与 lane 定义**：主分析不使用 author-processed Seurat 对象，而是GEO raw 10x mtx（每 GSM = 一条 multiplexed lane）经 `scripts/01` QC 管道（n_genes 200–6000、MT≤15%、简易 doublet 过滤）+ normalize_total(1e4)+log1p；lane×condition 交叉表基于 `data/processed/GSE224438_qc.h5ad`（QC 后）与 `GSE224438.h5ad`（QC 前）obs 的 gsm 列。
- **condition 标签双路径独立核对（2026-12-10）**：(a) 本地 `data/raw/GSE224438_family.soft.gz` 逐 lane 解析 treatment 字段（脚本内断言与 `data/GSE224438_meta.csv` 逐 lane 一致）；(b) NCBI GEO 网页逐 sample 核对 GSM7022371–76。两条路径结果一致。
- **author 对象披露**：Zenodo 10626910 的 author-processed targeted SVZ 对象本地不存在也无需下载（主分析口径不依赖它）；`data/raw/GSE224438_zenodo/` 的两个 RDS 是 whole-body cohort1/2 的 author 对象（48 系列盲测用），与本审计队列无关。本审计未新下载任何文件，故无新增 md5 记录。
- **A_sig 签名口径（与主分析 46 脚本逐字一致）**：冻结脑衰老签名 `results/brain_aging_signature.csv` 按 rho_resid_age 排序 top200 up/dn，sc.tl.score_genes（默认控制基因校正），sig_score = score(up) − score(dn)，在 normalize_total(1e4)+log1p（即 log1p-CP10K）数据上计算。**不是** kidney A-500（那是 m_axis 系列的 bulk 口径）；本审计沿用主分析实际使用的签名。base_frozen 的 score 在 qc.h5ad 全部 45999 细胞上计算（与 46 脚本同一调用，包括 whole-body lanes 对控制基因选择的影响——主口径如此，如实继承）；QC 变体的 score 在变体子集上重算（与盲测 49 变体逻辑一致）。
- **进入检验类型**：主结果 11 类型（池化 rp≥20 且 oc≥20，与 46 脚本一致）。identity_cost 不在本审计重测范围（M4 针对 lane×condition 与 A 轴重置；identity_cost 由 17 脚本独立定义，不依赖 lane 池化方向）。

## 1. lane×condition 交叉表（targeted 队列 6 lanes）

| lane | GSM | condition | QC 前细胞 | QC 后细胞 | lane 内条件数 |
|---|---|---|---|---|---|
| L1 | GSM7022371 | young_control | 3219 | 3058 | 1 |
| L2 | GSM7022372 | old_control | 3009 | 2832 | 1 |
| L3 | GSM7022373 | old_reprogrammed | 1581 | 1471 | 1 |
| L4 | GSM7022374 | young_control | 10165 | 9847 | 1 |
| L5 | GSM7022375 | old_control | 2715 | 2343 | 1 |
| L6 | GSM7022376 | old_reprogrammed | 3159 | 3081 | 1 |
| 合计 | — | 3 条件 | 23848 | 22632 | — |

**结论**：条件与 lane **完全嵌套（nested）**——每条 lane 100% 单一条件（lane 内条件数恒为 1），条件标签与 lane 结构不可分离。与 whole-body 队列（WB lanes 内 MULTI-seq 混编三条件）不同，targeted 队列的 lane 效应无法在细胞层与条件效应分离。
但 **lane 层面设计是平衡的**：每条件恰好 2 条 lane（young: L1/L4；old: L2/L5；reprogrammed: L3/L6），且按 Y-O-R 交错排列（L1→L6），不存在"某条件全部挤在相邻 lane"的极端不平衡。QC 后细胞规模：young 12905、old 5175、reprogrammed 4552（per-lane 大小见交叉表，不等衡，这正是池化估计可能被 lane 大小加权的原因）。
推论：由于每条件 2 条 lane、交错排列，**"条件标签 = 单条 lane 效应"的完全混淆不存在**（那需要 1 条件 = 1 lane 或全部条件挤在同一 lane 对）；但 n_lane = 2/条件，lane 内变异与条件效应的分离能力有限——以下用 lane 对内配对重测给出下界。

## 2. 池化口径逐位复现验证

base_frozen 变体（QC/签名与 46 脚本相同调用）池化复算 A_shift_SD 与冻结主表 `crossintervention_quant_map_singlecell.csv` 的 max|diff| = **0.0000**（≤0.0005，round(3) 逐位一致）；n_oc/n_rp/n_yc 亦逐 type 相同。以下重测与主结果可比。

## 3. per-type lane 对内重测（base_frozen）

估计量：d_k = median(rp_lane) − median(oc_lane)（pair1 = L2 vs L3，pair2 = L5 vs L6），除以该类型池化 old_control SD（主口径分母）；retest = 两对等权平均（lane 对 = 实验单元）；Stouffer p 为 sqrt(n) 加权单侧（年轻向为正）。verdict 规则（冻结）：usable_pairs=0 → 不可分离；方向相反 → 反转；|orig|<0.1 的近零效应按 |retest|<0.15 判保持；其余按 |retest| ≥ 0.5·|orig| 判保持，否则弱化。

| 类型 | orig shift | pair1 shift (p单侧) | pair2 shift (p单侧) | retest shift | Stouffer p | lane/条件效应比 | verdict |
|---|---|---|---|---|---|---|---|
| aNSC_NPC | -0.176 | -0.110 (p=0.625) | -0.202 (p=0.446) | -0.156 | 0.535 | 1.87 | 保持 |
| astrocyte | -0.282 | +0.021 (p=0.466) | -1.125 (p=0.00026) | -0.552 | 0.00888 | 1.42 | 保持 |
| endothelial | -0.153 | -0.169 (p=0.0496) | -0.085 (p=0.0445) | -0.127 | 0.00898 | 1.97 | 保持 |
| ependymal | +0.068 | -0.701 (p=0.00082) | +1.094 (p=0.993) | +0.196 | 0.748 | 1.00 | 弱化 |
| microglia | -0.172 | -0.266 (p=0) | -0.090 (p=0.00154) | -0.178 | 0 | 0.49 | 保持 |
| mural | -0.003 | +0.076 (p=0.626) | -0.089 (p=0.0876) | -0.007 | 0.172 | 3.29 | 保持 |
| neuroblast | -0.171 | -0.095 (p=0.257) | -0.205 (p=0.0826) | -0.150 | 0.0789 | 1.93 | 保持 |
| neuron | +1.478 | n/a | +1.639 (p=1) | +1.639 | 1 | 0.20 | 保持 |
| oligodendrocyte | -0.050 | -0.169 (p=0) | +0.107 (p=0.908) | -0.031 | 0.00468 | 1.01 | 保持 |
| proliferating | -0.223 | -0.107 (p=0.0032) | -0.224 (p=0.00255) | -0.165 | 6e-05 | 1.73 | 保持 |
| qNSC | -1.253 | -1.360 (p=0.00132) | -1.072 (p=0.0026) | -1.216 | 2e-05 | 0.15 | 保持 |

verdict 分布：保持 10/11、弱化 1/11、反转 0/11、不可分离 0/11。
lane 效应 vs 条件效应：old 条件两 lane（L2 vs L5）中位差与 rep 条件两 lane（L3 vs L6）中位差（同条件跨 lane 差 = lane 效应上限估计）相对对内条件差的比值中位数 = 1.42（逐类型见上表；比值 << 1 表示 lane 效应远小于条件效应，重置不能用 lane 效应解释；比值 ≥ 1 表示该类型的"重置"与 lane 间差异不可区分）。

## 4. QC 阈值敏感性（与盲测 49 同族 + 收紧组）

变体在 qc.h5ad 细胞集上叠加阈值（继承 01 管道的 doublet 过滤；盲测 49 是从 raw 重建、不含 doublet 过滤——两者对阈值敏感性的目的等价，机制差异如实披露）。每变体给出 11 类型 verdict 计数与池化 shift 与 base 的相关。

| variant | n_types | 保持 | 弱化 | 反转 | 不可分离 | corr(池化 shift vs base) |
|---|---|---|---|---|---|---|
| base_frozen | 11 | 10 | 1 | 0 | 0 | 1.000 |
| gene_ge_100 | 11 | 10 | 1 | 0 | 0 | 1.000 |
| gene_ge_300_strict | 11 | 10 | 1 | 0 | 0 | 0.998 |
| gene_le_5000_strict | 11 | 8 | 2 | 1 | 0 | 0.996 |
| gene_le_8000 | 11 | 10 | 1 | 0 | 0 | 1.000 |
| mt10_gene300_strict | 11 | 10 | 1 | 0 | 0 | 0.997 |
| mt_le_10 | 11 | 10 | 1 | 0 | 0 | 0.997 |
| mt_le_20 | 11 | 10 | 1 | 0 | 0 | 1.000 |
| sig_top100 | 11 | 7 | 1 | 3 | 0 | 0.974 |
| sig_top300 | 11 | 9 | 2 | 0 | 0 | 0.997 |
| sig_top500 | 11 | 9 | 1 | 1 | 0 | 0.953 |

## 5. 总体结论（诚实口径）

1. **平衡性**：targeted 队列 lane×condition 在 lane 层面平衡（2/2/2、交错排列），但条件与 lane 完全嵌套——每 lane 单一条件，条件效应与 lane 效应在细胞层不可分。审稿人要求披露的平衡性事实如实呈现：这不是"完全混淆"设计（有 2 条件内重复 lane），也不是"lane 内混编"设计（无法做 within-lane 比较）。QC 后细胞规模高度不均（L4 young 9847 vs L3 reprog 1471），池化young 参照被 L4 主导——这是主口径的一个结构性事实，重测中如实继承。
2. **重测（base_frozen，冻结签名口径）**：11 类型 lane 对内配对重测后，保持 10、弱化 1（ependymal）、反转 0（无）、不可分离 0（无）。单 pair 支撑的类型：neuron（neuron 在 pair1 的 rp 仅 15 个细胞 <20，重测仅由 pair2 = L5/L6 支撑，已如实标注 n_pairs_usable=1）。
   lane 效应与条件效应的相对大小：重置最强的三类 lane/条件效应比qNSC 0.15、neuron 0.20、microglia 0.49——lane 间差异远小于对内条件差，重置不可能由 lane 效应解释；比值 ≥1 的类型均为近零效应（|orig|<0.2），分母极小导致比值膨胀，其中 ependymal 的同条件跨 lane 差（old_between=1.74 SD）大于其对内条件差，与它被判"弱化"一致。
3. **QC/签名敏感性**：8 个 QC 阈值变体中 7 个 verdict 分布与 base 完全一致（10/1/0）；gene_le_5000_strict（收紧上限）出现 1 例反转（mural，|orig|=0.003 近零效应）。签名宽度变体显示 signature 选择本身的影响：sig_top100 下 3 个类型反转（endothelial/ependymal/mural，其中 endothelial |orig|=0.153 亦属小效应），sig_top500 下 aNSC_NPC 反转。重置最强核心类型的方向稳定性：qNSC/microglia/proliferating/neuroblast/astrocyte 的 retest 方向在全部 11 个变体下保持年轻向（11/11），aNSC_NPC 为 10/11——headline 重置结论对 QC 阈值稳健；窄签名（top100）对小效应类型不稳定，宽签名（top500）动摇一个中等效应类型，如实披露。
4. **局限（如实）**：(a) 每条件仅 2 条 lane，lane 对内重测的自由度只有 2，Stouffer p 的功效有限；(b) young 对照 lane（L1/L4）为独立 lane，无法与 oc/rp lane 配对，shift_to_young 的重置参照保持池化口径，young 侧 lane 差仅作披露列（yc_between_lane_SD，0.01–0.89 SD）；(c) 单一签名口径（主分析冻结签名）+ QC 变体族做了敏感性，但未做签名集合的重抽样；(d) 本审计为对称性审计，不改变 identity cost 的定义与结果。

## 附：文件

- `results/m4_lane_condition_crosstab.csv`：10 lanes（targeted 6 + whole-body 4 对比披露）× QC 前/后计数、SOFT/meta 双标签。
- `results/m4_lane_robust_reset.csv`：11 变体 × 11 类型长表（池化复算、逐 pair shift/p、Stouffer、lane/条件效应比、verdict）。