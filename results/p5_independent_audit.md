# P5 独立验证队列审计（task123）

检索时间：2026-12-19；检索方式：GEO E-utilities 多组关键词（partial reprogramming / OSK / OSKM / Yamanaka / aging / aged / cyclic / transient / chemical reprogramming），
结果表见 `results/p5_public_cohort_search.csv`，脚本 `scripts/94_p5_independent_search.py`。

## 结论先行

**未发现满足 P23 严格定义的公共独立队列**：同一体内组织、同队列同时具备
(1) 性成熟年龄参照（小鼠 3 月龄 / 肾 12w / 肝 D56）、(2) 老年对照、(3) 部分重编程干预臂、(4) 可用的表达/多组学数据，且未用于 P19–P23 判据校准。

最接近的公共候选：

| accession | 体系 | 年龄/分组 | 干预 | 数据 | 对 P23 的适用性 |
|---|---|---|---|---|---|
| **GSE245385** | 小鼠原代 SVZ 神经干细胞（体外） | young 3–4 月（n=5）vs old 25 月（n=4） | iOSKM + Dox，6/18/48h 时间程；另有分化臂 | bulk RNA-seq counts（65 样本） | **最接近**：young 3–4 月≈SM 参照、同细胞类型、含 Dox 干预；但为体外短时、非组织、n 小；仅可作探索性独立回放（见下） |
| **GSE231658 / GSE289856** | 小鼠皮肤/尾表皮 | young 3 月、old 22 月、long-term 4F（15→22 月） | 长期 4F（OSKM） | WGBS（22 样本）+ ChIP-seq（17 样本） | 独立 CpG 层候选：可检验 A-drift CpG vs M/identity CpG 是否被 4F 选择性回拨；但无表达层、为长期 4F 非单周期 |
| GSE246954 / GSE247179 | 小鼠耳成纤维细胞（体外） | young 4 月 vs old 20 月 | 化学 2c/7c，6 天 | bulk RNA-seq（24）+ array（36） | 同队列有 young/old/treat，但为体外、4 月非严格 SM 参照、化学重编程非 OSKM；仅探索性 |
| GSE176206 | 小鼠脂肪细胞/MSC（体外） | young 2–4 月 vs aged 20–30 月 | TetO-SOKM 3 天 + 3 天 chase | scRNA-seq h5ad | 有 young/aged/SOKM；体外、非组织、不同细胞类型；可作探索性对照 |
| GSE190665 | 4F 小鼠多物种 | 标题含 4F，样本标题匿名 | 4F | 甲基化 array（168 样本） | 需元数据审计；非表达层，暂不适用 |
| GSE297233 / GSE297234 | 人细胞 | 无 young/old 分层 | OSK ± dox 4 天 | RNA-seq/scRNA（n=8） | 不满足年龄参照，不适用 |

## GSE245385 独立回放（计划/若数据可用）

- 数据：`GSE245385_countTable.csv.gz`（GEO supplementary；本地直连 NCBI 过慢且两次截断，最终经 Kaggle kernel 完整取回 2,745,316 字节，gzip/shape/总计数校验通过；存于 `kaggle_kernel/gse245385_fetch/out/`）。

## GSE245385 探索性回放结果（task126，scripts/96_p5_gse245385_replay.py）

- 样本映射（机械推导 + 逐组校验）：Dox-only 组（A06h/A48h/D06h/D18h/D48h Dox）title 全部为 old →
  940/946/966/967 = old，1892/1893/1894/1914/1926 = young；12 个 medium×time×treat 分组的
  young/old 计数与 series matrix title 完全吻合（65 样本）。
- 签名命中：A up 315/363、dn 201/227；M imm 490/500、mat 495/500——命中率门槛（≥60%）通过。
- 年龄 gap 验证（old untr − young untr 的 A_sig）：4 个可检验组方向全为正
  （NSC 18h +0.135，p=0.013 显著；DIFF 三组 +0.047~+0.060 不显著），映射独立成立。
- Dox 效应（old Dox vs old untr，单侧 Welch 备择 ΔA<0）：
  | medium×time | ΔA | p（单侧） | R_SM | ΔMmat | M 幼稚判定 |
  |---|---|---|---|---|---|
  | DIFF 18h | −0.059 | 0.067 | **1.27** | +0.038 | 否 |
  | DIFF 48h | −0.060 | 0.131 | **1.00** | +0.013 | 否 |
  | DIFF 6h | +0.041 | 0.80 | −0.83 | −0.008 | 否 |
  | NSC 18h | −0.029 | 0.22 | 0.21 | −0.034 | 否 |
- 判读（如实）：方向与 A-only 走廊一致——分化培养基中 18h/48h Dox 后 A 轴年轻向、
  R_SM 点估计 ≥1（达/越过 young 参照），而 Mmat 无任何显著幼稚位移（0/4）；
  但所有 p>0.05（n=4/组），统计上不显著，R_SM 在 DIFF 基质中年 gap 小（~0.05）导致分母不稳，
  属探索性方向证据，**不构成 P23 验证**。另：age_gap_Mmat 全组为负（old 未处理 NSC 的
  Mmat 反而更"幼稚"），提示该体外体系中 M 的年龄行为与体内组织不同，如实记录。
- 分组：`A06h/A18h/A48h`（A = expansion/NSC media? 需按元数据确认）；`D06h/D18h/D48h`（differentiation media）；`Dox` vs `untr`；`young` vs `old`。
- P23 冻结判据：pan-organ bulk core `A_sig`（raw counts→CPM→log1p→逐基因 z→mean up−mean dn）；SM 参照 = young 3–4 月；`R_SM = (A_old_untr − A_old_Dox)/(A_old_untr − A_young_untr)`；Mmat = `m_axis_gene_corr` top500 正/负；bulk M 不越界要求 Mmat 不显著向幼稚（单侧 p<0.05 且 ΔMmat<0）。
- 注意：这是体外 NSC、短时 6–48h、young 3–4 月（≈SM），与 P23 的体内组织严格定义不同；结果只能作为“最接近独立体系的探索性回放”，不能算 P23 严格验证。GSE245385 的 Dox 时间程也适合检验“短时在走廊内、持续/强诱导越界”的方向。

## 仍需的前瞻实验

公共数据无法同时满足“体内同组织 + SM 年龄参照 + 老年 + 干预 + 多组学”，
最小前瞻设计见 `results/p5_prospective_experiment_spec.md`。
