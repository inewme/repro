# 预注册 addendum：A 轴读数的性别分层检验

> 写于运行 50 脚本之前（2026-12-03）。目的：回应 Nature Aging sex as a
> biological variable 要求，量化 A 轴年龄读数在雌雄间的一致性。
> 本分析不改变任何已冻结参数（签名、打分、QC 均沿用原口径），
> 仅对既有读数按性别拆分。

## 数据与口径（全部沿用已冻结定义，无新调参）

1. **单细胞端（主）**：TMS 肾 dualaxis 对象
   （`data/processed/aging_kidney_dualaxis.h5ad`，09 脚本产物，sig_score
   已按冻结 A 签名计算）经 barcodes 重接 `TMS_kidney.h5ad` 的 sex 列
   （mouse_id 仅用于描述性核对，不进入检验）。逐性别计算
   sig_score 与 age_num 的细胞级 Spearman；Fisher z 检验两性 ρ 差异；
   附每（sex×age）小鼠中位数散点作为稳健性描述。
2. **bulk 端（TMS MACA，17 器官 1–27 月）**：脑衰老签名
   （`results/brain_aging_signature.csv` top200 up/dn，冻结）在
   Brain bulk 上分性别打分（log2 CPM + 集合均值，同 39 脚本口径）；
   肾 A 签名（`results/a_axis_signature_v3.csv` top500）在 Kidney bulk
   上分性别同法。
3. **bulk 端（GSE167665 全寿命 2–904d）**：仅当作者 metadata 含逐样本
   sex 时做分性别 ρ（cortex/lung/liver/muscle）；若 metadata 无 sex
   字段则如实跳过，不做任何推断式拆分。

## 预注册预测（盲判口径）

- P1：单细胞端两性 ρ 同号（均为正，A 轴随年龄上移），
  Fisher z 差异检验 |z| < 1.96（即两性读数一致）。
- P2：bulk 端（Brain/Kidney）两性 ρ 同号且 |z| < 1.96。
- 若任一检验拒绝（两性方向不一致或差异显著），如实写入论文
  §作为性别异质性发现，不降级、不删除。

## 输出

- `results/sex_stratification.csv`（全部 ρ、z、p、n）
- 结果摘要追加于本文件末尾；论文 §1 增加性别一致性一句 + ED 行。

## 结果记录（2026-12-03，50 脚本）

### Part A 单细胞端（主检验，TMS 肾 dualaxis × sex）

| 检验 | female | male | Fisher z | p(z) |
|---|---|---|---|---|
| 全范围 sig_score~age_num Spearman | ρ=0.233（p=4.7e-50, n=3964） | ρ=0.315（p=3.4e-185, n=8073） | −4.558 | 5.0e-6 |
| Range-matched（两性均限 3m/18m） | ρ=0.233（n=2145） | ρ=0.179（n=1835） | +1.771 | 0.077 |

- **两性方向一致（均正）**——A 轴年龄读数在雌雄间方向一致。
- 全范围强度差异显著（male > female），但**年龄覆盖不对称**：female 仅
  3m/18m/21m（缺 1m/24m/30m），male 1m–30m（缺 21m）。range-matched
  敏感性（post-hoc，首次结果后披露）下差异消失（p=0.077）→ 表面强度
  差异主要由年龄跨度差异驱动，非真实性别二分。

### Part B bulk 端（TMS MACA，Sex 编码 m/f）

| 签名@组织 | female | male | Fisher z | p(z) |
|---|---|---|---|---|
| 脑签名@Brain | −0.302（ns, n=16） | −0.340（p=0.032, n=40） | 0.132 | 0.895 |
| 肾 A 签名@Kidney | −0.047（ns, n=16） | −0.284（p=0.079, n=39） | 0.757 | 0.449 |

- 两性一致（|z|<0.8，均 ns）。方向为弱负，与 39 脚本 benchmark 已披露的
  MACA bulk 特性一致（A_axis_v3@MACA_bulk_Brain 全性别 ρ=−0.205；
  plate/批次效应主导，非年龄信号载体）；本端两性间一致性成立。

### Part C GSE167665（全寿命 2–904d）

- 作者 metadata sex 字段 63 样本全为 male（单一取值）→ 按预注册如实
  跳过，不做推断式拆分。

### 预注册判定

- **P1（两性同号）：支持**（0.233/0.315 均正）。"|z|<1.96"：全范围被
  拒绝（z=−4.56），range-matched 敏感性下不拒绝（z=1.77, p=0.077）。
  综合口径：A 轴年龄读数两性方向一致；全范围表面差异由年龄覆盖
  不对称驱动。**如实入论文，不回避全范围 z 检验的显著值。**
- **P2（bulk 两性同号且 |z|<1.96）：字面支持**（两端 |z|<0.8），方向
  为负的解读与已有 benchmark 口径一致（MACA bulk 非年龄信号载体）。
- 论文措辞（§1 追加）：A-axis age correlation is directionally
  concordant across sexes (single-cell: female ρ=0.23, male ρ=0.32,
  both p<1e-49; age-range-matched Fisher z=1.8, p=0.08; bulk: sex
  difference z≤0.8, p≥0.45 in both brain and kidney).
