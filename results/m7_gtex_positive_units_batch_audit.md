# M7-4：GTEx 15 个阳性显著单位的批次残差化审计（与 GI 阴性对称）

**审稿意见 M7 要求 (4)**：对 15 个 GTEx 阳性显著单位执行与 GI 阴性单位对称的
批次残差化审计并报告存活数。

## 口径（冻结，kernel task44-gtex-patch / P18s1）

- 签名：pan-organ bulk core（up 363 / dn 227，`panorgan_core_shell.csv`）。
- 打分：log1p(TPM) 逐基因 z（单元内）→ A_sig = mean(z_up) − mean(z_dn)；
  与 v4 主表逐位一致（kernel 内置 46 单元逐位对照，mismatch = NONE）。
- 残差化：单元内按 SMNABTCH 测序批次类别均值中心化
  （resid[m] = a[m] − mean(a[m])），不涉及年龄/性别协变量。
- 判据：重算 Spearman（年龄带序号），BH 跨全部 46 单元；
  仍显著 = rho_resid>0 且 q_resid<0.05（与 v4 阳性定义对称）。

## 结果：阳性 15 → 12 存活（80%），方向无一翻转

| 组 | v4 状态 | 残差化后 | 存活数 |
|---|---|---|---|
| **阳性显著单位（本审计）** | 15 个 rho>0 且 q<0.05 | 12 个仍正显著；3 个失去显著（方向仍为正） | **12/15（80%）** |
| GI 阴性单位（对称参照，M7 引用） | 5 个 rho<0 且 q<0.05 | 2 个仍负显著 | 2/5（40%） |
| 原不显著 → 残差化后新阳性 | — | Ovary、Pancreas、Prostate、Thyroid | +4 |

- 全表阳性显著 15 → 16（delta = +1）；判定格 v4 = SUPPORTED →
  resid = SUPPORTED，P18s1 冻结判定 **ROBUST**（正显著变化 ≤ ±3 且格不变）。
- **15 个原阳性单元残差化后 rho_resid 全部仍为正**（无一方向翻转）；
  最小 rho_resid = 0.046（Adipose - Subcutaneous）。

## 失去显著的 3 个阳性单元（如实列出）

| 单元 | rho_raw | q_raw | rho_resid | q_resid | 备注 |
|---|---|---|---|---|---|
| Adipose - Subcutaneous | 0.094 | 0.037 | 0.046 | 0.374 | 幅度本来最弱，批次占比高 |
| Brain - Substantia nigra | 0.208 | 0.036 | 0.191 | 0.059 | 临界（q_resid 略过 0.05） |
| Testis | 0.173 | 0.0037 | 0.098 | 0.130 | 幅度减半 |

GI 阴性 5 单元中存活的 2 个：Colon - Transverse（−0.225→−0.124）、
Esophagus - Mucosa（−0.295→−0.106）；Colon - Sigmoid 残差化后方向翻正
（+0.031，ns）；Small Intestine - Terminal Ileum（−0.151，q=0.085）与
Cells - Cultured fibroblasts（−0.049，ns）失去显著。

## 解读（与 M7 组成主导性关切的关系）

1. 阳性信号对批次残差化**总体稳健**：12/15 存活、15/15 方向保持正、
   全表判定格不变；残差化还揭示了 4 个被批次掩盖的阳性单元（+4/−3）。
2. 阴性 GI 单元对批次/组成更敏感（5→2），与论文"bulk GI 阴性主要由
   组成变化贡献、阳性侧主要由细胞自主漂移承载"的解读方向一致；
   本审计为该不对称补充了量化对照：阳性存活率 80% vs 阴性存活率 40%。
3. 如实陈述：阳性侧亦有批次贡献（3/15 失显著、4/15 中 Adipose-Subq/
   Testis 幅度明显衰减），故"阳性=细胞自主"不宜读成绝对。

产物：`results/m7_gtex_positive_units_batch_audit.csv`
（24 行 = 15 阳性 + 5 GI 阴性 + 4 新阳性，含前后 rho/q 与状态）。
