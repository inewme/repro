# -*- coding: utf-8 -*-
"""M7 审稿要求(4)：GTEx 15 个阳性显著单位的批次残差化审计（与 GI 阴性对称）。

背景（Nature Aging 审稿意见 M7-4）：
  P18s1 批次敏感性此前只对称报告了 GI 阴性单位（5→2），审稿要求对
  15 个阳性显著单位执行同样的审计并报告存活数。

数据与口径（全部沿用冻结产物，不重算）：
  - 主表基准：results/gtex_tissue_rhos.csv（v4，46 单元，rho/sig_pos）。
    阳性显著单元定义 = rho>0 且 BH q<0.05（即 sig_pos==True），共 15 个。
  - 残差化后逐单元结果：results/gtex_patch_batch_sensitivity.csv
    （kernel task44-gtex-patch 产物，P18s1）。
    冻结口径（scripts/gen_kaggle_kernel_44_gtex_patch.py 与
    kaggle_kernel/task44_gtex_patch/task44_gtex_patch.py）：
      签名 = pan-organ bulk core（up363/dn227，results/panorgan_core_shell.csv）；
      打分 = log1p(TPM) 逐基因 z（单元内）→ A_sig = mean(z_up) − mean(z_dn)；
      残差化 = 单元内按 SMNABTCH 批次类别均值中心化（resid[m] = a[m] − mean）；
      重算 Spearman(年龄带序号, resid)，BH 跨全部 46 单元，
      sig_pos_resid = rho_resid>0 且 q_resid<0.05。
  - 本脚本做一致性校验（46 单元 rho_raw 与 v4 逐位一致，sig_pos_raw 与
    v4 sig_pos 一致），不一致即报错停止，不产出结论。

输出：
  - results/m7_gtex_positive_units_batch_audit.csv
    （15 个原阳性单元 + GI 阴性 5 单元对称呈现 + 残差化后新阳性 4 单元，
      set 列区分三组）
  - results/m7_gtex_positive_units_batch_audit.md（中文小结）
"""
from __future__ import annotations

import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = os.path.join(DIR, "results")

RHOS = os.path.join(RES, "gtex_tissue_rhos.csv")
PATCH = os.path.join(RES, "gtex_patch_batch_sensitivity.csv")
OUT_CSV = os.path.join(RES, "m7_gtex_positive_units_batch_audit.csv")
OUT_MD = os.path.join(RES, "m7_gtex_positive_units_batch_audit.md")

# GI 阴性单位（P18s2 冻结名单，gen_kaggle_kernel_44_gtex_patch.py）
GI_UNITS = ["Colon - Transverse", "Colon - Sigmoid", "Esophagus - Mucosa",
            "Small Intestine - Terminal Ileum", "Cells - Cultured fibroblasts"]


def main():
    rhos = pd.read_csv(RHOS)
    patch = pd.read_csv(PATCH)
    m = rhos.merge(patch, on="smtsd", suffixes=("_v4", "_p"))

    # ---- 一致性校验：残差化脚本的 raw 值必须与 v4 主表逐位一致 ----
    assert len(m) == 46, f"单元数 {len(m)} != 46"
    max_diff = (m["rho"] - m["rho_raw"]).abs().max()
    assert max_diff < 1e-9, f"rho_raw 与 v4 不一致（max diff {max_diff}）"
    assert (m["sig_pos"].astype(str) == m["sig_pos_raw"].astype(str)).all(), \
        "sig_pos_raw 与 v4 sig_pos 不一致"
    assert (m["n_v4"] == m["n_p"]).all(), "n 不一致"

    # ---- 三组单位 ----
    pos = m[m["sig_pos"] == True].copy()          # noqa: E712  v4 阳性显著 15 个
    neg = m[m["smtsd"].isin(GI_UNITS)].copy()     # v4 GI 阴性 5 个
    new = m[(m["sig_pos"] == False) &             # noqa: E712
            (m["sig_pos_resid"] == True)].copy()  # noqa: E712  残差化后新阳性

    n_pos, n_surv = len(pos), int(pos["sig_pos_resid"].sum())
    n_neg, n_neg_surv = len(neg), int(neg["sig_neg_resid"].sum())
    n_new, n_total_resid = len(new), int(m["sig_pos_resid"].sum())
    assert n_pos == 15, f"阳性显著单元 {n_pos} != 15"
    assert n_neg == 5 and n_new == 4
    # 全表核算：resid 正显著总数 = 存活 + 新增
    assert n_surv + n_new == n_total_resid, "delta 核算不一致"

    def status_pos(row):
        if row["sig_pos_resid"]:
            return "仍正显著（存活）"
        return ("不再显著（方向仍正）" if row["rho_resid"] > 0
                else "不再显著（方向翻转）")

    def status_neg(row):
        if row["sig_neg_resid"]:
            return "仍负显著（存活）"
        return ("不再显著（方向仍负）" if row["rho_resid"] < 0
                else "不再显著（方向翻转）")

    rows = []
    for _, r in pos.iterrows():
        rows.append(dict(set="pos_sig_v4（原阳性显著）", smtsd=r["smtsd"],
                         smts=r["smts"], n=r["n_v4"], n_batches=r["n_batches"],
                         rho_raw=r["rho"], q_raw=r["q"],
                         rho_resid=r["rho_resid"], p_resid=r["p_resid"],
                         q_resid=r["q_resid"], sig_raw="pos",
                         sig_resid="pos" if r["sig_pos_resid"] else "ns",
                         status=status_pos(r)))
    for _, r in neg.iterrows():
        rows.append(dict(set="gi_neg_v4（GI 阴性对称组）", smtsd=r["smtsd"],
                         smts=r["smts"], n=r["n_v4"], n_batches=r["n_batches"],
                         rho_raw=r["rho"], q_raw=r["q"],
                         rho_resid=r["rho_resid"], p_resid=r["p_resid"],
                         q_resid=r["q_resid"], sig_raw="neg",
                         sig_resid="neg" if r["sig_neg_resid"] else "ns",
                         status=status_neg(r)))
    for _, r in new.iterrows():
        rows.append(dict(set="new_pos_resid（残差化后新阳性）", smtsd=r["smtsd"],
                         smts=r["smts"], n=r["n_v4"], n_batches=r["n_batches"],
                         rho_raw=r["rho"], q_raw=r["q"],
                         rho_resid=r["rho_resid"], p_resid=r["p_resid"],
                         q_resid=r["q_resid"], sig_raw="ns",
                         sig_resid="pos", status="残差化后新阳性显著"))
    out = pd.DataFrame(rows).sort_values(["set", "rho_resid"])
    out.to_csv(OUT_CSV, index=False, encoding="utf-8-sig")
    print(f"audit rows written: {len(out)} -> {OUT_CSV}")

    lost = pos[~pos["sig_pos_resid"]]["smtsd"].tolist()
    md = f"""# M7-4：GTEx 15 个阳性显著单位的批次残差化审计（与 GI 阴性对称）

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
  最小 rho_resid = {pos['rho_resid'].min():.3f}（Adipose - Subcutaneous）。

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
"""
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write(md)
    print(f"summary written -> {OUT_MD}")
    print(f"P18s1 阳性审计: {n_pos} -> {n_surv} 存活（{n_surv}/{n_pos}）；"
          f"GI 阴性对称: {n_neg} -> {n_neg_surv}；新阳性 +{n_new}；"
          f"全表 {n_pos} -> {n_total_resid}（delta {n_total_resid - n_pos:+d}）")


if __name__ == "__main__":
    main()
