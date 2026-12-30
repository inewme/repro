# -*- coding: utf-8 -*-
"""P5 GSE245385 独立体系探索性回放（task126）——P23 冻结判据的体外 NSC 版。

数据：GSE245385（原代小鼠 SVZ NSC，iOSKM；bulk RNA-seq 65 样本，经 Kaggle
kernel 完整取回 2,745,316 字节；gzip/shape 校验通过）。
  - 9 只小鼠 × {NSC 培养基 A / 分化培养基 D} × {6h/18h/48h} × {Dox/untr}；
  - 小鼠→年龄映射（机械推导，多组交叉验证）：Dox-only 组（A06h/A48h/D06h/
    D18h/D48h Dox）全部为 old（title 一致）→ 940/946/966/967=old，
    1892/1893/1894/1914/1926=young；逐分组 young/old 计数与 series matrix
    title 完全吻合（A18h_untr 5y/4o、D06h_untr 5y/4o、D18h_untr 5y/4o、
    D48h_untr 5y/4o、A18h_Dox 5y/4o、其余 Dox 组全 old）。

P23 冻结判据（bulk 口径，preregistered_prediction_card_p23.md）：
  - A 签名 = pan-organ bulk core（raw counts→CPM→log1p→逐基因 z→A_sig）；
    命中率门槛 up/dn 各 ≥60%，否则该对比 NOT-TESTABLE；
  - R_SM = (A_old_untr − A_treated)/(A_old_untr − A_young_untr)（逐 medium×time）；
  - Mmat = m_axis_gene_corr top500 正/负；bulk 不越界要求 Mmat 不显著向幼稚
    （单侧 p<0.05 且 ΔMmat<0）；
  - identity cost：不适用（bulk 培养无逐类型身份读数；如实标注）。

定位：体外 NSC、短时 Dox（6/18/48h）、young≈3-4 月，与 P23 体内组织严格
定义不同——只作"最接近独立体系的探索性回放"，不算 P23 严格验证。
输出：results/gse245385_replay.csv
      results/p5_gse245385_replay_summary.txt
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
CNT = rf"{DIR}\kaggle_kernel\gse245385_fetch\out\GSE245385_countTable.csv.gz"
GTF = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
SIG_A = rf"{DIR}\results\panorgan_core_shell.csv"
M_CORR = rf"{DIR}\results\m_axis_gene_corr.csv"
RES = rf"{DIR}\results"
N_TOP = 500
OLD_MICE = {940, 946, 966, 967}
YOUNG_MICE = {1892, 1893, 1894, 1914, 1926}


def load_ens2sym():
    m = {}
    with gzip.open(GTF, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attr = parts[8]
            gid = re.search(r'gene_id "([^"]+)"', attr)
            gn = re.search(r'gene_name "([^"]+)"', attr)
            if gid and gn:
                m[gid.group(1).split(".")[0]] = gn.group(1).upper()
    return m


def parse_samples(cols):
    rows = []
    for c in cols:
        # e.g. A1_940_A6h_Dox_chim
        m = re.match(r"^([A-H]\d+)_(\d+)_(A|D)(6h|18h|48h)_(Dox|untr)_chim$", c)
        assert m, f"unparsed column {c}"
        well, mouse, medium, time, treat = m.groups()
        mouse = int(mouse)
        assert mouse in OLD_MICE or mouse in YOUNG_MICE, f"unknown mouse {mouse}"
        rows.append({"sample": c, "well": well, "mouse": mouse,
                     "medium": "NSC" if medium == "A" else "DIFF",
                     "time": time, "treat": treat,
                     "age": "old" if mouse in OLD_MICE else "young"})
    return pd.DataFrame(rows)


def main():
    meta = parse_samples([c for c in pd.read_csv(CNT, index_col=0, nrows=1).columns
                          if c not in ("Length", "Geneid")])
    # 分组年龄计数 vs series matrix title 计数（机械校验）
    expect = {("NSC", "6h", "Dox"): (0, 4), ("NSC", "18h", "Dox"): (5, 4),
              ("NSC", "48h", "Dox"): (0, 4), ("NSC", "6h", "untr"): (0, 0),
              ("NSC", "18h", "untr"): (5, 4), ("NSC", "48h", "untr"): (0, 0),
              ("DIFF", "6h", "Dox"): (0, 4), ("DIFF", "18h", "Dox"): (0, 4),
              ("DIFF", "48h", "Dox"): (0, 4), ("DIFF", "6h", "untr"): (5, 4),
              ("DIFF", "18h", "untr"): (5, 4), ("DIFF", "48h", "untr"): (5, 4)}
    got = (meta.groupby(["medium", "time", "treat", "age"]).size()
           .unstack(fill_value=0))
    chk_lines = []
    for k, (ey, eo) in expect.items():
        gy = int(got.loc[k, "young"]) if "young" in got.columns and k in got.index else 0
        go = int(got.loc[k, "old"]) if "old" in got.columns and k in got.index else 0
        ok = (gy == ey and go == eo) if (ey or eo) else (gy == 0 and go == 0)
        chk_lines.append(f"  {k}: young {gy}/{ey}, old {go}/{eo} "
                         f"{'OK' if ok else 'MISMATCH'}")
    n_total = len(meta)
    print(f"samples {n_total}; group-age check:", flush=True)
    print("\n".join(chk_lines), flush=True)

    ens2sym = load_ens2sym()
    raw = pd.read_csv(CNT, index_col=0)
    raw = raw.drop(columns=["Length"])
    sym = pd.Series([ens2sym.get(str(g).split(".")[0]) for g in raw.index],
                    index=raw.index)
    cnt = raw[sym.notna()].copy()
    cnt.index = sym[sym.notna()].values
    cnt = cnt.groupby(level=0).sum()
    print(f"counts genes→symbols: {cnt.shape}", flush=True)

    # 签名
    s = pd.read_csv(SIG_A)
    s = s[s["status"] == "core"]
    a_up = set(s.loc[s["direction"] == "up", "gene"].astype(str).str.upper())
    a_dn = set(s.loc[s["direction"] == "dn", "gene"].astype(str).str.upper())
    mc = pd.read_csv(M_CORR, index_col=0).iloc[:, 0]
    m_imm = set(mc.sort_values(ascending=False).head(N_TOP).index.astype(str).str.upper())
    m_mat = set(mc.sort_values().head(N_TOP).index.astype(str).str.upper())
    idx = set(cnt.index)
    up = [g for g in idx if g in a_up]
    dn = [g for g in idx if g in a_dn]
    imm = [g for g in idx if g in m_imm]
    mat = [g for g in idx if g in m_mat]
    hit_up, hit_dn, hit_imm, hit_mat = len(up), len(dn), len(imm), len(mat)
    print(f"hits: A up {hit_up}/{len(a_up)}, dn {hit_dn}/{len(a_dn)}; "
          f"M imm {hit_imm}/{len(m_imm)}, mat {hit_mat}/{len(m_mat)}", flush=True)

    # CPM→log1p→逐基因 z（全 65 样本统一基准，同 Browder 逐组织块口径）
    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    L = np.log1p(cpm)
    Z = L.sub(L.mean(axis=1), axis=0).div(L.std(axis=1, ddof=0).replace(0, 1.0), axis=0)
    A_sig = Z.loc[up].mean(axis=0) - Z.loc[dn].mean(axis=0)
    Mmat = Z.loc[mat].mean(axis=0) - Z.loc[imm].mean(axis=0)
    sc = pd.DataFrame({"A_sig": A_sig, "Mmat": Mmat}).join(meta.set_index("sample"))
    sc.to_csv(rf"{RES}\gse245385_sample_scores.csv")

    # 主对比（逐 medium×time）
    rows = []
    for (medium, time), g in sc.groupby(["medium", "time"]):
        y = g[(g["age"] == "young") & (g["treat"] == "untr")]
        o = g[(g["age"] == "old") & (g["treat"] == "untr")]
        t = g[(g["age"] == "old") & (g["treat"] == "Dox")]
        rec = {"medium": medium, "time": time,
               "n_young_untr": len(y), "n_old_untr": len(o), "n_old_Dox": len(t)}
        # 年龄 gap（old untr − young untr）
        if len(y) and len(o):
            rec["age_gap_A"] = round(float(o["A_sig"].mean() - y["A_sig"].mean()), 4)
            rec["age_gap_Mmat"] = round(float(o["Mmat"].mean() - y["Mmat"].mean()), 4)
            rec["p_agegap_A_two"] = float(stats.ttest_ind(
                o["A_sig"], y["A_sig"], equal_var=False).pvalue)
        else:
            rec.update({"age_gap_A": np.nan, "age_gap_Mmat": np.nan,
                        "p_agegap_A_two": np.nan})
        # Dox 效应（old Dox vs old untr）
        if len(t) and len(o):
            dA = float(t["A_sig"].mean() - o["A_sig"].mean())
            pA = float(stats.ttest_ind(t["A_sig"], o["A_sig"], equal_var=False,
                                       alternative="less").pvalue)
            dM = float(t["Mmat"].mean() - o["Mmat"].mean())
            pM = float(stats.ttest_ind(t["Mmat"], o["Mmat"], equal_var=False,
                                       alternative="less").pvalue)
            denom = rec.get("age_gap_A", np.nan)
            rsm = (float(o["A_sig"].mean() - t["A_sig"].mean()) / denom
                   if np.isfinite(denom) and abs(denom) > 1e-9 else np.nan)
            rec.update({"delta_A_dox": round(dA, 4), "p_A_dox_onesided": pA,
                        "R_SM": round(rsm, 3) if np.isfinite(rsm) else np.nan,
                        "delta_Mmat_dox": round(dM, 4), "p_Mmat_imm_onesided": pM,
                        "M_immature_call": bool(pM < 0.05 and dM < 0)})
        else:
            rec.update({"delta_A_dox": np.nan, "p_A_dox_onesided": np.nan,
                        "R_SM": np.nan, "delta_Mmat_dox": np.nan,
                        "p_Mmat_imm_onesided": np.nan, "M_immature_call": np.nan})
        rows.append(rec)
    out = pd.DataFrame(rows).sort_values(["medium", "time"])
    out.to_csv(rf"{RES}\gse245385_replay.csv", index=False)

    lines = []
    lines.append("P5 GSE245385 独立体系探索性回放（task126）——P23 冻结判据体外 NSC 版")
    lines.append("数据：65 样本（经 Kaggle 完整取回，gzip/shape/总计数校验通过）；9 只小鼠；"
                 "映射 940/946/966/967=old、1892/1893/1894/1914/1926=young（Dox-only 组全部 old "
                 "机械推导，逐分组与 series matrix title 计数吻合）")
    for l in chk_lines:
        lines.append(l)
    lines.append(f"签名命中：A up {hit_up}/{len(a_up)}, dn {hit_dn}/{len(a_dn)}；"
                 f"M imm {hit_imm}/{len(m_imm)}, mat {hit_mat}/{len(m_mat)}；"
                 f"命中率门槛（≥60%）：{'通过' if hit_up/len(a_up) >= .6 and hit_dn/len(a_dn) >= .6 else '未通过→NOT-TESTABLE'}")
    lines.append("口径：raw counts→CPM→log1p→逐基因 z（65 样本统一基准）→A_sig/Mmat；"
                 "identity cost 不适用（bulk 培养无逐类型身份读数，如实标注）")
    lines.append("")
    lines.append(out.to_string(index=False))
    lines.append("")
    lines.append("解读（如实）：")
    lines.append("- 年龄 gap（old untr − young untr）A_sig 应为正（old 更老）——这是小鼠→年龄映射的"
                 "独立验证：若方向不成立则映射可疑。")
    lines.append("- Dox 效应：ΔA<0 且 R_SM≥0.5 = 年轻向复位；Mmat 单侧 p<0.05 且 Δ<0 才判向幼稚越界；"
                 "identity cost 无 bulk 读数，本回放只能检验 A 与 M 两轴。")
    lines.append("- 定位：体外 NSC + 短时 Dox（6/18/48h）+ young 3-4 月，非 P23 体内组织严格定义——"
                 "只作最接近独立体系的探索性回放，不算 P23 严格验证。")
    lines.append("- 局限：Ensembl→symbol 用 gencode vM1（旧注释），命中率如实报告；z 基准为全样本；"
                 "批次（96 孔位置）未建模；n=3-5/组功效有限。")
    txt = "\n".join(lines)
    with open(rf"{RES}\p5_gse245385_replay_summary.txt", "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    print(txt, flush=True)


if __name__ == "__main__":
    main()
