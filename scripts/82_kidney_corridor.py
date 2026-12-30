# -*- coding: utf-8 -*-
"""P23 走廊分析 (i)：肾器官匹配的成年衰老走廊（task105）。

假说：老年细胞沿 A 轴漂移到老态，而 M 坐标仍停在性成熟平台（SM 锚点）；
那么"沿 A 轴回拨、M 不动"就是该过程的逆过程。

数据：data/processed/aging_kidney_dualaxis.h5ad（TMS 肾 + GSE153562；
21,068 细胞；年龄 1m/3m/18m/21m/24m/30m/1y/2y；obs 含 m0/m3/m10/m8/m1 与
sig_score=A 轴签名得分）。M 参照与锚点质心逐字取自 A1 冻结值
（results/a1_anchor_convergence_summary.txt：肾参照 mu/sd 与
results/sm_anchor_centroid_v1.csv 的 centroid_z）。

口径：
  - z_dim = (m_dim - mu_dim) / sd_dim（肾参照 z，与 A1 同一尺度）；
  - M_coord = mean(z_dim)（正=幼稚，负=成熟）；d5 = ||z - centroid_z||_2；
  - 主分析：TMS_kidney 内 3m（性成熟刚达成参照）vs 老年 >=18m（18/21/24/30m）；
  - 敏感性：合并 GSE153562（1y/2y）的老年组。
输出：results/kidney_corridor_aging.csv,
      results/kidney_corridor_trajectory.csv,
      results/kidney_corridor_summary.txt
"""
from __future__ import annotations

import h5py
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
H5 = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
RES = rf"{DIR}\results"

# A1 冻结的肾参照 z 参数（dims M0/M3/M10/M8/M1）
MU = np.array([-0.516121, -0.653224, -0.603531, -0.065008, 0.218255])
SD = np.array([1.398168, 1.074271, 1.280342, 0.97179, 1.09015])
CENTROID = np.array([-0.62166, -0.174291, -0.421798, 0.071191, 0.496037])
CZ_MEAN = float(CENTROID.mean())
DIMS = ["m0", "m3", "m10", "m8", "m1"]
M_ESCAPE_20PCT = 0.67  # 全重编程 20% 规则（GSE106340 查询集 z；尺度说明见 summary）


def load_obs():
    with h5py.File(H5, "r") as f:
        o = f["obs"]

        def cat(k):
            g = o[k]
            cats = [c.decode() if isinstance(c, bytes) else str(c)
                    for c in g["categories"][:]]
            return np.array([cats[i] for i in g["codes"][:]])

        df = pd.DataFrame({
            "age": cat("age"),
            "age_num": o["age_num"][:].astype(float),
            "ct": cat("ct"),
            "src": cat("src"),
            "A_score": o["sig_score"][:].astype(float),
        })
        for k in DIMS:
            df[k] = o[k][:].astype(float)
    return df


def add_m_metrics(df):
    z = (df[DIMS].to_numpy() - MU[None, :]) / SD[None, :]
    df = df.copy()
    df["M_coord"] = z.mean(axis=1)
    df["d5"] = np.sqrt(((z - CENTROID[None, :]) ** 2).sum(axis=1))
    df["dM"] = np.abs(df["M_coord"] - CZ_MEAN)
    return df


def main():
    df = add_m_metrics(load_obs())
    print(f"loaded {len(df)} cells; ages: {sorted(df['age'].unique())}")

    # ---------- 主分析：TMS_kidney，3m vs >=18m ----------
    tms = df[df["src"] == "TMS_kidney"].copy()
    young = tms[tms["age"] == "3m"]
    old = tms[tms["age"].isin(["18m", "21m", "24m", "30m"])]
    rows = []
    for ct in sorted(tms["ct"].unique()):
        y = young[young["ct"] == ct]
        o = old[old["ct"] == ct]
        if len(y) < 30 or len(o) < 30:
            continue
        rec = {"ct": ct, "n_3m": len(y), "n_old": len(o)}
        for col in ["M_coord", "d5", "dM", "A_score"]:
            rec[f"med_{col}_3m"] = round(float(y[col].median()), 4)
            rec[f"med_{col}_old"] = round(float(o[col].median()), 4)
            rec[f"delta_{col}"] = round(
                float(o[col].median() - y[col].median()), 4)
        # 老年 A 变化以 3m 细胞级 SD 为单位（同 identity cost 口径）
        sd_a = float(y["A_score"].std())
        rec["delta_A_sd"] = round(rec["delta_A_score"] / sd_a, 3) if sd_a > 0 else np.nan
        for col in ["M_coord", "d5", "A_score"]:
            u, p = stats.mannwhitneyu(o[col], y[col], alternative="two-sided")
            rec[f"p_{col}"] = float(p)
        rows.append(rec)

    out = pd.DataFrame(rows)
    # 方向统计
    n = len(out)
    n_a_up = int((out["delta_A_score"] > 0).sum())
    n_a_sig = int(((out["delta_A_score"] > 0) & (out["p_A_score"] < 0.05)).sum())
    n_m_small = int((out["delta_M_coord"].abs() < 0.1).sum())
    n_d5_small = int((out["delta_d5"].abs() < 0.1).sum())
    print(out.to_string(index=False))
    out.to_csv(rf"{RES}\kidney_corridor_aging.csv", index=False)

    # ---------- 年龄轨迹（TMS，按 ct × age） ----------
    traj = (tms.groupby(["ct", "age", "age_num"], observed=True)
            .agg(n=("M_coord", "size"), med_M_coord=("M_coord", "median"),
                 med_d5=("d5", "median"), med_A=("A_score", "median"))
            .reset_index().sort_values(["ct", "age_num"]))
    traj.to_csv(rf"{RES}\kidney_corridor_trajectory.csv", index=False)

    # 成年段斜率（3m 之后 TMS 各年龄中位数对 age_num 回归）
    sl = []
    for ct, g in traj.groupby("ct"):
        g = g[g["age_num"] >= 3]
        if len(g) >= 3:
            sl.append({"ct": ct,
                       "slope_M_per_month": round(float(np.polyfit(
                           g["age_num"], g["med_M_coord"], 1)[0]), 5),
                       "slope_d5_per_month": round(float(np.polyfit(
                           g["age_num"], g["med_d5"], 1)[0]), 5),
                       "slope_A_per_month": round(float(np.polyfit(
                           g["age_num"], g["med_A"], 1)[0]), 5)})
    sl = pd.DataFrame(sl)
    print("\n成年段斜率（TMS，3m 起）：")
    print(sl.to_string(index=False))

    # ---------- 敏感性：含 GSE153562 的老年组 ----------
    y2 = df[df["age"] == "3m"]
    o2 = df[df["age"].isin(["18m", "21m", "24m", "30m", "1y", "2y"])]
    rows2 = []
    for ct in sorted(df["ct"].unique()):
        y = y2[y2["ct"] == ct]
        o = o2[o2["ct"] == ct]
        if len(y) < 30 or len(o) < 30:
            continue
        rows2.append({
            "ct": ct, "n_3m": len(y), "n_old_all": len(o),
            "delta_M_coord": round(float(o["M_coord"].median() - y["M_coord"].median()), 4),
            "delta_d5": round(float(o["d5"].median() - y["d5"].median()), 4),
            "delta_A_score": round(float(o["A_score"].median() - y["A_score"].median()), 4),
            "p_A_score": float(stats.mannwhitneyu(o["A_score"], y["A_score"],
                                                  alternative="two-sided")[1])})
    out2 = pd.DataFrame(rows2)

    lines = []
    lines.append("P23 走廊分析 (i)：肾器官匹配的成年衰老走廊（task105）")
    lines.append("数据：data/processed/aging_kidney_dualaxis.h5ad（TMS 肾 + GSE153562）")
    lines.append("M 参照：A1 冻结肾参照 mu/sd；锚点质心：sm_anchor_centroid_v1.csv")
    lines.append("口径：M_coord = 5 维肾参照 z 均值（正=幼稚）；d5 = 到锚点质心 5 维欧氏距离；A = sig_score（A 轴签名）")
    lines.append("")
    lines.append("== 主分析：TMS_kidney，3m（性成熟刚达成参照）vs 老年 >=18m ==")
    lines.append(f"可评估细胞类型（两组各 >=30 细胞）：{n} 类")
    lines.append(f"A 轴老年升高（delta_A_score>0）：{n_a_up}/{n} 类；其中 p<0.05：{n_a_sig}/{n} 类")
    lines.append(f"M_coord 变化幅度 <0.1 z：{n_m_small}/{n} 类；d5 变化幅度 <0.1 z：{n_d5_small}/{n} 类")
    lines.append(f"中位 delta_M_coord={out['delta_M_coord'].median():+.4f} z；"
                 f"中位 delta_d5={out['delta_d5'].median():+.4f} z；"
                 f"中位 delta_A_score={out['delta_A_score'].median():+.4f} "
                 f"(中位 delta_A_sd={out['delta_A_sd'].median():+.3f} SD)")
    lines.append(f"参考边界：全重编程 20% 规则 M-escape = {M_ESCAPE_20PCT} z"
                 "（GSE106340 查询集 z；与肾参照 z 的尺度换算见统一度量分析 task107）")
    lines.append("")
    lines.append("逐类型（主分析）：")
    lines.append(out.to_string(index=False))
    lines.append("")
    lines.append("成年段斜率（TMS，3m 起，每月）：")
    lines.append(sl.to_string(index=False))
    lines.append("")
    lines.append("敏感性（合并 GSE153562 1y/2y 老年）：")
    lines.append(out2.to_string(index=False))
    lines.append("")
    med_m = float(out["delta_M_coord"].median())
    med_a = float(out["delta_A_score"].median())
    lines.append("解读（如实）：")
    lines.append(f"- 观察：成年衰老中 A 轴老年升高 {n_a_up}/{n} 类（p<0.05 {n_a_sig}/{n} 类），"
                 f"中位 delta_A_score={med_a:+.3f}（约 {out['delta_A_sd'].median():+.2f} SD）；"
                 f"M_coord 中位变化={med_m:+.3f} z（正=偏幼稚/远离锚点），"
                 f"为 0.67 z 全重编程边界的 {abs(med_m) / M_ESCAPE_20PCT:.0%}；"
                 f"|delta_M_coord|<0.1 z 的类型 {n_m_small}/{n}。")
    lines.append("- 结论：成年衰老以 A 轴漂移为主，但 M 并非严格不动——M_coord 多数类型小幅偏向幼稚方向"
                 "（与 A1 中 old 更远离锚点一致），幅度远小于全重编程 M-escape 边界；"
                 "「M 不动」应作为近似而非精确事实，且 M_coord 与 d5 方向不完全一致（部分类型 d5 下降）。")
    lines.append("- 尺度提醒：0.5 SD（identity cost）与 0.67 z（GSE106340 查询集 z 的 M-escape）度量不同，"
                 "数值不作直接比较；统一度量见 task107。")
    lines.append("- 局限：TMS 3m 每类型细胞数有限（30+）；3m 与老年组来自同一 TMS 队列但不同鼠；")
    lines.append("  合并 GSE153562 时存在数据集批次；A_score 为 09 脚本冻结签名得分。")
    with open(rf"{RES}\kidney_corridor_summary.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\nsaved kidney_corridor_*")


if __name__ == "__main__":
    main()
