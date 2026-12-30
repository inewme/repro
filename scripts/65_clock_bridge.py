# -*- coding: utf-8 -*-
"""task52：正式外部哺乳动物钟 × A 轴跨模态桥接（预注册 preregistered_clock_bridge.md，2026-12-09 冻结）。

数据：GSE295416 β 矩阵（HorvathMammalMethylChip320，本地）× Lu 2023 官方
pan-mammalian 钟系数（clock1/2/3，data/raw/clock*.csv，jsDelivr 镜像）。
A 轴锚 = 44 脚本冻结输出 methylation_pairing_sample_scores.csv（硬对照
组均值 0.424 / -0.530，mismatch → FATAL）。

口径（预注册 F1）：列 base ID = cgID.split("_")[0]，多变体列取均值；
特征缺失 → 贡献置 0（官方 mammalian2 reference=0 约定）；覆盖逐钟披露
（特征命中 + Σ|β| 质量比）；E5 敏感性 = 缺失插补 β=0.35。

终点：E1 clock1 校验（Welch + P(old>young)≥0.95）；E2 主终点
Spearman(clock1 DNAmAge, A_axis)，<0.2 判独立注册升格；E3 clock2/3
线性分一致性；E4 与⑬内构 score 一致性；E5 插补敏感性。
"""
import hashlib
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
BETA = rf"{DIR}\data\raw\GSE295416_beta.txt.gz"
ANCHOR = rf"{RES}\methylation_pairing_sample_scores.csv"

YOUNG = ["M1", "M2", "M3", "M4", "M10", "M11", "M12", "M13"]
OLD = ["M5", "M6", "M7", "M8", "M9", "M14", "M15", "M16", "M17", "M18"]
IMPUTE_ALT = 0.35   # E5 敏感性插补值


def load_clock(name, beta_col):
    """读官方系数表：首数据行=Intercept，其余=CpG 特征。"""
    df = pd.read_csv(rf"{DIR}\data\raw\{name}")
    coef = dict(zip(df["var"][1:], df[beta_col][1:].astype(float)))
    icpt = float(df[beta_col][0])
    sha = hashlib.sha256(
        open(rf"{DIR}\data\raw\{name}", "rb").read()).hexdigest()[:16]
    print(f"{name}: intercept={icpt:.6f} | features={len(coef)} | sha{sha}")
    return coef, icpt


def main():
    # ---------------- 0. 冻结锚硬对照 ----------------
    sc = pd.read_csv(ANCHOR, index_col=0)
    m_old = sc.loc[OLD, "A_axis"].mean()
    m_young = sc.loc[YOUNG, "A_axis"].mean()
    print(f"anchor A_axis means: Old {m_old:.3f} / Young {m_young:.3f}")
    if not (abs(m_old - 0.424) < 5e-3 and abs(m_young - (-0.530)) < 5e-3):
        raise SystemExit("FATAL: A 轴锚硬对照 mismatch，停判（预注册 F3）")

    # ---------------- 1. 时钟系数 ----------------
    c1, i1 = load_clock("clock1.csv", "beta_clock1")
    c2, i2 = load_clock("clock2.csv", "beta_clock2")
    c3, i3 = load_clock("clock3.csv", "beta_clock3")

    # ---------------- 2. β 矩阵读入 + base ID 映射 ----------------
    beta = pd.read_csv(BETA, index_col=0)
    print(f"beta raw: {beta.shape[1]} cols x {beta.shape[0]} samples")
    bases = [c.split("_")[0] for c in beta.columns]
    need = set(c1) | set(c2) | set(c3)
    hit_cols = [c for c, b in zip(beta.columns, bases) if b in need]
    print(f"clock-relevant columns: {len(hit_cols)} "
          f"({beta[hit_cols].shape[1]} raw -> aggregated)")
    sub = beta[hit_cols].copy()
    sub.columns = [b for c, b in zip(beta.columns, bases) if b in need]
    n_var = sub.shape[1]
    sub = sub.T.groupby(level=0).mean().T.loc[beta.index]   # 多变体列取均值（F1）
    print(f"aggregated base-CpG matrix: {sub.shape} (from {n_var} variant cols)")

    # ---------------- 3. 时钟得分 ----------------
    def clock_score(coef, icpt, mat, impute=None):
        feats_hit = [g for g in coef if g in mat.columns]
        miss = [g for g in coef if g not in mat.columns]
        mass_all = sum(abs(v) for v in coef.values())
        mass_hit = sum(abs(coef[g]) for g in feats_hit)
        x = mat.reindex(columns=feats_hit).values          # 样本 × 命中特征
        b = np.array([coef[g] for g in feats_hit])
        linear = mat.reindex(columns=feats_hit).mul(b, axis=1).sum(axis=1)
        linear = linear + icpt
        if impute is not None:
            # 缺失特征 β 一律按 impute 值插补：贡献 = impute × Σ(缺失系数)
            linear = linear + float(np.sum([coef[g] for g in miss])) * impute
        print(f"  hit {len(feats_hit)}/{len(coef)} | Σ|β| coverage "
              f"{mass_hit / mass_all:.3f} | missing {len(miss)}")
        return linear, len(feats_hit), mass_hit / mass_all

    print("clock1:"); lin1, n1, cov1 = clock_score(c1, i1, sub)
    print("clock2:"); lin2, n2, cov2 = clock_score(c2, i2, sub)
    print("clock3:"); lin3, n3, cov3 = clock_score(c3, i3, sub)
    dnam1 = np.exp(lin1) - 2.0          # anti_logp2（官方公式，单位年）
    print("clock1 E5 敏感性插补 0.35:")
    lin1b, _, _ = clock_score(c1, i1, sub, impute=IMPUTE_ALT)
    dnam1b = np.exp(lin1b) - 2.0

    out = pd.DataFrame({
        "group": ["Young" if m in YOUNG else "Old" for m in sub.index],
        "A_axis": sc.loc[sub.index, "A_axis"],
        "meth_age_score": sc.loc[sub.index, "meth_age_score"],
        "clock1_linear": lin1, "clock1_dnam_age": dnam1,
        "clock1_dnam_age_imp035": dnam1b,
        "clock2_relative_linear": lin2, "clock3_linear": lin3},
        index=sub.index)
    out.index.name = "sample"
    out.to_csv(rf"{RES}\clock_bridge_sample_scores.csv")

    # ---------------- 4. 终点 E1-E5 ----------------
    g = out["group"]
    rows = []

    def add(test, **kw):
        rows.append({"test": test, **kw})
        print(f"  {test}: {kw}")

    # E1 校验
    t1, p1 = stats.ttest_ind(dnam1[g == "Old"], dnam1[g == "Young"],
                             equal_var=False)
    u1, pu1 = stats.mannwhitneyu(dnam1[g == "Old"], dnam1[g == "Young"],
                                 alternative="greater")
    pyoung = stats.mannwhitneyu(dnam1[g == "Young"], dnam1[g == "Old"],
                                alternative="greater")[1]
    p_first = float((dnam1[g == "Old"].values[:, None]
                     > dnam1[g == "Young"].values[None, :]).mean())
    add("E1_clock1_validation", mean_old=float(dnam1[g == "Old"].mean()),
        mean_young=float(dnam1[g == "Young"].mean()), welch_t=float(t1),
        welch_p=float(p1), p_old_greater=float(pu1), p_young_greater=float(pyoung),
        frac_old_gt_young=p_first)
    e1_ok = p_first >= 0.95

    def sp(x, y, tag):
        r, p = stats.spearmanr(x, y)
        return r, float(p)

    r2, p2 = sp(dnam1, out["A_axis"], "clock1")
    add("E2_clock1_vs_A_axis", spearman=float(r2), p=float(p2),
        verdict=("STRONG-COUPLE" if r2 >= 0.4 and p2 < 0.05 else
                 "PARTIAL" if r2 >= 0.2 else "INDEPENDENT-CONFIRMED"),
        e1_gate_ok=e1_ok)
    r3, p3 = sp(lin2, out["A_axis"], "clock2")
    add("E3_clock2_relative_vs_A_axis", spearman=float(r3), p=float(p3))
    r4, p4 = sp(lin3, out["A_axis"], "clock3")
    add("E3_clock3_linear_vs_A_axis", spearman=float(r4), p=float(p4))
    r5, p5 = sp(dnam1, out["meth_age_score"], "consistency")
    add("E4_clock1_vs_in_data_score", spearman=float(r5), p=float(p5))
    t1b, p1b = stats.ttest_ind(dnam1b[g == "Old"], dnam1b[g == "Young"],
                               equal_var=False)
    r2b, p2b = sp(dnam1b, out["A_axis"], "clock1_imp035")
    add("E5_clock1_imp035", mean_old=float(dnam1b[g == "Old"].mean()),
        mean_young=float(dnam1b[g == "Young"].mean()), welch_p=float(p1b),
        spearman_vs_A=float(r2b), p=float(p2b))

    tests = pd.DataFrame(rows)
    tests.to_csv(rf"{RES}\clock_bridge_tests.csv", index=False)
    print("\n=== 判读 ===")
    e2 = tests[tests["test"] == "E2_clock1_vs_A_axis"].iloc[0]
    print(f"E1 gate (frac old>young >=0.95): {'PASS' if e1_ok else 'FAIL'}")
    print(f"E2 verdict: {e2['verdict']} (rho={e2['spearman']:.3f}, p={e2['p']:.3g})")
    print(f"E5 sensitivity: rho={r2b:.3f} (主口径 {r2:.3f})")

    # ---------------- 5. 图 ----------------
    fig, axes_ = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax = axes_[0]
    colors = {"Young": "#3b7bb8", "Old": "#c0392b"}
    for i, gg in enumerate(["Young", "Old"]):
        v = dnam1[g == gg]
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.06, 0.06, len(v)),
                   v, s=45, alpha=0.85, color=colors[gg])
        ax.hlines(v.mean(), i - 0.18, i + 0.18, color="k", lw=1.6)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Young (6.18 mo)", "Old (19.76 mo)"])
    ax.set_ylabel("clock1 DNAmAge (years)")
    ax.set_title(f"Lu 2023 clock1 validation: Welch p={p1:.2g}")
    ax = axes_[1]
    for gg in ["Young", "Old"]:
        m = g == gg
        ax.scatter(dnam1[m], out.loc[m, "A_axis"], s=55, color=colors[gg],
                   label=gg)
    ax.set_xlabel("clock1 DNAmAge (years)")
    ax.set_ylabel("A axis (RNA, 44-script frozen)")
    ax.set_title(f"cross-modal rho={r2:.2f} (p={p2:.2g})")
    ax.legend(fontsize=8)
    fig.suptitle("Formal pan-mammalian clock vs transcriptomic A axis "
                 "(GSE295416+295587, same 18 mice)")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_clock_bridge.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
