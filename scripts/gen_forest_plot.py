# -*- coding: utf-8 -*-
"""生成 A 轴效应量森林图（D 项）：全数据集 ΔA_sig 效应一图总览。
口径约定：ΔA_sig = 干预组 − 对照组（z 单位，各数据集内部口径不可跨集绝对比较），
负 = 向年轻（重置方向），正 = 向老。数据源：results/ 各任务冻结结果 CSV +
paper_core_numbers.md（人工核对过的冻结数字，注明来源）。
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei",
                                          "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (组, 数据集/比较, ΔA_sig, p 文本, 来源)
ROWS = [
    ("延长寿命干预（阳性参照）", "HSC lifelong CR (GSE284988)", -0.287, "p=0.005", "paper_core L815"),
    ("延长寿命干预（阳性参照）", "Rapamycin+Acarbose lifelong (f)", -0.641, "p=0.025", "paper_core L804"),
    ("完整程序·老年漂移底物", "OSKM SVZ sc (GSE224438, 12ct median)", -0.376, "8/9 ct sig", "reprogram_a_axis_brain_v1.csv"),
    ("完整程序·老年漂移底物", "OSKM aged cortex spatial (Sun2024, 4ct mouse-avg)", -0.053, "12/15 toward", "preregistered_sun2024"),
    ("短程/不完全程序（阴性链）", "full reprog young MEF iPSC (GSE106340)", +0.036, "flat (ref D0)", "a_axis_kinetics_gse106340.csv"),
    ("短程/不完全程序（阴性链）", "single-TF screen hits (task36)", -0.003, "p=0.323", "preregistered_pnas2025"),
    ("短程/不完全程序（阴性链）", "liver bulk EZH2 aged (task36-6)", -0.017, "p=0.977", "liver_bulk_ezh2_asig.csv"),
    ("短程/不完全程序（阴性链）", "OSKM young pancreas (task37)", +0.092, "p=5.75e-76", "preregistered_gse188819"),
    ("短程/不完全程序（阴性链）", "SOKM aged adipo (task41)", +0.051, "p=7.6e-181", "preregistered_gse176206"),
    ("短程/不完全程序（阴性链）", "SOKM young adipo (task41)", +0.039, "p=4.8e-80", "preregistered_gse176206"),
    ("短程/不完全程序（阴性链）", "SOKM aged MSC (task41)", +0.155, "p~0", "preregistered_gse176206"),
    ("短程/不完全程序（阴性链）", "SOKM young MSC (task41)", +0.135, "p~0", "preregistered_gse176206"),
    ("临床锚点（对照，非重编程）", "AD vs Control donor-level (task40)", -0.009, "p=0.111", "preregistered_ad_scna_anchors"),
    ("临床锚点（对照，非重编程）", "cerulein vs WT young pancreas (task37)", +0.131, "0.122 vs -0.009", "preregistered_gse188819"),
    ("例外（如实展示）", "SVZ neuron (反向例外)", +3.661, "5.5e-7", "reprogram_a_axis_brain_v1.csv"),
]

COLORS = {
    "延长寿命干预（阳性参照）": "#1a7f37",
    "完整程序·老年漂移底物": "#1f77b4",
    "短程/不完全程序（阴性链）": "#d62728",
    "临床锚点（对照，非重编程）": "#7f7f7f",
    "例外（如实展示）": "#ff7f0e",
}

with open(os.path.join(DIR, "results", "asig_effect_summary.csv"), "w",
          newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["group", "comparison", "dA_sig", "p_or_note", "source"])
    for r in ROWS:
        w.writerow(r)

fig, ax = plt.subplots(figsize=(11.5, 7.2))
rows = ROWS[::-1]  # 自上而下按定义顺序
ys = range(len(rows))
for y, (grp, lab, d, p, src) in zip(ys, rows):
    c = COLORS[grp]
    ax.scatter(d, y, s=64, color=c, zorder=3,
               marker="D" if "例外" in grp else "o")
    ax.text(3.55, y, p, va="center", fontsize=8.5, color="#333")
ax.axvline(0, color="k", lw=1, ls="--", zorder=1)
ax.set_yticks(list(ys))
ax.set_yticklabels([r[1] for r in rows], fontsize=8.5)
# 组分隔线与组标题
bounds, seen = [], None
for y, (grp, *_ ) in enumerate(rows):
    if grp != seen:
        bounds.append((y, grp))
        seen = grp
for y, grp in bounds[1:]:
    ax.axhline(y - 0.5, color="#cccccc", lw=0.7)
for y, grp in bounds:
    ax.text(-3.55, y - 0.42, grp, fontsize=9, color=COLORS[grp], weight="bold")
ax.text(0.02, 0.985, "← reset (younger)     ΔA_sig (z, within-dataset)     older →",
        transform=ax.transAxes, fontsize=9, ha="left", style="italic")
ax.set_xlim(-3.8, 4.3)
ax.set_xlabel("ΔA_sig (intervention − control); negative = toward young", fontsize=10)
ax.set_title("A-axis reset boundary: cross-dataset effect map (tasks 33-41)",
             fontsize=12, weight="bold")
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(left=False)
plt.tight_layout()
out = os.path.join(DIR, "figures", "fig_forest_asig.png")
plt.savefig(out, dpi=200, bbox_inches="tight")
print("written:", out)
print("written:", os.path.join(DIR, "results", "asig_effect_summary.csv"))
