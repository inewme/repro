# -*- coding: utf-8 -*-
"""ED 重整（二轮审稿接受条件）：ED3/ED12 撤回内容重绘 + 14 -> 10 压缩重拼。

接受条件（docs/response_letter_NatureAging.md Remaining items 1/3）：
1. ED Fig.3 / ED Fig.12 面板重绘——撤回内容不得以任何视觉形式出现：
   - ED3 b 面板（肾脏 closing-peak motif scan，含 Perturb-seq 交联半幅）整体移除
     （closing 峰集已随 argsort 平局秩审计撤回）；替换面板 = 肾 identity-peak
     cCRE 分析（M2 重审计后存活的 identity 元内容，全部来源冻结 CSV）。
   - ED12 a 面板移除肾 drift-peak 对照注释（"kidney: 314.7 vs 1,082.8 kb,
     z = -7.0"，属撤回的肾 drift-peak 构建）；d 面板肾参照更新为 M2 平均秩
     重审计值（348/373, p=3.8e-29）。肝 ATAC（GSE328206）面板全部保留。
2. ED 14 -> 10 压缩（脚本级重拼，复用 scripts/47 的装配风格）：
   合并映射见 figures_restructure/ed_mapping.md。
   - new ED2 = 旧 ED2 + 旧 ED3（重绘版）  —— 构建内部 + 肾 scATAC 层
   - new ED4 = 旧 ED5 + 旧 ED6           —— bulk 层干预 I-III + 统一图
   - new ED7 = 旧 ED9 + fig_clock_bridge —— 基准 + 甲基化 + 外部钟桥接
   - new ED8 = 旧 ED10 + 旧 ED11         —— Perturb-seq 因果层 + 全身盲测
   - new ED10 = 旧 ED13 + 旧 ED14        —— 跨物种组成分解 + GTEx honesty patches
   其余（旧 ED1/4/7/8/12）编号前移原样重拼（标题条编号烧在图内，必须重渲染）。

新面板全部由冻结 CSV 重绘/重渲染（无随机数；GTEx/猴散点与条形图逐点
复刻 scripts/65/66 口径）。旧 ED14（GTEx honesty patches）此前未拼装，
本脚本首次组装（其 46 单元 rho 主图已在新 Fig 6e，不重复收录）。

输出: figures_restructure/new_ED_fig1..10.png
      figures_restructure/panels/*.png（重绘面板中间产物）
"""
from __future__ import annotations

import os
import string
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from scipy.stats import binomtest

DIR = r"D:\code\bioinformatics\repro"
FIG = os.path.join(DIR, "figures")
RES = os.path.join(DIR, "results")
SUB = os.path.join(DIR, "submission_NatureAging")
OUT = os.path.join(DIR, "figures_restructure")
PAN = os.path.join(OUT, "panels")
os.makedirs(PAN, exist_ok=True)

PANEL_H = 1000          # 47 脚本口径：统一面板高度 px
GAP = 36
TITLE_H = 110
FONT_SIZE_PANEL = 44
FONT_SIZE_TITLE = 40


def _font(size: int, bold: bool = True):
    for name in (["arialbd.ttf", "arial.ttf"] if bold else ["arial.ttf"]):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


# ------------------------------------------------------------------
# 装配（47 风格扩展为多行：每行面板等高 PANEL_H，行按序堆叠，
# 面板字母 a,b,c,... 按行优先自动编号）
# ------------------------------------------------------------------
def assemble_rows(out_path: str, ed_num: int, title: str,
                  rows: list[list[str]]):
    """rows: [[png_path, ...], ...]（路径；字母自动按行优先分配）。"""
    row_imgs = []
    for row in rows:
        imgs = []
        for p in row:
            im = Image.open(p).convert("RGB")
            w = round(im.width * PANEL_H / im.height)
            imgs.append(im.resize((w, PANEL_H), Image.LANCZOS))
        row_imgs.append(imgs)

    W = max(sum(im.width for im in row) + GAP * (len(row) + 1)
            for row in row_imgs)
    H = TITLE_H + PANEL_H * len(rows) + GAP * (len(rows) + 1)
    canvas = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(canvas)
    d.text((GAP, 18), f"Extended Data Fig. {ed_num} | {title}",
           fill="black", font=_font(FONT_SIZE_TITLE))
    letters = iter(string.ascii_lowercase)
    y = TITLE_H
    for row in row_imgs:
        x = GAP
        for im in row:
            canvas.paste(im, (x, y))
            letter = next(letters)
            d.rectangle([x, y, x + 66, y + 66], fill="white")
            d.text((x + 12, y + 4), letter, fill="black",
                   font=_font(FONT_SIZE_PANEL))
            x += im.width + GAP
        y += PANEL_H + GAP
    canvas.save(out_path)
    print("saved", out_path, f"{W}x{H}", flush=True)


def fig_path(name: str) -> str:
    return os.path.join(FIG, name + ".png")


# ------------------------------------------------------------------
# 新面板 1：肾 identity-peak cCRE 替换面板（ED3 撤回 motif scan 的替代）
#   数据：results/m2_identity_ccre_fisher.csv（M2 平均秩重审计）
#         results/atac_ccre_independence.csv（universe / 随机对照，冻结）
#         results/m2_identity_by_ct.csv（逐类型集合构成）
# ------------------------------------------------------------------
def render_kidney_identity_panel():
    f_new = pd.read_csv(os.path.join(RES, "m2_identity_ccre_fisher.csv"))
    row = f_new[f_new["set"] == "identity_new_avg_tie"].iloc[0]
    ind = pd.read_csv(os.path.join(RES, "atac_ccre_independence.csv")) \
            .set_index("item")["value"]
    by_ct = pd.read_csv(os.path.join(RES, "m2_identity_by_ct.csv"))

    id_rate = row["overlap_rate"] * 100                    # 93.30
    rnd_rate = ind["random_ctrl_ccre_overlap"] / 533 * 100  # 99.81（identity 同数随机）
    univ_rate = ind["universe_ccre_overlap"] / ind["universe_peaks"] * 100  # 99.54
    orr, p = row["odds_ratio"], row["p_value"]

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), dpi=200)
    ax = axes[0]
    bars = ax.bar(["identity peaks\n(avg-tie re-audit)",
                   "identity-size\nrandom control",
                   "detectable-peak\nuniverse"],
                  [id_rate, rnd_rate, univ_rate],
                  color=["#4c78a8", "#bbbbbb", "#dddddd"], width=0.62)
    for b, v, n in zip(bars, [id_rate, rnd_rate, univ_rate],
                       [f"{int(row['n_ccre_overlap'])}/{int(row['n_in_universe'])}",
                        f"{int(ind['random_ctrl_ccre_overlap'])}/533",
                        f"{int(ind['universe_ccre_overlap'])}/"
                        f"{int(ind['universe_peaks'])}"]):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.2,
                f"{v:.1f}%\n({n})", ha="center", fontsize=8)
    ax.set_ylim(0, 118)
    ax.set_ylabel("ENCODE mm10 cCRE overlap (%)")
    ax.set_title("cCRE overlap of kidney identity peaks", loc="left",
                 fontsize=10)
    ax.text(0.02, 0.97,
            f"Fisher OR = {orr:.4f}, p = {p:.1e}\n"
            "(identity vs universe; average-tie re-audit)",
            transform=ax.transAxes, va="top", fontsize=8)

    ax = axes[1]
    s = by_ct.sort_values("n_unique_new")
    ax.barh(s["ct"], s["n_unique_new"], color="#4c78a8")
    ax.set_xlabel("unique identity peaks (age-stable, cell-type specific)")
    ax.set_title("identity peaks per cell type", loc="left", fontsize=10)
    setm = pd.read_csv(os.path.join(RES, "m2_identity_peak_set_metrics.csv")) \
             .set_index("metric")["value"]
    tot_u = int(setm["n_stable_unique_peaks_new"])
    tot_r = int(setm["n_stable_rows_new"])
    jac = float(setm["jaccard_unique_peaks"])
    ax.text(0.97, 0.06,
            f"{tot_r} rows / {tot_u} unique peaks, 13 cell types\n"
            f"unique-peak Jaccard vs pre-audit set = {jac:.3f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
    fig.tight_layout()
    out = os.path.join(PAN, "kidney_identity_ccre.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, f"(id {id_rate:.2f}%, rnd {rnd_rate:.2f}%, "
          f"univ {univ_rate:.2f}%, OR {orr:.4g}, p {p:.2e})", flush=True)


# ------------------------------------------------------------------
# 新面板 2/3：肝 ATAC ED12 a/d 重绘
#   a：移除肾 drift-peak 对照注释（撤回的肾 drift→identity 距离 z=-7.0）
#   d：肾参照更新为 M2 平均秩重审计值（348/373, p=3.8e-29）
# ------------------------------------------------------------------
def render_liver_a():
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    ax.bar(["observed", "permutation"], [358.3, 413.4],
           color=["#4c78a8", "#bbbbbb"], width=0.55)
    ax.set_ylabel("median drift→identity distance (kb)")
    ax.set_title("a  Genome partition (liver)", loc="left", fontsize=10)
    ax.text(0.5, 0.94, "one-sided p = 0.885 (1,000 perm, seed 0)",
            transform=ax.transAxes, ha="center", fontsize=8)
    fig.tight_layout()
    out = os.path.join(PAN, "liver_atac_ed12_a_v2.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, "(kidney drift-peak annotation removed)", flush=True)


def render_liver_d():
    df = pd.read_csv(os.path.join(RES, "liver_atac_ccre_overlap.csv"))
    ident = df[df["set"] == "identity_peaks"].iloc[0]
    f_new = pd.read_csv(os.path.join(RES, "m2_identity_ccre_fisher.csv"))
    k = f_new[f_new["set"] == "identity_new_avg_tie"].iloc[0]
    ind = pd.read_csv(os.path.join(RES, "atac_ccre_independence.csv")) \
            .set_index("item")["value"]

    liver_vals = [ident["frac"] * 100,
                  ident["bg_overlap"] / ident["bg_n"] * 100]
    kidney_vals = [k["overlap_rate"] * 100,
                   ind["universe_ccre_overlap"] / ind["universe_peaks"] * 100]
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    x = [0, 1]
    ax.bar([i - 0.18 for i in x], liver_vals, width=0.36,
           color="#4c78a8", label="liver")
    ax.bar([i + 0.18 for i in x], kidney_vals, width=0.36,
           color="#f58518", label="kidney")
    for xi, lv, kv in zip(x, liver_vals, kidney_vals):
        ax.text(xi - 0.18, lv + 1.5, f"{lv:.1f}", ha="center", fontsize=8)
        ax.text(xi + 0.18, kv + 1.5, f"{kv:.1f}", ha="center", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(["identity peaks", "universe"])
    ax.set_ylabel("cCRE overlap (%)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_ylim(0, 118)
    ax.set_title("d  cCRE overlap (post-hoc)", loc="left", fontsize=10)
    ax.text(0.5, 0.965,
            f"liver Fisher p={ident['fisher_p']:.1e};  "
            f"kidney p={k['p_value']:.1e} (avg-tie re-audit)",
            transform=ax.transAxes, ha="center", fontsize=8)
    ax.text(0.5, 0.895,
            "background coverage differs (94.7% vs 99.5%);\ncross-organ "
            "comparison limited to sign contrast",
            transform=ax.transAxes, ha="center", fontsize=7, color="#444")
    fig.tight_layout()
    out = os.path.join(PAN, "liver_atac_ed12_d_v2.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, f"(kidney identity {kidney_vals[0]:.2f}%, "
          f"universe {kidney_vals[1]:.2f}%, p {k['p_value']:.2e})", flush=True)


# ------------------------------------------------------------------
# 新面板 4-7：GTEx / 猕猴组成分解逐面板重渲染（逐点复刻 65/66 口径，
# 全部来自冻结 CSV；suptitle 中关于冻结判定的文字移入面板内注释）
# ------------------------------------------------------------------
GI_UNITS = ["Colon - Transverse", "Colon - Sigmoid", "Esophagus - Mucosa",
            "Small Intestine - Terminal Ileum"]


def render_gtex_scatter():
    S = pd.read_csv(os.path.join(RES, "gtex_deconv_summary.csv"))
    brain = S[S["smts"] == "Brain"]
    gi = S[S["smtsd"].isin(GI_UNITS)]
    cov = S[S["coverage"] == "covered"]
    fig, ax = plt.subplots(figsize=(5.75, 4.8), dpi=200)
    plot_bg = S.drop(brain.index).drop(gi.index).drop(cov.index)
    ax.scatter(plot_bg["rho_age_a_obs"], plot_bg["rho_age_fitted"],
               facecolors="none", edgecolors="#bbbbbb", s=30, lw=1,
               label="other")
    for name, d_, c in [("Brain", brain, "#8e44ad"), ("GI neg", gi, "#2c7fb8"),
                        ("covered", cov, "#c0392b")]:
        ax.scatter(d_["rho_age_a_obs"], d_["rho_age_fitted"], color=c, s=46,
                   label=name, zorder=3)
    lim = [-0.42, 0.42]
    ax.plot(lim, lim, "--", color="#aaaaaa", lw=1)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.axhline(0, color="#dddddd", lw=0.8)
    ax.axvline(0, color="#dddddd", lw=0.8)
    ax.set_xlabel(r"$\rho$(age, $A_{obs}$)  [task44 v4 frozen]")
    ax.set_ylabel(r"$\rho$(age, composition-fitted)")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    ax.text(0.03, 0.99, "46 units; hard-control PASS (rho=v4)",
            transform=ax.transAxes, va="top", fontsize=8.5)
    ax.text(0.03, 0.90,
            "frozen NNLS gate: NOT IDENTIFIABLE\n"
            f"(z-space rel_resid {S['rel_resid_med'].min():.2f}-"
            f"{S['rel_resid_med'].max():.2f}); descriptive/post-hoc",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_title("GTEx A-axis: observed vs composition-fitted", fontsize=10)
    fig.tight_layout()
    out = os.path.join(PAN, "gtex_deconv_scatter.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, flush=True)


def render_gtex_immune():
    S = pd.read_csv(os.path.join(RES, "gtex_deconv_summary.csv"))
    brain = S[S["smts"] == "Brain"]
    gi = S[S["smtsd"].isin(GI_UNITS)]
    fig, ax = plt.subplots(figsize=(5.75, 4.8), dpi=200)
    Ss = S.sort_values("rho_age_immune")
    cols = ["#c0392b" if (q < 0.05 and v > 0) else
            "#3465a4" if (q < 0.05 and v < 0) else "#cccccc"
            for v, q in zip(Ss["rho_age_immune"], Ss["q_immune"])]
    ax.barh(np.arange(len(Ss)), Ss["rho_age_immune"], color=cols, height=0.72)
    ax.set_yticks(np.arange(len(Ss)))
    labels = [t if t.startswith(("Brain", "Colon", "Esophagus - Mucosa",
                                 "Small Intestine", "Artery", "Liver", "Lung",
                                 "Muscle", "Nerve")) else ""
              for t in Ss["smtsd"]]
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.axvline(0, color="#555555", lw=0.8)
    ax.set_xlabel(r"$\rho$(age, immune fraction)   [colored: BH q<0.05]")
    nb = int(((brain["q_immune"] < 0.05) & (brain["rho_age_immune"] > 0)).sum())
    ng = int(((gi["q_immune"] < 0.05) & (gi["rho_age_immune"] < 0)).sum())
    ax.text(0.97, 0.97, f"Brain immune-up sig {nb}/{len(brain)}; "
            f"GI immune-down sig {ng}/{len(gi)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5)
    ax.set_title("GTEx immune-fraction drift vs age (46 units)",
                 fontsize=10)
    fig.tight_layout()
    out = os.path.join(PAN, "gtex_deconv_immune.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, f"(brain up {nb}/{len(brain)}, GI dn {ng}/{len(gi)})",
          flush=True)


def render_macaque_scatter():
    S = pd.read_csv(os.path.join(RES, "macaque_deconv_summary.csv"))
    cov = S["coverage"] == "covered"
    fig, ax = plt.subplots(figsize=(5.75, 4.6), dpi=200)
    ax.scatter(S.loc[~cov, "rho_age_a_obs"], S.loc[~cov, "rho_age_fitted"],
               facecolors="none", edgecolors="#999999", s=42, lw=1.1,
               label="coverage-limited (n=24)")
    ax.scatter(S.loc[cov, "rho_age_a_obs"], S.loc[cov, "rho_age_fitted"],
               color="#c0392b", s=52, label="covered (n=8)")
    lim = [-0.55, 1.05]
    ax.plot(lim, lim, "--", color="#bbbbbb", lw=1)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.axhline(0, color="#dddddd", lw=0.8)
    ax.axvline(0, color="#dddddd", lw=0.8)
    ax.set_xlabel(r"$\rho$(age, $A_{obs}$)")
    ax.set_ylabel(r"$\rho$(age, composition-fitted)")
    ax.legend(frameon=False, fontsize=8.5)
    r_med = S["ratio"].median()
    same = int((np.sign(S["rho_age_fitted"]) ==
                np.sign(S["rho_age_a_obs"])).sum())
    ax.text(0.03, 0.95,
            f"median ratio={r_med:.2f}\nsame-sign {same}/{len(S)}",
            transform=ax.transAxes, va="top", fontsize=8.5)
    ax.set_title("Macaque A-axis: observed vs composition-fitted "
                 "(32 tissues)", fontsize=10)
    fig.tight_layout()
    out = os.path.join(PAN, "macaque_deconv_scatter.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, f"(ratio {r_med:.2f}, same-sign {same}/{len(S)})",
          flush=True)


def render_macaque_immune():
    S = pd.read_csv(os.path.join(RES, "macaque_deconv_summary.csv"))
    fig, ax = plt.subplots(figsize=(5.75, 4.6), dpi=200)
    Ss = S.sort_values("rho_age_immune")
    colors = ["#c0392b" if v > 0 else "#3465a4" for v in Ss["rho_age_immune"]]
    ax.barh(np.arange(len(Ss)), Ss["rho_age_immune"], color=colors,
            height=0.72)
    ax.set_yticks(np.arange(len(Ss)))
    ax.set_yticklabels(Ss["tissue"], fontsize=6.5)
    ax.axvline(0, color="#555555", lw=0.8)
    ax.set_xlabel(r"$\rho$(age, immune fraction)")
    npos = int((S["rho_age_immune"] > 0).sum())
    p_bin = binomtest(npos, len(S), 0.5).pvalue
    ax.text(0.97, 0.97, f"pos {npos}/{len(S)} (binomial p={p_bin:.3f})",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5)
    ax.set_title("Macaque immune-fraction drift vs age (32 tissues)",
                 fontsize=10)
    fig.tight_layout()
    out = os.path.join(PAN, "macaque_deconv_immune.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, f"(pos {npos}/{len(S)}, binom p={p_bin:.4f})",
          flush=True)


# ------------------------------------------------------------------
# 新面板 8：GTEx 阳性单位批次残差化审计（旧 ED14 honesty patch；
# 冻结产物 results/m7_gtex_positive_units_batch_audit.csv，24 行）
# ------------------------------------------------------------------
def render_gtex_batch_audit():
    A = pd.read_csv(os.path.join(RES, "m7_gtex_positive_units_batch_audit.csv"))
    pos = A[A["set"].str.startswith("pos_sig")]
    neg = A[A["set"].str.startswith("gi_neg")]
    new = A[A["set"].str.startswith("new_pos")]
    n_pos, surv = len(pos), int(pos["sig_resid"].eq("pos").sum())
    dirkeep = int((pos["rho_resid"] > 0).sum())
    n_neg, neg_surv = len(neg), int(neg["sig_resid"].eq("neg").sum())
    assert (n_pos, surv, dirkeep, n_neg, neg_surv, len(new)) == \
        (15, 12, 15, 5, 2, 4), "audit counts drifted from frozen values"

    group_style = [("pos_sig", "#4c78a8", "positive-significant (v4, n=15)"),
                   ("gi_neg", "#f58518", "GI negatives (n=5)"),
                   ("new_pos", "#54a24b",
                    "new positive after residualization (n=4)")]
    frames = []
    for prefix, color, label in group_style:
        g = A[A["set"].str.startswith(prefix)].sort_values("rho_resid")
        g = g.assign(_color=color, _label=label)
        frames.append(g)
    P = pd.concat(frames).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(7.4, 5.8), dpi=200)
    for i, r in P.iterrows():
        ax.plot([r["rho_raw"], r["rho_resid"]], [i, i],
                color=r["_color"], lw=1.1, alpha=0.75, zorder=2)
    ax.scatter(P["rho_raw"], P.index, s=26, facecolors="white",
               edgecolors=P["_color"], lw=1.1, zorder=3, label="raw (v4)")
    ax.scatter(P["rho_resid"], P.index, s=30, color=P["_color"], zorder=4,
               label="batch-residualized")
    ax.set_yticks(np.arange(len(P)))
    ax.set_yticklabels(P["smtsd"], fontsize=6.5)
    ax.axvline(0, color="#555555", lw=0.8)
    ax.set_xlabel(r"$\rho$(age band, A axis)  —  open: raw v4, "
                  "filled: within-batch residualized")
    for prefix, color, label in group_style:
        n_g = int(P["set"].str.startswith(prefix).sum())
        ax.scatter([], [], s=30, color=color, label=f"{label}")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax.text(0.03, 0.985,
            f"positive units: {surv}/{n_pos} retain significance, "
            f"{dirkeep}/{n_pos} keep positive direction;\n"
            f"GI negatives {n_neg} → {neg_surv}; verdict grid unchanged "
            "(P18 SUPPORTED, patch ROBUST)",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_title("GTEx batch-residualization audit (SMNABTCH)", fontsize=10)
    fig.tight_layout()
    out = os.path.join(PAN, "gtex_batch_audit.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, flush=True)


# ------------------------------------------------------------------
# 修订扩展（2026-12-13）：甲基化 register 扩展新面板（ED7 d/e）
#   数据源：results/register_extension/ 下 axis2 独立预注册审计报告的冻结
#   逐字转写 CSV（来源 D:\code\bioinformatics\axis2\docs\final_harvest.md，
#   tag v1.0-harvest）。转写纪律：数字逐字、不改写不复算；面板渲染前先对
#   冻结值做 assert，数值漂移即报错停止（同 render_gtex_batch_audit 口径）。
#   引用纪律：两面板在图注与补充材料中一律注明「独立预注册审计，独立代码库」。
# ------------------------------------------------------------------
REG = os.path.join(RES, "register_extension")


def render_register_timecourse():
    """ED7 d：重编程时程 devAge 面板（D-2 GSE54848，450K，30 样本）。

    左轴 Bohlin 发育钟（孕周当量），右轴 horvath2013 衰老钟（岁），
    两钟同降 = 发育回拨（co-reset，25/30 样本）；hESC H9 锚线取冻结值
    17.58 周；iPSC p1–p3 为审计报告原文给出的区间（16.19–16.68 周），
    画成区间竖线，不虚构中位点。"""
    df = pd.read_csv(os.path.join(REG, "f5_gse54848_devage_timecourse.csv"),
                     comment="#", encoding="utf-8-sig").set_index("label")
    # 冻结值 assert（与 final_harvest §2 逐字一致）
    for lbl, col, want in [("day0", "bohlin_weeks_min", 24.71),
                           ("day28", "bohlin_weeks_min", 16.27),
                           ("hESC_H9", "bohlin_weeks_min", 17.58),
                           ("day0", "horvath2013_years_min", 54.17),
                           ("day28", "horvath2013_years_max", -0.46)]:
        assert abs(float(df.loc[lbl, col]) - want) < 1e-9, \
            f"冻结值漂移：{lbl}/{col} 与 final_harvest §2 不一致"

    order = ["day0", "day3", "day7", "day11", "day15", "day20", "day28",
             "iPSC_p1_p3", "iPSC_201B7", "hESC_H9"]
    xt = ["day 0", "day 3", "day 7", "day 11", "day 15", "day 20", "day 28",
          "iPSC\np1–p3", "iPSC\n201B7", "hESC\nH9"]
    day_idx = [i for i, l in enumerate(order) if l.startswith("day")]
    b_day = [float(df.loc[l, "bohlin_weeks_min"])
             for l in order if l.startswith("day")]
    h_day = [float(df.loc[l, "horvath2013_years_min"])
             for l in order if l.startswith("day")]

    fig, ax1 = plt.subplots(figsize=(7.4, 4.8), dpi=200)
    ax2 = ax1.twinx()
    i3 = order.index("iPSC_p1_p3")
    i7 = order.index("iPSC_201B7")
    ih = order.index("hESC_H9")

    ln1, = ax1.plot(day_idx, b_day, "-o", color="#4c78a8", lw=1.6, ms=5,
                    label="Bohlin (developmental clock)")
    ln2, = ax2.plot(day_idx, h_day, "-s", color="#c0392b", lw=1.6, ms=5,
                    label="horvath2013 (aging clock)")
    # iPSC p1–p3 区间竖线（min–max，审计原文区间，不取中点）
    ax1.plot([i3, i3], [float(df.loc["iPSC_p1_p3", "bohlin_weeks_min"]),
                        float(df.loc["iPSC_p1_p3", "bohlin_weeks_max"])],
             color="#4c78a8", lw=4, alpha=0.7, solid_capstyle="butt")
    ax2.plot([i3, i3], [float(df.loc["iPSC_p1_p3", "horvath2013_years_min"]),
                        float(df.loc["iPSC_p1_p3", "horvath2013_years_max"])],
             color="#c0392b", lw=4, alpha=0.7, solid_capstyle="butt")
    ax1.scatter([i7], [float(df.loc["iPSC_201B7", "bohlin_weeks_min"])],
                marker="D", s=26, color="#4c78a8", zorder=4)
    ax2.scatter([i7], [float(df.loc["iPSC_201B7", "horvath2013_years_min"])],
                marker="D", s=26, color="#c0392b", zorder=4)
    ax1.scatter([ih], [float(df.loc["hESC_H9", "bohlin_weeks_min"])],
                marker="*", s=130, color="#2c7fb8", zorder=5)
    ax2.scatter([ih], [float(df.loc["hESC_H9", "horvath2013_years_min"])],
                marker="*", s=130, color="#e07b39", zorder=5)
    # hESC H9 发育钟锚线（17.58 周，冻结值）
    ax1.axhline(float(df.loc["hESC_H9", "bohlin_weeks_min"]), ls="--", lw=1,
                color="#2c7fb8", alpha=0.7)
    ax1.text(0.08, float(df.loc["hESC_H9", "bohlin_weeks_min"]) + 0.3,
             "hESC H9 anchor (17.58 wk)", fontsize=7.5, color="#2c7fb8")

    ax1.set_xticks(np.arange(len(order)))
    ax1.set_xticklabels(xt, fontsize=8)
    ax1.set_ylabel("developmental clock (Bohlin, gestational-week "
                   "equivalents)", fontsize=8.5)
    ax2.set_ylabel("aging clock (horvath2013, years)", fontsize=8.5,
                   color="#c0392b")
    ax1.set_xlabel("reprogramming time course (HDF\u2192iPSC, 450K; "
                   "30 samples)", fontsize=8.5)
    ax1.set_title("Reprogramming resets both clocks together "
                  "(developmental co-reset)", loc="left", fontsize=10)
    ax1.legend(handles=[ln1, ln2], frameon=False, fontsize=8,
               loc="center left", bbox_to_anchor=(0.02, 0.52))
    ax1.text(0.02, 0.97, "co-reset: both clocks fall in lockstep "
             "(25/30 samples)", transform=ax1.transAxes, va="top",
             fontsize=8, color="#34597a")
    ax1.text(0.02, 0.38, "aging clock 54.17 \u2192 \u22120.46 y "
             "(total \u221254.6 y)\ndevAge 24.71 \u2192 16.27 wk, "
             "floor \u224816 wk (iPSC 16.19\u201316.68)",
             transform=ax1.transAxes, va="top", fontsize=7.5, color="#444")
    ax1.text(0.99, 0.02, "devAge readings = relative displacements in clock "
             "units\n(GA clocks extrapolate post-natally; audit "
             "measurement note)", transform=ax1.transAxes, ha="right",
             va="bottom", fontsize=7, color="#444")
    fig.tight_layout()
    out = os.path.join(PAN, "register_devage_timecourse.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, "(D-2 co-reset 25/30; frozen transcription)",
          flush=True)


def render_register_plane():
    """ED7 e：双钟平面三情形面板（co-reset / 整体年龄交换 / 病理性贴龄）。

    坐标为定性方向示意（示意图性质，面板内注明），全部数值取冻结转写
    f5_dualclock_scenarios.csv（final_harvest §1.3 逐字值）；目标象限
    （eAge 降 ∧ devAge 不降）在全部审计数据中缺席，如实标注。"""
    S = pd.read_csv(os.path.join(REG, "f5_dualclock_scenarios.csv"),
                    comment="#", encoding="utf-8-sig")
    v = S.set_index(["scenario", "quantity"])["value"]
    # 冻结值 assert（与 final_harvest §1.3 逐字一致）
    assert v[("co_reset", "samples in two-clock co-decline "
              "(co-reset) quadrant")] == "25/30", "冻结值漂移：co-reset 25/30"
    assert v[("whole_age_exchange", "OldHet vs OldIso median age "
              "difference")] == "-0.29", "冻结值漂移：OldHet −0.29"
    assert v[("whole_age_exchange", "YoungHet vs YoungIso median age "
              "difference")] == "+0.18", "冻结值漂移：YoungHet +0.18"
    assert v[("pathological_on_target", "horvath2013 acceleration median "
              "HGPS vs CTRL")] == "+0.5 vs +0.4", "冻结值漂移：HGPS +0.5/+0.4"

    fig, ax = plt.subplots(figsize=(7.4, 4.8), dpi=200)
    # 目标象限：eAge 降（左半平面）∧ devAge 不降（水平窄带）；缺席如实标注
    ax.axvspan(-1.35, 0, ymin=0.40, ymax=0.60, color="#d9f0d3", zorder=0)
    ax.text(-0.675, 0.0, "target quadrant:\neAge \u2193 \u2227 devAge flat\n"
            "absent in all audited data", ha="center", va="center",
            fontsize=8, color="#2e7d32")
    ax.axhline(0, color="#bbbbbb", lw=0.8, zorder=1)
    ax.axvline(0, color="#bbbbbb", lw=0.8, zorder=1)

    akw = dict(width=0.02, head_width=0.07, head_length=0.09,
               length_includes_head=True)
    # ① 发育回拨（co-reset）：两钟同降 → 对角向左下
    ax.arrow(0, 0, -0.75, -0.70, color="#4c78a8", zorder=3, **akw)
    ax.text(-1.32, -1.32, "developmental co-reset (D-2, reprogramming)\n"
            "25/30 samples; both clocks fall in lockstep\n"
            "\u0394eAge \u221254.6 y; \u0394devAge \u22128.4 wk Bohlin / "
            "\u221210.7 wk Knight", fontsize=7.5, color="#34597a",
            ha="left", va="bottom")
    # ② 整体年龄交换：两端相向移动、中点不动（y≈0 带）
    ax.arrow(0, 0.42, -0.62, 0, color="#f58518", zorder=3, **akw)
    ax.arrow(0, 0.42, 0.62, 0, color="#f58518", zorder=3, **akw)
    ax.text(0, 0.56, "whole-age exchange (D-4, heterochronic parabiosis)\n"
            "OldHet \u22120.29 (p = 0.032)  \u2194  YoungHet +0.18 "
            "(p = 0.008); midpoint invariant", fontsize=7.5,
            color="#a35b10", ha="center", va="bottom")
    # ③ 病理性贴龄：衰老钟贴实龄、无分离（原点附近）
    ax.scatter([0], [0], s=110, marker="o", facecolors="none",
               edgecolors="#c0392b", lw=2.0, zorder=5)
    ax.text(0.10, -0.30, "pathological on-target (D-1, HGPS blood)\n"
            "acceleration median +0.5 vs CTRL +0.4;\nno separation "
            "(Horvath 2018-consistent)", fontsize=7.5, color="#8c2d2d",
            ha="left", va="top")

    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.35, 1.35)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("aging-clock (eAge) displacement   \u2190  youngward",
                  fontsize=8.5)
    ax.set_ylabel("developmental-clock (devAge) displacement", fontsize=8.5)
    ax.set_title("Dual-clock plane: three behaviours, one absent quadrant "
                 "(schematic; frozen audit values)", loc="left", fontsize=10)
    ax.text(0.99, 0.01, "schematic \u2014 directions qualitative, all numbers "
            "verbatim from the independent preregistered audit "
            "(independent codebase)", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=6.8, color="#444")
    fig.tight_layout()
    out = os.path.join(PAN, "register_dualclock_plane.png")
    fig.savefig(out)
    plt.close(fig)
    print("saved", out, "(3 scenarios + absent target quadrant; frozen "
          "transcription)", flush=True)


# ------------------------------------------------------------------
# 10 幅新 ED 的行布局配置（面板路径按行给出）
# ------------------------------------------------------------------
def build_all(only=None):
    p_kid = os.path.join(PAN, "kidney_identity_ccre.png")
    p_la, p_ld = (os.path.join(PAN, "liver_atac_ed12_a_v2.png"),
                  os.path.join(PAN, "liver_atac_ed12_d_v2.png"))
    p_gsc, p_gim = (os.path.join(PAN, "gtex_deconv_scatter.png"),
                    os.path.join(PAN, "gtex_deconv_immune.png"))
    p_msc, p_mim = (os.path.join(PAN, "macaque_deconv_scatter.png"),
                    os.path.join(PAN, "macaque_deconv_immune.png"))
    p_aud = os.path.join(PAN, "gtex_batch_audit.png")

    EDS = [
        (1, "GSE224438 cohort QC and cell-type signature overview",
            [[fig_path("GSE224438_qc_umap"), fig_path("GSE224438_signature_bars")]]),
        (2, "M/A axis construction internals and the kidney scATAC "
            "identity-element layer",
            [[fig_path("fig_ma_corr_heatmap_v3"), fig_path("fig_a1_age_v3")],
             [fig_path("fig_atac_lsi_age"), p_kid]]),
        (3, "Cross-tissue constraint and safety-window threshold sensitivity",
            [[fig_path("fig_crosstissue_brain_v1"),
              fig_path("fig_threshold_sensitivity")]]),
        (4, "Bulk-tier interventions: p16-OSK tissues, EZH2 CRISPRa liver, "
            "sustained 4F and the unified cross-intervention map",
            [[fig_path("fig_intervention_gse201710"),
              fig_path("fig_ezh2_liver_validation")],
             [fig_path("fig_gse144600_validation"),
              fig_path("ED_crossinterv_quant_map")]]),
        (5, "Population-tier interventions: CR/rapamycin ladder and "
            "heterochronic parabiosis",
            [[fig_path("fig_cr_rapamycin"),
              fig_path("fig_parabiosis_dualaxis")]]),
        (6, "Human post-mortem brain snRNA-seq: mouse brain aging "
            "signature tracks donor age",
            [[fig_path("fig_gse291605_wholebrain_aging")]]),
        (7, "Signature benchmark, the methylation register, the "
            "pan-mammalian clock bridge and the dual-clock plane",
            [[fig_path("fig_signature_benchmark")],
             [fig_path("fig_methylation_pairing")],
             [fig_path("fig_clock_bridge")],
             [os.path.join(PAN, "register_devage_timecourse.png")],
             [os.path.join(PAN, "register_dualclock_plane.png")]]),
        (8, "Perturb-seq causal layer and the pre-registered whole-body "
            "OSKM blind test",
            [[fig_path("fig_perturbseq_framework_map"),
              fig_path("fig_perturbseq_stats")],
             [fig_path("fig_perturbseq_axis_loop"),
              os.path.join(SUB, "fig_blindtest_wholebody.png")]]),
        (9, "Pre-registered liver ATAC replication test of the regulatory "
            "partition (negative result)",
            [[p_la, fig_path("liver_atac_ed12_b")],
             [fig_path("liver_atac_ed12_c"), p_ld]]),
        (10, "Cross-species bulk composition decomposition and GTEx "
             "honesty patches",
             [[p_aud, p_gsc, p_gim], [p_msc, p_mim]]),
    ]
    for num, title, rows in EDS:
        if only is not None and num != only:
            continue
        assemble_rows(os.path.join(OUT, f"new_ED_fig{num}.png"), num,
                      title, rows)


def main():
    # 用法：python scripts/75_ed_restructure.py [ed_num]
    #   不带参数 = 全量重渲染（原行为）；带编号（如 7）= 只重渲染该幅
    #   new_ED_fig 及其依赖的新面板（register 扩展只动 ED7，其余 9 幅不动）。
    only = None
    if len(sys.argv) > 1 and sys.argv[1].strip().isdigit():
        only = int(sys.argv[1])
    if only in (None, 7):
        render_register_timecourse()
        render_register_plane()
    if only in (None, 1):
        render_kidney_identity_panel()
    if only in (None, 9):
        render_liver_a()
        render_liver_d()
    if only in (None, 10):
        render_gtex_scatter()
        render_gtex_immune()
        render_macaque_scatter()
        render_macaque_immune()
        render_gtex_batch_audit()
    build_all(only)


if __name__ == "__main__":
    main()
