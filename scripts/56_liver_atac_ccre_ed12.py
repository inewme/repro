"""增量 B post-hoc 收尾（预注册修订预留项）：肝 ATAC 峰 vs ENCODE
SCREEN V3 mm10 cCRE 的 Fisher 重叠分析 + ED Fig.12 面板图。

口径镜像 14 脚本（肾模块 3）：
- overlap = 峰区间与 cCRE 区间任一碱基相交（searchsorted 区间查询）；
- 背景全集 = 内核检出峰（drift_peaks_all.csv.gz，34,632 峰）；
- Fisher 2x2：集合 overlap vs 全集 overlap；
- 随机对照：与身份峰同数的全集随机峰（种子 0，单次抽取，同 14 脚本）。

输出: results/liver_atac_ccre_overlap.csv
      figures/liver_atac_ed12_a-d.png（ED12 拼装面板）
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

DIR = r"D:\code\bioinformatics\repro"
KOUT = os.path.join(DIR, r"data\raw\GSE328206\kaggle_atac\out")
PEAKS = os.path.join(DIR, r"data\raw\GSE328206\kaggle_extract\out\archR_peaks.bed")
CCRE = os.path.join(DIR, r"data\external\mm10-cCREs.bed")
FIG = os.path.join(DIR, r"figures")
RES = os.path.join(DIR, r"results")
OUT = os.path.join(RES, r"liver_atac_ccre_overlap.csv")

TOP = 500

# 肾模块 3 参照值（results/atac_ccre_independence.csv，14 脚本输出）
KIDNEY = {"universe": 5633, "universe_ovl": 5607,
          "id_in_univ": 374, "id_ovl": 349,
          "age_ovl": 516, "age_n": 525}


def load_ccre():
    df = pd.read_csv(CCRE, sep="\t", header=None,
                     usecols=[0, 1, 2], names=["chrom", "start", "end"])
    df["chrom"] = df["chrom"].str.replace("^chr", "", regex=False)
    out = {}
    for c, g in df.sort_values(["chrom", "start"]).groupby("chrom"):
        out[c] = (g["start"].to_numpy(), g["end"].to_numpy())
    print(f"cCRE: {len(df)} elements, {len(out)} chroms", flush=True)
    return out


def overlap_frac(cc, chrom, start, end):
    """逐峰判 cCRE 相交（14 脚本 searchsorted 口径）。"""
    res = np.zeros(len(chrom), bool)
    for c in np.unique(chrom):
        if c not in cc:
            continue
        idxs = np.flatnonzero(chrom == c)
        st, en = cc[c]
        s = start[idxs]
        e = end[idxs]
        i0 = np.searchsorted(en, s, side="right")
        i1 = np.searchsorted(st, e, side="left")
        res[idxs] = (i1 - i0) > 0
    return res


def fisher_row(name, hit, n, bg_hit, bg_n):
    orr, p = fisher_exact([[hit, n - hit],
                           [bg_hit - hit, (bg_n - n) - (bg_hit - hit)]])
    print(f"{name}: {hit}/{n} ({hit/n:.1%}) vs bg {bg_hit}/{bg_n} "
          f"({bg_hit/bg_n:.1%}) OR={orr:.3f} p={p:.2e}", flush=True)
    return {"set": name, "n_in_universe": n, "overlap": hit,
            "frac": hit / n, "bg_overlap": bg_hit, "bg_n": bg_n,
            "odds_ratio": float(orr), "fisher_p": float(p)}


def main():
    peaks = pd.read_csv(PEAKS, sep="\t", header=None,
                        names=["chrom", "start", "end"])
    peaks["chrom"] = peaks["chrom"].str.replace("^chr", "", regex=False)
    cc = load_ccre()

    drift = pd.read_csv(os.path.join(KOUT, "drift_peaks_all.csv.gz"))
    pk = drift["peak_idx"].to_numpy()
    rho = drift["rho"].to_numpy()
    open_idx = pk[np.argsort(-rho)[:TOP]]
    close_idx = pk[np.argsort(rho)[:TOP]]
    drift_set = np.unique(np.concatenate([open_idx, close_idx]))
    ident = pd.read_csv(os.path.join(KOUT, "identity_peaks.csv"))
    ident_set = np.unique(ident["peak_idx"].to_numpy())
    print(f"universe {len(pk)}, drift_set {len(drift_set)}, "
          f"identity {len(ident_set)}", flush=True)

    ovl_all = overlap_frac(cc, peaks["chrom"].to_numpy(),
                           peaks["start"].to_numpy(),
                           peaks["end"].to_numpy())
    bg_hit = int(ovl_all[pk].sum())
    bg_n = len(pk)

    rng = np.random.default_rng(0)
    rnd_idx = rng.choice(pk, size=len(ident_set), replace=False)
    rows = []
    for name, idx in (("open_top500", open_idx), ("close_top500", close_idx),
                      ("drift_top500_union", drift_set),
                      ("identity_peaks", ident_set),
                      ("random_ctrl_id_size", rnd_idx)):
        rows.append(fisher_row(name, int(ovl_all[idx].sum()), len(idx),
                               bg_hit, bg_n))
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(f"写出 {OUT}", flush=True)

    # ---------- ED Fig.12 面板 ----------
    # a) P1 距离置换（v8 汇总）
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    ax.bar(["observed", "permutation"], [358.3, 413.4],
           color=["#4c78a8", "#bbbbbb"], width=0.55)
    ax.set_ylabel("median drift→identity distance (kb)")
    ax.set_title("a  Genome partition (liver)", loc="left", fontsize=10)
    ax.text(0.5, 0.94, "one-sided p = 0.885 (1,000 perm, seed 0)",
            transform=ax.transAxes, ha="center", fontsize=8)
    ax.text(0.5, 0.86, "kidney: 314.7 vs 1,082.8 kb, z = -7.0",
            transform=ax.transAxes, ha="center", fontsize=8, color="#444")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "liver_atac_ed12_a.png"))
    plt.close(fig)

    # b) P2 方向富集森林点
    enr = pd.read_csv(os.path.join(RES, "liver_atac_marker_enrichment.csv"))
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    labels = [f"{r['peaks']}×{r['axis_side']}" for _, r in enr.iterrows()]
    ax.axvline(1.0, color="#999", lw=0.8, ls="--")
    ax.scatter(enr["odds_ratio"], range(len(enr)), s=40, color="#4c78a8")
    ax.set_yticks(range(len(enr)))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Fisher odds ratio")
    ax.set_title("b  Direction enrichment (liver)", loc="left", fontsize=10)
    for i, (_, r) in enumerate(enr.iterrows()):
        ax.text(1.02, i, f"p={r['fisher_p']:.2f}", va="center", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "liver_atac_ed12_b.png"))
    plt.close(fig)

    # c) 逐类型身份峰数
    ct_counts = ident.groupby("cell_type").size().sort_values()
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    ax.barh(ct_counts.index, ct_counts.to_numpy(), color="#4c78a8")
    ax.set_xlabel("identity peaks (top300/type, |rho_age|<=0.3)")
    ax.set_title("c  Identity peaks (liver, n=955)", loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "liver_atac_ed12_c.png"))
    plt.close(fig)

    # d) cCRE 重叠：肝 vs 肾参照
    fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=200)
    ident_row = df[df["set"] == "identity_peaks"].iloc[0]
    x = [0, 1, 2, 3]
    liver_vals = [ident_row["frac"] * 100,
                  ident_row["bg_overlap"] / ident_row["bg_n"] * 100]
    kidney_vals = [KIDNEY["id_ovl"] / KIDNEY["id_in_univ"] * 100,
                   KIDNEY["universe_ovl"] / KIDNEY["universe"] * 100]
    ax.bar([i - 0.18 for i in x[:2]], liver_vals, width=0.36,
           color="#4c78a8", label="liver")
    ax.bar([i + 0.18 for i in x[:2]], kidney_vals, width=0.36,
           color="#f58518", label="kidney")
    ax.set_xticks(x[:2])
    ax.set_xticklabels(["identity peaks", "universe"])
    ax.set_ylabel("cCRE overlap (%)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_ylim(0, 118)
    ax.set_title("d  cCRE overlap (post-hoc)", loc="left", fontsize=10)
    ax.text(0.5, 0.95,
            f"liver Fisher p={ident_row['fisher_p']:.1e};  "
            f"kidney p=4.1e-29",
            transform=ax.transAxes, ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "liver_atac_ed12_d.png"))
    plt.close(fig)
    print("ED12 面板已保存", flush=True)

    # ---------- ED Fig.12 拼装（2x2，同 47 脚本 PIL 风格） ----------
    from PIL import Image, ImageDraw, ImageFont

    def _font(size, bold=True):
        for name in (["arialbd.ttf", "arial.ttf"] if bold
                     else ["arial.ttf"]):
            try:
                return ImageFont.truetype(name, size)
            except OSError:
                continue
        return ImageFont.load_default()

    PANEL_H = 800
    GAP = 36
    TITLE_H = 96
    panels = ["liver_atac_ed12_a", "liver_atac_ed12_b",
              "liver_atac_ed12_c", "liver_atac_ed12_d"]
    imgs = []
    for name in panels:
        im = Image.open(os.path.join(FIG, name + ".png")).convert("RGB")
        w = round(im.width * PANEL_H / im.height)
        imgs.append(im.resize((w, PANEL_H), Image.LANCZOS))
    W = max(imgs[0].width, imgs[2].width) + max(imgs[1].width,
                                                imgs[3].width) + GAP * 3
    H = TITLE_H + PANEL_H * 2 + GAP * 3
    canvas = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(canvas)
    d.text((GAP, 18), "Extended Data Fig. 12 | Pre-registered liver ATAC "
           "replication of the regulatory partition (negative result)",
           fill="black", font=_font(36))
    pos = [(GAP, TITLE_H), (GAP * 2 + max(imgs[0].width,
                                          imgs[2].width), TITLE_H),
           (GAP, TITLE_H + PANEL_H + GAP),
           (GAP * 2 + max(imgs[0].width, imgs[2].width),
            TITLE_H + PANEL_H + GAP)]
    for im, (x, y), letter in zip(imgs, pos, ["a", "b", "c", "d"]):
        canvas.paste(im, (x, y))
        d.rectangle([x, y, x + 60, y + 60], fill="white")
        d.text((x + 10, y + 2), letter, fill="black", font=_font(40))
    out = os.path.join(FIG, "ED_fig12.png")
    canvas.save(out)
    print("saved", out, f"{W}x{H}", flush=True)


if __name__ == "__main__":
    main()
