"""模块5-④：外部干预验证（非 OSKM 平台）——GSE201710 p16-OSK 双物种检验。

验证逻辑（对应 dataset_inventory 模块5 第④项）：
  鼠组织 bulk（HOMER tag counts，mm9，肝/皮/脾/骨髓，LAKI 老 C57BL/6）：
    - 组织匹配衰老签名：MACA bulk（Tabula Muris 衰老 bulk RNA-seq，1-27m）
      按 Organ 内基因-年龄 Spearman 取 top200 up/down（检出过滤先行）。
    - GSE201710 中 OSK vs Control 按组织检验签名得分方向（OSK 应向年轻）。
    - MHC-II/抗原呈递轴（19 脚本候选靶点 10 基因 + H2/Tap/Cd74 集合）
      方向检验，跨组织 Stouffer 合并。
  人 IMR90（TPM xlsx，复制性衰老 D20/50/85/125 ± P16OSK）：
    - 人同源 MHC-II/IFN 集合随培养天数趋势（GFP 内 Spearman，衰老漂移）。
    - 逆转检验：D125 P16OSK vs GFP（应下降），并对照 D20 GFP 基线。
  GSM→tag 列映射：抓取 33 个 GSM SOFT 记录正则 tags/S{n}（含 suppl 回退）。
输出: results/intervention_validation_gse201710.csv,
      results/maca_tissue_aging_signatures.csv,
      figures/fig_intervention_gse201710.png
"""
from __future__ import annotations

import gzip
import io
import re
import time
import urllib.request
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind, norm

warnings.filterwarnings("ignore")

DIR = r"D:\code\bioinformatics\repro"
TMS = rf"{DIR}\data\raw\TMS"
G17 = rf"{DIR}\data\raw\GSE201710"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
TARGETS = rf"{DIR}\results\candidate_targets_v1.csv"

ORGANS = {"Liver": "liver", "Skin": "skin", "Spleen": "spleen",
          "Marrow": "bone_marrow"}
GSM_IDS = list(range(6069984, 6070017))  # 33 鼠组织样本
N_HALF = 200
MIN_MEAN_LOGCPM = 1.0

# 人同源 MHC-II / IFN 集合（IMR90，handoff 指定 H2-Aa→HLA-DRA/DRB 映射口径）
HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
              "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
              "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
             "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
# 鼠候选靶点的人同源（1:1 直配部分）
HUMAN_TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1",
                        "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}
MOUSE_MHC2 = ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-Ea", "H2-K1",
              "H2-K2", "H2-D1", "H2-Q7", "Tap1", "Tap2", "B2m", "Cd74",
              "Ciita"]


def zscore(df: pd.DataFrame) -> pd.DataFrame:
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0)


def welch_mwu(x, y):
    t, pt = ttest_ind(x, y, equal_var=False)
    try:
        _, pm = mannwhitneyu(x, y, alternative="two-sided")
    except ValueError:
        pm = np.nan
    return float(pt), float(pm)


# ---------------- 1. MACA bulk → 组织衰老签名 ----------------

def build_maca_signatures():
    meta = pd.read_csv(rf"{TMS}\MACA_Bulk_metadata.csv")
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    cnt = pd.read_csv(rf"{TMS}\MACA_bulk_counts.csv", index_col=0)
    cnt.columns = [re.sub(r"_S\d+\.gencode.*$", "", c) for c in cnt.columns]
    cnt = cnt.loc[:, ~cnt.columns.duplicated()]
    cnt = cnt.groupby(level=0).sum()  # 同名基因合并
    # 列名 → 样本对齐
    common = [c for c in cnt.columns if c in set(meta["Sample_Name"])]
    cnt = cnt[common]
    meta = meta.set_index("Sample_Name").loc[common]

    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    logcpm = np.log2(cpm + 1)

    sig_rows = []
    scores_by_organ = {}
    for organ, tag in ORGANS.items():
        m = meta.index[meta["Organ"] == organ]
        X = logcpm[m]
        ages = meta.loc[m, "Age"].astype(float)
        keep = X.mean(axis=1) > MIN_MEAN_LOGCPM
        X = X[keep]
        rhos = X.apply(lambda r: spearmanr(r.values, ages).statistic, axis=1)
        rhos = rhos.dropna().sort_values()
        up = list(rhos.tail(N_HALF).index)
        dn = list(rhos.head(N_HALF).index)
        scores_by_organ[tag] = {"up": up, "dn": dn}
        for g in up:
            sig_rows.append({"organ": tag, "gene": g, "rho": round(rhos[g], 3),
                             "direction": "up"})
        for g in dn:
            sig_rows.append({"organ": tag, "gene": g, "rho": round(rhos[g], 3),
                             "direction": "down"})
        print(f"MACA {organ}: n={len(m)}, 签名 up/dn 各 {N_HALF} "
              f"(top up rho {rhos.max():.2f}, top down {rhos.min():.2f})")
    pd.DataFrame(sig_rows).to_csv(
        rf"{RES}\maca_tissue_aging_signatures.csv", index=False)
    return scores_by_organ


# ---------------- 2. GSM→tag 映射（series matrix 顺序 = tag 编号顺序） ----------------
# 核实：tag 编号 S1-S34（缺 S25）按提交顺序编号；缺的 S25 恰为第 25 个样本
# （OSK Bone marrow R1，无数据列）。列↔GSM 1:1 后用组织 marker 交叉验证。

MARKERS = {
    "liver": ["Alb", "Ttr", "Apob", "Cyp2e1", "SerPina1" ],
    "skin": ["Krt1", "Krt10", "Krt14", "Krt2", "Krt5"],
    "spleen": ["Ms4a1", "Cd3e", "Ighm", "Igkc", "Coro1a"],
    "bone_marrow": ["Hba-a1", "Hbb-bs", "Elane", "Mpo", "Car2"],
}


def build_sample_map(cnt: pd.DataFrame) -> pd.DataFrame:
    path = rf"{G17}\GSM_matrix_GPL21103.txt.gz"
    with gzip.open(path, "rt") as f:
        text = f.read()
    titles = re.findall(r'"([^"]+)"',
                        re.search(r'^!Sample_title\t(.+)$', text,
                                  flags=re.M).group(1))
    assert len(titles) == cnt.shape[1] == 33, (len(titles), cnt.shape)
    # tag 编号 → 位置 n；矩阵列按 tag 字母序排列
    # tag(lane)编号 1-34 连续编号、缺 25 → 位置 n(1-33) 对应 lane n(<25) 或 n+1(>=25)
    tag2title = {}
    for i in range(1, 34):
        lane = i if i < 25 else i + 1
        tag2title[f"S{lane}_"] = titles[i - 1]
    col2title = {}
    for c in cnt.columns:  # c = "S10_S51" 等
        n = int(re.match(r"S(\d+)_", c).group(1))
        if n == 25:
            raise ValueError("S25 列不应存在")
        col2title[c] = tag2title[f"S{n}_"]
    titles_map = pd.Series(col2title)
    tissue = []
    treat = []
    for t in titles_map:
        tl = t.lower()
        if "liver" in tl:
            tissue.append("liver")
        elif "skin" in tl:
            tissue.append("skin")
        elif "spleen" in tl:
            tissue.append("spleen")
        elif "bone marrow" in tl:
            tissue.append("bone_marrow")
        else:
            raise ValueError(f"未识别组织: {t}")
        treat.append("osk" if "osk" in tl else "control")
    meta = pd.DataFrame({"tissue": tissue, "treat": treat, "title": titles_map},
                        index=cnt.columns)
    return meta


def validate_mapping(cnt: pd.DataFrame, meta: pd.DataFrame):
    """组织 marker 交叉验证：每类 marker 在推断组织的均值应高于其他组织。"""
    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    logcpm = np.log2(cpm + 1)
    ok = True
    for tis, genes in MARKERS.items():
        gg = [g for g in genes if g in logcpm.index]
        own = logcpm.loc[gg, meta.index[meta["tissue"] == tis]].mean().mean()
        others = max(
            float(logcpm.loc[gg, meta.index[meta["tissue"] == t2]].mean().mean())
            for t2 in MARKERS if t2 != tis)
        status = "OK" if own > others else "FAIL"
        ok &= own > others
        print(f"  marker[{tis}]: own={own:.2f} vs best-other={others:.2f} {status}")
    if not ok:
        raise RuntimeError("tag→GSM 映射的 marker 交叉验证失败，需人工核查")
    print("  映射验证通过")


# ---------------- 3. GSE201710 鼠矩阵 ----------------

def parse_mouse_matrix():
    path = rf"{G17}\mouse_tissues_raw.txt.gz"
    df = pd.read_csv(path, sep="\t", header=0, index_col=0,
                     compression="gzip")
    # 列结构（已核实）：0 chr, 1 start, 2 end, 3 strand, 4 Length,
    # 5 Copies, 6 Annotation/Divergence（基因符号，管道分隔）, 7.. 33 个 tag 列
    sym = df.iloc[:, 6].astype(str).str.split("|").apply(
        lambda parts: next((p for p in parts if p and p != "-"), None))
    cnt = df.iloc[:, 7:]
    cnt.columns = [re.search(r"tags/(S\d+_S\d+)", c).group(1)
                   for c in cnt.columns]
    assert cnt.columns.is_unique and cnt.shape[1] == 33, cnt.shape
    cnt.index = sym.values
    cnt = cnt[cnt.index.notna()]
    cnt = cnt.groupby(level=0).sum()
    cnt = cnt.loc[cnt.sum(axis=1) > 0]
    print(f"GSE201710 鼠矩阵: {cnt.shape[0]} 基因 × {cnt.shape[1]} 样本")
    print(f"tag 顺序: {list(cnt.columns)}")
    return cnt


def mouse_analysis(sig_sets):
    cnt = parse_mouse_matrix()
    meta = build_sample_map(cnt)
    validate_mapping(cnt, meta)
    print(meta.groupby(["tissue", "treat"]).size().to_string())

    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    logcpm = np.log2(cpm + 1)
    Z = zscore(logcpm)

    tgt = pd.read_csv(TARGETS)
    target_genes = list(tgt.loc[tgt["passes"], "gene"])

    rows = []
    for tag, sig in sig_sets.items():
        sub = meta[meta["tissue"] == tag]
        # A 签名得分（组织匹配）
        up = [g for g in sig["up"] if g in Z.index]
        dn = [g for g in sig["dn"] if g in Z.index]
        ov = len(up) + len(dn)
        sA = (Z.loc[up, sub.index].mean() if up else 0) \
             - (Z.loc[dn, sub.index].mean() if dn else 0)
        c = sA[sub[sub["treat"] == "control"].index]
        o = sA[sub[sub["treat"] == "osk"].index]
        pt, pm = welch_mwu(o.values, c.values)
        rows.append({
            "dataset": "mouse", "tissue": tag, "test": "A_signature_MACA",
            "genes_overlap": f"{ov}/400",
            "n_ctrl": len(c), "n_osk": len(o),
            "ctrl_mean": round(float(c.mean()), 3),
            "osk_mean": round(float(o.mean()), 3),
            "delta_osk_minus_ctrl": round(float(o.mean() - c.mean()), 3),
            "toward_young": bool(o.mean() < c.mean()),
            "p_welch": pt, "p_mwu": pm,
        })
        # MHC-II 轴
        for name, genes in [("MHC2_axis", MOUSE_MHC2),
                            ("target_axis", target_genes)]:
            gg = [g for g in genes if g in Z.index]
            if not gg:
                continue
            s = Z.loc[gg, sub.index].mean()
            c = s[sub[sub["treat"] == "control"].index]
            o = s[sub[sub["treat"] == "osk"].index]
            pt, pm = welch_mwu(o.values, c.values)
            rows.append({
                "dataset": "mouse", "tissue": tag, "test": name,
                "genes_overlap": f"{len(gg)}/{len(genes)}",
                "n_ctrl": len(c), "n_osk": len(o),
                "ctrl_mean": round(float(c.mean()), 3),
                "osk_mean": round(float(o.mean()), 3),
                "delta_osk_minus_ctrl": round(float(o.mean() - c.mean()), 3),
                "toward_young": bool(o.mean() < c.mean()),
                "p_welch": pt, "p_mwu": pm,
            })
    df = pd.DataFrame(rows)
    # Stouffer 合并（A 签名，单侧：OSK<Control）
    zs = []
    for tag in sig_sets:
        r = df[(df["test"] == "A_signature_MACA") & (df["tissue"] == tag)]
        if len(r) and not np.isnan(r["p_welch"].iloc[0]):
            p1 = r["p_welch"].iloc[0] / 2  # 单侧方向已由 toward_young 记录
            z = norm.isf(min(max(p1, 1e-12), 1.0))
            if not r["toward_young"].iloc[0]:
                z = -abs(z)
            zs.append(z * np.sqrt(r["n_osk"].iloc[0] + r["n_ctrl"].iloc[0]))
    stouffer_A = float(np.sum(zs) / np.sqrt(sum(
        (df[(df["test"] == "A_signature_MACA") & (df["tissue"] == t)]
         [["n_osk", "n_ctrl"]].iloc[0].sum()) for t in sig_sets)))
    print(f"\nA 签名跨组织 Stouffer z = {stouffer_A:.2f}")
    return df


# ---------------- 4. IMR90 ----------------

def imr90_analysis(rows):
    path = rf"{G17}\GSE201710_IMR90_OSK_TPM_merge.xlsx"
    xls = pd.read_excel(path, sheet_name=None)
    sheet_name = next(iter(xls))
    df = xls[sheet_name]
    print(f"IMR90 xlsx sheet='{sheet_name}' shape={df.shape}; "
          f"cols={list(df.columns)[:20]}")
    # 自适应：第一列为基因，其余列匹配 [IMR90_]D{n}_{GFP|P16OSK}[_R{k}]
    df = df.set_index(df.columns[0])
    df.index.name = "gene"
    colmap = {}
    for c in df.columns:
        m = re.search(r"(?:IMR90_)?D(\d+)_(GFP|P16OSK)(?:_R(\d+))?", str(c))
        if m:
            rep = m.group(3) or "1"
            colmap[c] = f"D{m.group(1)}_{m.group(2)}_R{rep}"
    if not colmap:
        raise RuntimeError("IMR90 列名未匹配 IMR90_D*_GFP/P16OSK_*，需人工核查")
    df = df[list(colmap)].rename(columns=colmap)
    df = df.groupby(level=0).sum()
    df = df[df.sum(axis=1) > 0]
    logtpm = np.log2(df + 1)
    Z = zscore(logtpm)
    print(f"IMR90 矩阵: {df.shape[0]} 基因 × {df.shape[1]} 样本")

    sets = {"MHC2_axis": HUMAN_MHC2, "IFN_axis": HUMAN_IFN}
    tgt = pd.read_csv(TARGETS)
    h_tgt = [HUMAN_TARGET_HOMOLOG[g] for g in tgt.loc[tgt["passes"], "gene"]
             if g in HUMAN_TARGET_HOMOLOG]
    sets["target_axis_homolog"] = [g for g in h_tgt if g in Z.index]

    gfp_cols = [c for c in df.columns if "GFP" in c]
    days = sorted({int(re.match(r"D(\d+)_", c).group(1)) for c in gfp_cols})

    for name, genes in sets.items():
        gg = [g for g in genes if g in Z.index]
        if not gg:
            print(f"  {name}: 基因全缺失，跳过")
            continue
        s = Z.loc[gg].mean()
        gv = [float(s[c]) for c in gfp_cols]
        gd = [int(re.match(r"D(\d+)_", c).group(1)) for c in gfp_cols]
        rho, p = spearmanr(gd, gv)
        # 时程趋势（GFP 内）
        rows.append({
            "dataset": "IMR90", "tissue": "fibroblast",
            "test": f"{name}_aging_trend_GFP",
            "genes_overlap": f"{len(gg)}/{len(genes)}",
            "n_ctrl": len(gfp_cols), "n_osk": 0,
            "ctrl_mean": round(float(np.mean(gv)), 3), "osk_mean": np.nan,
            "delta_osk_minus_ctrl": np.nan,
            "toward_young": rho < 0,
            "p_welch": round(float(p), 5), "p_mwu": np.nan,
        })
        print(f"  {name}: GFP 时程 rho={rho:.2f} p={p:.3g}")
        # 逆转检验：D125 P16OSK vs GFP
        dmax = max(days)
        cg = [c for c in gfp_cols if c.startswith(f"D{dmax}_")]
        co = [c for c in df.columns if c.startswith(f"D{dmax}_P16OSK")]
        c, o = s[cg], s[co]
        pt, pm = welch_mwu(o.values, c.values)
        d20 = float(np.mean([s[c] for c in gfp_cols if c.startswith("D20_")]))
        rows.append({
            "dataset": "IMR90", "tissue": "fibroblast",
            "test": f"{name}_reversal_D{dmax}_OSK_vs_GFP",
            "genes_overlap": f"{len(gg)}/{len(genes)}",
            "n_ctrl": len(cg), "n_osk": len(co),
            "ctrl_mean": round(float(c.mean()), 3),
            "osk_mean": round(float(o.mean()), 3),
            "delta_osk_minus_ctrl": round(float(o.mean() - c.mean()), 3),
            "toward_young": bool(o.mean() < c.mean()),
            "p_welch": pt, "p_mwu": pm,
        })
        rows.append({
            "dataset": "IMR90", "tissue": "fibroblast",
            "test": f"{name}_D{dmax}_OSK_vs_D20_GFP_baseline",
            "genes_overlap": f"{len(gg)}/{len(genes)}",
            "n_ctrl": len(gfp_cols), "n_osk": len(co),
            "ctrl_mean": round(d20, 3),
            "osk_mean": round(float(o.mean()), 3),
            "delta_osk_minus_ctrl": round(float(o.mean() - d20), 3),
            "toward_young": bool(o.mean() < d20),
            "p_welch": np.nan, "p_mwu": np.nan,
        })
    return rows


# ---------------- 5. 图 ----------------

def make_figure(dfm: pd.DataFrame, dfh: pd.DataFrame | None):
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, 2 if dfh is not None else 1,
                             figsize=(11 if dfh is not None else 6, 4.5))
    ax = axes[0] if dfh is not None else axes
    tests = ["A_signature_MACA", "MHC2_axis", "target_axis"]
    tissues = list(dfm["tissue"].unique())
    w = 0.26
    cmap = {"control": "#555555", "osk": "#2ca02c"}
    for i, tst in enumerate(tests):
        sub = dfm[dfm["test"] == tst].set_index("tissue")
        for j, tr in enumerate(["control", "osk"]):
            vals = [sub.loc[t, "osk_mean" if tr == "osk" else "ctrl_mean"]
                    for t in tissues]
            xs = np.arange(len(tissues)) + (i - 1) * w + (j - 0.5) * (w / 2)
            ax.bar(xs, vals, width=w / 2, color=cmap[tr],
                   alpha=0.85 if tr == "osk" else 0.5, label=tr if i == 0 else None)
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(np.arange(len(tissues)))
    ax.set_xticklabels(tissues)
    ax.set_ylabel("module score (z)")
    ax.set_title("p16-OSK in aged mice (GSE201710): gray=Control, green=OSK")
    ax.legend(fontsize=8)

    if dfh is not None:
        ax2 = axes[1]
        for tst, colr, mk in [("MHC2_axis", "#4c78a8", "o"),
                              ("IFN_axis", "#d62728", "s")]:
            for tr, ls in [("GFP", "-"), ("P16OSK", "--")]:
                cols = [c for c in dfh.columns if f"_{tr}_" in c]
                if not cols:
                    continue
                gg = [g for g in (HUMAN_MHC2 if tst == "MHC2_axis"
                                  else HUMAN_IFN) if g in dfh.index]
                if not gg:
                    continue
                s = zscore(np.log2(dfh.loc[gg, cols] + 1)).mean()
                xs = sorted({int(re.match(r"D(\d+)_", c).group(1))
                             for c in cols})
                ys = [np.mean([s[c] for c in cols
                               if c.startswith(f"D{x}_")]) for x in xs]
                ax2.plot(xs, ys, marker=mk, ls=ls, color=colr,
                         label=f"{tst} {tr}")
        ax2.set_xlabel("culture day (replicative aging)")
        ax2.set_ylabel("module score (z)")
        ax2.set_title("IMR90 aging ± P16OSK")
        ax2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_intervention_gse201710.png")
    plt.close(fig)


def main():
    sig_sets = build_maca_signatures()
    dfm = mouse_analysis(sig_sets)
    dfh_log = None
    dfh = None
    try:
        rows = []
        rows = imr90_analysis(rows)
        dfi = pd.DataFrame(rows)
        # 重新读 xlsx 供绘图
        df_raw = pd.read_excel(rf"{G17}\GSE201710_IMR90_OSK_TPM_merge.xlsx",
                               sheet_name=0, index_col=0)
        df_raw = df_raw.groupby(level=0).sum()
        dfh = df_raw
        dfi.to_csv(rf"{RES}\intervention_validation_imr90.csv", index=False)
        dfh_log = dfi
    except FileNotFoundError:
        print("IMR90 xlsx 尚未下载完成，跳过 IMR90 部分（鼠部分已出结果）")
    except Exception as e:
        print(f"IMR90 部分失败: {e}")

    dfm.to_csv(rf"{RES}\intervention_validation_gse201710.csv", index=False)
    print("\n=== GSE201710 鼠组织检验 ===")
    print(dfm.to_string(index=False))
    make_figure(dfm, dfh)
    print(f"\n已存 {RES}\\intervention_validation_gse201710.csv "
          f"+ {FIG}\\fig_intervention_gse201710.png")


if __name__ == "__main__":
    main()
