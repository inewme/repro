"""补强④扩展：EZH2 体内肝脏年轻化验证（Sengstack et al. 2026 PNAS，figshare 30899018）。

背景：模块 5-④ 用 p16-OSK（GSE201710）检验了框架对「无效干预」的判别（鼠 bulk
无信号、人 IFN 轴显著逆转）。本脚本加入第三个干预点：CRISPRa 过表达 EZH2 在
老年小鼠肝脏（aged_EZH2 n=4 vs aged_GFP n=3；年轻参照 young_GFP n=5 /
young_EZH2 n=4，共 16 样本 bulk RNA-seq）。原作者报告 EZH2 OE 逆转肝脏衰老
基因表达谱。框架预测：若 EZH2 复位 A 轴而保留身份，应为「有效干预」。

数据：data/raw/ezh2_liver/mouse_liver_raw_count_figshare.csv（22384 ENSMUSG
× 16 样本，原始 counts）+ mouse_rnaseq_sample_name.csv（样本→组别）。

分析：
  1. ENSMUSG → symbol 映射（Ensembl REST 批量 lookup，缓存到本地 CSV）。
  2. MACA bulk 肝衰老签名（results/maca_tissue_aging_signatures.csv，20 脚本
     口径：Organ 内基因-年龄 Spearman top200 up/dn）。
  3. 每基因跨 16 样本 z 标准化 → 每样本 A 得分 = mean z(up) - mean z(dn)。
  4. 三个对照：aged_GFP vs young_GFP（衰老效应，签名方向验证）；
     aged_EZH2 vs aged_GFP（干预效应，预测 <0=复位）；aged_EZH2 相对
     aged_GFP→young_GFP 区间的复位比例 reset_frac。
  5. 轴级：MHC-II/抗原呈递轴、候选靶点轴（candidate_targets_v1.csv 10 基因）、
     增殖轴（Mki67/Top2a/Pcna）、PRC2 靶轴（Ezh2 直接响应，Hox/Eph/Enc1 类）。

诚实口径：
  - aged_GFP 仅 n=3，aged_EZH2 n=4：Welch t 功效有限，只报效应方向+幅度。
  - bulk 混合灵敏度低（同 GSE201710 口径备忘）。
  - 原文阳性结论独立复算，不因原文说法而放大。

输出: results/ezh2_liver_aging_validation.csv（轴级主表）
      results/ezh2_liver_sample_scores.csv（每样本 A 得分）
      figures/fig_ezh2_liver_validation.png
"""
from __future__ import annotations

import json
import time
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
LIVER_DIR = rf"{DIR}\data\raw\ezh2_liver"
ID_MAP_CACHE = rf"{LIVER_DIR}\ens_to_sym.csv"

REST_URL = "https://rest.ensembl.org/lookup/id"
BATCH = 500


def ensembl_to_symbol(ids: list[str]) -> dict[str, str]:
    """Ensembl REST 批量 lookup（format=full，取 display_name），缓存 CSV。"""
    if pd.io.common.file_exists(ID_MAP_CACHE):
        cache = pd.read_csv(ID_MAP_CACHE, dtype=str)
        return dict(zip(cache["ens"], cache["sym"]))
    out: dict[str, str] = {}
    uniq = sorted({i.split(".")[0] for i in ids})
    for s in range(0, len(uniq), BATCH):
        chunk = uniq[s:s + BATCH]
        payload = json.dumps({"ids": chunk, "format": "full"}).encode()
        for attempt in range(3):
            try:
                req = urllib.request.Request(
                    REST_URL, method="POST", data=payload,
                    headers={"Content-Type": "application/json",
                             "Accept": "application/json",
                             "User-Agent": "bio-repro-analysis"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    res = json.loads(r.read())
                break
            except Exception as e:  # noqa: BLE001
                print(f"  batch {s//BATCH} attempt {attempt}: {e}, retry in 5s")
                time.sleep(5)
        else:
            continue
        for eid, info in res.items():
            if info and info.get("display_name"):
                out[eid] = info["display_name"]
        print(f"  batch {s//BATCH}: {len(chunk)} ids -> "
              f"{sum(k in out for k in chunk)} hits")
        time.sleep(0.5)
    pd.DataFrame({"ens": list(out.keys()), "sym": list(out.values())}) \
      .to_csv(ID_MAP_CACHE, index=False)
    return out


def axis_score(Z: pd.DataFrame, genes: list[str]) -> pd.Series:
    cols = [g for g in genes if g in Z.index]
    return Z.loc[cols].mean(axis=0) if cols else pd.Series(np.nan, index=Z.columns)


def main():
    sig = pd.read_csv(rf"{RES}\maca_tissue_aging_signatures.csv")
    sig_liv = sig[sig["organ"] == "liver"]
    up = sig_liv[sig_liv["direction"] == "up"]["gene"].tolist()
    dn = sig_liv[sig_liv["direction"] == "down"]["gene"].tolist()
    print(f"MACA liver signature: up {len(up)}, dn {len(dn)}")

    cnt = pd.read_csv(rf"{LIVER_DIR}\mouse_liver_raw_count_figshare.csv", index_col=0)
    smap = pd.read_csv(rf"{LIVER_DIR}\mouse_rnaseq_sample_name.csv").astype(str)
    smap["sample_label"] = smap["sample_label"].str.replace(r"\.0$", "", regex=True)
    groups = dict(zip(smap["sample_label"], smap["full_name"]))
    print(cnt.shape, {k: sum(1 for v in groups.values() if v == k)
                      for k in set(groups.values())})

    ens2sym = ensembl_to_symbol(list(cnt.index))
    stripped = [i.split(".")[0] for i in cnt.index]
    cnt = cnt[[i in ens2sym for i in stripped]]
    cnt.index = [ens2sym[i] for i in stripped if i in ens2sym]
    cnt = cnt.groupby(level=0).sum()
    # 唯一列名：组_S样本编号（组名本身会重复，直接作列名会产生重复标签）
    cnt.columns = [f"{groups[c]}_S{c}" for c in cnt.columns]
    col_group = lambda c: c.rsplit("_S", 1)[0]  # noqa: E731
    print(f"after mapping: {cnt.shape}")

    # CPM log2 -> 每基因 z
    lib = cnt.sum(axis=0)
    X = np.log2(cnt.div(lib, axis=1) * 1e6 + 1)
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1, ddof=1), axis=0)

    scores = pd.DataFrame({"A_sig": axis_score(Z, up) - axis_score(Z, dn)})
    mhc2 = [g for g in ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-DMa", "H2-DMb1",
                        "H2-DMb2", "Tap1", "Tap2", "Cd74", "Ciita", "B2m"]
            if g in Z.index]
    cand = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")
    cand_genes = [g for g in cand["gene"].tolist() if g in Z.index]
    prolif = [g for g in ["Mki67", "Top2a", "Pcna", "Mcm2", "Birc5"] if g in Z.index]
    scores["MHC2_axis"] = axis_score(Z, mhc2)
    scores["candidate_axis"] = axis_score(Z, cand_genes)
    scores["proliferation_axis"] = axis_score(Z, prolif)
    scores.index.name = "sample"
    scores["group"] = pd.Series([col_group(c) for c in Z.columns], index=Z.columns)
    scores.to_csv(rf"{RES}\ezh2_liver_sample_scores.csv")
    print(scores)

    rows = []
    contrasts = [("aged_GFP", "young_GFP", "aging_effect"),
                 ("aged_EZH2", "aged_GFP", "ezh2_effect"),
                 ("aged_EZH2", "young_GFP", "ezh2_vs_young_baseline")]
    for axis in ["A_sig", "MHC2_axis", "candidate_axis", "proliferation_axis"]:
        for g_hi, g_lo, tag in contrasts:
            a = scores[scores["group"] == g_hi][axis].values
            b = scores[scores["group"] == g_lo][axis].values
            t, p = stats.ttest_ind(a, b, equal_var=False)
            row = {"axis": axis, "contrast": tag,
                   "mean_hi": float(np.mean(a)), "mean_lo": float(np.mean(b)),
                   "delta": float(np.mean(a) - np.mean(b)),
                   "welch_t": round(float(t), 3), "p": float(p),
                   "n_hi": len(a), "n_lo": len(b),
                   "genes_n": len(mhc2) if axis == "MHC2_axis"
                              else len(cand_genes) if axis == "candidate_axis"
                              else len(prolif) if axis == "proliferation_axis"
                              else len(up) + len(dn)}
            # 复位比例：aged_EZH2 向 young_GFP 移动的比例（0=未动, 1=完全复位, <0=过冲）
            if tag == "ezh2_effect":
                yg = scores[scores["group"] == "young_GFP"][axis].mean()
                ag = scores[scores["group"] == "aged_GFP"][axis].mean()
                ae = float(np.mean(a))
                row["reset_frac"] = float((ag - ae) / (ag - yg)) if ag != yg else np.nan
            rows.append(row)
        print(f"{axis}: aging Δ={rows[-3]['delta']:.3f} (p={rows[-3]['p']:.3g}), "
              f"EZH2 Δ={rows[-2]['delta']:.3f} (p={rows[-2]['p']:.3g}), "
              f"reset_frac={rows[-2].get('reset_frac', float('nan')):.2f}")
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\ezh2_liver_aging_validation.csv", index=False)

    # 基因级 R_rej：logFC(aged_EZH2 vs aged_GFP) 与 logFC(young_GFP vs aged_GFP)
    # 的符号相关性（原文口径），全基因与签名基因分别报告
    cols = list(Z.columns)
    c_ze = [c for c in cols if c.startswith("aged_EZH2")]
    c_zg = [c for c in cols if c.startswith("aged_GFP")]
    c_yg = [c for c in cols if c.startswith("young_GFP")]
    lfc_int = X[c_ze].mean(axis=1) - X[c_zg].mean(axis=1)
    lfc_age = X[c_yg].mean(axis=1) - X[c_zg].mean(axis=1)
    rho_all, p_all = stats.spearmanr(lfc_int, lfc_age)
    sig_genes = [g for g in up + dn if g in X.index]
    rho_sig, p_sig = stats.spearmanr(lfc_int.loc[sig_genes], lfc_age.loc[sig_genes])
    pd.DataFrame([{"level": "all_genes", "n": X.shape[0], "R_rej_spearman": rho_all,
                   "p": p_all},
                  {"level": "signature_genes", "n": len(sig_genes),
                   "R_rej_spearman": rho_sig, "p": p_sig}]) \
      .to_csv(rf"{RES}\ezh2_liver_rrej.csv", index=False)
    print(f"R_rej all: rho={rho_all:.3f} (p={p_all:.3g}); "
          f"signature: rho={rho_sig:.3f} (p={p_sig:.3g})")

    # ---------------- 图 ----------------
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    order = ["young_GFP", "young_EZH2", "aged_GFP", "aged_EZH2"]
    colors = {"young_GFP": "#3b7bb8", "young_EZH2": "#7fb2e5",
              "aged_GFP": "#c0392b", "aged_EZH2": "#e0973f"}
    for ax, axis in zip(axes, ["A_sig", "MHC2_axis", "candidate_axis"]):
        for g in order:
            v = scores[scores["group"] == g][axis].values
            ax.scatter(np.full(len(v), order.index(g)) + np.random.uniform(-0.08, 0.08, len(v)),
                       v, color=colors[g], s=45, alpha=0.8, label=g)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, rotation=30, fontsize=8)
        ax.set_title(f"{axis} (z units)")
    axes[0].legend(fontsize=7)
    fig.suptitle("EZH2 CRISPRa in aged mouse liver (Sengstack 2026): framework readouts")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_ezh2_liver_validation.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
