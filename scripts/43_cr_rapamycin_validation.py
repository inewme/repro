"""补强⑦c：CR / rapamycin 群体级干预验证（ITP 老年肝 + CR 肝 + HSC 终身 CR）。

框架叙事位置：模块 5 干预梯度已有 OSKM 脉冲（强，8/9 类型复位）、EZH2（中间）、
p16-OSK 鼠 bulk（无信号）。本脚本补第四档：**群体级延长寿命干预**（ITP 化合物、
热量限制）——它们明确延长寿命，但不制造可塑性窗口。框架预测：A 轴复位依赖
可塑性阈值，CR/rapamycin 应落在 OSK 侧（弱/无复位）或中间，且 MHC-II/IFN
轴作为保守读数应区分干预有效与否。

数据（全部 bulk RNA-seq，组织匹配 MACA 签名）：
  1. GSE292884（ITP，Tyshkovskiy 2026，PMID 42203874）：UM-HET3 肝，22-23 月老
     × 18 种化合物 × 2 性别（n=3/性别，canagliflozin n=7）+ 老年对照 24/性别 +
     年轻对照 6/性别（4-6 月）。rapamycin 臂：Rapamycin+Acarbose（lifelong）/
     Middle-start R+A / Late-start Rapamycin（单药晚开始）。
  2. GSE299228：C57BL/6 肝，8 周干预：CR / rapamycin / metformin / PAI-1
     抑制剂 TM5614 vs ad libitum（n=3-6，年龄未标注——诚实注明）。
  3. GSE284988：HSC FACS bulk（骨髓签名代理）：YWT/YCR/YCRRF/OWT/OCR/OCRRF
     各 n=4（OCRRF n=2）。CR→refeeding 是天然「复位消失」对照。

分析口径（同 20/35/36 脚本）：
  - CPM log2 → 每基因跨样本 z → A 得分 = mean z(up200) − mean z(dn200)
  - MHC-II 轴 / 候选靶点轴 / 增殖轴
  - 衰老效应 = OldCtl − YoungCtl；干预效应 = treat − OldCtl；
    reset_frac = (old_ctl − treat)/(old_ctl − young_ctl)
  - 性别内 Welch t → 跨性别 Stouffer 合并
  - 跨数据集 Stouffer：rapamycin（ITP R+A + GSE299228 rapa）、CR（GSE299228
    CR + GSE284988 OCR）

诚实口径：
  - GSE292884 干预臂 n=3/性别：Welch 功效有限，主报方向 + reset_frac。
  - ITP 无 rapamycin 单药终身臂（只有 R+A 组合与晚开始单药）。
  - GSE299228 年龄未标注。
  - GSE284988 用骨髓签名代理 HSC（FACS bulk 亲本一致）。

输出: results/cr_rapamycin_validation.csv（轴级主表）
      results/cr_rapamycin_itp_ladder.csv（18 干预 A 轴梯度）
      results/cr_rapamycin_sample_scores.csv.gz（每样本得分）
      figures/fig_cr_rapamycin.png
"""
from __future__ import annotations

import json
import os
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
D_ITP = rf"{DIR}\data\raw\GSE292884"
D_CR = rf"{DIR}\data\raw\GSE299228"
D_HSC = rf"{DIR}\data\raw\GSE284988"
ID_MAP_CACHE = rf"{D_ITP}\ens_to_sym_itp.csv"

REST_URL = "https://rest.ensembl.org/lookup/id"
BATCH = 500

MHC2 = ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-DMa", "H2-DMb1",
        "H2-DMb2", "H2-Ea", "Tap1", "Tap2", "Cd74", "Ciita", "B2m"]
PROLIF = ["Mki67", "Top2a", "Pcna", "Mcm2", "Birc5"]


def ensembl_to_symbol(ids: list[str]) -> dict[str, str]:
    """Ensembl REST 批量 lookup；缓存为合并式（多次调用累积，互不覆盖）。"""
    out: dict[str, str] = {}
    cached_ens: set[str] = set()
    for path in [rf"{DIR}\data\raw\ezh2_liver\ens_to_sym.csv", ID_MAP_CACHE]:
        if os.path.exists(path):
            df = pd.read_csv(path, dtype=str)
            out.update(dict(zip(df["ens"], df["sym"])))
            cached_ens.update(df["ens"].dropna())
    uniq = sorted({i.split(".")[0] for i in ids
                   if i.split(".")[0] not in out})
    if not uniq:
        return out
    for s in range(0, len(uniq), BATCH):
        chunk = uniq[s:s + BATCH]
        payload = json.dumps({"ids": chunk, "format": "full"}).encode()
        res = None
        for attempt in range(3):
            try:
                import urllib.request
                req = urllib.request.Request(
                    REST_URL, method="POST", data=payload,
                    headers={"Content-Type": "application/json",
                             "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    res = json.loads(r.read())
                break
            except Exception as e:  # noqa: BLE001
                print(f"  batch {s//BATCH} attempt {attempt}: {e}")
                import time
                time.sleep(5)
        if not res:
            continue
        for eid, info in res.items():
            if info and info.get("display_name"):
                out[eid] = info["display_name"]
        print(f"  REST batch {s//BATCH}: {len(chunk)} -> "
              f"{sum(k in out for k in chunk)}")
        import time
        time.sleep(0.5)
    all_ens = sorted(cached_ens | {i.split(".")[0] for i in ids})
    pd.DataFrame({"ens": all_ens,
                  "sym": [out.get(e, "") for e in all_ens]}) \
      .to_csv(ID_MAP_CACHE, index=False)
    return out


def axis_score(Z: pd.DataFrame, genes: list[str]) -> pd.Series:
    cols = [g for g in genes if g in Z.index]
    return Z.loc[cols].mean(axis=0) if cols else pd.Series(np.nan, index=Z.columns)


def make_scores(cnt: pd.DataFrame, sig: pd.DataFrame, organ: str,
                label: str) -> pd.DataFrame:
    """CPM log2 → per-gene z → 各轴得分。返回样本×轴 DataFrame（列带数据集前缀）。"""
    lib = cnt.sum(axis=0)
    X = np.log2(cnt.div(lib, axis=1) * 1e6 + 1)
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1, ddof=1), axis=0)
    sg = sig[sig["organ"] == organ]
    up = sg[sg["direction"] == "up"]["gene"].tolist()
    dn = sg[sg["direction"] == "down"]["gene"].tolist()
    cand = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")
    rows = pd.DataFrame(index=cnt.columns)
    rows[f"{label}_A_sig"] = axis_score(Z, up) - axis_score(Z, dn)
    rows[f"{label}_MHC2_axis"] = axis_score(Z, MHC2)
    rows[f"{label}_candidate_axis"] = axis_score(Z, cand["gene"].tolist())
    rows[f"{label}_proliferation_axis"] = axis_score(Z, PROLIF)
    rows[f"{label}_group"] = None
    meta = {"up": len(up), "dn": len(dn)}
    print(f"  [{label}] {cnt.shape[0]} genes x {cnt.shape[1]} samples; "
          f"sig up {meta['up']} dn {meta['dn']}")
    return rows, meta


def welch_row(axis_scores: pd.Series, groups: pd.Series, g_hi: str, g_lo: str):
    a = axis_scores[groups == g_hi].dropna().values
    b = axis_scores[groups == g_lo].dropna().values
    if len(a) < 2 or len(b) < 2:
        return None
    t, p = stats.ttest_ind(a, b, equal_var=False)
    return {"delta": float(np.mean(a) - np.mean(b)), "welch_t": float(t),
            "p": float(p), "n_hi": len(a), "n_lo": len(b)}


def stouffer(pvals: list[float], signs: list[float]) -> tuple[float, float]:
    """方向性 Stouffer：p→z（带方向），加权 1/√k 合并。"""
    zs = []
    for p, s in zip(pvals, signs):
        p = min(max(p, 1e-300), 1.0)
        zs.append(s * stats.norm.isf(p / 2))
    k = len(zs)
    Zc = np.sum(zs) / np.sqrt(k)
    return float(Zc), float(2 * stats.norm.sf(abs(Zc)))


def main():
    sig = pd.read_csv(rf"{RES}\maca_tissue_aging_signatures.csv")
    all_scores = []
    result_rows = []
    ladder_rows = []

    # ---------------- 1. GSE292884 ITP 肝 ----------------
    print("== GSE292884 ITP liver ==")
    meta = pd.read_csv(rf"{D_ITP}\sample_meta.csv")
    lib2meta = meta.set_index("library")
    cnt = pd.read_csv(rf"{D_ITP}\GSE292884_Raw_counts_ITP.csv.gz", index_col=0)
    ens2sym = ensembl_to_symbol(list(cnt.index))
    stripped = [i.split(".")[0] for i in cnt.index]
    keep = [s in ens2sym and bool(ens2sym[s]) for s in stripped]
    cnt = cnt[keep]
    cnt.index = [ens2sym[s] for s in stripped if s in ens2sym and bool(ens2sym[s])]
    cnt = cnt.groupby(level=0).sum()
    cnt.columns = [c for c in cnt.columns if c in lib2meta.index]
    print(f"  mapped {cnt.shape}")

    groups = pd.Series([lib2meta.loc[c, "title"] for c in cnt.columns],
                       index=cnt.columns)
    sex = pd.Series([lib2meta.loc[c, "title"].split(",")[0] for c in cnt.columns],
                    index=cnt.columns)
    trt = pd.Series([", ".join(lib2meta.loc[c, "title"].split(", ")[2:-1])
                     .replace("1, 3-", "1,3-") for c in cnt.columns],
                    index=cnt.columns)
    agegrp = pd.Series([lib2meta.loc[c, "title"].split(", ")[1]
                        for c in cnt.columns], index=cnt.columns)
    dur = pd.Series([(int(lib2meta.loc[c, "age"].split()[0])
                      - int(str(lib2meta.loc[c, "age_start"]).split()[0])
                      if str(lib2meta.loc[c, "age_start"]) not in ("NA", "nan")
                      else np.nan)
                     for c in cnt.columns], index=cnt.columns)
    print("  treatment duration (mo):", dur.groupby(agegrp).mean().to_dict())

    sg_liv = sig[sig["organ"] == "liver"]
    cov = np.mean([g in cnt.index for g in
                   sg_liv[sg_liv["direction"] == "up"]["gene"].tolist()])
    print(f"  liver sig up-gene coverage after mapping: {cov:.2f}")

    rows, _ = make_scores(cnt, sig, "liver", "ITP")
    rows["ITP_group"] = groups
    rows["ITP_sex"] = sex
    rows["ITP_trt"] = trt
    rows["ITP_agegrp"] = agegrp
    rows["ITP_dur_mo"] = dur
    all_scores.append(rows)

    # site 混杂诊断：老年对照 A_sig 是否随提交站点（JL/UM/UT 前缀）漂移
    sites = pd.Series([c[:2] for c in cnt.columns], index=cnt.columns)
    oc_mask = (agegrp == "Old") & (trt == "Control")
    print("  OldCtl A_sig by site:",
          rows.loc[oc_mask].groupby(sites[oc_mask])["ITP_A_sig"]
          .agg(["mean", "count"]).to_dict())
    print("  YoungCtl A_sig:",
          rows[agegrp == "Young"].groupby("ITP_sex")["ITP_A_sig"]
          .agg(["mean", "count"]).to_dict())
    print("  OldCtl A_sig:",
          rows[oc_mask].groupby("ITP_sex")["ITP_A_sig"]
          .agg(["mean", "count"]).to_dict())

    axes = ["ITP_A_sig", "ITP_MHC2_axis", "ITP_candidate_axis",
            "ITP_proliferation_axis"]
    for axname in axes:
        # 衰老效应（验证签名方向，分性别；仅老年对照 vs 年轻对照）
        ctl_old = (agegrp == "Old") & (trt == "Control")
        for sx in ["Female", "Male"]:
            m_old = rows[ctl_old & (sex == sx)][axname]
            m_yng = rows[(agegrp == "Young") & (sex == sx)][axname]
            t, p = stats.ttest_ind(m_old, m_yng, equal_var=False)
            print(f"    [dbg] {axname} {sx}: old {np.mean(m_old):.4f} (n={len(m_old)}) "
                  f"young {np.mean(m_yng):.4f} (n={len(m_yng)}) d={np.mean(m_old)-np.mean(m_yng):.4f}")  # noqa: E501
            result_rows.append({
                "dataset": "GSE292884_ITP_liver", "axis": axname,
                "contrast": f"aging_effect_{sx}",
                "delta": float(np.mean(m_old) - np.mean(m_yng)),
                "welch_t": float(t), "p": float(p),
                "n_hi": len(m_old), "n_lo": len(m_yng),
                "reset_frac": np.nan})
        m_o_f = rows[ctl_old & (sex == "Female")][axname]
        m_o_m = rows[ctl_old & (sex == "Male")][axname]
        m_y_f = rows[(agegrp == "Young") & (sex == "Female")][axname]
        m_y_m = rows[(agegrp == "Young") & (sex == "Male")][axname]
        _, p_f = stats.ttest_ind(m_o_f, m_y_f, equal_var=False)
        _, p_m = stats.ttest_ind(m_o_m, m_y_m, equal_var=False)
        zc, pc = stouffer([p_f, p_m],
                          [np.sign(m_o_f.mean() - m_y_f.mean()),
                           np.sign(m_o_m.mean() - m_y_m.mean())])
        result_rows.append({
            "dataset": "GSE292884_ITP_liver", "axis": axname,
            "contrast": "aging_effect_stouffer",
            "delta": float(m_o_f.mean() + m_o_m.mean()
                           - m_y_f.mean() - m_y_m.mean()) / 2,
            "stouffer_z": zc, "p": pc, "reset_frac": np.nan})

    # 干预效应（A 轴 + 各轴）
    trts = sorted(t for t in trt.unique() if t != "Control")
    for t_ in trts:
        for axname in axes:
            per_sex = {}
            deltas = []
            for sx in ["Female", "Male"]:
                m_t = rows[(agegrp == "Old") & (sex == sx) & (trt == t_)][axname]
                m_c = rows[(agegrp == "Old") & (sex == sx) & (trt == "Control")][axname]
                if len(m_t) < 2:
                    continue
                tt, pp = stats.ttest_ind(m_t, m_c, equal_var=False)
                d = float(np.mean(m_t) - np.mean(m_c))
                per_sex[sx] = (pp, d)
                deltas.append(d)
                m_yng = rows[(agegrp == "Young") & (sex == sx)][axname]
                ag = float(m_c.mean()); yg = float(m_yng.mean())
                rf = float((ag - np.mean(m_t)) / (ag - yg)) if ag != yg else np.nan
                result_rows.append({
                    "dataset": "GSE292884_ITP_liver", "axis": axname,
                    "contrast": f"{t_}_vs_OldCtl_{sx}",
                    "delta": d, "welch_t": float(tt), "p": float(pp),
                    "n_hi": len(m_t), "n_lo": len(m_c), "reset_frac": rf})
                if axname == "ITP_A_sig":
                    ladder_rows.append({
                        "treatment": t_, "sex": sx, "delta": d, "p": float(pp),
                        "reset_frac": rf, "n_treat": len(m_t),
                        "dur_mo": float(dur[(trt == t_)].mean())})
            if len(per_sex) == 2:
                zc, pc = stouffer([v[0] for v in per_sex.values()],
                                  [np.sign(v[1]) for v in per_sex.values()])
                result_rows.append({
                    "dataset": "GSE292884_ITP_liver", "axis": axname,
                    "contrast": f"{t_}_vs_OldCtl_stouffer",
                    "delta": float(np.mean(deltas)), "stouffer_z": zc,
                    "p": pc, "reset_frac": np.nan})
    ladder = pd.DataFrame(ladder_rows).sort_values("reset_frac")
    ladder.to_csv(rf"{RES}\cr_rapamycin_itp_ladder.csv", index=False)
    print("\nITP A-axis ladder (reset_frac):")
    print(ladder.to_string(index=False))

    # ---------------- 2. GSE299228 CR 肝 ----------------
    print("== GSE299228 CR liver ==")
    cnt2 = pd.read_csv(rf"{D_CR}\GSE299228_CR_normalized_counts_DESeq2.csv.gz",
                       index_col=0)
    stripped2 = [i.split(".")[0] for i in cnt2.index]
    ens2sym2 = ensembl_to_symbol(list(cnt2.index))
    keep2 = [s in ens2sym2 and bool(ens2sym2[s]) for s in stripped2]
    cnt2 = cnt2[keep2]
    cnt2.index = [ens2sym2[s] for s in stripped2
                  if s in ens2sym2 and bool(ens2sym2[s])]
    cnt2 = cnt2.groupby(level=0).sum()
    print(f"  mapped {cnt2.shape}")
    # 列名 1-V5884-RNA → 编号排序不对应分组；GSM 标题 C57BL6_1_{TRT}_{rep}
    # 需 GSM→列映射：抓 SOFT（缓存 json）
    gsm2title_file = rf"{D_CR}\gsm_titles.json"
    if os.path.exists(gsm2title_file):
        gsm2title = json.load(open(gsm2title_file))
    else:
        out = subprocess_run_soft()
        gsm2title = out
        json.dump(gsm2title, open(gsm2title_file, "w"), indent=1)
    # 列名前缀编号 1..18 = SOFT 提交顺序（同 GSE201710 tag 编号口径）
    titles_in_order = [gsm2title[g] for g in sorted(gsm2title)]
    cols_sorted = sorted(cnt2.columns, key=lambda c: int(c.split("-")[0]))
    col_group = {}
    for k, c in enumerate(cols_sorted):
        t = titles_in_order[k]
        col_group[c] = t.replace("C57BL6_1_", "").rsplit("_", 1)[0]
    rows2, _ = make_scores(cnt2, sig, "liver", "CR")
    rows2["CR_group"] = pd.Series([col_group[c] for c in cnt2.columns],
                                  index=cnt2.columns)
    all_scores.append(rows2)
    al = rows2[rows2["CR_group"] == "AL"]
    for axname in ["CR_A_sig", "CR_MHC2_axis", "CR_candidate_axis",
                   "CR_proliferation_axis"]:
        for g in ["CR", "Rapamycin", "Metformin", "TM5614"]:
            m_g = rows2[rows2["CR_group"] == g][axname]
            m_a = al[axname]
            t_, p_ = stats.ttest_ind(m_g, m_a, equal_var=False)
            result_rows.append({
                "dataset": "GSE299228_CR_liver", "axis": axname,
                "contrast": f"{g}_vs_AL",
                "delta": float(np.mean(m_g) - np.mean(m_a)),
                "welch_t": float(t_), "p": float(p_),
                "n_hi": len(m_g), "n_lo": len(m_a), "reset_frac": np.nan})
            print(f"  {axname} {g}: d={result_rows[-1]['delta']:.3f} p={p_:.3g}")

    # ---------------- 3. GSE284988 HSC CR ----------------
    print("== GSE284988 HSC CR ==")
    mats = {}
    gsm2grp = {}
    for f in sorted(os.listdir(D_HSC)):
        if f.endswith(".txt.gz") and "mRNAseq" in f:
            gsm = f.split("_")[0]
            g = f.split("_mRNAseq_")[1].split("_rep")[0]
            g = {"YWT": "YWT", "YCR": "YCR", "YCRRF": "YCRRF",
                 "OWT": "OWT", "OCR": "OCR", "OCRRF": "OCRRF"}[g]
            df = pd.read_csv(rf"{D_HSC}\{f}", sep=r"\s+", header=None,
                             names=["gene", "cnt"])
            df["gene"] = df["gene"].astype(str)
            mats[gsm] = df.set_index("gene")["cnt"]
            gsm2grp[gsm] = g
    cnt3 = pd.DataFrame(mats)
    rep_ct = {}
    new_cols = []
    grp_list = []
    for c in cnt3.columns:
        g = gsm2grp[c]
        rep_ct[g] = rep_ct.get(g, 0) + 1
        new_cols.append(f"{g}_{rep_ct[g]}")
        grp_list.append(g)
    cnt3.columns = new_cols
    cnt3 = cnt3.groupby(level=0).sum()
    rows3, _ = make_scores(cnt3, sig, "bone_marrow", "HSC")
    rows3["HSC_group"] = grp_list
    all_scores.append(rows3)
    hsc_axes = ["HSC_A_sig", "HSC_MHC2_axis", "HSC_candidate_axis"]
    for axname in hsc_axes:
        contrasts = [("OWT", "YWT", "aging_effect"),
                     ("OCR", "OWT", "CR_old_effect"),
                     ("OCRRF", "OCR", "refeeding_reversal"),
                     ("YCR", "YWT", "CR_young_effect")]
        for hi, lo, tag in contrasts:
            r = welch_row(rows3[axname], rows3["HSC_group"], hi, lo)
            if r:
                result_rows.append({
                    "dataset": "GSE284988_HSC", "axis": axname,
                    "contrast": tag, **{k: r[k] for k in
                                        ("delta", "welch_t", "p", "n_hi", "n_lo")},
                    "reset_frac": np.nan})
                print(f"  {axname} {tag}: d={r['delta']:.3f} p={r['p']:.3g}")

    # ---------------- 4. 跨数据集 Stouffer（A 轴） ----------------
    df = pd.DataFrame(result_rows)
    print("\n== cross-dataset Stouffer (A_sig) ==")
    combos = {
        "rapamycin_lifelong_ITP_R+A": [("GSE292884_ITP_liver", "Rapamycin+Acarbose_vs_OldCtl_stouffer")],
        "rapamycin_late_start_ITP": [("GSE292884_ITP_liver", "Late-start Rapamycin_vs_OldCtl_stouffer")],
        "rapamycin_cross_dataset": [("GSE292884_ITP_liver", "Rapamycin+Acarbose_vs_OldCtl_stouffer"),
                                    ("GSE299228_CR_liver", "Rapamycin_vs_AL")],
        "CR_cross_dataset": [("GSE299228_CR_liver", "CR_vs_AL"),
                             ("GSE284988_HSC", "CR_old_effect")],
    }
    for name, specs in combos.items():
        ps, ss = [], []
        for ds, ct in specs:
            row = df[(df["dataset"] == ds) & (df["contrast"] == ct)
                     & (df["axis"].str.contains("A_sig"))]
            if len(row) == 0:
                print(f"  {name}: missing {ds}/{ct}")
                continue
            ps.append(float(row["p"].iloc[0]))
            ss.append(float(np.sign(row["delta"].iloc[0])) or 1.0)
        if ps:
            zc, pc = stouffer(ps, ss)
            result_rows.append({
                "dataset": "cross_dataset", "axis": "A_sig",
                "contrast": f"{name}_stouffer", "delta": np.nan,
                "stouffer_z": zc, "p": pc, "reset_frac": np.nan})
            print(f"  {name}: Z={zc:.2f} p={pc:.3g} (k={len(ps)})")

    df = pd.DataFrame(result_rows)
    df.to_csv(rf"{RES}\cr_rapamycin_validation.csv", index=False)
    pd.concat(all_scores).to_csv(rf"{RES}\cr_rapamycin_sample_scores.csv.gz",
                                 index=True, index_label="sample")

    # ---------------- 图 ----------------
    fig, axes_ = plt.subplots(1, 3, figsize=(15, 5.2))
    # A: ITP 梯度（合并性别 reset_frac 均值 ± 性别极差）
    lad = pd.read_csv(rf"{RES}\cr_rapamycin_itp_ladder.csv")
    agg = lad.groupby("treatment").agg(rf_mean=("reset_frac", "mean"),
                                       rf_lo=("reset_frac", "min"),
                                       rf_hi=("reset_frac", "max")).sort_values("rf_mean")
    colors = ["#c0392b" if "Rapamycin" in t or t == "17aE2"
              else "#8e8e8e" for t in agg.index]
    colors = ["#c0392b" if "Rapamycin" in t else
              "#e0973f" if "17aE2" in t else "#8e8e8e" for t in agg.index]
    ax = axes_[0]
    for i, (t_, r) in enumerate(agg.iterrows()):
        ax.plot([r.rf_lo, r.rf_hi], [i, i], color=colors[i], lw=2, alpha=0.6)
        ax.scatter(r.rf_mean, i, color=colors[i], s=55, zorder=3)
    ax.set_yticks(range(len(agg)))
    ax.set_yticklabels(agg.index, fontsize=7)
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_xlabel("A-axis reset_frac (female+male mean, range)")
    ax.set_title("ITP aged liver: 17 interventions (A axis)")
    # B: GSE299228
    ax = axes_[1]
    order = ["AL", "CR", "Rapamycin", "Metformin", "TM5614"]
    for i, g in enumerate(order):
        v = rows2[rows2["CR_group"] == g]["CR_A_sig"].values
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.08, 0.08, len(v)),
                   v, s=45, alpha=0.85,
                   color="#3b7bb8" if g == "AL" else "#c0392b")
        ax.errorbar(i, np.mean(v), yerr=np.std(v) / np.sqrt(len(v)),
                    color="k", capsize=3, zorder=0)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=30, fontsize=8)
    ax.set_title("GSE299228 liver CR/rapa/metformin (A axis)")
    # C: HSC CR
    ax = axes_[2]
    order3 = ["YWT", "YCR", "YCRRF", "OWT", "OCR", "OCRRF"]
    for i, g in enumerate(order3):
        v = rows3[rows3["HSC_group"] == g]["HSC_A_sig"].values
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.08, 0.08, len(v)),
                   v, s=45, alpha=0.85,
                   color="#3b7bb8" if g.startswith("Y") else "#c0392b")
        ax.errorbar(i, np.mean(v), yerr=np.std(v) / np.sqrt(len(v)),
                    color="k", capsize=3, zorder=0)
    ax.set_xticks(range(len(order3)))
    ax.set_xticklabels(order3, rotation=30, fontsize=8)
    ax.set_title("GSE284988 HSC lifelong CR (+refeeding)")
    fig.suptitle("CR / rapamycin: population-level longevity interventions on the A axis")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_cr_rapamycin.png", dpi=200)
    print("figure saved")


def subprocess_run_soft():
    import subprocess
    out = subprocess.run(
        ["curl.exe", "-s", "--ssl-no-revoke",
         "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299228&targ=gsm&form=text&view=brief"],
        capture_output=True, text=True).stdout
    titles = {}
    cur = None
    for line in out.splitlines():
        if line.startswith("^SAMPLE"):
            cur = line.split(" = ")[1]
        elif line.startswith("!Sample_title") and cur:
            titles[cur] = line.split(" = ")[1]
    return titles


if __name__ == "__main__":
    main()
