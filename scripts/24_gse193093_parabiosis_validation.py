"""模块5-④b：异体共生多组织验证（GSE193093，20 组织 scRNA）。

验证逻辑（dataset_inventory 模块5 第④项第二部分）：
  异体共生（heterochronic parabiosis，4mo↔19mo 吻合循环）的系统性证据：
  - 年轻化检验：异体老（HA, 19mo 共生年轻鼠）vs 同体老（IA, 19mo 共生老鼠）
    组织匹配 A 轴签名应下降（HA < IA）
  - 年轻端转老检验：异体年轻（HY, 4mo 共生老鼠）vs 同体年轻（IY, 4mo 共生
    年轻鼠）A 轴应上升（HY > IY）——衰老的可传递性/双向性
  - MHC-II/抗原呈递轴 + 19 脚本候选靶点轴方向同检
分析单位 = mouse×tissue 伪bulk（obs 无细胞类型注释，10 对 20 鼠 × 20 组织）：
  - 签名：MACA bulk 按器官 top200 up/dn（20 脚本口径，扩展到全部器官）
  - 每组织内基因 z 标准化 → 细胞级得分 → 按鼠平均（≥30 细胞）
  - 每组织 MWU（鼠为单位）+ 方向，跨组织 Stouffer 合并
输出: results/gse193093_parabiosis_dualaxis.csv,
      figures/fig_parabiosis_dualaxis.png
"""
from __future__ import annotations

import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu, norm, spearmanr

DIR = r"D:\code\bioinformatics\repro"
TMS = rf"{DIR}\data\raw\TMS"
PB = rf"{DIR}\data\raw\GSE193093_parabiosis_raw.h5ad.bin"
TARGETS = rf"{DIR}\results\candidate_targets_v1.csv"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
N_HALF = 200
MIN_MEAN_LOGCPM = 1.0
MIN_CELLS = 30

# GSE193093 tissue → MACA bulk Organ（实测 organ 名；无对应者运行时自动跳过）
TISSUE2ORGAN = {
    "bladder": "Bladder", "brain": "Brain", "heart": "Heart",
    "kidney": "Kidney", "large intestine": "Large_Intestine",
    "liver": "Liver", "lung": "Lung", "limb muscle": "Limb_Muscle",
    "diaphragm": "Limb_Muscle", "marrow": "Marrow", "pancreas": "Pancreas",
    "skin": "Skin", "spleen": "Spleen", "thymus": "Thymus",
    "tongue": "Tongue", "trachea": "Trachea",
    "fat GAT": "Gonadal_Fat", "fat SCAT": "Subcutaneous_Fat",
    "fat BAT": "Brown_Fat",
}
MOUSE_MHC2 = ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-Ea", "H2-K1",
              "H2-K2", "H2-D1", "H2-Q7", "Tap1", "Tap2", "B2m", "Cd74",
              "Ciita"]


def build_maca_signatures():
    """MACA bulk：全部器官 top200 up/dn（年龄 Spearman，检出过滤）。"""
    meta = pd.read_csv(rf"{TMS}\MACA_Bulk_metadata.csv")
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    cnt = pd.read_csv(rf"{TMS}\MACA_bulk_counts.csv", index_col=0)
    cnt.columns = [re.sub(r"_S\d+\.gencode.*$", "", c) for c in cnt.columns]
    cnt = cnt.loc[:, ~cnt.columns.duplicated()].groupby(level=0).sum()
    common = [c for c in cnt.columns if c in set(meta["Sample_Name"])]
    cnt = cnt[common]
    meta = meta.set_index("Sample_Name").loc[common]
    logcpm = np.log2(cnt.div(cnt.sum(axis=0), axis=1) * 1e6 + 1)
    sigs = {}
    for organ in meta["Organ"].unique():
        m = meta.index[meta["Organ"] == organ]
        if len(m) < 6:
            continue
        ages = meta.loc[m, "Age"].astype(float)
        X = logcpm[m]
        keep = X.mean(axis=1) > MIN_MEAN_LOGCPM
        X = X[keep]
        rhos = X.apply(lambda r: spearmanr(r.values, ages).statistic,
                       axis=1).dropna().sort_values()
        if len(rhos) < 2 * N_HALF:
            continue
        sigs[organ] = {"up": list(rhos.tail(N_HALF).index),
                       "dn": list(rhos.head(N_HALF).index)}
        print(f"MACA {organ}: n={len(m)} (up rho {rhos.max():.2f} / "
              f"dn {rhos.min():.2f})")
    return sigs


def main():
    sigs = build_maca_signatures()
    tgt = pd.read_csv(TARGETS)
    target_genes = list(tgt.loc[tgt["passes"], "gene"])

    import anndata as ad
    a = ad.read_h5ad(PB)
    print(f"parabiosis: {a.shape}")

    rows = []
    tissues = sorted(t for t in a.obs["tissue"].unique()
                     if t in TISSUE2ORGAN and TISSUE2ORGAN[t] in sigs)
    print(f"可检验组织: {len(tissues)}")
    for tis in tissues:
        sub = a[a.obs["tissue"] == tis]
        # 稀疏管道：log2-CPM → 组织内逐基因 z → 加权均值
        # score_c = X@w2 - w2·mu，其中 w2 = w/sd（避免稠密化，brain ~22k×54k）
        X = sub.X.tocsr()
        lib = np.asarray(X.sum(axis=1)).ravel()
        lcpm = X.multiply((np.float64(1e6) / np.maximum(lib, 1))[:, None]).tocsr()
        lcpm.data = np.log2(lcpm.data + 1.0)
        mu = np.asarray(lcpm.mean(axis=0)).ravel()
        ex2 = np.asarray(lcpm.power(2.0).mean(axis=0)).ravel()
        sd = np.sqrt(np.maximum(ex2 - mu ** 2, 1e-18))
        sd[sd < 1e-9] = 1e-9
        genes = list(sub.var_names)
        # 该 dataset 基因名全大写（ALB/H2-AA），大小写无关匹配 MACA 符号
        gidx = {}
        for i, g in enumerate(genes):
            gidx.setdefault(g.upper(), i)

        sig = sigs[TISSUE2ORGAN[tis]]
        up = [gidx[g.upper()] for g in sig["up"] if g.upper() in gidx]
        dn = [gidx[g.upper()] for g in sig["dn"] if g.upper() in gidx]
        mhc2 = [gidx[g.upper()] for g in MOUSE_MHC2 if g.upper() in gidx]
        tg = [gidx[g.upper()] for g in target_genes if g.upper() in gidx]

        obs = sub.obs
        mouse = obs["mouse_id"].astype(str).to_numpy()
        cond = obs["condition"].astype(str).to_numpy()

        def zset_mean(idx):
            if not idx:
                return None
            w = np.zeros(lcpm.shape[1])
            w[idx] = 1.0 / len(idx)
            w2 = w / sd
            return lcpm @ w2 - float(w2 @ mu)

        scores = {"A_axis": None, "MHC2_axis": None, "target_axis": None}
        if up and dn:
            zu, zd = zset_mean(up), zset_mean(dn)
            scores["A_axis"] = zu - zd
        scores["MHC2_axis"] = zset_mean(mhc2)
        scores["target_axis"] = zset_mean(tg)
        del lcpm
        # mouse×condition 聚合（≥MIN_CELLS）
        for name, s in scores.items():
            if s is None:
                continue
            df = pd.DataFrame({"m": mouse, "c": cond, "s": s})
            agg = df.groupby(["m", "c"])["s"].agg(["mean", "size"])
            agg = agg[agg["size"] >= MIN_CELLS]["mean"]
            if agg.empty:
                continue
            piv = agg.unstack("c")
            for test, young_cond, old_cond, expect in [
                    ("rejuv_HA_vs_IA", "HA", "IA", "down"),
                    ("transfer_HY_vs_IY", "HY", "IY", "up")]:
                if young_cond not in piv or old_cond not in piv:
                    continue
                y = piv[young_cond].dropna()
                o = piv[old_cond].dropna()
                # 实验设计：多数组织每条件仅 2 鼠（10 对 × 20 组织），
                # ≥2 即纳入（2v2 方向信息 + 跨组织 Stouffer 合并为主检验）
                if len(y) < 2 or len(o) < 2:
                    continue
                try:
                    _, pv = mannwhitneyu(y, o, alternative="two-sided")
                except ValueError:
                    pv = np.nan
                delta = float(y.mean() - o.mean())
                direction_ok = (delta < 0) if expect == "down" else (delta > 0)
                rows.append({
                    "tissue": tis, "organ_sig": TISSUE2ORGAN[tis],
                    "module": name, "test": test,
                    "n_young_mice": len(y), "n_old_mice": len(o),
                    "mean_young_cond": round(float(y.mean()), 3),
                    "mean_old_cond": round(float(o.mean()), 3),
                    "delta_young_minus_old": round(delta, 3),
                    "expected": expect, "direction_ok": direction_ok,
                    "p_mwu": float(pv) if pv == pv else None,
                })
        print(f"{tis}: A rejuv/transfer 完成")

    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\gse193093_parabiosis_dualaxis.csv", index=False)

    # 跨组织 Stouffer：双侧 p 取单侧 z = s·Φ^{-1}(1-p/2)，s=方向（预期+1/否则-1）
    summ = []
    for (module, test), grp in df.groupby(["module", "test"]):
        d = grp.dropna(subset=["p_mwu"]).copy()
        if d.empty:
            continue
        p = np.clip(d["p_mwu"].astype(float).values, 1e-12, 1.0)
        z = np.clip(norm.isf(np.clip(p / 2.0, 1e-16, 1 - 1e-16)), -8, 8)
        s = np.where(d["direction_ok"].values, 1.0, -1.0)
        zz = float((z * s).sum() / np.sqrt(len(z)))
        k = int(d["direction_ok"].sum())
        n = len(d)
        bt = binomtest(k, n, 0.5, alternative="two-sided")
        summ.append({"module": module, "test": test,
                     "n_tissues": n,
                     "frac_direction_ok": round(k / n, 3),
                     "stouffer_z": round(zz, 3),
                     "p_stouffer": float(norm.sf(abs(zz))),
                     "sign_p": float(bt.pvalue)})
    ds = pd.DataFrame(summ)
    ds.to_csv(rf"{RES}\gse193093_parabiosis_stouffer.csv", index=False)
    print("\n=== 跨组织 Stouffer ===")
    print(ds.to_string(index=False))

    # 图：每组织 A 轴两检验的 delta（带符号）
    da = df[(df["module"] == "A_axis")].pivot_table(
        index="tissue", columns="test", values="delta_young_minus_old")
    plt.rcParams.update({"figure.dpi": 150})
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    yt = np.arange(len(da))
    if "rejuv_HA_vs_IA" in da:
        ax.barh(yt - 0.18, da["rejuv_HA_vs_IA"], height=0.36,
                color="#c44e52", label="rejuvenation (HA-IA, expect<0)")
    if "transfer_HY_vs_IY" in da:
        ax.barh(yt + 0.18, da["transfer_HY_vs_IY"], height=0.36,
                color="#4c78a8", label="aging transfer (HY-IY, expect>0)")
    ax.axvline(0, c="k", lw=0.8)
    ax.set_yticks(yt)
    ax.set_yticklabels(da.index, fontsize=8)
    ax.set_xlabel("A-axis score delta (hetero - iso, z)")
    ax.set_title("GSE193093 heterochronic parabiosis: A-axis shift per tissue")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_parabiosis_dualaxis.png")
    plt.close(fig)
    print(f"已存 {RES}\\gse193093_parabiosis_dualaxis.csv / "
          f"gse193093_parabiosis_stouffer.csv + 图")


if __name__ == "__main__":
    main()
