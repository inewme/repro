"""模块 5-⑧：A 轴签名 vs 已发表衰老签名横评（任务 B，v2）。

对照（均为已发表、可溯源集合；dAMAGE/CellAge 列表无法直接获取，
诚实替代并在 Methods 注明）：
  - A_axis_v3 (ours)：TMS 肾残差-年龄 top500（本仓库 10-19 脚本系）
  - SenMayo：MSigDB 小鼠 SAUL_SEN_MAYO（Saul 2022 Nat Commun，117 基因）
  - MA_RAT_AGING_UP/DN：MSigDB 小鼠跨组织衰老签名
  - MACA_kidney_top200：MACA bulk Kidney 基因-Age Spearman top200
    （本脚本按 20 脚本口径现算；肾签名此前未建，20 脚本只建了
    liver/skin/spleen/bone_marrow）
  - FRIDMAN_SENESCENCE_UP：MSigDB 人版，人->鼠大写匹配
  - elastic_net_all_genes：23 脚本监督式时钟基准（直接引用）

评分口径（与 23 脚本 A 轴基准一致）：
  单细胞：sc.tl.score_genes（控制基因校正，ctrl_size 50 / n_bins 25），
    up+dn 签名 = score(up) - score(dn)；up-only = score(up)
  bulk：全基因 log2(CPM+1) 后逐基因 z（跨样本），得分 = mean z(up) - mean z(dn)

评估三场地：
  1. TMS 肾 sc：全数据 Spearman + GroupShuffleSplit by mouse.id 4 折
     test-fold Spearman（held-out）+ 身份泄漏 eta²
  2. TMS 脑髓系 sc：跨组织 portability（同口径）
  3. MACA bulk：per-organ Spearman vs Age（bulk portability）
对称性注记：ours 与 MACA_kidney 均为「组织内推导」签名，在肾场地属
in-domain 评估，跨场地（脑）属 out-of-domain portability——横评对称。

内存策略：MACA bulk 55k 基因 x ~947 样本，一次读入后转 float32
（~200MB）；秩相关用 float32 手工 Pearson，避免 corrcoef 的 float64 爆量。
串行运行，勿与其他大内存任务并行。

输出: results/signature_benchmark_tms.csv
      figures/fig_signature_benchmark.png
"""
from __future__ import annotations

import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupShuffleSplit

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
EXT = rf"{DIR}\data\external"
TMS = rf"{DIR}\data\raw\TMS"
N_TOP = 200


def read_grp(path: str) -> list[str]:
    lines = [l.strip() for l in open(path) if l.strip()]
    return [l for l in lines[1:] if not l.startswith("#")]


def eta2(score: np.ndarray, groups: pd.Series) -> float:
    df = pd.DataFrame({"s": score, "g": groups.values})
    gm = df.groupby("g")["s"].transform("mean")
    ss_b = float(((gm - df["s"].mean()) ** 2).sum())
    ss_t = float(((df["s"] - df["s"].mean()) ** 2).sum())
    return ss_b / ss_t if ss_t > 0 else np.nan


def load_maca_bulk() -> tuple[pd.DataFrame, pd.DataFrame]:
    """MACA bulk counts（float32）+ 样本级 organ/age 映射。

    列名 = "{Sample_Name}_S{n}.gencode.vM19"；S 号为 96 孔位编号，与
    metadata 的 Number 列不同，故剥离 _S\\d+ 后按 Sample_Name 匹配。
    """
    meta = pd.read_csv(rf"{TMS}\MACA_Bulk_metadata.csv")
    meta["Sample_Name"] = meta["Sample_Name"].astype(str).str.strip()
    meta = meta.set_index("Sample_Name")
    bulk = pd.read_csv(rf"{TMS}\MACA_bulk_counts.csv", index_col=0)
    base = [re.sub(r"_S\d+$", "", c.split(".")[0].strip())
            for c in bulk.columns]
    keep = [i for i, b in enumerate(base) if b in meta.index]
    print(f"MACA bulk: {bulk.shape[0]} genes, {len(keep)}/{bulk.shape[1]} "
          f"columns mapped to metadata")
    cols = [bulk.columns[i] for i in keep]
    bulk = bulk[cols].astype(np.float32)
    bulk = bulk.groupby(level=0).sum()   # 同符号重复行合并
    m = meta.loc[[re.sub(r"_S\d+$", "", c.split(".")[0].strip())
                  for c in cols]][["Organ", "Age"]]
    m.index = cols
    return bulk, m


def maca_kidney_signature(bulk: pd.DataFrame, m: pd.DataFrame) -> dict:
    """20 脚本口径：Organ 内 mean log2CPM>1 过滤后，基因-Age Spearman top200。"""
    cols = m.index[m["Organ"] == "Kidney"]
    ages = m.loc[cols, "Age"].astype(float).to_numpy()
    X = bulk[cols].to_numpy()
    lib = X.sum(axis=0).clip(min=1)
    lcpm = np.log2(X / lib * 1e6 + 1)
    mean_ok = lcpm.mean(axis=1) > 1.0
    print(f"MACA kidney: n={len(cols)}, mean>1 filter keeps "
          f"{int(mean_ok.sum())} genes")
    rk = np.apply_along_axis(lambda v: pd.Series(v).rank().to_numpy(),
                             1, lcpm[mean_ok]).astype(np.float32)
    ark = pd.Series(ages).rank().to_numpy().astype(np.float32)
    rc = rk - rk.mean(axis=1, keepdims=True)
    ac = ark - ark.mean()
    cov = rc @ ac
    rho = cov / np.sqrt((rc ** 2).sum(axis=1) * (ac ** 2).sum())
    genes = np.array(bulk.index[mean_ok])
    order = np.argsort(rho)
    sig = {"up": list(genes[order[-N_TOP:][::-1]]),
           "dn": list(genes[order[:N_TOP]]),
           "src": "MACA bulk kidney age-Spearman top200 (script-20 "
                  "convention, derived here)"}
    print(f"MACA kidney signature: up rho max {rho[order[-1]]:.2f}, "
          f"dn rho min {rho[order[0]]:.2f}")
    return sig


def build_signatures() -> dict[str, dict]:
    sigs: dict[str, dict] = {}
    ours = pd.read_csv(rf"{RES}\a_axis_signature_v3.csv", index_col=0).iloc[:, 0]
    sigs["A_axis_v3 (ours)"] = {
        "up": list(ours.sort_values(ascending=False).head(500).index),
        "dn": list(ours.sort_values().head(500).index),
        "src": "this study (TMS kidney residual-age top500)"}
    sigs["SenMayo"] = {"up": read_grp(rf"{EXT}\senmayo_mouse.grp"), "dn": [],
                       "src": "Saul 2022 Nat Commun (MSigDB mouse)"}
    sigs["MA_RAT_AGING"] = {
        "up": read_grp(rf"{EXT}\ma_rat_aging_up.grp"),
        "dn": read_grp(rf"{EXT}\ma_rat_aging_dn.grp"),
        "src": "MSigDB mouse MA_RAT_AGING_UP/DN"}
    sigs["FRIDMAN_SENESCENCE"] = {
        "up": read_grp(rf"{EXT}\fridman_senescence_up_human.grp"), "dn": [],
        "src": "Fridman 2007 (MSigDB human, uppercase match)"}
    # 2026-12-04 扩展（task34-③）：HAGR CellAge/GenAge + de Magalhães
    # meta 签名（39a 脚本生成 grp；原计划 "AlAzhar" 无法溯源至任何
    # 发表签名，PubMed/MSigDB/GitHub 均无，诚实弃用并记录）
    sigs["CellAge_senescence"] = {
        "up": read_grp(rf"{EXT}\cellage_sig_up.grp"),
        "dn": read_grp(rf"{EXT}\cellage_sig_dn.grp"),
        "src": "CellAge senescence signature (hagr.ageing-map.org, "
               "Adivar-Gok & de Magalhaes 2020 Genome Biology)"}
    sigs["CellAge_drivers"] = {
        "up": read_grp(rf"{EXT}\cellage_drivers_up.grp"), "dn": [],
        "src": "CellAge driver genes Induces (hagr.ageing-map.org, "
               "uppercase match)"}
    sigs["GenAge_mouse"] = {
        "up": read_grp(rf"{EXT}\genage_mouse_up.grp"), "dn": [],
        "src": "GenAge model organisms Mus musculus (hagr.ageing-map.org)"}
    sigs["deMagalhaes_meta"] = {
        "up": read_grp(rf"{EXT}\demag_mouse_meta_up.grp"),
        "dn": read_grp(rf"{EXT}\demag_mouse_meta_dn.grp"),
        "src": "de Magalhaes 2009 cross-species aging meta-analysis "
               "(supplementary_tables.xls)"}
    return sigs


def eval_single_cell(path: str, sigs: dict, label: str) -> list[dict]:
    import anndata as ad
    import scanpy as sc
    a = ad.read_h5ad(path)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    ages = a.obs["age"].str.rstrip("m").astype(float).to_numpy()
    mice = a.obs["mouse.id"].to_numpy()
    cts = pd.Series(a.obs["cell_ontology_class"].astype(str).to_numpy())
    pos_u = {}
    for i, g in enumerate(a.var_names):
        pos_u.setdefault(g.upper(), i)
    rows = []
    gss = GroupShuffleSplit(n_splits=4, test_size=0.25, random_state=0)
    for name, sig in {**sigs}.items():
        up = [a.var_names[pos_u[g.upper()]] for g in sig["up"]
              if g.upper() in pos_u]
        dn = [a.var_names[pos_u[g.upper()]] for g in sig["dn"]
              if g.upper() in pos_u]
        s = np.zeros(a.n_obs)
        if up:
            sc.tl.score_genes(a, up, score_name="_up", ctrl_size=50,
                              n_bins=25, random_state=0)
            s += a.obs["_up"].to_numpy()
        if dn:
            sc.tl.score_genes(a, dn, score_name="_dn", ctrl_size=50,
                              n_bins=25, random_state=0)
            s -= a.obs["_dn"].to_numpy()
        rho_all = spearmanr(ages, s).statistic
        folds = [spearmanr(ages[te], s[te]).statistic
                 for tr, te in gss.split(np.zeros(a.n_obs), ages, groups=mice)]
        rows.append({"signature": name, "dataset": label,
                     "age_spearman": round(float(rho_all), 3),
                     "heldout_spearman_mean": round(float(np.mean(folds)), 3),
                     "heldout_spearman_sd": round(float(np.std(folds)), 3),
                     "identity_leakage_eta2": round(float(eta2(s, cts)), 3)
                     if cts.nunique() > 1 else np.nan,
                     "n_genes_hit": len(up) + len(dn)})
        print(f"  [{label}] {name}: rho={rho_all:.3f} "
              f"heldout={np.mean(folds):.3f}±{np.std(folds):.3f} "
              f"eta2={rows[-1]['identity_leakage_eta2']}")
    del a
    return rows


def eval_maca_bulk(bulk: pd.DataFrame, m: pd.DataFrame, sigs: dict) -> list[dict]:
    X = bulk.to_numpy()
    lib = X.sum(axis=0).clip(min=1)
    lcpm = np.log2(X / lib * 1e6 + 1)
    mean = lcpm.mean(axis=1)
    sd = lcpm.std(axis=1, ddof=1)
    sd[sd == 0] = np.nan
    Z = ((lcpm - mean[:, None]) / sd[:, None]).astype(np.float32)
    sym_upper = {g.upper(): g for g in bulk.index}
    sd_ok = {g.upper(): bool(np.isfinite(sd[i])) for i, g in enumerate(bulk.index)}

    rows = []
    for name, sig in sigs.items():
        up = [sym_upper[g.upper()] for g in sig["up"]
              if g.upper() in sym_upper and sd_ok[g.upper()]]
        dn = [sym_upper[g.upper()] for g in sig["dn"]
              if g.upper() in sym_upper and sd_ok[g.upper()]]
        s = np.zeros(Z.shape[1])
        if up:
            s += np.nanmean(Z[[bulk.index.get_loc(g) for g in up]], axis=0)
        if dn:
            s -= np.nanmean(Z[[bulk.index.get_loc(g) for g in dn]], axis=0)
        for organ in sorted(m["Organ"].unique()):
            cols = m.index[m["Organ"] == organ]
            ages = m.loc[cols, "Age"].astype(float).to_numpy()
            if len(set(ages)) < 3:
                continue
            sv = pd.Series(s, index=m.index).loc[cols].to_numpy()
            rho = spearmanr(ages, sv).statistic
            rows.append({"signature": name, "dataset": f"MACA_bulk_{organ}",
                         "age_spearman": round(float(rho), 3),
                         "heldout_spearman_mean": np.nan,
                         "heldout_spearman_sd": np.nan,
                         "identity_leakage_eta2": np.nan,
                         "n_genes_hit": len(up) + len(dn)})
            print(f"  [MACA {organ}] {name}: rho={rho:.3f} (n={len(cols)})")
    return rows


def main():
    sigs = build_signatures()
    bulk, meta = load_maca_bulk()
    sigs["MACA_kidney_top200"] = maca_kidney_signature(bulk, meta)
    for n, s in sigs.items():
        print(f"{n}: up {len(s['up'])} dn {len(s['dn'])} ({s['src']})")

    rows = []
    rows += eval_single_cell(rf"{TMS}\Kidney.h5ad", sigs, "TMS_kidney_sc")
    rows += eval_single_cell(rf"{TMS}\Brain_Myeloid.h5ad", sigs,
                             "TMS_brain_myeloid_sc")
    rows += eval_maca_bulk(bulk, meta, sigs)
    del bulk

    df = pd.DataFrame(rows)
    clk = pd.read_csv(rf"{RES}\clock_benchmark_tms_kidney.csv")
    en = {mtr: float(clk[(clk["model"] == "elastic_net_all_genes")
                         & (clk["metric"] == mtr)]["value"].iloc[0])
          for mtr in ["age_spearman_oof", "identity_leakage_eta2"]}
    df = pd.concat([df, pd.DataFrame([{
        "signature": "elastic_net_all_genes (supervised)",
        "dataset": "TMS_kidney_sc",
        "age_spearman": en["age_spearman_oof"],
        "heldout_spearman_mean": en["age_spearman_oof"],
        "heldout_spearman_sd": np.nan,
        "identity_leakage_eta2": en["identity_leakage_eta2"],
        "n_genes_hit": np.nan}])], ignore_index=True)
    df.to_csv(rf"{RES}\signature_benchmark_tms.csv", index=False)
    print(df.to_string(index=False))

    names = ["A_axis_v3 (ours)", "SenMayo", "MA_RAT_AGING",
             "MACA_kidney_top200", "FRIDMAN_SENESCENCE",
             "CellAge_senescence", "CellAge_drivers", "GenAge_mouse",
             "deMagalhaes_meta", "elastic_net_all_genes (supervised)"]
    pal = ["#2e8b57", "#c0392b", "#3b7bb8", "#e0973f", "#7d5ba6",
           "#d4a017", "#8b4513", "#5f9ea0", "#b04898", "#555555"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4))

    tick_lbl = ["A-axis\n(ours)", "SenMayo", "MA_RAT\nAGING",
                "MACA\nkidney", "FRIDMAN\nSENESC", "CellAge\nsig",
                "CellAge\ndrv", "GenAge\nmouse", "deMag\nmeta",
                "elastic\nnet"]

    ax = axes[0]
    for i, n in enumerate(names):
        r = df[(df["signature"] == n) & (df["dataset"] == "TMS_kidney_sc")]
        if not len(r):
            continue
        r = r.iloc[0]
        err = r["heldout_spearman_sd"] if not np.isnan(
            r["heldout_spearman_sd"]) else 0
        ax.bar(i, r["age_spearman"], color=pal[i], yerr=err, capsize=3)
        ax.text(i, r["age_spearman"] + 0.02, f"{r['age_spearman']:.2f}",
                ha="center", fontsize=7)
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(range(len(names)), tick_lbl, fontsize=7)
    ax.set_ylabel("age Spearman (TMS kidney sc)")
    ax.set_title("Kidney: signature vs age\n(err bar = held-out mouse SD)")
    ax.tick_params(axis="y", labelsize=7)

    ax = axes[1]
    for i, n in enumerate(names):
        r = df[(df["signature"] == n)
               & (df["dataset"] == "TMS_brain_myeloid_sc")]
        if not len(r):
            continue
        v = r["age_spearman"].iloc[0]
        ax.bar(i, v, color=pal[i])
        ax.text(i, v + 0.02, f"{v:.2f}", ha="center", fontsize=7)
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(range(len(names)), tick_lbl, fontsize=7)
    ax.set_ylabel("age Spearman (TMS brain myeloid)")
    ax.set_title("Cross-tissue portability")
    ax.tick_params(axis="y", labelsize=7)

    ax = axes[2]
    bl = df[df["dataset"].str.startswith("MACA_bulk")]
    organs = sorted({d.replace("MACA_bulk_", "") for d in bl["dataset"]})
    xs = np.arange(len(organs))
    w = 0.8 / len(names)
    for i, n in enumerate(names):
        vals = []
        for o in organs:
            rr = bl[(bl["signature"] == n)
                    & (bl["dataset"] == f"MACA_bulk_{o}")]
            vals.append(float(rr["age_spearman"].iloc[0]) if len(rr)
                        else np.nan)
        ax.bar(xs + (i - len(names) / 2 + 0.5) * w, vals, w * 0.92,
               color=pal[i], label=n.split(" ")[0])
    ax.axhline(0, c="k", lw=0.8)
    ax.set_xticks(xs, organs, fontsize=7, rotation=30, ha="right")
    ax.set_ylabel("age Spearman (MACA bulk)")
    ax.set_title("Bulk portability (per organ)")
    ax.legend(fontsize=6, frameon=False)
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_signature_benchmark.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
