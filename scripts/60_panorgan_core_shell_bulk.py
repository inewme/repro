"""task35③-A：MACA bulk 泛器官 A 轴签名「保守核心 vs 组织外壳」分解
+ GSE167665 成人段转移验证（预注册 results/preregistered_panorgan_core_shell.md）。

Part A（16 器官分解）：
  MACA_bulk_counts.csv + metadata 逐器官（n>=6 且 >=4 个年龄）；
  log2CPM、检出过滤 mean>1、逐基因 Spearman vs Age、BH；
  up/dn 各 top300；核心 = 同方向进 >=3 器官 top300 且无器官反方向 q<0.05
  （K=3 主口径，K=4/5 敏感性）；外壳 = 仅 1 器官 top300 且方向 q<0.05；
  2 器官 = 中间带。
Part B（通路读出）：核心/外壳 vs 参考集超几何富集。
Part C（主终点）：core 与各器官 shell-up/dn 签名在 GSE167665 成人段（>=90d）
  4 组织的 Spearman；P2 核心 >=3/4 组织老向一致；P3 外壳自家组织 |rho| 最大。
输出: results/panorgan_bulk_signatures.csv, results/panorgan_core_shell.csv,
      results/panorgan_pathway_enrichment.csv,
      results/panorgan_core_transfer_gse167665.csv,
      results/panorgan_shell_transfer_gse167665.csv
"""
from __future__ import annotations

import re
import tarfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, hypergeom

DIR = r"D:\code\bioinformatics\repro"
TMS = rf"{DIR}\data\raw\TMS"
G665 = rf"{DIR}\data\raw\GSE167665"
RES = rf"{DIR}\results"

N_TOP = 300
MIN_N = 6
MIN_AGES = 4
CORE_K = 3
ADULT_MIN_MONTHS = 90 / 30.4  # ~2.96

REF_SETS = {
    "ifn": ["Ifit1", "Ifit3", "Isg15", "Irf7", "Stat1", "Mx1", "Oas1a",
            "Oas2", "Cxcl10", "Isg20", "Ifi27", "Rsad2", "Iigp1", "Ifi44"],
    "nfkb_ap1": ["Nfkbia", "Nfkb1", "Rela", "Tnf", "Il1b", "Fos", "Jun",
                 "Junb", "Atf3", "Egr1", "Egr2", "Nfkbia", "Tnfaip3"],
    "mhc2_ap": ["H2-Aa", "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-Ea", "H2-K1",
                "H2-D1", "Cd74", "Ciita", "Tap1", "Tap2", "B2m", "Cd4",
                "Cd8a", "Lck"],
    "complement": ["C1qa", "C1qb", "C1qc", "C2", "C3", "C4a", "Cfb", "Cfh",
                   "C4b", "Serping1"],
    "ecm": ["Col1a1", "Col1a2", "Col3a1", "Col6a1", "Fn1", "Lum", "Dcn",
            "Mmp2", "Mmp9", "Mmp12", "Mmp13", "Mmp14", "Timp1", "Timp2",
            "Postn", "Vim"],
    "cell_cycle": ["Mki67", "Pcna", "Top2a", "Mcm2", "Mcm4", "Mcm6", "Ccnd1",
                   "Ccne1", "Cdk1", "Cdkn1a", "Cdkn2a", "Cdkn2b"],
    "senescence": ["Cdkn1a", "Cdkn2a", "Cdkn2b", "Serpine1", "Gadd45a",
                   "Timp1", "Timp2", "Mmp12", "Mmp13", "Glb1", "Ccnd1"],
    "mito_oxphos": ["Cox5a", "Cox6a1", "Ndufs4", "Ndufv1", "Atp5a1", "Atp5b",
                    "Uqcrc1", "Cyc1", "Sdha", "Idh3a"],
}


def bh_q(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p, kind="stable")
    ranked = p[order] * n / np.arange(1, n + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(q_sorted, 1.0)
    return q


def load_maca():
    meta = pd.read_csv(rf"{TMS}\MACA_Bulk_metadata.csv")
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    cnt = pd.read_csv(rf"{TMS}\MACA_bulk_counts.csv", index_col=0)
    cnt.columns = [re.sub(r"_S\d+\.gencode.*$", "", c) for c in cnt.columns]
    cnt = cnt.loc[:, ~cnt.columns.duplicated()]
    cnt = cnt.groupby(level=0).sum()
    common = [c for c in cnt.columns if c in set(meta["Sample_Name"])]
    cnt = cnt[common]
    meta = meta.set_index("Sample_Name").loc[common]
    cpm = cnt.div(cnt.sum(axis=0), axis=1) * 1e6
    logcpm = np.log2(cpm + 1)
    print(f"MACA bulk: {logcpm.shape[0]} 基因 × {logcpm.shape[1]} 样本")
    return logcpm, meta


def part_a_organ_signatures(logcpm: pd.DataFrame, meta: pd.DataFrame):
    ages = meta["Age"].astype(float)
    rows = []
    organ_stats = {}
    for organ, m_idx in meta.groupby("Organ").groups.items():
        m_idx = list(m_idx)
        a = ages.loc[m_idx]
        if len(m_idx) < MIN_N or a.nunique() < MIN_AGES:
            print(f"  跳过 {organ}: n={len(m_idx)}, ages={a.nunique()}")
            continue
        X = logcpm[m_idx]
        keep = X.mean(axis=1) > 1.0
        Xk = X[keep]
        rho = Xk.apply(lambda r: spearmanr(r.values, a.loc[m_idx]).statistic,
                       axis=1)
        # 向量化 p 近似（Spearman t 近似）足够排序；严格 p 用 perm 太慢，
        # 用 scipy spearmanr 的 p 也逐基因慢——改为 t 分布近似 p
        from scipy.stats import t as tdist
        n = len(m_idx)
        tt = rho * np.sqrt((n - 2) / (1 - rho ** 2).clip(1e-12))
        p = 2 * tdist.sf(np.abs(tt), n - 2)
        q_all = pd.Series(bh_q(np.asarray(p)), index=Xk.index)
        up = list(rho.sort_values(ascending=False).head(N_TOP).index)
        dn = list(rho.sort_values().head(N_TOP).index)
        organ_stats[organ] = {
            "up": up, "dn": dn,
            "q": q_all, "rho": rho, "n": n,
            "ages": sorted(a.unique().tolist()),
            "sex": meta.loc[m_idx, "Sex"].value_counts().to_dict(),
        }
        print(f"  {organ}: n={n}, ages={sorted(a.unique().tolist())}, "
              f"sex={organ_stats[organ]['sex']}")
        for g in up:
            rows.append({"organ": organ, "gene": g, "direction": "up",
                         "rho": round(float(rho[g]), 3),
                         "q": float(q_all[g]), "in_top": True})
        for g in dn:
            rows.append({"organ": organ, "gene": g, "direction": "dn",
                         "rho": round(float(rho[g]), 3),
                         "q": float(q_all[g]), "in_top": True})
    sig = pd.DataFrame(rows)
    sig.to_csv(rf"{RES}\panorgan_bulk_signatures.csv", index=False)
    return organ_stats


def classify_core_shell(organ_stats: dict) -> pd.DataFrame:
    genes = sorted({r["gene"] for o in organ_stats.values() for r in
                    [{"gene": g} for g in o["up"] + o["dn"]]})
    rows = []
    for g in genes:
        up_organs = [o for o, s in organ_stats.items() if g in s["up"]]
        dn_organs = [o for o, s in organ_stats.items() if g in s["dn"]]
        sig_up = [o for o in up_organs if organ_stats[o]["q"][g] < 0.05]
        sig_dn = [o for o in dn_organs if organ_stats[o]["q"][g] < 0.05]
        for direction, tops, sigs in (("up", up_organs, sig_up),
                                      ("dn", dn_organs, sig_dn)):
            opp = sig_dn if direction == "up" else sig_up
            n_top = len(tops)
            if n_top == 0:
                continue
            if n_top >= CORE_K and not opp:
                status = "core"
            elif n_top == 1 and sigs:
                status = "shell"
            elif n_top == 2:
                status = "intermediate"
            else:
                status = "other"
            rows.append({
                "gene": g, "direction": direction, "n_organs_top": n_top,
                "organs_top": ";".join(sorted(tops)),
                "organs_sig": ";".join(sorted(sigs)),
                "organs_opposite_sig": ";".join(sorted(opp)),
                "status": status,
            })
    df = pd.DataFrame(rows)
    # K 敏感性
    sens = {}
    for k in (3, 4, 5):
        n = int(((df["direction"] == "up") & (df["n_organs_top"] >= k)).sum())
        sens[f"core_up_K{k}"] = n
        n = int(((df["direction"] == "dn") & (df["n_organs_top"] >= k)).sum())
        sens[f"core_dn_K{k}"] = n
    print("K 敏感性:", sens)
    df.to_csv(rf"{RES}\panorgan_core_shell.csv", index=False)
    return df


def part_b_pathways(df: pd.DataFrame, organ_stats: dict) -> pd.DataFrame:
    all_genes = organ_stats and set(
        g for s in organ_stats.values() for g in s["up"] + s["dn"])
    N_bg = len(all_genes)
    rows = []
    for name, status, direction in [
        ("core_up", "core", "up"), ("core_dn", "core", "dn"),
    ]:
        sub = df[(df["status"] == status) & (df["direction"] == direction)]
        genes = set(sub["gene"])
        K = len(genes)
        for set_name, ref in REF_SETS.items():
            ref = [g for g in dict.fromkeys(ref)]
            overlap = genes & set(ref)
            k = len(overlap)
            Kset = len(set(g for g in ref if g in all_genes))
            p = hypergeom.sf(k - 1, N_bg, Kset, K) if k > 0 else 1.0
            rows.append({"set": name, "reference": set_name, "n_sig_genes": K,
                         "n_ref_in_bg": Kset, "overlap": k,
                         "genes": ";".join(sorted(overlap)) if overlap else "",
                         "hypergeom_p": float(p)})
    for status, direction in [("shell", "up"), ("shell", "dn")]:
        sub = df[(df["status"] == status) & (df["direction"] == direction)]
        for organ, grp in sub.groupby(sub["organs_top"].str.split(";").str[0]):
            genes = set(grp["gene"])
            K = len(genes)
            for set_name, ref in REF_SETS.items():
                ref = [g for g in dict.fromkeys(ref)]
                overlap = genes & set(ref)
                k = len(overlap)
                Kset = len(set(g for g in ref if g in all_genes))
                p = hypergeom.sf(k - 1, N_bg, Kset, K) if k > 0 else 1.0
                rows.append({"set": f"shell_{organ}_{direction}",
                             "reference": set_name, "n_sig_genes": K,
                             "n_ref_in_bg": Kset, "overlap": k,
                             "genes": ";".join(sorted(overlap)) if overlap else "",
                             "hypergeom_p": float(p)})
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\panorgan_pathway_enrichment.csv", index=False)
    return out


def load_ens2sym() -> dict:
    import gzip
    path = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
    ens2sym = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if "\tgene\t" not in line:
                continue
            m = re.search(r'gene_id "([^"]+)"', line)
            n = re.search(r'gene_name "([^"]+)"', line)
            if m and n:
                ens2sym[m.group(1).split(".")[0]] = n.group(1)
    print(f"GENCODE vM1: {len(ens2sym)} Ensembl->symbol")
    return ens2sym


def part_c_transfer(core_df: pd.DataFrame, organ_stats: dict):
    m665 = pd.read_csv(rf"{RES}\gse167665_bulk_dualaxis.csv")
    adult = m665[m665["age_months"] >= ADULT_MIN_MONTHS].copy()
    print(f"GSE167665 成人段: {len(adult)}/{len(m665)} 样本, "
          f"各组织 n={adult.groupby('tissue').size().to_dict()}")
    ens2sym = load_ens2sym()

    core_up = list(core_df[(core_df["status"] == "core")
                           & (core_df["direction"] == "up")]["gene"])
    core_dn = list(core_df[(core_df["status"] == "core")
                           & (core_df["direction"] == "dn")]["gene"])
    shell_sets = {}
    sub = core_df[core_df["status"] == "shell"]
    for direction in ("up", "dn"):
        for organ, grp in sub[sub["direction"] == direction].groupby(
                sub["organs_top"].str.split(";").str[0]):
            shell_sets.setdefault(organ, {})[direction] = list(grp["gene"])
    print(f"core: up {len(core_up)} / dn {len(core_dn)}; "
          f"shell organs: { {o: {d: len(g) for d, g in v.items()} for o, v in shell_sets.items()} }")

    tf = tarfile.open(rf"{G665}\GSE167665_RAW.tar", "r")
    rows_core = []
    shell_rows = {t: [] for t in adult["tissue"].unique()}
    for name in tf.getnames():
        gm = re.search(r"(GSM\d+)", name)
        if not gm or gm.group(1) not in set(adult["gsm"]):
            continue
        r = adult[adult["gsm"] == gm.group(1)].iloc[0]
        df = pd.read_csv(tf.extractfile(name), sep=None, engine="python",
                         compression="gzip")
        gcol = df.columns[0]
        expr = df.set_index(gcol).iloc[:, 0]
        expr.index = [ens2sym.get(i.split(".")[0]) for i in expr.index]
        expr = expr[expr.index.notna()].groupby(level=0).mean()
        Z = (expr - expr.mean()) / (expr.std() + 1e-12)
        gset = set(expr.index)

        def score(up, dn):
            su = [Z[g] for g in up if g in gset]
            sd = [Z[g] for g in dn if g in gset]
            return (np.mean(su) if su else np.nan) - (np.mean(sd) if sd else np.nan)

        rows_core.append({
            "gsm": gm.group(1), "tissue": r["tissue"],
            "age_months": r["age_months"],
            "A_core": score(core_up, core_dn),
            "n_core_up_hit": sum(g in gset for g in core_up),
            "n_core_dn_hit": sum(g in gset for g in core_dn),
        })
        for organ, sets in shell_sets.items():
            s_up = sets.get("up", [])
            s_dn = sets.get("dn", [])
            shell_rows[r["tissue"]].append({
                "gsm": gm.group(1),
                "organ": organ,
                "A_shell": score(s_up, s_dn),
                "n_up_hit": sum(g in gset for g in s_up),
                "n_dn_hit": sum(g in gset for g in s_dn),
            })
    cd = pd.DataFrame(rows_core)
    core_summary = []
    for t, grp in cd.groupby("tissue"):
        g = grp.sort_values("age_months")
        rho, p = spearmanr(g["age_months"], g["A_core"])
        core_summary.append({"tissue": t, "n": len(g),
                             "rho_core": round(float(rho), 3), "p": float(p)})
        print(f"core@{t}: n={len(g)} rho={rho:.2f} p={p:.2e}")
    cd.to_csv(rf"{RES}\panorgan_core_transfer_gse167665.csv", index=False)

    # P3：外壳组织锁定——每器官 shell 签名在 GSE167665 各组织的 rho
    sh = pd.DataFrame(
        [{"tissue": t, **r} for t, lst in shell_rows.items() for r in lst])
    ages = cd.set_index("gsm")["age_months"]
    sh["age_months"] = sh["gsm"].map(ages)
    summary = []
    for organ, grp in sh.groupby("organ"):
        for t, g2 in grp.groupby("tissue"):
            g2 = g2.sort_values("age_months")
            rho, p = spearmanr(g2["age_months"], g2["A_shell"])
            summary.append({"shell_organ": organ, "tissue": t, "n": len(g2),
                            "rho_shell_vs_age": round(float(rho), 3),
                            "p": float(p),
                            "abs_rho": round(abs(float(rho)), 3)})
    sd = pd.DataFrame(summary)
    sd.to_csv(rf"{RES}\panorgan_shell_transfer_gse167665.csv", index=False)
    sh.to_csv(rf"{RES}\panorgan_shell_scores_gse167665.csv", index=False)
    print(pd.DataFrame(core_summary).to_string())
    print(sd.pivot(index="shell_organ", columns="tissue",
                   values="abs_rho").to_string())
    return cd, sd


def main():
    logcpm, meta = load_maca()
    organ_stats = part_a_organ_signatures(logcpm, meta)
    del logcpm
    core_df = classify_core_shell(organ_stats)
    n_core = (core_df["status"] == "core").sum()
    n_shell = (core_df["status"] == "shell").sum()
    print(f"core {n_core} 行, shell {n_shell} 行")
    part_b_pathways(core_df, organ_stats)
    part_c_transfer(core_df, organ_stats)


if __name__ == "__main__":
    main()
