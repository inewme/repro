"""task34-②：GSE167665 bulk 全寿命衰老信号「组成 vs 固有」分解（58）。

预注册：results/preregistered_bulk_deconvolution.md（2026-12-04 冻结）。

bulk = GSE167665_RAW.tar 4 组织（cortex/lung/liver/muscle，2d-904d），
参考 = TMS droplet 逐组织谱（58b 产物 bulk_ref_profiles_<tissue>.npz）。

口径：bulk 每样本列归一 sum=1e6；NNLS（p>=0，归一和 1）估计组成；
主要终点限成人段（age>=2m）；年龄置换 null 999 次；参考谱敏感性
（young vs all）。
输出：bulk_deconv_composition.csv / bulk_deconv_summary.csv /
bulk_deconv_gene_level.csv / bulk_deconv_ref_sensitivity.csv
"""
from __future__ import annotations

import gzip
import re
import tarfile

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import spearmanr

DIR = r"D:\code\bioinformatics\repro"
G665 = rf"{DIR}\data\raw\GSE167665"
RES = rf"{DIR}\results"
MIN_AGE = 2.0  # 成人段（月）
N_PERM = 999
rng = np.random.default_rng(0)
T2T = {"cortex": "Brain", "lung": "Lung", "liver": "Liver",
       "muscle": "Limb_Muscle"}


def fetch_665_meta() -> pd.DataFrame:
    url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/"
           "GSE167665/matrix/GSE167665_series_matrix.txt.gz")
    raw = urllib_open(url)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")

    def vec(name):
        m = re.search(rf"^{name}\t(.+)$", text, flags=re.M)
        return re.findall(r'"([^"]+)"', m.group(1)) if m else []

    titles = vec("!Sample_title")
    gsm = vec("!Sample_geo_accession")
    chars = [l for l in text.splitlines()
             if l.startswith("!Sample_characteristics_ch1")]
    pools = [re.findall(r'"([^"]+)"', l) for l in chars]
    df = pd.DataFrame({"title": titles}, index=gsm)
    for i, pool in enumerate(pools):
        df[f"char{i}"] = pool
    return df


def urllib_open(url: str) -> bytes:
    import urllib.request
    return urllib.request.urlopen(url, timeout=300).read()


def load_ens2sym() -> dict:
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


def load_bulk() -> dict[str, dict]:
    """返回 {tissue: {expr: gene x sample CPM df, ages: gsm->months}}。"""
    tf = tarfile.open(rf"{G665}\GSE167665_RAW.tar", "r")
    meta = fetch_665_meta()
    ens2sym = load_ens2sym()
    mats: dict[str, dict[str, pd.Series]] = {}
    ages: dict[str, dict[str, float]] = {}
    for name in tf.getnames():
        gsm = re.search(r"(GSM\d+)", name)
        if not gsm or gsm.group(1) not in meta.index:
            continue
        r = meta.loc[gsm.group(1)]
        blob = " ".join(str(v) for v in r.values).lower()
        tissue = next((t for t in ["cortex", "lung", "liver", "muscle"]
                       if t in blob), None)
        if tissue is None:
            continue
        tm = re.search(r"-\s*(\d+)\s*(day|d|month|m|year|y)\b", blob)
        am = re.search(r"age[:\s]*([0-9]+)", blob)
        if tm:
            v, unit = float(tm.group(1)), tm.group(2)
        elif am:
            v, unit = float(am.group(1)), "d"
        else:
            continue
        months = v / 30.4 if unit.startswith(("day", "d")) else \
            v * 12 if unit.startswith(("year", "y")) else v
        df = pd.read_csv(tf.extractfile(name), sep=None, engine="python",
                         compression="gzip")
        gcol = df.columns[0]
        expr = df.set_index(gcol).iloc[:, 0]
        expr.index = [ens2sym.get(i.split(".")[0]) for i in expr.index]
        expr = expr[expr.index.notna()].groupby(level=0).mean()
        mats.setdefault(tissue, {})[gsm.group(1)] = expr
        ages.setdefault(tissue, {})[gsm.group(1)] = months
    out = {}
    for tissue, d in mats.items():
        df = pd.DataFrame(d)  # gene x sample
        df = df / df.sum(axis=0) * 1e6
        a = pd.Series(ages[tissue])
        print(f"[bulk {tissue}] {df.shape[1]} samples, "
              f"age {a.min():.2f}-{a.max():.2f} m, genes {df.shape[0]}")
        out[tissue] = {"expr": df, "ages": pd.Series(ages[tissue])}
    return out


def deconvolve(bulk: pd.DataFrame, S: np.ndarray, types: list[str],
               genes_ref: list[str]) -> tuple[pd.DataFrame, float]:
    common = [g for g in genes_ref if g in bulk.index]
    b = bulk.loc[common].to_numpy().T  # sample x gene
    Ss = S[[genes_ref.index(g) for g in common], :]
    scale = Ss.mean(axis=1, keepdims=True)  # 逐基因谱均值缩放 (genes,1)
    scale[scale == 0] = 1e-12
    Ss = Ss / scale
    b = b / scale.T
    P = np.zeros((b.shape[0], len(types)))
    resid = 0.0
    for i in range(b.shape[0]):
        p, rn = nnls(Ss, b[i])
        P[i] = p
        resid += rn ** 2 / max(np.sum(b[i] ** 2), 1e-12)
    P = P / np.clip(P.sum(axis=1, keepdims=True), 1e-12, None)
    comp = pd.DataFrame(P, index=bulk.columns, columns=types)
    return comp, resid / b.shape[0]


def perm_p(x: np.ndarray, y: np.ndarray, obs: float) -> float:
    cnt = 0
    for _ in range(N_PERM):
        r = spearmanr(x[rng.permutation(len(x))], y).statistic
        if r == r and abs(r) >= abs(obs):
            cnt += 1
    return (cnt + 1) / (N_PERM + 1)


def row(tissue, tag, typ, endpoint, value, p_perm=np.nan,
        p_start=np.nan, p_end=np.nan, rel_resid=np.nan):
    return {"tissue": tissue, "ref": tag, "type": typ, "endpoint": endpoint,
            "value": None if value != value else round(float(value), 4),
            "p_perm": None if p_perm != p_perm else round(float(p_perm), 4),
            "p_start": None if p_start != p_start else round(float(p_start), 4),
            "p_end": None if p_end != p_end else round(float(p_end), 4),
            "rel_resid": round(float(rel_resid), 4)}


def run_tissue(tissue: str, bulk: pd.DataFrame, ages: pd.Series,
               A_obs: pd.Series, npz: dict, tag: str):
    S = npz[f"S_{tag}"]
    tkey = {"young": "types_y", "18m": "types_18", "all": "types_a"}[tag]
    types = list(npz[tkey])
    A_mean = npz[f"A_mean_{tag}"]
    genes_ref = list(npz["genes"])
    if not types:  # 空锚（如 liver 18m 仅 698 细胞无类型≥阈值）
        rows = [row(tissue, tag, "ALL", "E2_anchor_unusable_K0", 0.0)]
        return pd.DataFrame(rows), pd.DataFrame(index=bulk.columns)
    comp, rel_resid = deconvolve(bulk, S, types, genes_ref)
    A_pred = comp @ pd.Series(A_mean, index=types).reindex(comp.columns).fillna(0)

    adult = (ages >= MIN_AGE).to_numpy()
    rows = []
    for k in comp.columns:
        v = comp.loc[adult, k].to_numpy()
        rho = spearmanr(ages[adult], v).statistic
        rows.append(row(tissue, tag, k, "E1_comp_rho_adult", rho,
                        p_perm=perm_p(ages[adult].to_numpy(), v, rho),
                        p_start=float(v[0]), p_end=float(v[-1]),
                        rel_resid=rel_resid))
    a_o = A_obs[adult].to_numpy()
    a_p = A_pred[adult].to_numpy()
    rho_o = spearmanr(ages[adult], a_o).statistic
    rho_p = spearmanr(ages[adult], a_p).statistic
    M = np.vstack([a_p, np.ones_like(a_p)]).T
    coef, *_ = np.linalg.lstsq(M, a_o, rcond=None)
    ss_tot = np.sum((a_o - a_o.mean()) ** 2)
    r2 = 1 - np.sum((a_o - M @ coef) ** 2) / ss_tot if ss_tot > 0 else np.nan
    resid_r = a_o - M @ coef
    rho_res = spearmanr(ages[adult], resid_r).statistic
    rows.append(row(tissue, tag, "ALL", "E2_rho_A_obs_adult", rho_o,
                    rel_resid=rel_resid))
    rows.append(row(tissue, tag, "ALL", "E2_rho_A_pred_adult", rho_p,
                    p_perm=perm_p(ages[adult].to_numpy(), a_p, rho_p),
                    rel_resid=rel_resid))
    rows.append(row(tissue, tag, "ALL", "E2_R2_Aobs_Apred_adult", r2,
                    rel_resid=rel_resid))
    rho_ap = spearmanr(a_o, a_p).statistic
    rows.append(row(tissue, tag, "ALL", "E2b_rho_Aobs_Apred_adult", rho_ap,
                    rel_resid=rel_resid))
    rows.append(row(tissue, tag, "ALL", "E4_rho_A_resid_adult", rho_res,
                    rel_resid=rel_resid))
    return pd.DataFrame(rows), comp


def main():
    bulk_all = load_bulk()
    results, comps = [], []
    e3_parts = []
    for tissue, pack in bulk_all.items():
        import os
        npz_path = rf"{RES}\bulk_ref_profiles_{T2T[tissue]}.npz"
        if not os.path.exists(npz_path):
            print(f"[{tissue}] 参考谱缺失（数据未就绪），跳过")
            continue
        bulk = pack["expr"]
        ages = pack["ages"].reindex(bulk.columns)
        npz = np.load(npz_path, allow_pickle=True)

        # 23 脚本 A_score（z 分均值口径，直接复用其结果表）
        adf = pd.read_csv(rf"{RES}\gse167665_bulk_dualaxis.csv")
        A_obs = adf.loc[adf["tissue"] == tissue].set_index("gsm")[
            "A_score"].reindex(bulk.columns)
        assert A_obs.notna().all(), f"{tissue} A_score 缺失"

        for tag in ["young", "18m", "all"]:
            res, comp = run_tissue(tissue, bulk, ages, A_obs, npz, tag)
            results.append(res)
            comps.append(comp.assign(tissue=tissue, ref=tag).reset_index()
                         .rename(columns={"index": "gsm"}))
            print(res.to_string(index=False))

        # E3 基因级（young 参考）
        genes_ref = list(npz["genes"])
        S = npz["S_young"]
        types = list(npz["types_y"])
        comp_y = next(c for c in reversed(comps)
                      if (c["tissue"] == tissue).all()
                      and (c["ref"] == "young").all())
        P = comp_y[types].to_numpy()
        common = [g for g in genes_ref if g in bulk.index]
        Ss = S[[genes_ref.index(g) for g in common], :]
        g_pred = pd.DataFrame(P @ Ss.T, index=bulk.columns,
                              columns=common).T.reindex(bulk.index)
        g_obs = np.log1p(bulk)
        g_prd = np.log1p(g_pred)
        ad_mask = (ages >= MIN_AGE).to_numpy()
        g_age = ages.to_numpy()
        rows = []
        for g in bulk.index:
            r = spearmanr(g_age[ad_mask], g_obs.loc[g].to_numpy()[ad_mask])
            if r.pvalue == r.pvalue:
                rows.append({"tissue": tissue, "gene": g,
                             "rho_obs": float(r.statistic),
                             "p_obs": float(r.pvalue)})
        gl = pd.DataFrame(rows)
        n = len(gl)
        gl = gl.sort_values("p_obs")
        # BH：q_i = min_{j>=i} p_j*n/j（升序 p 上反向 cummin）
        adj = gl["p_obs"].to_numpy() * n / np.arange(1, n + 1)
        gl["fdr"] = np.minimum.accumulate(adj[::-1])[::-1].clip(max=1)
        sig_g = gl[gl["fdr"] < 0.1]
        gi = {g: i for i, g in enumerate(g_prd.index)}
        r2s, ratios = [], []
        for _, rr in sig_g.iterrows():
            if rr["gene"] not in gi:
                continue
            x_full = g_prd.to_numpy()[gi[rr["gene"]]].astype(float)
            y_full = g_obs.loc[rr["gene"]].to_numpy().astype(float)
            ok = np.isfinite(x_full) & np.isfinite(y_full)
            if ok.sum() < 5 or np.ptp(x_full[ok]) < 1e-9:
                continue
            x, y = x_full[ok], y_full[ok]
            M = np.vstack([x, np.ones_like(x)]).T
            coef, *_ = np.linalg.lstsq(M, y, rcond=None)
            ss_tot = np.sum((y - y.mean()) ** 2)
            if ss_tot <= 0:
                continue
            r2s.append(1 - np.sum((y - M @ coef) ** 2) / ss_tot)
            rp = spearmanr(g_age[ok], x_full[ok]).statistic
            if rr["rho_obs"] != 0 and rp == rp:
                ratios.append(abs(rp) / abs(rr["rho_obs"]))
        n_in_ref = int(sig_g["gene"].isin(gi).sum())
        # E3b 方向一致性：age 基因上 rho_pred 与 rho_obs 的跨基因相关
        # + 符号一致比例
        r_os, r_ps = [], []
        for _, rr in sig_g.iterrows():
            if rr["gene"] not in gi:
                continue
            x = g_prd.to_numpy()[gi[rr["gene"]]].astype(float)
            if not np.isfinite(x).all() or np.ptp(x) < 1e-9:
                continue
            rp = spearmanr(g_age[ad_mask], x[ad_mask]).statistic
            if rp == rp and rr["rho_obs"] == rr["rho_obs"]:
                r_os.append(rr["rho_obs"])
                r_ps.append(rp)
        cross = spearmanr(r_os, r_ps).statistic if len(r_os) > 2 else np.nan
        conc = float(np.mean([np.sign(a) == np.sign(b)
                              for a, b in zip(r_os, r_ps)])) if r_os else np.nan
        part = {"tissue": tissue,
                "n_age_genes_fdr01": int(len(sig_g)),
                "n_age_genes_in_ref": n_in_ref,
                "median_R2_gpred": round(float(np.median(r2s)), 4) if r2s else np.nan,
                "median_ratio_rho": round(float(np.median(ratios)), 4) if ratios else np.nan,
                "E3b_crossgene_rho": round(float(cross), 4) if cross == cross else np.nan,
                "E3b_sign_concord": round(conc, 4) if conc == conc else np.nan}
        e3_parts.append(part)
        print(part)
        sig_g.to_csv(rf"{RES}\bulk_deconv_age_genes_{tissue}.csv", index=False)

    pd.concat(results, ignore_index=True).to_csv(
        rf"{RES}\bulk_deconv_summary.csv", index=False)
    pd.concat(comps, ignore_index=True).to_csv(
        rf"{RES}\bulk_deconv_composition.csv", index=False)
    e3 = pd.DataFrame(e3_parts)
    e3.to_csv(rf"{RES}\bulk_deconv_gene_level.csv", index=False)
    print(e3.to_string(index=False))
    print("完成")


if __name__ == "__main__":
    main()
