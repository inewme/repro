"""模块5-③：clock 基准 + bulk 全寿命双轴复检。

Part A（TMS 肾 droplet，本地）：弹性网年龄回归基准（ElasticNet 坐标下降，
GroupShuffleSplit 按 mouse.id 分折避免伪重复）对比框架 A 轴得分：
  - 年龄读出：elastic net CV R² / Spearman vs A 轴得分 Spearman
  - 身份泄漏：eta²（cell_ontology_class one-hot 对预测年龄的解释度），
    elastic net 预测 vs A 轴得分（框架构造性排除身份信息）
Part B（GSE167665 bulk 全寿命 2d-904d 4 组织，数据就绪后自动跑）：
  模块得分（M 成熟/幼稚基因集 + A 签名）随年龄 Spearman——
  "发育与衰老轨迹对立"跨组织复检。
输出: results/clock_benchmark_tms_kidney.csv,
      results/gse167665_bulk_dualaxis.csv,
      figures/fig_clock_benchmark_tms.png
"""
from __future__ import annotations

import gzip
import re
import tarfile
import urllib.request

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr
from sklearn.linear_model import ElasticNet
from sklearn.model_selection import GroupShuffleSplit

DIR = r"D:\code\bioinformatics\repro"
TMS_KIDNEY = rf"{DIR}\data\raw\TMS\Kidney.h5ad"
A_SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
M_CORR = rf"{DIR}\results\m_axis_gene_corr.csv"
G665 = rf"{DIR}\data\raw\GSE167665"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
N_TOP = 500
DET_MIN = 0.05


def eta2(pred: np.ndarray, groups: pd.Series) -> float:
    """R² of one-hot(group) regression on pred（组均值模型）。"""
    df = pd.DataFrame({"p": pred, "g": groups.values})
    gm = df.groupby("g")["p"].transform("mean")
    ss_between = float(((gm - df["p"].mean()) ** 2).sum())
    ss_total = float(((df["p"] - df["p"].mean()) ** 2).sum())
    return ss_between / ss_total if ss_total > 0 else np.nan


# ---------------- Part A：TMS 弹性网基准 ----------------

def part_a():
    a = ad.read_h5ad(TMS_KIDNEY)
    print(f"TMS kidney: {a.shape}")
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    det = (a.X > 0).mean(axis=0)
    det = np.asarray(det).ravel()
    keep = det >= DET_MIN
    print(f"检出率>=5% 基因: {keep.sum()}")

    # A 轴得分（v3 肾签名 top500 up/down，仅限检出过滤后的基因）
    sig = pd.read_csv(A_SIG, index_col=0).iloc[:, 0]
    kept = set(a.var_names[keep])
    up = [g for g in sig.sort_values(ascending=False).head(N_TOP).index
          if g in kept]
    dn = [g for g in sig.sort_values().head(N_TOP).index if g in kept]
    sc.tl.score_genes(a, up, score_name="A_score")
    print(f"A 签名命中 up {len(up)} dn {len(dn)}")

    ages = a.obs["age"].str.rstrip("m").astype(float).to_numpy()
    mice = a.obs["mouse.id"].to_numpy()
    cts = a.obs["cell_ontology_class"].astype(str).to_numpy()
    A_score = a.obs["A_score"].to_numpy(dtype=float)

    # 弹性网年龄回归（log 值域直接入模，不做 with_mean=False 缩放：
    # 训练折内近零方差基因的 scale 会爆炸导致 SGD 发散；坐标下降稳定）
    X = a.X[:, keep].tocsr()
    gss = GroupShuffleSplit(n_splits=4, test_size=0.25, random_state=0)
    oof = np.full(a.n_obs, np.nan)
    for tr, te in gss.split(X, ages, groups=mice):
        m = ElasticNet(alpha=0.1, l1_ratio=0.3, max_iter=5000,
                       random_state=0)
        m.fit(X[tr], ages[tr])
        oof[te] = m.predict(X[te])
    print(f"OOF 预测范围: {np.nanmin(oof):.2f} ~ {np.nanmax(oof):.2f}")
    ok = ~np.isnan(oof)
    r2_en = 1 - np.sum((ages[ok] - oof[ok]) ** 2) / np.sum(
        (ages[ok] - ages[ok].mean()) ** 2)
    rho_en = spearmanr(ages[ok], oof[ok]).statistic
    rho_A = spearmanr(ages, A_score).statistic
    leak_en = eta2(oof[ok], pd.Series(cts[ok]))
    leak_A = eta2(A_score, pd.Series(cts))

    rows = [
        {"model": "elastic_net_all_genes", "metric": "age_R2_oof",
         "value": round(float(r2_en), 3), "n_cells": int(ok.sum())},
        {"model": "elastic_net_all_genes", "metric": "age_spearman_oof",
         "value": round(float(rho_en), 3), "n_cells": int(ok.sum())},
        {"model": "elastic_net_all_genes", "metric": "identity_leakage_eta2",
         "value": round(float(leak_en), 3), "n_cells": int(ok.sum())},
        {"model": "A_axis_signature_score", "metric": "age_spearman",
         "value": round(float(rho_A), 3), "n_cells": a.n_obs},
        {"model": "A_axis_signature_score", "metric": "identity_leakage_eta2",
         "value": round(float(leak_A), 3), "n_cells": a.n_obs},
    ]
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\clock_benchmark_tms_kidney.csv", index=False)
    print(df.to_string(index=False))

    # 图：预测年龄 vs 真实年龄 + 泄漏对比
    plt.rcParams.update({"figure.dpi": 150})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    idx = np.flatnonzero(ok)
    jitter = np.random.default_rng(0).uniform(-0.15, 0.15, len(idx))
    for age in np.unique(ages[idx]):
        m = ages[idx] == age
        ax.scatter(age + jitter[m], oof[idx][m], s=5, alpha=0.4,
                   c="#4c78a8")
    ax.plot([1, 30], [1, 30], "k--", lw=0.8)
    ax.set_xlabel("true age (months)")
    ax.set_ylabel("elastic net predicted age (OOF)")
    ax.set_title(f"TMS kidney clock: R2={r2_en:.2f}, rho={rho_en:.2f}")
    ax = axes[1]
    ax.bar(["elastic net\n(all genes)", "A-axis score\n(identity-filtered)"],
           [leak_en, leak_A], color=["#c44e52", "#2ca02c"], alpha=0.8)
    ax.set_ylabel("identity leakage (eta2, cell type)")
    ax.set_title("Identity leakage comparison")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_clock_benchmark_tms.png")
    plt.close(fig)
    print(f"已存 {RES}\\clock_benchmark_tms_kidney.csv "
          f"+ {FIG}\\fig_clock_benchmark_tms.png")
    return df


# ---------------- Part B：GSE167665 bulk 全寿命 ----------------

def fetch_665_meta() -> pd.DataFrame:
    url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/"
           "GSE167665/matrix/GSE167665_series_matrix.txt.gz")
    raw = urllib.request.urlopen(url, timeout=180).read()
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


def load_ens2sym() -> dict:
    """GENCODE vM1 gtf（本地）→ Ensembl gene_id → gene_name。"""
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


def part_b():
    tar_path = rf"{G665}\GSE167665_RAW.tar"
    try:
        tf = tarfile.open(tar_path, "r")
        names = tf.getnames()
    except Exception as e:
        print(f"GSE167665 tar 不可读（{e}），跳过 Part B")
        return
    print(f"tar 内文件 {len(names)}: {names[:5]} ...")
    meta = fetch_665_meta()
    print(meta.head(5).to_string())
    ens2sym = load_ens2sym()

    sig = pd.read_csv(A_SIG, index_col=0).iloc[:, 0]
    up = list(sig.sort_values(ascending=False).head(N_TOP).index)
    dn = list(sig.sort_values().head(N_TOP).index)
    mc = pd.read_csv(M_CORR, index_col=0).iloc[:, 0]
    m_imm = list(mc.sort_values(ascending=False).head(N_TOP).index)
    m_mat = list(mc.sort_values().head(N_TOP).index)

    rows = []
    for name in names:
        gsm = re.search(r"(GSM\d+)", name)
        if not gsm or gsm.group(1) not in meta.index:
            continue
        r = meta.loc[gsm.group(1)]
        blob = " ".join(str(v) for v in r.values).lower()
        tissue = next((t for t in ["cortex", "lung", "liver", "muscle"]
                       if t in blob), None)
        if tissue is None:
            continue
        # 年龄优先从 title 取带单位值（"Cortex - 2d"/"- 3m"），
        # 回退 age: 数字字段（该 series 无单位时默认 day，2d-904d 全寿命）
        tm = re.search(r"-\s*(\d+)\s*(day|d|month|m|year|y)\b", blob)
        am = re.search(r"age[:\s]*([0-9]+)", blob)
        if tm:
            v = float(tm.group(1))
            unit = tm.group(2)
        elif am:
            v = float(am.group(1))
            unit = "d"
        else:
            continue
        months = v / 30.4 if unit.startswith(("day", "d")) else \
            v * 12 if unit.startswith(("year", "y")) else v
        df = pd.read_csv(tf.extractfile(name), sep=None, engine="python",
                         compression="gzip")
        gcol = df.columns[0]
        expr = df.set_index(gcol).iloc[:, 0]
        # Ensembl ID → 基因符号（同符号多转录本基因取均值）
        expr.index = [ens2sym.get(i.split(".")[0]) for i in expr.index]
        expr = expr[expr.index.notna()]
        expr = expr.groupby(level=0).mean()
        Z = (expr - expr.mean()) / (expr.std() + 1e-12)
        gset = set(expr.index)
        rows.append({
            "gsm": gsm.group(1), "title": r["title"], "tissue": tissue,
            "age_months": round(months, 2),
            "A_up": float(np.mean([Z[g] for g in up if g in gset])),
            "A_dn": float(np.mean([Z[g] for g in dn if g in gset])),
            "M_imm": float(np.mean([Z[g] for g in m_imm if g in gset])),
            "M_mat": float(np.mean([Z[g] for g in m_mat if g in gset])),
        })
    if not rows:
        print("GSE167665 样本映射为空，需人工核查")
        return
    df = pd.DataFrame(rows)
    df["A_score"] = df["A_up"] - df["A_dn"]
    df["M_mat_score"] = -df["M_imm"]
    for tissue, grp in df.groupby("tissue"):
        g = grp.sort_values("age_months")
        rho_a = spearmanr(g["age_months"], g["A_score"]).statistic
        rho_m = spearmanr(g["age_months"], g["M_mat_score"]).statistic
        rho_mi = spearmanr(g["age_months"], g["M_imm"]).statistic
        print(f"{tissue}: n={len(g)} A rho={rho_a:.2f} "
              f"M_mat rho={rho_m:.2f} M_imm rho={rho_mi:.2f}")
    df.to_csv(rf"{RES}\gse167665_bulk_dualaxis.csv", index=False)
    print(f"已存 {RES}\\gse167665_bulk_dualaxis.csv")


def main():
    part_a()
    try:
        part_b()
    except Exception as e:
        print(f"Part B 失败（数据未就绪或映射问题）: {e}")


if __name__ == "__main__":
    main()
