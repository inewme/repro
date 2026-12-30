"""性别分层检验（预注册 addendum：results/preregistered_addendum_sex.md）。

三部分（口径全部沿用已冻结定义，仅按性别拆分）：
  A. 单细胞端（主）：TMS 肾 dualaxis sig_score × sex（重接 TMS_kidney sex 列）
     逐性别细胞级 Spearman + Fisher z 差异检验 + 每（sex×age）鼠中位数描述。
  B. TMS MACA bulk（17 器官，Sex 列现成）：脑签名@Brain、肾 A 签名@Kidney
     分性别 log2 CPM 集合均值打分 → Spearman。
  C. GSE167665 全寿命 bulk：仅当 metadata 有逐样本 sex 才做，否则如实跳过。

输出: results/sex_stratification.csv
"""
from __future__ import annotations

import gzip
import re
import sys
import urllib.request

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import norm, spearmanr

sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
from marepro import AGING_GENESETS, SM_GENESETS  # noqa: F401  (保持口径一致)

DIR = r"D:\code\bioinformatics\repro"
DUAL = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
TMSK = rf"{DIR}\data\processed\TMS_kidney.h5ad"
MACA_COUNTS = rf"{DIR}\data\raw\TMS\MACA_bulk_counts.csv"
MACA_META = rf"{DIR}\data\raw\TMS\MACA_Bulk_metadata.csv"
BRAIN_SIG = rf"{DIR}\results\brain_aging_signature.csv"
A_SIG = rf"{DIR}\results\a_axis_signature_v3.csv"
OUT = rf"{DIR}\results\sex_stratification.csv"
G665_TAR = rf"{DIR}\data\raw\GSE167665\GSE167665_RAW.tar"


def fisher_z(r1: float, n1: int, r2: float, n2: int):
    """两独立 Spearman ρ 的 Fisher z 差异检验（双侧 p，z 统计量）。"""
    z1 = np.arctanh(r1)
    z2 = np.arctanh(r2)
    se = np.sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
    z = (z1 - z2) / se
    return float(z), float(2 * norm.sf(abs(z)))


def part_a_singlecell() -> list[dict]:
    print("=== Part A: 单细胞（TMS 肾 dualaxis × sex）===")
    a = ad.read_h5ad(DUAL)
    # 仅 TMS 子集（09 脚本 sig_score 的训练域）；重接 sex
    mask = a.obs["src"] == "TMS_kidney"
    obs = a.obs[mask].copy()
    sex_map = h5py_read_sex(TMSK)
    obs["sex"] = pd.Index(obs.index).map(sex_map)
    miss = obs["sex"].isna().sum()
    print(f"TMS 子集 {len(obs)} 细胞；sex 缺失 {miss}")
    obs = obs[obs["sex"].notna() & obs["sex"].isin(["female", "male"])]

    rows = []
    rho_by_sex = {}
    for sex, grp in obs.groupby("sex"):
        rho, p = spearmanr(grp["sig_score"], grp["age_num"])
        rho_by_sex[sex] = (rho, p, len(grp))
        rows.append({"part": "A_singlecell", "tissue": "kidney",
                     "test": f"sc_{sex}", "rho": round(float(rho), 3),
                     "p": float(p), "n": len(grp), "z_diff": None,
                     "p_diff": None})
        print(f"{sex}: rho={rho:.3f} (p={p:.2e}, n={len(grp)})")

    if len(rho_by_sex) == 2:
        (r1, _, n1) = rho_by_sex["female"]
        (r2, _, n2) = rho_by_sex["male"]
        z, pd_ = fisher_z(r1, n1, r2, n2)
        rows.append({"part": "A_singlecell", "tissue": "kidney",
                     "test": "sc_fisher_z_diff", "rho": None, "p": None,
                     "n": n1 + n2, "z_diff": round(z, 3), "p_diff": float(pd_)})
        print(f"Fisher z = {z:.3f}, p = {pd_:.3f}")

        # Range-matched 敏感性（post-hoc 披露）：首次结果后发现的年龄覆盖
        # 不对称（female 仅 3m/18m/21m，male 含 1m/24m/30m）→ 两性都限制
        # 到共有年龄组重算，检验表面差异是否由年龄跨度差异驱动
        common_ages = None
        ag = {}
        for sex, grp in obs.groupby("sex"):
            ag[sex] = set(grp["age"])
        common_ages = ag["female"] & ag["male"]
        rm = {}
        for sex, grp in obs.groupby("sex"):
            g = grp[grp["age"].isin(common_ages)]
            rho, p = spearmanr(g["sig_score"], g["age_num"])
            rm[sex] = (rho, p, len(g))
            rows.append({"part": "A_singlecell_rangematched", "tissue":
                         f"kidney({'/'.join(sorted(common_ages))})",
                         "test": f"sc_{sex}", "rho": round(float(rho), 3),
                         "p": float(p), "n": len(g),
                         "z_diff": None, "p_diff": None})
            print(f"range-matched {sex}: rho={rho:.3f} (p={p:.2e}, n={len(g)})")
        if len(rm) == 2:
            z, pd_ = fisher_z(rm["female"][0], rm["female"][2],
                              rm["male"][0], rm["male"][2])
            rows.append({"part": "A_singlecell_rangematched", "tissue":
                         f"kidney({'/'.join(sorted(common_ages))})",
                         "test": "sc_fisher_z_diff", "rho": None, "p": None,
                         "n": rm["female"][2] + rm["male"][2],
                         "z_diff": round(z, 3), "p_diff": float(pd_)})
            print(f"range-matched Fisher z = {z:.3f}, p = {pd_:.3f}")

    # 描述性：每（sex×age）鼠中位数
    med = (obs.groupby(["sex", "age"])["sig_score"].agg(["median", "count"])
           .reset_index())
    for _, r in med.iterrows():
        rows.append({"part": "A_singlecell_desc", "tissue": f"{r['sex']}_{r['age']}",
                     "test": "median_sig_by_mousegroup",
                     "rho": round(float(r["median"]), 4), "p": None,
                     "n": int(r["count"]), "z_diff": None, "p_diff": None})
    del a
    return rows


def h5py_read_sex(path: str):
    """流式读取 TMS_kidney h5ad obs 的 barcode→sex 映射（不加载矩阵）。"""
    import h5py
    out = {}
    with h5py.File(path, "r") as f:
        enc = f["obs/sex/categories"][:]
        codes = f["obs/sex/codes"][:]
        # h5ad 索引列名由 obs attrs["_index"] 指定（此处实际列名为 "index"）
        idx_name = f["obs"].attrs.get("_index")
        if isinstance(idx_name, bytes):
            idx_name = idx_name.decode()
        idx = f[f"obs/{idx_name}"][:]
        cats = [c.decode() if isinstance(c, bytes) else c for c in enc]
        for i, code in enumerate(codes):
            if code >= 0:
                out[idx[i].decode() if isinstance(idx[i], bytes) else idx[i]] = \
                    cats[code]
    return out


def _maca_col2meta():
    meta = pd.read_csv(MACA_META)
    key = {}
    for _, r in meta.iterrows():
        well = str(r["Well_384"]).strip()
        plate = str(int(float(r["Plate_number_384"]))) \
            if pd.notna(r["Plate_number_384"]) else "?"
        key[(plate, well)] = r
    return key


def _maca_map_columns(df: pd.DataFrame, meta_key) -> dict:
    import re as _re
    out = {}
    for c in df.columns:
        m = _re.match(r"([A-P])(\d+)_384Bulk_Plate(\d+)", c)
        if not m:
            continue
        k = (m.group(3), f"{m.group(1)}{int(m.group(2))}")
        if k in meta_key:
            out[c] = meta_key[k]
    return out


def part_b_maca_bulk() -> list[dict]:
    print("\n=== Part B: TMS MACA bulk × Sex ===")
    df = pd.read_csv(MACA_COUNTS, sep=None, engine="python", index_col=0)
    col2meta = _maca_map_columns(df, _maca_col2meta())
    samples = sorted(col2meta)
    expr = df[samples].T
    lib = expr.sum(axis=1)
    expr = np.log2(expr.div(lib, axis=0) * 1e6 + 1)
    obs = pd.DataFrame([col2meta[c] for c in samples], index=expr.index)
    # MACA 元数据 Sex 编码为 m/f → 标准化为 female/male
    obs["Sex"] = obs["Sex"].astype(str).str.lower().map(
        {"m": "male", "f": "female", "male": "male", "female": "female"})
    obs["Age"] = obs["Age"].astype(float)
    print(f"bulk 样本 {len(expr)}；Sex 分布:\n{obs['Sex'].value_counts()}")

    brain_sig = pd.read_csv(BRAIN_SIG, index_col=0)
    a_sig = pd.read_csv(A_SIG, index_col=0).iloc[:, 0]
    # brain_aging_signature.csv 探查列结构后按值列取 top200 up/dn
    print("brain_sig columns:", brain_sig.columns.tolist())
    vcol = [c for c in brain_sig.columns if c not in ("direction", "gene")][0]
    up_b = list(brain_sig.sort_values(vcol, ascending=False).head(200).index)
    dn_b = list(brain_sig.sort_values(vcol).head(200).index)
    up_a = list(a_sig.sort_values(ascending=False).head(250).index)
    dn_a = list(a_sig.sort_values().head(250).index)
    sig_scores = {"brain_sig@Brain": (up_b, dn_b),
                  "kidney_A@Kidney": (up_a, dn_a)}

    def score_mat(expr: pd.DataFrame, up: list[str], dn: list[str]) -> pd.Series:
        u = [g for g in up if g in expr.columns]
        d = [g for g in dn if g in expr.columns]
        return expr[u].mean(axis=1) - expr[d].mean(axis=1)

    rows = []
    rho_by_sex = {}
    for label, (up, dn) in sig_scores.items():
        organ = label.split("@")[1]
        sub_obs = obs[obs["Organ"] == organ]
        sub_expr = expr.loc[sub_obs.index]
        s = score_mat(sub_expr, up, dn)
        for sex, grp in sub_obs.groupby("Sex"):
            if grp.shape[0] < 4:
                continue
            rho, p = spearmanr(s.loc[grp.index], grp["Age"])
            rho_by_sex[label] = rho_by_sex.get(label, {})
            rho_by_sex[label][sex] = (rho, p, len(grp))
            rows.append({"part": "B_maca_bulk", "tissue": label,
                         "test": f"bulk_{sex}", "rho": round(float(rho), 3),
                         "p": float(p), "n": len(grp),
                         "z_diff": None, "p_diff": None})
            print(f"{label} {sex}: rho={rho:.3f} (p={p:.2e}, n={len(grp)})")
        if len(rho_by_sex.get(label, {})) == 2:
            (r1, _, n1) = rho_by_sex[label]["female"]
            (r2, _, n2) = rho_by_sex[label]["male"]
            z, pd_ = fisher_z(r1, n1, r2, n2)
            rows.append({"part": "B_maca_bulk", "tissue": label,
                         "test": "bulk_fisher_z_diff", "rho": None,
                         "p": None, "n": n1 + n2,
                         "z_diff": round(z, 3), "p_diff": float(pd_)})
            print(f"{label} Fisher z={z:.3f}, p={pd_:.3f}")
    return rows


def part_c_gse167665() -> list[dict]:
    print("\n=== Part C: GSE167665 全寿命 bulk（若有 sex）===")
    try:
        url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/"
               "GSE167665/matrix/GSE167665_series_matrix.txt.gz")
        raw = urllib.request.urlopen(url, timeout=120).read()
        text = gzip.decompress(raw).decode("utf-8", errors="replace")
    except Exception as e:
        print(f"metadata 拉取失败（{e}），跳过")
        return []
    def vec(name):
        m = re.search(rf"^{name}\t(.+)$", text, flags=re.M)
        return re.findall(r'"([^"]+)"', m.group(1)) if m else []
    gsm = vec("!Sample_geo_accession")
    chars = [re.findall(r'"([^"]+)"', l) for l in text.splitlines()
             if l.startswith("!Sample_characteristics_ch1")]
    meta = pd.DataFrame(index=gsm)
    for i, pool in enumerate(chars):
        meta[f"char{i}"] = pool
    sex_pool = None
    for i, pool in enumerate(chars):
        joined = " ".join(pool).lower()
        if "sex" in joined or "gender" in joined:
            sex_pool = i
            break
    if sex_pool is None:
        print("GSE167665 metadata 无逐样本 sex 字段 → 按预注册如实跳过")
        return [{"part": "C_gse167665", "tissue": "-", "test": "skipped_no_sex_meta",
                 "rho": None, "p": None, "n": len(gsm),
                 "z_diff": None, "p_diff": None}]
    def extract_sex(v: str) -> str | None:
        v = v.lower()
        if re.search(r"\bfemale\b", v):
            return "female"
        if re.search(r"\bmale\b", v):
            return "male"
        return None
    meta["sex"] = meta[f"char{sex_pool}"].map(extract_sex)
    print(f"sex 字段命中（char{sex_pool}），分布:\n{meta['sex'].value_counts(dropna=False)}")
    # sex 存在但可能非逐样本（如 pooled 描述）——若全部同一值则无法分层，如实跳过
    uniq = meta["sex"].dropna().unique()
    if len(uniq) < 2:
        print("sex 仅单一取值（pooled）→ 无法分层，跳过")
        return [{"part": "C_gse167665", "tissue": "-", "test": "skipped_single_sex_value",
                 "rho": None, "p": None, "n": len(gsm),
                 "z_diff": None, "p_diff": None}]
    # 有逐样本 sex：复用 23 脚本 Part B 逻辑做分性别 ρ（A 签名 top500 加权口径）
    import tarfile
    from scipy.stats import spearmanr as _spr
    a_sig = pd.read_csv(A_SIG, index_col=0).iloc[:, 0]
    up_a = list(a_sig.sort_values(ascending=False).head(250).index)
    dn_a = list(a_sig.sort_values().head(250).index)
    ens2sym = {}
    try:
        gz = rf"{DIR}\data\external\gencode_vM1.gtf.gz"
        with gzip.open(gz, "rt") as f:
            for line in f:
                if "\tgene\t" not in line:
                    continue
                m = re.search(r'gene_id "([^"]+)"', line)
                n = re.search(r'gene_name "([^"]+)"', line)
                if m and n:
                    ens2sym[m.group(1).split(".")[0]] = n.group(1)
    except Exception as e:
        print(f"GENCODE 不可读（{e}），跳过 Part C")
        return []
    tf = tarfile.open(G665_TAR, "r")
    rows = []
    recs = []
    for name in tf.getnames():
        gm = re.search(r"(GSM\d+)", name)
        if not gm or gm.group(1) not in meta.index:
            continue
        r = meta.loc[gm.group(1)]
        if not isinstance(r["sex"], str):
            continue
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
        expr = df.set_index(df.columns[0]).iloc[:, 0]
        expr.index = [ens2sym.get(i.split(".")[0]) for i in expr.index]
        expr = expr[expr.index.notna()]
        expr = expr.groupby(level=0).mean()
        Z = (expr - expr.mean()) / (expr.std() + 1e-12)
        gset = set(expr.index)
        recs.append({"tissue": tissue, "sex": r["sex"],
                     "age": months,
                     "s": float(np.mean([Z[g] for g in up_a if g in gset])
                                - np.mean([Z[g] for g in dn_a if g in gset]))})
    tf.close()
    recs = pd.DataFrame(recs)
    rho_by = {}
    for (tissue, sex), grp in recs.groupby(["tissue", "sex"]):
        if len(grp) < 4:
            continue
        rho, p = _spr(grp["s"], grp["age"])
        rho_by.setdefault(tissue, {})[sex] = (rho, p, len(grp))
        rows.append({"part": "C_gse167665", "tissue": tissue,
                     "test": f"bulk_{sex}", "rho": round(float(rho), 3),
                     "p": float(p), "n": len(grp), "z_diff": None,
                     "p_diff": None})
        print(f"{tissue} {sex}: rho={rho:.3f} (n={len(grp)})")
    for tissue, d in rho_by.items():
        if len(d) == 2:
            (r1, _, n1) = d["female"]
            (r2, _, n2) = d["male"]
            z, pd_ = fisher_z(r1, n1, r2, n2)
            rows.append({"part": "C_gse167665", "tissue": tissue,
                         "test": "bulk_fisher_z_diff", "rho": None, "p": None,
                         "n": n1 + n2, "z_diff": round(z, 3),
                         "p_diff": float(pd_)})
            print(f"{tissue} Fisher z={z:.3f}, p={pd_:.3f}")
    return rows


def main():
    rows = []
    rows += part_a_singlecell()
    rows += part_b_maca_bulk()
    rows += part_c_gse167665()
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(f"\n已存 {OUT}")
    print(df[df["test"].str.contains("fisher|_female|_male", regex=True)]
          .to_string(index=False))


if __name__ == "__main__":
    main()
