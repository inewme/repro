"""补强①扩展：GSE291605 人全脑 snRNA-seq 9 类型衰老验证（模块 5-① 的多类型版）。

背景：27 脚本在 CXG PFC 髓系（in silico sorted myeloid，78555 核/423 供体）上验证了
「组织匹配鼠脑衰老签名 → 人同源 → 供体级年龄相关」（Stouffer z=2.93）。本脚本把
同一签名移植到 GEO 原始全脑 snRNA（GSE291605，31 供体 18-94 岁），检验签名在
非髓系类型（神经元/星形/少突/OPC/内皮/周细胞/室管膜）上是否同样成立——
即鼠脑签名捕捉的是全脑共享衰老漂移还是髓系特异漂移。

数据：GSE291605_RAW.tar（962007040 字节），31 个 GSM（8838349-8838379），
每 GSM 10x trio（features.tsv.gz / barcodes.tsv.gz / matrix.mtx.gz）。
元数据 data/raw/GSE291605/gsm_meta.json：age/sex/region/grp/PMI（title 内 "N hr"）。

流程：
  1. MACA bulk 脑签名（27 脚本同口径：均值 logCPM>1 过滤先行，Organ=Brain
     基因-年龄 Spearman top200 up/dn），鼠基因大写映射人符号。
  2. 解 tar → 逐 GSM 读 trio → QC（200<=n_genes<=6000, mt<=15%）→
     log1p CPM → A 得分 = up 均值 - dn 均值；marker 集均值 → argmax 注释。
  3. 供体级（donor x 类型，>=20 核）：主检验 = region 分层 donor 级 Spearman
     + Stouffer 合并（age 为连续变量 18-94）。
  4. 敏感性：age 组间（Old>60 vs Young<=39，Wilcoxon）；性别/PMI 记录。

诚实口径：
  - RAW 无官方注释，marker argmax 为粗注释； 与 CXG 官方髓系注释的交叉验证
    仅能在 microglia 上定性比对（27 脚本为主检验，本脚本为扩展）。
  - VLPFC 24 供体 / MFG 6 / DLPFC 1 —— region 分层以 VLPFC 为主。
  - 不做多对一同源映射修正（大写符号天然一一对应，方法节注明）。

输出: results/gse291605_wholebrain_cellmeta.csv.gz（细胞级）
      results/gse291605_wholebrain_donor_aging.csv（供体 x 类型）
      results/gse291605_wholebrain_ct_aging.csv（类型级主检验+Stouffer）
      figures/fig_gse291605_wholebrain_aging.png
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import os
import re
import tarfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm, spearmanr

DIR = r"D:\code\bioinformatics\repro"
SCRIPT27 = rf"{DIR}\scripts\27_human_snrna_aging_validation.py"
SCRIPT20 = rf"{DIR}\scripts\20_intervention_validation_gse201710.py"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
RAW_DIR = rf"{DIR}\data\raw\GSE291605"
TAR = rf"{RAW_DIR}\GSE291605_RAW.tar"
EXTRACT_DIR = Path(rf"{RAW_DIR}\extracted")
META_JSON = rf"{RAW_DIR}\gsm_meta.json"

QC_MIN_GENES, QC_MAX_GENES, QC_MAX_MT = 200, 6000, 15.0
MIN_CELLS_DONOR_CT = 20
ADULT_MIN_AGE = 18.0

MT_RE = re.compile(r"^MT-")
MARKERS = {
    "excitatory neuron": ["SLC17A7", "SLC17A6", "CAMK2A", "SATB2"],
    "inhibitory neuron": ["GAD1", "GAD2", "PVALB", "SST", "LHX6"],
    "astrocyte": ["GFAP", "AQP4", "ALDH1L1", "SLC1A3"],
    "oligodendrocyte": ["MBP", "PLP1", "MOBP", "MAG"],
    "OPC": ["PDGFRA", "VCAN", "BCAN"],
    "microglia": ["C1QA", "C1QB", "CX3CR1", "P2RY12", "SPI1"],
    "endothelial": ["CLDN5", "FLT1", "PECAM1"],
    "mural": ["PDGFRB", "RGS5", "ACTA2"],
    "ependymal": ["FOXJ1", "PIFO", "TUBB4A"],
}


def load_signature() -> tuple[dict, dict]:
    """MACA 脑签名直接读 27 脚本已保存的 CSV（避免重读 2GB bulk counts 爆内存）。"""
    df = pd.read_csv(rf"{RES}\maca_brain_aging_signature.csv")
    sig_mouse = {"up": df[df["direction"] == "up"]["gene"].tolist(),
                 "dn": df[df["direction"] == "dn"]["gene"].tolist()}
    print(f"MACA brain signature loaded from CSV: up {len(sig_mouse['up'])}, "
          f"dn {len(sig_mouse['dn'])}")
    return sig_mouse, {"N_HALF": 200}


def load_gsm_meta() -> pd.DataFrame:
    with open(META_JSON, encoding="utf-8") as fh:
        raw = json.load(fh)
    rows = []
    for gsm, d in raw.items():
        # json 里 title 是纯字符串、其余字段是单元素列表（两者都兼容）
        title = d["title"][0] if isinstance(d["title"], list) else d["title"]
        age_fld = d.get("age")
        age_fld = age_fld[0] if isinstance(age_fld, list) else age_fld
        m_age = re.search(r"(\d+)\s*yrs", title)
        m_pmi = re.search(r"(\d+(?:\.\d+)?)\s*hr", title)
        age = (float(age_fld) if age_fld not in (None, "")
               else (float(m_age.group(1)) if m_age else np.nan))
        rows.append({
            "gsm": "GSM" + gsm,  # json 键无前缀，trio 分组用 GSMxxxxx
            "age": age,
            "sex": d["sex"][0].strip().lower(),
            "region": re.sub(r"\s+", " ", d["region"][0]).strip(),
            "grp": d["grp"][0].strip(),
            "pmi_hr": float(m_pmi.group(1)) if m_pmi else np.nan,
        })
    return pd.DataFrame(rows)


def extract_tar() -> list[str]:
    """双层解包：外层 tar → 每 GSM 的 tar.gz → trio。幂等。"""
    if not any(EXTRACT_DIR.rglob("*.mtx.gz")):
        print("extracting outer tar ...")
        with tarfile.open(TAR) as tf:
            tf.extractall(EXTRACT_DIR)
        for gz in sorted(EXTRACT_DIR.glob("GSM*.tar.gz")):
            sub = EXTRACT_DIR / gz.name.replace(".tar.gz", "")
            sub.mkdir(exist_ok=True)
            print(f"  extracting {gz.name}")
            with tarfile.open(gz) as tf2:
                tf2.extractall(sub)
    return [str(p) for p in EXTRACT_DIR.rglob("*.gz")]


def group_gsm_files(files: list[str]) -> dict[str, dict[str, str]]:
    """按 GSM 分组 trio：GSM 前缀在父目录名（内层文件名无 GSM），文件名按关键词识别。"""
    out: dict[str, dict[str, str]] = {}
    for f in files:
        norm = f.replace("\\", "/")
        gsm = None
        for part in norm.split("/"):
            m = re.search(r"GSM\d+", part)
            if m:
                gsm = m.group(0)
        if not gsm:
            continue
        low = norm.lower()
        if "features" in low or "genes.tsv" in low:
            kind = "features"
        elif "barcodes" in low:
            kind = "barcodes"
        elif "matrix" in low:
            kind = "matrix"
        else:
            continue
        out.setdefault(gsm, {})[kind] = f
    return out


def read_tsv_genes(path: str) -> list[str]:
    genes = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[1])  # 10x trio 第 2 列 = gene symbol
    return genes


def _chunk_arrays(path: str, chunk: int = 2_000_000):
    """流式 yield (gene_idx int32, cell_idx int32, val float32) 块（不缓存全文件）。"""
    import io as _io
    buf = []
    with gzip.open(path, "rt") as fh:
        first_data = True
        for line in fh:
            if line.startswith("%"):
                continue
            if first_data:
                first_data = False
                continue  # 尺寸行
            buf.append(line)
            if len(buf) >= chunk:
                df = pd.read_csv(_io.StringIO("".join(buf)), sep=" ", header=None,
                                 usecols=[0, 1, 2], names=["g", "c", "v"])
                buf = []
                yield (df["g"].to_numpy(np.int32) - 1,
                       df["c"].to_numpy(np.int32) - 1,
                       df["v"].to_numpy(np.float32))
        if buf:
            df = pd.read_csv(_io.StringIO("".join(buf)), sep=" ", header=None,
                             usecols=[0, 1, 2], names=["g", "c", "v"])
            yield (df["g"].to_numpy(np.int32) - 1,
                   df["c"].to_numpy(np.int32) - 1,
                   df["v"].to_numpy(np.float32))


def process_sample(gsm: str, files: dict[str, str], sig_human: dict,
                   marker_sets: dict[str, list[str]]):
    """两遍流式解析（不建矩阵、不缓存行）：QC + Σ log1p(CPM) 签名/marker。"""
    genes = read_tsv_genes(files["features"])
    gpos = {g: i for i, g in enumerate(genes)}
    mt_idx = np.array(sorted(i for i, g in enumerate(genes) if MT_RE.match(g)),
                      dtype=np.int32)
    up_idx = np.array(sorted(gpos[g] for g in sig_human["up"] if g in gpos),
                      dtype=np.int32)
    dn_idx = np.array(sorted(gpos[g] for g in sig_human["dn"] if g in gpos),
                      dtype=np.int32)
    mk_idx = {ct: np.array(sorted(gpos[g] for g in mk if g in gpos), dtype=np.int32)
              for ct, mk in marker_sets.items()}

    def grow(arr, need, fill=0.0, dtype=np.float64):
        if len(arr) < need:
            return np.concatenate([arr, np.full(need - len(arr), fill, dtype=dtype)])
        return arr

    # pass1: lib/ngene/mt
    lib = np.zeros(0)
    ngene = np.zeros(0, dtype=np.int64)
    mt_sum = np.zeros(0)
    for gi, ci, vv in _chunk_arrays(files["matrix"]):
        m = int(ci.max()) + 1
        lib = grow(lib, m)
        ngene = grow(ngene, m, 0, np.int64)
        mt_sum = grow(mt_sum, m)
        lib[:m] += np.bincount(ci, weights=vv.astype(np.float64), minlength=m)
        ngene[:m] += np.bincount(ci, minlength=m)
        mt_sum[:m] += np.bincount(ci, weights=np.where(np.isin(gi, mt_idx),
                                                       vv.astype(np.float64), 0.0),
                                  minlength=m)
    mt_pct = np.where(lib > 0, 100.0 * mt_sum / np.maximum(lib, 1), 100.0)
    keep = ((ngene >= QC_MIN_GENES) & (ngene <= QC_MAX_GENES)
            & (mt_pct <= QC_MAX_MT) & (lib > 0))
    kept_cells = np.where(keep)[0]
    if len(kept_cells) < 100:
        print(f"  {gsm}: QC too strict, kept {len(kept_cells)}, skip")
        return None
    nk = len(kept_cells)

    # pass2: 签名/marker Σ log1p(CPM)
    up_sum = np.zeros(nk)
    dn_sum = np.zeros(nk)
    mk_sum = {ct: np.zeros(nk) for ct in mk_idx}
    for gi, ci, vv in _chunk_arrays(files["matrix"]):
        sel = np.isin(gi, up_idx) | np.isin(gi, dn_idx)
        for idxs in mk_idx.values():
            sel |= np.isin(gi, idxs)
        if not sel.any():
            continue
        m2 = keep[ci[sel]]
        if not m2.any():
            continue
        gs = gi[sel][m2]
        cs2 = ci[sel][m2]
        pos = np.searchsorted(kept_cells, cs2)
        cpm = vv[sel][m2].astype(np.float64) * 1e6 / lib[cs2]
        lcpm = np.log1p(cpm)
        up_sum += np.bincount(pos, weights=np.where(np.isin(gs, up_idx), lcpm, 0.0),
                              minlength=nk)
        dn_sum += np.bincount(pos, weights=np.where(np.isin(gs, dn_idx), lcpm, 0.0),
                              minlength=nk)
        for ct, idxs in mk_idx.items():
            mk_sum[ct] += np.bincount(
                pos, weights=np.where(np.isin(gs, idxs), lcpm, 0.0),
                minlength=nk)

    barcodes = [l.strip() for l in gzip.open(files["barcodes"], "rt")]
    meta = pd.DataFrame({
        "gsm": gsm,
        "barcode": np.array(barcodes)[kept_cells],
        "n_genes": ngene[kept_cells], "mt_pct": mt_pct[kept_cells],
        "a_score": (up_sum / len(up_idx) - dn_sum / len(dn_idx)).astype(np.float32),
    })
    for ct in mk_idx:
        meta[f"mk_{ct}"] = (mk_sum[ct] / len(mk_idx[ct])).astype(np.float32)
    return meta


def annotate(df: pd.DataFrame) -> pd.DataFrame:
    mk_cols = [c for c in df.columns if c.startswith("mk_")]
    mks = df[mk_cols].to_numpy()
    argmax = np.argmax(mks, axis=1)
    best = mks[np.arange(len(df)), argmax]
    names = [c[3:] for c in mk_cols]
    called = np.where(best > 0.05, [names[i] for i in argmax], "unannotated")
    df["cell_type"] = called
    return df


def stouffer_z(rhos: np.ndarray, ns: np.ndarray) -> tuple[float, float]:
    """s·norm.isf(p/2) 等价：z = arctanh(rho)*sqrt(n-3) 加权合并。"""
    zs = [np.arctanh(r) * np.sqrt(n - 3) for r, n in zip(rhos, ns)
          if np.isfinite(r) and n > 3]
    if not zs:
        return np.nan, np.nan
    z = float(np.sum(zs) / np.sqrt(len(zs)))
    return z, float(2 * norm.sf(abs(z)))


def main():
    sig_mouse, _ = load_signature()
    meta_gsm = load_gsm_meta()
    print(meta_gsm.groupby("grp")["age"].agg(["count", "min", "max"]))

    cache = rf"{RES}\gse291605_wholebrain_cellmeta.csv.gz"
    if os.path.exists(cache):
        cells = pd.read_csv(cache)
        cells = cells.drop(columns=[c for c in
                                    ["age", "sex", "region", "grp", "pmi_hr"]
                                    if c in cells.columns])
        cells = cells.merge(meta_gsm, on="gsm", how="left")
        print(f"cache hit: {len(cells)} cells, "
              f"donors {cells['gsm'].nunique()}, age ok "
              f"{cells['age'].notna().mean():.0%}")
    else:
        files = group_gsm_files(extract_tar())
        missing = set(meta_gsm["gsm"]) - set(files)
        if missing:
            print(f"missing trio for: {sorted(missing)} (need all 3 kinds)")

        # 同源映射需要基因名：先扫一个 features 文件确定全基因集合
        first = next(iter(files.values()))
        all_genes = read_tsv_genes(first["features"])
        hs = set(all_genes)
        sig_human = {d: [g.upper() for g in sig_mouse[d] if g.upper() in hs]
                     for d in ("up", "dn")}
        print(f"homology hit: up {len(sig_human['up'])}, dn {len(sig_human['dn'])}")

        parts = []
        for gsm, grp_files in sorted(files.items()):
            if len(grp_files) < 3:
                continue
            meta = process_sample(gsm, grp_files, sig_human, MARKERS)
            if meta is None:
                continue
            meta = annotate(meta)
            parts.append(meta)
            print(f"  {gsm}: kept {len(meta)}, "
                  f"types {dict(meta['cell_type'].value_counts())}")

        cells = pd.concat(parts, ignore_index=True)
        cells = cells.merge(meta_gsm, on="gsm", how="left")
        cells.to_csv(cache, index=False, compression="gzip")
    print(f"total cells: {len(cells)}, donors: {cells['gsm'].nunique()}")

    # ---------------- 供体级 ----------------
    cc = cells.groupby(["gsm", "cell_type"]).size().reset_index(name="n")
    valid = cc[cc["n"] >= MIN_CELLS_DONOR_CT]
    mv = cells.merge(valid, on=["gsm", "cell_type"], how="inner")
    donor = (mv.groupby(["gsm", "cell_type"], as_index=False)
             .agg(age=("age", "first"), region=("region", "first"),
                  grp=("grp", "first"), sex=("sex", "first"),
                  pmi_hr=("pmi_hr", "first"), score=("a_score", "mean"),
                  n=("n", "first")))
    donor.to_csv(rf"{RES}\gse291605_wholebrain_donor_aging.csv", index=False)

    # ---------------- 类型级主检验（region 分层 + Stouffer） ----------------
    rows = []
    for ct, grp in donor.groupby("cell_type"):
        for reg, sub in grp.groupby("region"):
            if sub["age"].nunique() < 5 or len(sub) < 8:
                continue
            rho, p = spearmanr(sub["score"], sub["age"])
            rows.append({"cell_type": ct, "region": reg, "n_donors": len(sub),
                         "n_cells": int(sub["n"].sum()),
                         "age_min": sub["age"].min(), "age_max": sub["age"].max(),
                         "donor_rho": round(float(rho), 3), "donor_p": float(p)})
    dfr = pd.DataFrame(rows)
    for ct in dfr["cell_type"].unique():
        sub = dfr[dfr["cell_type"] == ct]
        z, p = stouffer_z(sub["donor_rho"].values, sub["n_donors"].values)
        dfr.loc[sub.index, "stouffer_z"] = z
        dfr.loc[sub.index, "stouffer_p"] = p
    dfr.to_csv(rf"{RES}\gse291605_wholebrain_ct_aging.csv", index=False)
    print(dfr.sort_values("stouffer_z", ascending=False).to_string(index=False))

    # ---------------- 敏感性：Old(>60) vs Young(<=39) Wilcoxon ----------------
    sens = []
    for ct, grp in donor.groupby("cell_type"):
        yo = grp[grp["grp"] == "Young"]["score"].values
        ol = grp[grp["grp"] == "Old"]["score"].values
        if len(yo) >= 4 and len(ol) >= 4:
            u2, p = mannwhitneyu(ol, yo, alternative="two-sided")
            sens.append({"cell_type": ct, "n_young": len(yo), "n_old": len(ol),
                         "med_young": float(np.median(yo)),
                         "med_old": float(np.median(ol)),
                         "delta_med": float(np.median(ol) - np.median(yo)),
                         "mwu_p": float(p)})
    pd.DataFrame(sens).to_csv(rf"{RES}\gse291605_wholebrain_agegroup_sensitivity.csv",
                              index=False)

    # PMI / sex 混杂备注（donor 级 a_score 与 PMI 的相关，pooled cell_type）
    rho_pmi, p_pmi = spearmanr(donor["score"], donor["pmi_hr"], nan_policy="omit")
    print(f"PMI confound (donor-level pooled): rho={rho_pmi:.3f}, p={p_pmi:.3g}")

    # ---------------- 图 ----------------
    ctypes = sorted(dfr["cell_type"].unique())
    n = len(ctypes)
    ncols = 5
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.0, nrows * 2.6))
    axes = np.atleast_2d(axes)
    for i, ct in enumerate(ctypes):
        ax = axes[i // ncols, i % ncols]
        sub = donor[donor["cell_type"] == ct]
        ax.scatter(sub["age"], sub["score"], s=18, alpha=0.6, color="#3b7bb8")
        rr = dfr[dfr["cell_type"] == ct]["stouffer_z"].iloc[0]
        pp = dfr[dfr["cell_type"] == ct]["stouffer_p"].iloc[0]
        ax.set_title(f"{ct}\nStouffer z={rr:.2f}, p={pp:.1e}", fontsize=8)
        ax.tick_params(labelsize=7)
    for j in range(n, nrows * ncols):
        axes[j // ncols, j % ncols].axis("off")
    fig.suptitle("GSE291605 whole-brain: mouse-brain aging signature vs donor age")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_gse291605_wholebrain_aging.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
