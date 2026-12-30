"""task35③-B：sc 端 5 器官 A 轴签名 meta-consensus「核心 vs 外壳」
（预注册 results/preregistered_panorgan_core_shell.md Part B）。

器官（>=3 个年龄全部本地）：
  kidney   FACS  TMS_kidney.h5ad                  (cell_type, 6 ages)
  brain    FACS  TMS_brain_nonmyeloid + _myeloid  (cell_type, 3 ages, src 两源)
  liver    droplet  official-annotations-Liver    (cell_ontology_class, 6 ages)
  lung     droplet  official-annotations-Lung     (5 ages)
  muscle   droplet  official-annotations-Limb_Muscle (6 ages; 无肌纤维, 披露)

协议（与 12/23 同族统一重算）：log1p；HVG 4000 + 强制 AGING_GENESETS 面板；
ct one-hot (+brain 加 src) 残差化；逐基因 Spearman vs age_num；检出 <0.05 置零；
up/dn top300；核心 = 同方向 >=3 器官且无反向器官；外壳 = 仅 1 器官。
sc-core vs bulk-core（脚本 60 结果）对齐：Fisher（方向分层，bg = 两系统
top300 基因并集）。
输出: results/panorgan_sc_signatures.csv, results/panorgan_sc_core_shell.csv,
      results/panorgan_sc_bulk_core_alignment.csv
"""
from __future__ import annotations

import gc
import re
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import fisher_exact

warnings.filterwarnings("ignore")
sys.path.insert(0, r"D:\code\bioinformatics\repro\scripts")
from marepro import AGING_GENESETS

DIR = r"D:\code\bioinformatics\repro"
RAW_T = rf"{DIR}\data\raw\TMS"
RES = rf"{DIR}\results"
N_HVG = 4000
N_TOP = 300
CORE_K = 3

ORGANS = {
    "kidney": {"files": [rf"{DIR}\data\processed\TMS_kidney.h5ad"],
               "ct_col": "cell_type"},
    "brain": {"files": [rf"{DIR}\data\processed\TMS_brain_nonmyeloid.h5ad",
                        rf"{DIR}\data\processed\TMS_brain_myeloid.h5ad"],
              "ct_col": "cell_type"},
    "liver": {"files": [rf"{RAW_T}\tabula-muris-senis-droplet-processed-official-annotations-Liver.h5ad"],
              "ct_col": "cell_ontology_class"},
    "lung": {"files": [rf"{RAW_T}\tabula-muris-senis-droplet-processed-official-annotations-Lung.h5ad"],
             "ct_col": "cell_ontology_class"},
    "muscle": {"files": [rf"{RAW_T}\tabula-muris-senis-droplet-processed-official-annotations-Limb_Muscle.h5ad"],
               "ct_col": "cell_ontology_class"},
}


def lognorm_inplace(a: ad.AnnData):
    X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    X.data *= np.repeat((1e4 / np.maximum(tot, 1.0)).astype(np.float32),
                        np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    a.X = X


def resid_spearman_rho(Xd, age, cov):
    """残差化协变量后逐基因 Spearman vs age（12 脚本同函数）。"""
    C = np.hstack([cov, np.ones((len(age), 1))])
    coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr = Xd - C @ coef
    ar = np.argsort(np.argsort(age, kind="stable"))
    age_rank = np.empty(len(age), dtype=float)
    age_rank[np.argsort(ar, kind="stable")] = np.arange(len(age))
    order = np.argsort(Xr, axis=0, kind="stable")
    rnk = np.empty_like(Xr)
    rnk[order, np.arange(Xr.shape[1])[None, :]] = np.arange(len(Xr))[:, None]
    Xt = rnk - rnk.mean(axis=0, keepdims=True)
    at = age_rank - age_rank.mean()
    rho = (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum()) + 1e-12)
    return rho, Xr


def build_organ_signature(organ: str, cfg: dict):
    parts = []
    for i, p in enumerate(cfg["files"]):
        a = ad.read_h5ad(p)
        a.obs["age_num"] = a.obs["age"].astype(str).str.rstrip("m").astype(float)
        a.obs["ct"] = a.obs[cfg["ct_col"]].astype(str)
        a.obs["src"] = f"{organ}_src{i}"
        parts.append(a)
        del a
        gc.collect()
    a = parts[0] if len(parts) == 1 else ad.concat(
        parts, join="outer", merge="same", fill_value=0)
    parts = None
    gc.collect()
    Xmax = (a.X.max() if sp.issparse(a.X) else a.X.max())
    is_counts = Xmax > 50
    print(f"[{organ}] {a.shape}, Xmax={Xmax:.1f} → {'counts' if is_counts else 'log'}")
    if is_counts:
        a.layers["counts"] = a.X.copy()
        sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="cell_ranger",
                                    layer="counts")
        lognorm_inplace(a)
    else:
        sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="seurat")
    forced = [g for gs in AGING_GENESETS.values() for g in gs
              if g in a.var_names]
    panel = sorted(set(a.var_names[a.var["highly_variable"]]) | set(forced))
    print(f"[{organ}] panel={len(panel)} (HVG {N_HVG} + forced {len(set(forced))})")
    av = a[:, panel].copy()
    Xd = av.X.toarray() if sp.issparse(av.X) else np.asarray(av.X)
    cov_blocks = [pd.get_dummies(av.obs["ct"], dtype=float).to_numpy()]
    if len(cfg["files"]) > 1:
        cov_blocks.append(pd.get_dummies(av.obs["src"], dtype=float).to_numpy())
    cov = np.hstack(cov_blocks)
    age = av.obs["age_num"].to_numpy(dtype=float)
    rho, _ = resid_spearman_rho(Xd.astype(np.float64), age, cov)
    det = np.asarray((Xd > 0).mean(axis=0)).ravel()
    rho[det < 0.05] = 0.0
    sig = pd.Series(rho, index=av.var_names)
    n_cells = av.n_obs
    del av, Xd, a
    gc.collect()
    return sig, n_cells


def main():
    all_rows = []
    organ_top = {}
    for organ, cfg in ORGANS.items():
        sig, n_cells = build_organ_signature(organ, cfg)
        up = list(sig.sort_values(ascending=False).head(N_TOP).index)
        dn = list(sig.sort_values().head(N_TOP).index)
        organ_top[organ] = {"up": up, "dn": dn}
        for g in up:
            all_rows.append({"organ": organ, "gene": g, "direction": "up",
                             "rho": round(float(sig[g]), 3)})
        for g in dn:
            all_rows.append({"organ": organ, "gene": g, "direction": "dn",
                             "rho": round(float(sig[g]), 3)})
        print(f"[{organ}] n_cells={n_cells} up_top5={up[:5]} dn_top5={dn[:5]}")
    pd.DataFrame(all_rows).to_csv(rf"{RES}\panorgan_sc_signatures.csv",
                                  index=False)

    # 核心/外壳（与脚本 60 同口径）
    genes = sorted({r["gene"] for o in organ_top.values()
                    for r in [{"gene": g} for g in o["up"] + o["dn"]]})
    rows = []
    for g in genes:
        up_organs = [o for o, s in organ_top.items() if g in s["up"]]
        dn_organs = [o for o, s in organ_top.items() if g in s["dn"]]
        for direction, tops in (("up", up_organs), ("dn", dn_organs)):
            n_top = len(tops)
            if n_top == 0:
                continue
            opp = dn_organs if direction == "up" else up_organs
            if n_top >= CORE_K and not opp:
                status = "core"
            elif n_top == 1:
                status = "shell"
            elif n_top == 2:
                status = "intermediate"
            else:
                status = "other"
            rows.append({"gene": g, "direction": direction,
                         "n_organs_top": n_top,
                         "organs_top": ";".join(sorted(tops)),
                         "organs_opposite_top": ";".join(sorted(opp)),
                         "status": status})
    scdf = pd.DataFrame(rows)
    scdf.to_csv(rf"{RES}\panorgan_sc_core_shell.csv", index=False)
    for st in ("core", "shell"):
        for d in ("up", "dn"):
            n = int(((scdf["status"] == st) & (scdf["direction"] == d)).sum())
            print(f"sc {st}_{d}: {n}")

    # sc-core vs bulk-core Fisher（方向分层）
    bdf = pd.read_csv(rf"{RES}\panorgan_core_shell.csv")
    align = []
    for direction in ("up", "dn"):
        sc_core = set(scdf[(scdf["status"] == "core")
                           & (scdf["direction"] == direction)]["gene"])
        b_core = set(bdf[(bdf["status"] == "core")
                         & (bdf["direction"] == direction)]["gene"])
        sc_any = set(scdf[(scdf["direction"] == direction)]["gene"])
        b_any = set(bdf[(bdf["direction"] == direction)]["gene"])
        bg = sc_any | b_any
        inter = sc_core & b_core
        table = [[len(inter), len(sc_core) - len(inter)],
                 [len(b_core) - len(inter), len(bg) - len(sc_core | b_core)]]
        odds, p = fisher_exact(table)
        align.append({"direction": direction, "n_sc_core": len(sc_core),
                      "n_bulk_core": len(b_core), "overlap": len(inter),
                      "odds_ratio": round(float(odds), 3), "fisher_p": float(p),
                      "bg": len(bg),
                      "genes": ";".join(sorted(inter))})
        print(align[-1])
    pd.DataFrame(align).to_csv(rf"{RES}\panorgan_sc_bulk_core_alignment.csv",
                               index=False)


if __name__ == "__main__":
    main()
