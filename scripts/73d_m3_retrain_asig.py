"""73d（m3 补算）：retrain seeds 的同口径指标汇总 + A-500 签名分层加权 rho。

前置：scripts/73c_m3_seed_stability.py retrain-seed <s>（已改为训练后保存模型
至 models/m3_retrain_seed<s>/）。本脚本经 importlib 复用 73c 的全部口径常量与
函数（FROZEN_DIMS、orient_mmean、asig_weighted_rho、lognorm_inplace 等），
保证与 seed0 / 冻结版 / 68b 完全同口径。

用法:
  python 73d_m3_retrain_asig.py cache-frozen   # 冻结模型重编码训练集 → 缓存 npz；
                                               # seed0 的 Mmean 口径复核（审计 0.545
                                               # 是 A 口径还是 B 口径）；冻结模型
                                               # save/reload 冒烟测试；冻结 dualaxis
                                               # M 坐标 A-500 加权 rho 复核（0.2697）
  python 73d_m3_retrain_asig.py seed 1         # 重训 seed 的同口径指标
  python 73d_m3_retrain_asig.py all-seeds      # 汇总 frozen/seed0/1/2 + 两两一致性

指标（同 seed0/冻结口径）:
  - top-5 单调维度集合（训练 latent 各维 vs age_num 的 Pearson |corr| top-5）
  - 与冻结集 [0,3,10,8,1] 的重叠数 / Jaccard
  - 综合 M 坐标 Spearman vs 冻结（n=22,770 训练细胞，两口径）：
      own_top5  = Mmean(各自 top-5 维度均值, orient Spearman(Mmean,age)<0) —— 审计
                  §3.4 头条口径（"各自 top-5 均值、统一正=幼稚取向"）
      frozendims= Mmean(冻结维度索引在重训 latent 上的均值, orient) —— 73c 主分析
                  real_retrain 行的口径（selection csv schema）
  - top-1 |corr|
  - A-500 签名分层加权 rho：重训模型按 09 口径编码 dualaxis（21,068 肾细胞，
    prepare_query_anndata + SCVI.load + layers["counts"]=X）→ 重训 Mmean →
    68b 面板残差化 → avg-tie rho → top500 → 分层加权 rho（TMS_kidney）。
    冻结参照 0.2697（dualaxis obs m 坐标）。

输出:
  data/processed/m3_frozen_train_latent.npz（cache-frozen）
  results/m3_seed<s>_retrain_metrics.csv（seed 模式）
  results/m3_seed_stability_dims_all_seeds.csv（all-seeds）
  results/m3_seed_stability_pairwise_seeds.csv（all-seeds，seed 两两一致性）
  并把 real_retrain_seed<s> 行并入 results/m3_seed_stability_selection.csv
  （口径与 seed0 已并入行一致 = A 口径各自 top-5 均值；wall_min 修正为分钟，
  seed0 历史行的秒值一并修正）。
"""
from __future__ import annotations

import gc
import importlib.util
import os
import shutil
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
M3C = rf"{DIR}\scripts\73c_m3_seed_stability.py"
FROZEN_CACHE = rf"{DIR}\data\processed\m3_frozen_train_latent.npz"


def load_73c():
    spec = importlib.util.spec_from_file_location("m3c", M3C)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def dual_sig_setup(m):
    """同 73c.asig_fluctuation：DUAL → 面板 lognorm → Xd/C_base/strata/冻结 M 坐标。"""
    adata = ad.read_h5ad(m.DUAL)
    obs = adata.obs
    sig_old = pd.read_csv(m.SIG_OLD, index_col=0)
    panel = sig_old.index.astype(str).to_numpy()
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    a_view = ad.AnnData(
        X=X[:, pd.Index(adata.var_names.astype(str)).get_indexer(panel)].copy(),
        obs=pd.DataFrame(index=obs.index),
        var=pd.DataFrame(index=panel))
    m.lognorm_inplace(a_view)
    Xd = a_view.X.toarray() if sp.issparse(a_view.X) else np.asarray(a_view.X)
    del a_view, X
    gc.collect()
    age = obs["age_num"].to_numpy(dtype=float)
    ct = obs["ct"].astype(str).to_numpy()
    src = obs["src"].astype(str).to_numpy()
    C_base = np.hstack([pd.get_dummies(ct, dtype=float).to_numpy(),
                        pd.get_dummies(src, dtype=float).to_numpy(),
                        np.ones((len(obs), 1))])
    strata = []
    for c in pd.unique(ct[src == "TMS_kidney"]):
        msk = (src == "TMS_kidney") & (ct == c)
        if msk.sum() >= m.STRAT_MIN_N:
            strata.append((msk, c))
    m_frozen = obs[[f"m{d}" for d in m.FROZEN_DIMS]].to_numpy(dtype=float)
    return adata, {"Xd": Xd, "C_base": C_base, "age": age, "ct": ct,
                   "src": src, "strata": strata, "m_frozen": m_frozen}


def mmean_own(lat: np.ndarray, top5: list[int], age: np.ndarray,
              m) -> np.ndarray:
    """Mmean = 各自 top-5 维度均值，符号统一为 Spearman(Mmean, age)<0（正=幼稚）。"""
    return m.orient_mmean(lat[:, top5].mean(axis=1), age)


def mmean_frozendims(lat: np.ndarray, age: np.ndarray, m) -> np.ndarray:
    return m.orient_mmean(lat[:, list(m.FROZEN_DIMS)].mean(axis=1), age)


def encode_dual_with(model_dir: str, m):
    """09 口径：DUAL + layers['counts'] → prepare_query_anndata → load → latent。"""
    import scvi
    adata, setup = dual_sig_setup(m)
    adata.layers["counts"] = adata.X.copy()
    scvi.model.SCVI.prepare_query_anndata(adata, model_dir)
    qm = scvi.model.SCVI.load(model_dir, adata=adata)
    lat = np.asarray(qm.get_latent_representation(), dtype=np.float64)
    del qm
    gc.collect()
    return adata, setup, lat


# ---------- cache-frozen ----------
def cmd_cache_frozen():
    m = load_73c()
    import scvi
    t0 = time.time()
    a, model, lat, age, ct = m.load_train_latent()
    t5, corr = m.top5_by_abs_corr(lat, age)
    print(f"冻结模型重编码 top-5 复核: {list(t5)}（冻结 {m.FROZEN_DIMS}）, "
          f"top1 |corr| = {np.abs(corr).max():.3f}")
    np.savez_compressed(FROZEN_CACHE, latent=lat, age_num=age)
    print(f"冻结 train latent 已缓存: {FROZEN_CACHE}")

    # save/reload 冒烟测试（重训 seed 保存模型的前置验证）
    tmp = rf"{DIR}\models\_tmp_save_test"
    model.save(tmp, overwrite=True)
    a2 = a[:300].copy()
    qm2 = scvi.model.SCVI.load(tmp, adata=a2)
    lat2 = np.asarray(qm2.get_latent_representation(), dtype=np.float64)
    ok = np.allclose(lat[:300], lat2, rtol=1e-3, atol=1e-3)
    print(f"save/reload 冒烟测试: latent 一致 = {ok}")
    shutil.rmtree(tmp, ignore_errors=True)
    del model, a
    gc.collect()
    if not ok:
        raise RuntimeError("SCVI save/reload 不一致，中止（重训模型保存不可靠）")

    # seed0 Mmean 口径复核（审计 §3.4 报 0.545，需确认是 A 还是 B 口径）
    z = np.load(rf"{DIR}\data\processed\m3_seed0_retrain_latent.npz",
                allow_pickle=True)
    lat0, age0 = z["latent"], z["age_num"]
    top5_0 = [int(d) for d in z["top5"]]
    assert np.allclose(age0, age), "seed0 npz 与缓存 age 不一致"
    mm_f = mmean_frozendims(lat, age, m)
    sp_A = float(spearmanr(mm_f, mmean_own(lat0, top5_0, age0, m)).statistic)
    sp_B = float(spearmanr(mm_f, mmean_frozendims(lat0, age0, m)).statistic)
    print(f"seed0 Mmean Spearman vs 冻结: 口径A(各自top5均值)={sp_A:.4f} "
          f"口径B(冻结维度均值)={sp_B:.4f}（审计值 0.545 → "
          f"{'A' if abs(sp_A-0.545)<abs(sp_B-0.545) else 'B'} 口径）")

    # 冻结 dualaxis A-500 复核（应=0.2697）
    adata, setup = dual_sig_setup(m)
    print(f"dualaxis: {adata.shape}, TMS_kidney={int((setup['src']=='TMS_kidney').sum())}, "
          f"strata={len(setup['strata'])}")
    sp_dir = spearmanr(mmean_frozendims_from_coords(setup["m_frozen"]),
                       setup["age"]).statistic
    print(f"冻结 dualaxis Mmean 方向核验: Spearman(Mmean, age_num) = {sp_dir:.4f}")
    rho0 = m.asig_weighted_rho(setup["m_frozen"], setup["Xd"], setup["C_base"],
                               setup["age"], setup["ct"], setup["src"],
                               setup["strata"])
    print(f"冻结 dualaxis M 坐标 A-500 加权 rho 复核 = {rho0:.4f}（68b 0.270）")
    del adata, setup
    gc.collect()

    # seed0 指标行（asig 无法算：模型未持久化）
    summ = pd.read_csv(rf"{RES}\m3_seed0_retrain_summary.csv")
    frozen = frozenset(m.FROZEN_DIMS)
    ov = len(frozen & frozenset(top5_0))
    row = {"seed": 0, "top5_dims": str(top5_0),
           "overlap_with_frozen": ov,
           "jaccard_vs_frozen": round(ov / len(frozen | frozenset(top5_0)), 4),
           "top1_abs_corr": round(float(np.abs(z["corr_age"][top5_0[0]])), 4),
           "mcoord_spearman_vs_frozen_own_top5": round(sp_A, 4),
           "mcoord_spearman_vs_frozen_frozendims": round(sp_B, 4),
           "asig_weighted_rho": None,
           "wall_min": float(summ["wall_min"].iloc[0]),
           "epochs": float(summ["epochs"].iloc[0])}
    pd.DataFrame([row]).to_csv(rf"{RES}\m3_seed0_retrain_metrics.csv",
                               index=False)
    print(f"seed0 指标行已写 results/m3_seed0_retrain_metrics.csv "
          f"（asig_weighted_rho 空缺：模型未持久化，如实缺省）")
    print(f"cache-frozen 总耗时 {(time.time()-t0)/60:.1f} min")


def mmean_frozendims_from_coords(m_frozen: np.ndarray) -> np.ndarray:
    return m_frozen.mean(axis=1)


# ---------- seed <s> ----------
def cmd_seed(s: int):
    m = load_73c()
    fz = np.load(FROZEN_CACHE)
    lat_f, age_f = fz["latent"], fz["age_num"]
    z = np.load(rf"{DIR}\data\processed\m3_seed{s}_retrain_latent.npz",
                allow_pickle=True)
    lat_s, age_s = z["latent"], z["age_num"]
    top5 = [int(d) for d in z["top5"]]
    corr = z["corr_age"]
    assert np.allclose(age_s, age_f), "seed npz 与冻结缓存 age 不一致"
    frozen = frozenset(m.FROZEN_DIMS)
    ov = len(frozen & frozenset(top5))
    jac = ov / len(frozen | frozenset(top5))
    top1 = float(np.max(np.abs(corr)))

    mm_f = mmean_frozendims(lat_f, age_f, m)
    sp_A = float(spearmanr(mm_f, mmean_own(lat_s, top5, age_s, m)).statistic)
    sp_B = float(spearmanr(mm_f, mmean_frozendims(lat_s, age_s, m)).statistic)
    print(f"seed {s}: top5={top5}, 与冻结重叠 {ov}/5, Jaccard={jac:.2f}, "
          f"top1 |corr|={top1:.3f}")
    print(f"seed {s}: Mmean Spearman vs 冻结 (n={len(age_f)}): "
          f"A(各自top5)={sp_A:.4f}, B(冻结维度)={sp_B:.4f}")

    # A-500：重训模型按 09 口径编码 dualaxis
    model_dir = rf"{DIR}\models\m3_retrain_seed{s}"
    adata, setup, lat_d = encode_dual_with(model_dir, m)
    del adata
    gc.collect()
    mm_d = mmean_own(lat_d, top5, setup["age"], m)
    rho = m.asig_weighted_rho(mm_d.reshape(-1, 1), setup["Xd"],
                              setup["C_base"], setup["age"], setup["ct"],
                              setup["src"], setup["strata"])
    del setup, lat_d
    gc.collect()
    print(f"seed {s}: A-500 签名分层加权 rho（重训 Mmean）= {rho:.4f}"
          f"（冻结 0.2697）")

    summ = pd.read_csv(rf"{RES}\m3_seed{s}_retrain_summary.csv")
    row = {"seed": s, "top5_dims": str(top5), "overlap_with_frozen": ov,
           "jaccard_vs_frozen": round(jac, 4), "top1_abs_corr": round(top1, 4),
           "mcoord_spearman_vs_frozen_own_top5": round(sp_A, 4),
           "mcoord_spearman_vs_frozen_frozendims": round(sp_B, 4),
           "asig_weighted_rho": round(rho, 4),
           "wall_min": float(summ["wall_min"].iloc[0]),
           "epochs": float(summ["epochs"].iloc[0])}
    pd.DataFrame([row]).to_csv(rf"{RES}\m3_seed{s}_retrain_metrics.csv",
                               index=False)

    # 并入 selection csv（口径与 seed0 已并入行一致 = A 口径各自 top-5 均值，
    # 即审计 §3.4 头条 0.545 的口径；wall 单位修正为分钟）
    sel_path = rf"{RES}\m3_seed_stability_selection.csv"
    sel = pd.read_csv(sel_path)
    msk0 = sel["condition"] == "real_retrain_seed0"
    if msk0.any() and pd.notna(sel.loc[msk0, "wall_min"].iloc[0]) \
            and sel.loc[msk0, "wall_min"].iloc[0] > 1000:
        sel.loc[msk0, "wall_min"] = round(
            sel.loc[msk0, "wall_min"].iloc[0] / 60, 1)
        print("selection csv: real_retrain_seed0 的 wall_min 已从秒修正为分钟")
    sel = sel[sel["condition"] != f"real_retrain_seed{s}"]
    sel = pd.concat([sel, pd.DataFrame([{
        "condition": f"real_retrain_seed{s}", "sigma": None, "n_draws": 1,
        "exact_recovery_rate": float(frozenset(top5) == frozen),
        "mean_jaccard_vs_frozen": round(jac, 4),
        "min_jaccard_vs_frozen": None, "mean_pairwise_jaccard": None,
        "mmean_spearman_median": round(sp_A, 4), "mmean_spearman_min": None,
        "mmean_spearman_max": None,
        "wall_min": float(summ["wall_min"].iloc[0]),
        "epochs": float(summ["epochs"].iloc[0])}])],
        ignore_index=True)
    sel.to_csv(sel_path, index=False)
    print(f"seed {s} 指标已写 results/m3_seed{s}_retrain_metrics.csv，"
          f"real_retrain_seed{s} 行已并入 selection csv")


# ---------- all-seeds ----------
def cmd_all_seeds():
    m = load_73c()
    rows = []
    corr_f = pd.read_csv(rf"{RES}\m_axis_kidney_v2.csv")
    dims_corr = corr_f[corr_f["dim"].astype(str).str.isnumeric()].copy()
    dims_corr["dim"] = dims_corr["dim"].astype(int)
    top1_f = float(dims_corr.loc[dims_corr["dim"].isin(m.FROZEN_DIMS),
                                 "corr_age"].abs().max())
    asig = pd.read_csv(rf"{RES}\m3_seed_stability_asig_rho.csv")
    rho_f = float(asig.loc[asig["condition"] == "frozen_M_coords",
                           "weighted_rho"].iloc[0])
    rows.append({"version": "frozen(seed0_VAE)", "seed": "",
                 "top5_dims": str(list(m.FROZEN_DIMS)),
                 "overlap_with_frozen": 5, "jaccard_vs_frozen": 1.0,
                 "top1_abs_corr": round(top1_f, 4),
                 "mcoord_spearman_vs_frozen_own_top5": 1.0,
                 "mcoord_spearman_vs_frozen_frozendims": 1.0,
                 "asig_weighted_rho": rho_f, "wall_min": "", "epochs": ""})
    for s in (0, 1, 2):
        p = rf"{RES}\m3_seed{s}_retrain_metrics.csv"
        if os.path.exists(p):
            r = pd.read_csv(p).iloc[0].to_dict()
            rows.append({"version": f"retrain_seed{s}", **r})
        else:
            rows.append({"version": f"retrain_seed{s}", "seed": s,
                         "top5_dims": "NA", "overlap_with_frozen": "NA",
                         "jaccard_vs_frozen": "NA", "top1_abs_corr": "NA",
                         "mcoord_spearman_vs_frozen_own_top5": "NA",
                         "mcoord_spearman_vs_frozen_frozendims": "NA",
                         "asig_weighted_rho": "NA", "wall_min": "NA",
                         "epochs": "NA"})
    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\m3_seed_stability_dims_all_seeds.csv", index=False)
    print(out.to_string(index=False))

    # seed 两两一致性（own-top5 口径 Mmean；Jaccard）
    fz = np.load(FROZEN_CACHE)
    age_f = fz["age_num"]
    latents = {}
    for s in (0, 1, 2):
        fp = rf"{DIR}\data\processed\m3_seed{s}_retrain_latent.npz"
        if os.path.exists(fp):
            z = np.load(fp, allow_pickle=True)
            latents[s] = (z["latent"], [int(d) for d in z["top5"]])
    pairs = []
    seeds = sorted(latents)
    for i in range(len(seeds)):
        for j in range(i + 1, len(seeds)):
            si, sj = seeds[i], seeds[j]
            ti, tj = latents[si][1], latents[sj][1]
            inter = len(frozenset(ti) & frozenset(tj))
            jac = inter / len(frozenset(ti) | frozenset(tj))
            sp_ij = float(spearmanr(
                mmean_own(latents[si][0], ti, age_f, m),
                mmean_own(latents[sj][0], tj, age_f, m)).statistic)
            pairs.append({"seed_a": si, "seed_b": sj,
                          "top5_overlap": inter, "top5_jaccard": round(jac, 4),
                          "mcoord_spearman_own_top5": round(sp_ij, 4)})
            print(f"seed{si} vs seed{sj}: overlap={inter}/5, "
                  f"Jaccard={jac:.2f}, Mmean Spearman={sp_ij:.4f}")
    if pairs:
        pd.DataFrame(pairs).to_csv(
            rf"{RES}\m3_seed_stability_pairwise_seeds.csv", index=False)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "cache-frozen":
        cmd_cache_frozen()
    elif len(sys.argv) > 2 and sys.argv[1] == "seed":
        cmd_seed(int(sys.argv[2]))
    elif len(sys.argv) > 1 and sys.argv[1] == "all-seeds":
        cmd_all_seeds()
    else:
        print(__doc__)
        sys.exit(1)
