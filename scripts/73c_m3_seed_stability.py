"""73c（m3）：M-subspace 维度选择的稳定性证据（VAE seed 稳定性）。

审稿意见 m3：M-subspace 维度选择（latent dims [0,3,10,8,1]）未给出稳定性证据，
要求补充不同 VAE seed 与维度数下的选择一致性。

降级说明（如实）：按任务口径本应为 scVI seeds 0/1/2 全量重训（口径同 08/
marepro.train_m_subspace）。实测缓存训练集（22,770 细胞 × 3,000 HVG，08 口径
逐位复刻）单 epoch ≈ 25 s → 200 epochs ≈ 82 min/seed，3 seeds ≈ 4.1 h，
超出 30 min/seed 预算（任务书明确允许降级）。故主方案降级为 latent 空间扰动
稳定性方案；另附 1 个 seed=0 全量真重训作为实测参照（models 重训在后台完成
后并入，未完成则如实缺省）。

选择规则（从冻结产物反推并在本脚本复核）：08 冻结 M-subspace [0,3,10,8,1]
= 训练集 latent 各维与 age_num 的 Pearson 相关 |corr| top-5
（results/m_axis_kidney_v2.csv：0.557/0.430/0.390/0.283/0.232）。本脚本先在
冻结模型重编码的训练 latent 上复核该规则能否复现冻结集合。

扰动稳定性三轴（均在冻结模型/冻结训练 latent 上进行，成本低）：
  1) cell bootstrap（B=200）：训练细胞有放回重采样 → 重算各维 |corr(age)|
     → top-5 集合；统计与冻结集合的 Jaccard、精确复现率、逐维入选频率
     （选择规则对采样变异的稳定性）。
  2) latent 高斯噪声（σ_rel ∈ {0.1, 0.25, 0.5} × 各维 SD，各 50 抽样）：
     扰动 latent → 重选 top-5 + 扰动 Mmean（5 维均值，符号统一为
     Spearman(Mmean, age)<0）与原 Mmean 的 Spearman——"跨 seed M 坐标
     Spearman"的扰动类比。
  3) 输入 dropout（非零 counts 随机置零 10%/20%，各 30 抽样，重编码）：
     数据层扰动下的选择稳定性与 Mmean Spearman。

A-500 签名波动（降级版）：对 09 冻结 dualaxis 对象的 M 坐标
（obs m0/m3/m10/m8/m1）加同款噪声（σ_rel ∈ {0.1, 0.25, 0.5}，各 30 抽样）
→ 逐次残差化（M + ct 哑变量 + src 哑变量 + 截距，同 68b）→ average-tie 秩
逐基因 Spearman（TMS 内，同 68b）→ 重选 |rho| top500 → 签名得分
→ 分层加权 rho（11 脚本口径：逐类型 spearmanr，n≥150 且年龄组≥3，按 n 加权，
仅 TMS_kidney）→ 波动范围；先以冻结 M 坐标复核 68b 已发表的 0.270。

用法:
  python 73c_m3_seed_stability.py                 # 主分析（扰动稳定性）
  python 73c_m3_seed_stability.py retrain-seed 0  # 附：真重训 seed 0

输出:
  results/m3_seed_stability_selection.csv（各扰动的 top-5 集合稳定性汇总）
  results/m3_seed_stability_mcoord_spearman.csv（Mmean 扰动一致性）
  results/m3_seed_stability_asig_rho.csv（A-500 加权 rho 波动）
  results/m3_seed_stability_dim_freq.csv（逐维入选频率）
  results/m3_seed0_retrain_dims.csv / m3_seed0_retrain_summary.csv（retrain 模式）
"""
from __future__ import annotations

import gc
import os
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr

if not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = sp.csr_matrix.getnnz

DIR = r"D:\code\bioinformatics\repro"
MODEL_DIR = rf"{DIR}\models\m_axis_kidney_v2"
TRAIN_CACHE = rf"{DIR}\data\processed\trainset_08repro.h5ad"
DUAL = rf"{DIR}\data\processed\aging_kidney_dualaxis.h5ad"
SIG_OLD = rf"{DIR}\results\a_axis_signature_v3.csv"
RES = rf"{DIR}\results"
FROZEN_DIMS = [0, 3, 10, 8, 1]
N_SIG = 500
STRAT_MIN_N = 150
STRAT_MIN_AGE = 3
B_BOOT = 200
NOISE_SIGMAS = [0.1, 0.25, 0.5]
N_NOISE = 50
DROPOUT_FRACS = [0.1, 0.2]
N_DROPOUT = 30
ASIG_SIGMAS = [0.1, 0.25, 0.5]
N_ASIG = 30


# ---------- 公共 ----------
def load_train_latent():
    """训练集（08 口径缓存）+ 冻结模型重编码 → latent、age、ct。"""
    import scvi
    a = ad.read_h5ad(TRAIN_CACHE)
    print(f"trainset: {a.shape}")
    scvi.model.SCVI.prepare_query_anndata(a, MODEL_DIR)
    qm = scvi.model.SCVI.load(MODEL_DIR, adata=a)
    lat = np.asarray(qm.get_latent_representation(), dtype=np.float64)
    model = qm
    age = a.obs["age_num"].to_numpy(dtype=float)
    ct = a.obs["ct"].astype(str).to_numpy()
    print(f"参考 latent: {lat.shape}")
    return a, model, lat, age, ct


def top5_by_abs_corr(lat: np.ndarray, age: np.ndarray) -> np.ndarray:
    corr = np.array([np.corrcoef(lat[:, j], age)[0, 1] for j in range(lat.shape[1])])
    return np.argsort(-np.abs(corr), kind="stable")[:5], corr


def orient_mmean(mmean: np.ndarray, age: np.ndarray) -> np.ndarray:
    """符号统一为 Spearman(Mmean, age) < 0（正端=胚胎/幼稚，冻结约定）。"""
    return -mmean if spearmanr(mmean, age).statistic > 0 else mmean


def set_metrics(sets: list[frozenset], frozen: frozenset) -> dict:
    jac = [len(s & frozen) / len(s | frozen) for s in sets]
    exact = sum(s == frozen for s in sets) / len(sets)
    # 条件内两两 Jaccard 均值
    pw = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            u = sets[i] | sets[j]
            if u:
                pw.append(len(sets[i] & sets[j]) / len(u))
    return {"n_draws": len(sets),
            "exact_recovery_rate": round(float(exact), 4),
            "mean_jaccard_vs_frozen": round(float(np.mean(jac)), 4),
            "min_jaccard_vs_frozen": round(float(np.min(jac)), 4),
            "mean_pairwise_jaccard": round(float(np.mean(pw)), 4) if pw else None}


def dim_freq(sets: list[frozenset], n_dims: int) -> pd.DataFrame:
    cnt = np.zeros(n_dims, dtype=int)
    for s in sets:
        for j in s:
            cnt[j] += 1
    return pd.DataFrame({"dim": range(n_dims), "n_selected": cnt,
                         "freq": (cnt / len(sets)).round(4)})


# ---------- 扰动方案 ----------
def perturbation_analysis(a, model, lat, age):
    frozen = frozenset(FROZEN_DIMS)
    top5_orig, corr_orig = top5_by_abs_corr(lat, age)
    print(f"冻结模型重编码的 top-5: {list(top5_orig)}（冻结 {FROZEN_DIMS}）→ "
          f"规则复核 {'一致' if set(top5_orig) == frozen else '不一致！'}")
    mmean_orig = orient_mmean(lat[:, list(FROZEN_DIMS)].mean(axis=1), age)
    rows, freq_rows = [], []
    sd_dims = lat.std(axis=0, ddof=1)
    rng = np.random.default_rng(0)

    # 1) cell bootstrap（有放回重采样，选择规则的重采样稳定性）
    sets_b = []
    for _ in range(B_BOOT):
        idx = rng.integers(0, len(age), len(age))
        t5, _ = top5_by_abs_corr(lat[idx], age[idx])
        sets_b.append(frozenset(t5.tolist()))
    m = set_metrics(sets_b, frozen)
    rows.append({"condition": "cell_bootstrap", "sigma": None,
                 "n_draws": B_BOOT, **m,
                 "mmean_spearman_median": None, "mmean_spearman_min": None,
                 "mmean_spearman_max": None})
    freq_rows.append(("cell_bootstrap", dim_freq(sets_b, lat.shape[1])))
    print(f"bootstrap: {rows[-1]}")

    # 2) latent 高斯噪声
    for sig in NOISE_SIGMAS:
        sets_n, sps = [], []
        for _ in range(N_NOISE):
            lat_p = lat + rng.normal(0.0, sig * sd_dims, lat.shape)
            t5, _ = top5_by_abs_corr(lat_p, age)
            sets_n.append(frozenset(t5.tolist()))
            mm = orient_mmean(lat_p[:, list(FROZEN_DIMS)].mean(axis=1), age)
            sps.append(float(spearmanr(mm, mmean_orig).statistic))
        m = set_metrics(sets_n, frozen)
        rows.append({"condition": f"latent_noise(sigma={sig}xSD)",
                     "sigma": sig, "n_draws": N_NOISE, **m,
                     "mmean_spearman_median": round(float(np.median(sps)), 4),
                     "mmean_spearman_min": round(float(np.min(sps)), 4),
                     "mmean_spearman_max": round(float(np.max(sps)), 4)})
        freq_rows.append((f"latent_noise(sigma={sig}xSD)",
                          dim_freq(sets_n, lat.shape[1])))
        print(f"noise σ={sig}: {rows[-1]}")

    # 3) 输入 dropout（重编码）
    X = a.layers["counts"]
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    for frac in DROPOUT_FRACS:
        sets_d, sps = [], []
        for it in range(N_DROPOUT):
            Xp = X.copy()
            mask = rng.random(Xp.nnz) < frac
            Xp.data[mask] = 0.0
            Xp.eliminate_zeros()
            a2 = a.copy()
            a2.layers["counts"] = Xp.astype(np.float32)
            lat_p = np.asarray(model.get_latent_representation(a2),
                               dtype=np.float64)
            t5, _ = top5_by_abs_corr(lat_p, age)
            sets_d.append(frozenset(t5.tolist()))
            mm = orient_mmean(lat_p[:, list(FROZEN_DIMS)].mean(axis=1), age)
            sps.append(float(spearmanr(mm, mmean_orig).statistic))
            del a2, Xp, lat_p
            gc.collect()
        m = set_metrics(sets_d, frozen)
        rows.append({"condition": f"input_dropout({frac:.0%})",
                     "sigma": frac, "n_draws": N_DROPOUT, **m,
                     "mmean_spearman_median": round(float(np.median(sps)), 4),
                     "mmean_spearman_min": round(float(np.min(sps)), 4),
                     "mmean_spearman_max": round(float(np.max(sps)), 4)})
        freq_rows.append((f"input_dropout({frac:.0%})",
                          dim_freq(sets_d, lat.shape[1])))
        print(f"dropout {frac}: {rows[-1]}")

    # 4) 真 seed 重训参照（后台完成则并入）
    for seed in (0, 1, 2):
        fp = rf"{DIR}\data\processed\m3_seed{seed}_retrain_latent.npz"
        if os.path.exists(fp):
            z = np.load(fp, allow_pickle=True)
            lat_s, age_s = z["latent"], z["age_num"]
            t5_s = z["top5"]
            mm_s = orient_mmean(lat_s[:, list(FROZEN_DIMS)].mean(axis=1), age_s)
            sp0 = float(spearmanr(mm_s, mmean_orig).statistic)
            # 两 seed 重训之间的两两一致性（多个重训都存在时）
            rows.append({"condition": f"real_retrain_seed{seed}",
                         "sigma": None, "n_draws": 1,
                         "exact_recovery_rate":
                             float(frozenset(t5_s.tolist()) == frozen),
                         "mean_jaccard_vs_frozen": round(
                             len(frozen & frozenset(t5_s.tolist()))
                             / len(frozen | frozenset(t5_s.tolist())), 4),
                         "min_jaccard_vs_frozen": None,
                         "mean_pairwise_jaccard": None,
                         "mmean_spearman_median": round(sp0, 4),
                         "mmean_spearman_min": None,
                         "mmean_spearman_max": None,
                         "wall_min": float(z["wall_min"]),
                         "epochs": float(z["epochs"])})
            print(f"seed {seed} 真重训: top5={t5_s.tolist()}, "
                  f"Mmean Spearman vs 冻结={sp0:.4f}")

    pd.DataFrame(rows).to_csv(
        rf"{RES}\m3_seed_stability_selection.csv", index=False)
    freq_all = []
    for name, f in freq_rows:
        f2 = f.copy()
        f2.insert(0, "condition", name)
        freq_all.append(f2[f2["n_selected"] > 0])
    pd.concat(freq_all).to_csv(rf"{RES}\m3_seed_stability_dim_freq.csv",
                               index=False)
    sp_df = pd.DataFrame([r for r in rows
                          if r["mmean_spearman_median"] is not None])
    sp_df.to_csv(rf"{RES}\m3_seed_stability_mcoord_spearman.csv", index=False)
    return rows


# ---------- A-500 波动（降级版） ----------
def lognorm_inplace(adata: ad.AnnData):
    """68b/09 口径：logCP10k + log1p。"""
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    scale = (1e4 / np.maximum(tot, 1.0)).astype(np.float32)
    X.data *= np.repeat(scale, np.diff(X.indptr)).astype(np.float32)
    np.log1p(X.data, out=X.data)
    adata.X = X
    return adata


def asig_weighted_rho(m_coord: np.ndarray, Xd: np.ndarray,
                      C_base: np.ndarray, age: np.ndarray,
                      ct: np.ndarray, src: np.ndarray,
                      strata: list[tuple[np.ndarray, np.ndarray]]) -> float:
    """给定 M 坐标 → 残差化 → avg-tie rho → top500 → 分层加权 rho（TMS）。"""
    C = np.hstack([np.asarray(m_coord, dtype=float), C_base])
    coef, *_ = np.linalg.lstsq(C, Xd, rcond=None)
    Xr = Xd - C @ coef
    is_tms = src == "TMS_kidney"
    rho = rho_avg_tie(Xr[is_tms], age[is_tms])
    order = np.argsort(-np.abs(rho), kind="stable")[:N_SIG]
    w = rho[order]
    score = Xr[:, order] @ (w / np.linalg.norm(w))
    zs = []
    for m_mask, ct_m in strata:
        mm = is_tms & m_mask
        if mm.sum() < STRAT_MIN_N or pd.Series(age[mm]).nunique() < STRAT_MIN_AGE:
            continue
        r, _ = spearmanr(score[mm], age[mm])
        zs.append((mm.sum(), r))
    ww = np.array([z[0] for z in zs])
    rr = np.array([z[1] for z in zs])
    return float(np.sum(rr * ww) / ww.sum())


def rho_avg_tie(Xr_t: np.ndarray, age_t: np.ndarray) -> np.ndarray:
    """68b 口径：rankdata 平均并列秩 Spearman（逐基因 vs 年龄）。"""
    rnk = rankdata(Xr_t, axis=0, method="average")
    ar = rankdata(age_t, method="average")
    Xt = rnk - rnk.mean(axis=0, keepdims=True)
    at = ar - ar.mean()
    return (Xt.T @ at) / (np.sqrt((Xt ** 2).sum(axis=0) * (at ** 2).sum())
                          + 1e-12)


def asig_fluctuation():
    adata = ad.read_h5ad(DUAL)
    obs = adata.obs
    sig_old = pd.read_csv(SIG_OLD, index_col=0)
    panel = sig_old.index.astype(str).to_numpy()
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    a_view = ad.AnnData(
        X=X[:, pd.Index(adata.var_names.astype(str)).get_indexer(panel)].copy(),
        obs=pd.DataFrame(index=obs.index),
        var=pd.DataFrame(index=panel))
    lognorm_inplace(a_view)
    Xd = a_view.X.toarray() if sp.issparse(a_view.X) else np.asarray(a_view.X)
    del a_view, X, adata
    gc.collect()
    m_frozen = obs[[f"m{d}" for d in FROZEN_DIMS]].to_numpy(dtype=float)
    age = obs["age_num"].to_numpy(dtype=float)
    ct = obs["ct"].astype(str).to_numpy()
    src = obs["src"].astype(str).to_numpy()
    C_base = np.hstack([pd.get_dummies(ct, dtype=float).to_numpy(),
                        pd.get_dummies(src, dtype=float).to_numpy(),
                        np.ones((len(obs), 1))])
    # 分层掩码（固定，逐次复用；加权 rho 仅 TMS_kidney，同 68b 汇总口径）
    strata = []
    for c in pd.unique(ct[src == "TMS_kidney"]):
        m_mask = (src == "TMS_kidney") & (ct == c)
        if m_mask.sum() >= STRAT_MIN_N:
            strata.append((m_mask, c))
    rho0 = asig_weighted_rho(m_frozen, Xd, C_base, age, ct, src, strata)
    print(f"冻结 M 坐标 → A-500 分层加权 rho = {rho0:.4f}"
          f"（68b 已发表 0.270）")
    rows = [{"condition": "frozen_M_coords", "sigma": None, "draw": 0,
             "weighted_rho": round(rho0, 4)}]
    sd_m = m_frozen.std(axis=0, ddof=1)
    rng = np.random.default_rng(1)
    for sig in ASIG_SIGMAS:
        vals = []
        for d in range(N_ASIG):
            mp = m_frozen + rng.normal(0.0, sig * sd_m, m_frozen.shape)
            r = asig_weighted_rho(mp, Xd, C_base, age, ct, src, strata)
            rows.append({"condition": f"M_coord_noise(sigma={sig}xSD)",
                         "sigma": sig, "draw": d + 1,
                         "weighted_rho": round(r, 4)})
            vals.append(r)
        print(f"A-500 波动 σ={sig}: median={np.median(vals):.4f}, "
              f"range=[{min(vals):.4f}, {max(vals):.4f}]")
    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\m3_seed_stability_asig_rho.csv", index=False)
    summ = (df.groupby("condition", observed=True)["weighted_rho"]
            .agg(["count", "median", "min", "max", "std"]).round(4))
    summ.to_csv(rf"{RES}\m3_seed_stability_asig_rho_summary.csv")
    print(summ.to_string())


def main():
    t0 = time.time()
    a, model, lat, age, ct = load_train_latent()
    perturbation_analysis(a, model, lat, age)
    del model, lat, a
    gc.collect()
    asig_fluctuation()
    print(f"总耗时 {(time.time()-t0)/60:.1f} min")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "retrain-seed":
        # 复用 retrain 分支（同文件早期版本的独立入口）
        seed = int(sys.argv[2])
        import scvi
        a = ad.read_h5ad(TRAIN_CACHE)
        print(f"trainset: {a.shape}")
        scvi.settings.seed = seed
        scvi.model.SCVI.setup_anndata(a, layer="counts",
                                      batch_key="dataset",
                                      categorical_covariate_keys=["ct"])
        model = scvi.model.SCVI(a, n_latent=15)
        t0 = time.time()
        model.train(max_epochs=200, early_stopping=True,
                    enable_progress_bar=False)
        wall = time.time() - t0
        # 持久化重训模型（同口径编码 dualaxis / A-500 重选需要；73d 复用）
        model_dir_s = rf"{DIR}\models\m3_retrain_seed{seed}"
        model.save(model_dir_s, overwrite=True)
        print(f"模型已保存: {model_dir_s}")
        epochs = float(model.trainer.current_epoch)
        lat_r = np.asarray(model.get_latent_representation(),
                           dtype=np.float64)
        age_r = a.obs["age_num"].to_numpy(dtype=float)
        corr = np.array([np.corrcoef(lat_r[:, j], age_r)[0, 1]
                         for j in range(lat_r.shape[1])])
        top5 = list(np.argsort(-np.abs(corr), kind="stable")[:5])
        print(f"seed {seed}: 训练 {wall/60:.1f} min, epochs={epochs}")
        print(f"corr_age: {np.round(corr, 3).tolist()}")
        print(f"top-5 |corr| dims: {top5}")
        np.savez_compressed(
            rf"{DIR}\data\processed\m3_seed{seed}_retrain_latent.npz",
            latent=lat_r, age_num=age_r, corr_age=corr,
            # 单位修正：wall_min 存分钟（seed0 历史 npz 此键实为秒 8510.79 s
            # = 141.8 min；以 results/*_retrain_summary.csv 为准）
            top5=np.array(top5), wall_min=wall / 60.0, epochs=epochs)
        pd.DataFrame({"dim": range(len(corr)), "corr_age": corr.round(4),
                      "in_top5": [j in top5 for j in range(len(corr))]}
                     ).to_csv(rf"{RES}\m3_seed{seed}_retrain_dims.csv",
                              index=False)
        pd.DataFrame([{"seed": seed, "wall_min": round(wall / 60, 1),
                       "epochs": epochs, "top5_dims": str(top5),
                       "corr_top5": str(np.round(corr[top5], 3).tolist())}]
                     ).to_csv(rf"{RES}\m3_seed{seed}_retrain_summary.csv",
                              index=False)
        print("已存 latent 与 summary。")
    else:
        main()
