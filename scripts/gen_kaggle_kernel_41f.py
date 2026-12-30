"""生成②冻结 kernel（task41-frozen：GSE176206 老年×SOKM 2×2 冻结分析）。
预注册 results/preregistered_gse176206_aged_sokm.md。
"""
import json

DIR = r"D:\code\bioinformatics\repro"
import pandas as pd

pan = pd.read_csv(rf"{DIR}\results\panorgan_core_shell.csv", index_col=0)
core = pan[pan["status"] == "core"]
UP_CORE = list(core[core["direction"] == "up"].index)
DN_CORE = list(core[core["direction"] == "dn"].index)
brain = pd.read_csv(rf"{DIR}\results\brain_aging_signature.csv", index_col=0)["rho_resid_age"]
UP_B = list(brain.sort_values(ascending=False).head(500).index)
DN_B = list(brain.sort_values().head(500).index)

MARKERS = ["Adipoq", "Plin1", "Lpl", "Pparg", "Cebpa", "Hoxc10",
           "Myod1", "Myog", "Col11a1", "Prrx1"]

SCRIPT_41F = '''"""task41 冻结：GSE176206 老年×SOKM 2×2（预注册 results/preregistered_gse176206_aged_sokm.md）。
adipo + msc 两谱系；log1p_cpm 层直接打分；复合判读（老年 RESET + 年轻无重置）。
"""
import gzip, os, shutil, subprocess, sys, time, urllib.request, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "numpy", "pandas", "scipy", "h5py"], check=False)
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import mannwhitneyu

UP_CORE = {UP_CORE_JSON}
DN_CORE = {DN_CORE_JSON}
UP_B = {UP_B_JSON}
DN_B = {DN_B_JSON}
MARKERS = {MARKERS_JSON}

FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176206/suppl/"


def dl(url, dst):
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=1800) as r, open(dst, "wb") as f:
                shutil.copyfileobj(r, f, 1024 * 1024 * 8)
            return
        except Exception as e:
            print(f"DL retry {i+1}: {type(e).__name__}", flush=True)
            time.sleep(10 * (i + 1))
    raise RuntimeError("download failed")


def dec(arr):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def idx_key(f, group):
    for k in ["_index", "index", "index_0", "barcode", "gene"]:
        if f"{group}/{k}" in f:
            return k
    raise KeyError(f"no index key in {group}: {list(f[group].keys())}")


def analyze(fname, at_col, state_col, extra_cols, out_prefix):
    gzp = f"/tmp/{fname}"
    print(f"==== {fname} ====", flush=True)
    dl(FTP + fname, gzp)
    dst = gzp[:-3]
    with gzip.open(gzp, "rb") as fi, open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo, 1024 * 1024 * 8)
    os.remove(gzp)
    with h5py.File(dst, "r") as f:
        ok_, vk_ = idx_key(f, "obs"), idx_key(f, "var")
        print("index keys:", ok_, vk_, flush=True)
        barcodes = dec(f[f"obs/{ok_}"][:])
        genes = pd.Index(dec(f[f"var/{vk_}"][:]))
        cats_at = dec(f[f"obs/__categories/{at_col}"][:])
        at = np.array(cats_at)[f[f"obs/{at_col}"][:]]
        cats_st = dec(f[f"obs/__categories/{state_col}"][:])
        st = np.array(cats_st)[f[f"obs/{state_col}"][:]]
        extra = {}
        for c in extra_cols:
            try:
                cat_path = f"obs/__categories/{c}"
                if cat_path in f and f[f"obs/{c}"].dtype == np.int8:
                    extra[c] = np.array(dec(f[cat_path][:]))[f[f"obs/{c}"][:]]
                else:
                    extra[c] = f[f"obs/{c}"][:]
            except Exception as e:
                print(f"DISC extra col {c}: FAILED {type(e).__name__} {e}",
                      flush=True)
                extra[c] = np.full(len(barcodes), "", dtype=object)
        Xg = f["layers/log1p_cpm"]
        shape = (len(genes), len(barcodes))  # 该 h5ad 无根级 shape 数据集
        X = sp.csc_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]),
                          shape=(int(shape[0]), int(shape[1])))
        print("layer shape genes x cells:", X.shape, flush=True)
    # 无条件去重：原始名重复与 upper 映射碰撞都保留首次出现（机械性）
    m = np.ones(len(genes), dtype=bool)
    if not genes.is_unique:
        m &= ~np.asarray(genes.duplicated(keep="first"))
        print("GENE dup:", int((~m).sum()), "exact dups dropped", flush=True)
    gu0 = genes.str.upper()
    if not gu0.is_unique:
        m2 = ~np.asarray(gu0.duplicated(keep="first"))
        print("GENE upper-collapse: kept", int(m2.sum()), flush=True)
        m = m & m2
    X = X[m, :]
    genes = genes[m]
    gu = genes.str.upper()
    print("panel index final n:", len(gu), "unique:", gu.is_unique, flush=True)

    def panel_idx(panel, name):
        idx = gu.get_indexer(pd.Index([g.upper() for g in panel]))
        idx = idx[idx >= 0]
        print(f"SIG {name}: overlap {len(idx)}/{len(panel)}", flush=True)
        return idx

    up_idx, dn_idx = panel_idx(UP_CORE, "UP_core"), panel_idx(DN_CORE, "DN_core")
    ub_idx, db_idx = panel_idx(UP_B, "UP_brain"), panel_idx(DN_B, "DN_brain")

    def zscore_cols(idx):
        sub = X[idx, :].T.toarray().astype(np.float32)  # cells x genes
        mu, sd = sub.mean(0), sub.std(0) + 1e-12
        return ((sub - mu) / sd).mean(1)

    A_core = zscore_cols(up_idx) - zscore_cols(dn_idx)
    A_brain = zscore_cols(ub_idx) - zscore_cols(db_idx)
    # 身份 marker 条件均值（log1p_cpm 原值）
    mk_idx = [genes.get_loc(g) if g in genes else (gu.get_loc(g.upper())
              if g.upper() in gu else None) for g in MARKERS]
    mk_vals = {}
    for g, j in zip(MARKERS, mk_idx):
        if j is not None:
            mk_vals[g] = np.asarray(X[j, :].todense()).ravel()

    df = pd.DataFrame({"barcode": barcodes, "age_treatment": at,
                       "state": st, "A_core": A_core, "A_brain": A_brain})
    for c, v in extra.items():
        df[c] = v
    for g, v in mk_vals.items():
        df["mk_" + g] = v
    df.to_csv(f"/kaggle/working/{out_prefix}_cell_level.csv", index=False)
    print("GROUP counts:", df["age_treatment"].value_counts().to_dict(), flush=True)

    def verdict(delta, p):
        if delta < 0 and p < 0.05 and abs(delta) >= 0.05:
            return "RESET"
        if delta < 0 and p < 0.05:
            return "WEAK-RESET"
        return "NO-RESET"

    rows = []
    for age in ["Aged", "Young"]:
        tg_ = df[df["age_treatment"].str.contains(age)
                 & df["age_treatment"].str.contains("Tg-|NegCtrl")]["A_core"].to_numpy()
        tgP = df[df["age_treatment"].str.contains(age)
                 & df["age_treatment"].str.contains("Tg+|Tg_Dox")]["A_core"].to_numpy()
        if len(tg_) < 50 or len(tgP) < 50:
            print(f"MAIN {age}: low n={len(tg_)}v{len(tgP)}", flush=True)
            continue
        _, p = mannwhitneyu(tgP, tg_, alternative="two-sided")
        d = float(np.median(tgP) - np.median(tg_))
        v = verdict(d, p)
        rows.append({"age": age, "d_med": round(d, 4), "p": float(p), "verdict": v})
        print(f"MAIN {age} Tg+ vs Tg-: dA={d:+.4f} p={p:.3g} -> {v}", flush=True)
    d_ad = next((r for r in rows if r["age"] == "Aged"), None)
    d_yg = next((r for r in rows if r["age"] == "Young"), None)
    if d_ad and d_yg:
        if d_ad["verdict"] == "RESET" and not (d_yg["p"] < 0.05 and d_yg["d_med"] < 0):
            comp = "FULL-SUPPORT(需要漂移底物)"
        elif d_ad["verdict"] == "RESET" and (d_yg["p"] < 0.05 and d_yg["d_med"] < 0):
            comp = "SUBSTRATE-INDEPENDENT(普遍效应)"
        elif d_ad["verdict"] in ("WEAK-RESET", "NO-RESET") and d_yg["d_med"] >= 0:
            comp = "NO-RESET-AGED(与task37平行，如实)"
        else:
            comp = "MIXED(如实)"
        print(f"PREREG COMPOSITE [{out_prefix}]: {comp}", flush=True)
    # 重编程亚群 vs baseline
    rep_mask = df["state"].str.contains("reprogramming", case=False)
    if rep_mask.sum() > 100:
        base_key = "adipogenic" if "adipogenic" in df["state"].values else "baseline"
        base = df[df["state"].str.contains(base_key)]["A_core"].to_numpy()
        rep = df[rep_mask]["A_core"].to_numpy()
        _, p2 = mannwhitneyu(rep, base, alternative="two-sided")
        print(f"SUB rep vs baseline: dA={np.median(rep)-np.median(base):+.4f} "
              f"p={p2:.3g} (n={len(rep)}v{len(base)})", flush=True)
    # marker 条件均值
    mk_rows = []
    for age in ["Aged", "Young"]:
        for mk, v in mk_vals.items():
            m = df["age_treatment"].str.contains(age)
            neg = df[m & df["age_treatment"].str.contains("Tg-|NegCtrl")]["mk_" + mk]
            pos = df[m & df["age_treatment"].str.contains("Tg+|Tg_Dox")]["mk_" + mk]
            if len(neg) < 50 or len(pos) < 50:
                continue
            mk_rows.append({"age": age, "marker": mk,
                            "mean_Tg-": round(float(neg.mean()), 4),
                            "mean_Tg+": round(float(pos.mean()), 4),
                            "delta": round(float(pos.mean() - neg.mean()), 4)})
    mk_tab = pd.DataFrame(mk_rows)
    if len(mk_tab):
        print(mk_tab.to_string(), flush=True)
        mk_tab.to_csv(f"/kaggle/working/{out_prefix}_markers.csv", index=False)
    # animal 层（如有）
    if "animal" in df.columns:
        print("ANIMAL medians:", df.groupby("animal")["A_core"].median().round(4).to_dict(), flush=True)
    os.remove(dst)
    print("removed tmp", flush=True)
    return df


analyze("GSE176206_adipo_sokm.h5ad.gz", "age_treatment", "state",
        ["sample", "batch", "full_state"], "task41_adipo")
analyze("GSE176206_msc_sokm.h5ad.gz", "age_treatment", "state",
        ["sample", "animal", "multiseq_derived_treatment"], "task41_msc")
print("DONE", flush=True)
'''

SCRIPT_41F = (SCRIPT_41F.replace("{UP_CORE_JSON}", json.dumps(UP_CORE))
                         .replace("{DN_CORE_JSON}", json.dumps(DN_CORE))
                         .replace("{UP_B_JSON}", json.dumps(UP_B))
                         .replace("{DN_B_JSON}", json.dumps(DN_B))
                         .replace("{MARKERS_JSON}", json.dumps(MARKERS)))

open(rf"{DIR}\kaggle_kernel\task41_frozen\task41_frozen.py", "w",
     encoding="utf-8").write(SCRIPT_41F)
print("generated ok")
