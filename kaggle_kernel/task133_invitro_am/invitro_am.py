# -*- coding: utf-8 -*-
"""In-vitro A/M replay: GSE246954 (chemical 2c/7c, bulk RNA) and
GSE176206 (SOKM, scRNA adipo/MSC). Exploratory, not P23 validation."""
import base64, gzip, io, json, os, re, sys, time
import numpy as np
import pandas as pd
from scipy import stats
import urllib.request

W = "/kaggle/working"
BLOB = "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"
sigs = json.loads(gzip.decompress(base64.b64decode(BLOB)).decode())

def fetch(url, path, expected=None):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        if expected is None or os.path.getsize(path) == expected:
            return
    pos = os.path.getsize(path) if os.path.exists(path) else 0
    while True:
        hdr = {"Range": f"bytes={pos}-"} if pos else {}
        req = urllib.request.Request(url, headers=hdr)
        with urllib.request.urlopen(req, timeout=300) as r:
            with open(path, "ab" if pos else "wb") as f:
                while True:
                    b = r.read(1 << 22)
                    if not b:
                        break
                    f.write(b)
                    pos += len(b)
        if expected is None or pos >= expected:
            break
        print("  resume at", pos, flush=True)
    return

def score_matrix(expr, upper=True):
    """genes x samples -> A_pan, A_kid, Mmat, Mimm; z per gene."""
    E = expr.astype(float).copy()
    if np.nanmax(E.to_numpy()) > 100:
        E = np.log2(E + 1.0)
    mu = E.mean(axis=1)
    sd = E.std(axis=1, ddof=0).replace(0, np.nan)
    Z = E.sub(mu, axis=0).div(sd, axis=0)
    idx = list(Z.index)
    lookup = {g.upper(): g for g in idx} if upper else {g: g for g in idx}
    def pick(gs):
        return [lookup[g.upper()] for g in gs if g.upper() in lookup]
    out = pd.DataFrame(index=Z.columns)
    sets = {k: pick(v) for k, v in sigs.items()}
    out["A_pan"] = Z.loc[sets["a_pan_up"]].mean() - Z.loc[sets["a_pan_dn"]].mean()
    out["A_kid"] = Z.loc[sets["a_kid_up"]].mean() - Z.loc[sets["a_kid_dn"]].mean()
    out["Mmat"] = Z.loc[sets["m_mat"]].mean() - Z.loc[sets["m_imm"]].mean()
    out["Mimm"] = Z.loc[sets["m_imm"]].mean()
    hits = {k: len(v) for k, v in sets.items()}
    return out, hits

# ================= A. GSE246954 bulk chemical reprogramming =================
print("=== GSE246954 ===", flush=True)
D = "/tmp/gse246954"; os.makedirs(D, exist_ok=True)
cnt_p = f"{D}/GSE246954_raw_genecounts.xls.gz"
mat_p = f"{D}/GSE246954_series_matrix.txt.gz"
try:
    fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246954/suppl/GSE246954_raw_genecounts.xls.gz", cnt_p)
    fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246954/matrix/GSE246954_series_matrix.txt.gz", mat_p)
    print("sizes", os.path.getsize(cnt_p), os.path.getsize(mat_p), flush=True)
    # inspect first bytes
    with gzip.open(cnt_p, "rt", errors="ignore") as f:
        head = [next(f).rstrip("\n") for _ in range(3)]
    print("COUNT HEAD:", [h[:200] for h in head], flush=True)
    sep = "\t" if "\t" in head[0] else ","
    # find header row: first line with sample names (20mo etc.)
    with gzip.open(cnt_p, "rt", errors="ignore") as f:
        lines = [next(f).rstrip("\n") for _ in range(8)]
    hdr_i = 0
    for i, ln in enumerate(lines):
        if ("20mo" in ln or "4mo" in ln) and ("7c" in ln or "2c" in ln or "untreated" in ln):
            hdr_i = i; break
    print("header row idx", hdr_i, lines[hdr_i][:200], flush=True)
    df = pd.read_csv(cnt_p, sep=sep, skiprows=hdr_i, index_col=0)
    print("count shape", df.shape, "cols", list(df.columns)[:8], flush=True)
    # metadata from series matrix
    txt = gzip.open(mat_p, "rt", errors="ignore").read()
    titles = [x.strip('"') for x in re.search(r"!Sample_title\t(.*)", txt).group(1).split("\t")]
    chars = [x.strip('"') for x in re.search(r"!Sample_characteristics_ch1\t(.*)", txt).group(1).split("\t")]
    print("meta titles", len(titles), titles[:6], flush=True)
    # map columns: titles order vs count columns; print all titles
    for i, (t, c) in enumerate(zip(titles, chars)):
        print(i, t, "|", c, flush=True)
    # align count columns by sample name? likely columns are GSM or sample ids; use order if count columns match title tokens
    # try to match columns to titles via order after first column; if count columns are GSM, use titles order
    cols = list(df.columns)
    # Build metadata by matching condition tokens in column names if possible
    # fallback: assume count columns correspond to GSM order from series matrix
    gsms = re.search(r"!Sample_geo_accession\t(.*)", txt).group(1).split("\t")
    gsms = [x.strip('"') for x in gsms]
    print("gsm", gsms[:5], "cols", cols[:5], flush=True)
    if set(cols) & set(gsms):
        col_order = [g for g in gsms if g in cols]
    else:
        col_order = cols[:len(titles)]
    meta = pd.DataFrame({"sample": col_order, "title": titles[:len(col_order)]})
    def parse_title(t):
        low = t.lower()
        age = "20mo" if "20mo" in low or "20-month" in low or "20 month" in low else ("4mo" if "4mo" in low or "4-month" in low or "4 month" in low else "?")
        if "7c" in low: trt = "7c"
        elif "2c" in low: trt = "2c"
        elif "untreat" in low or "vehicle" in low or "control" in low: trt = "untreated"
        else: trt = "?"
        return age, trt
    meta[["age", "treat"]] = meta["title"].apply(lambda t: pd.Series(parse_title(t)))
    print(meta.to_string(index=False), flush=True)
    # counts to CPM/log; use all genes
    X = df[col_order].astype(float)
    lib = X.sum(0).replace(0, np.nan)
    X = X.div(lib, axis=1) * 1e6
    scores, hits = score_matrix(X, upper=True)
    print("hits", hits, flush=True)
    out = meta.merge(scores.reset_index().rename(columns={"index": "sample"}), on="sample", how="left")
    out.to_csv(f"{W}/gse246954_scores.csv", index=False)
    # group summary
    rows = []
    for trt in ["2c", "7c"]:
        old_u = out[(out["age"] == "20mo") & (out["treat"] == "untreated")]
        old_t = out[(out["age"] == "20mo") & (out["treat"] == trt)]
        yng_u = out[(out["age"] == "4mo") & (out["treat"] == "untreated")]
        for col in ["A_pan", "A_kid", "Mmat", "Mimm"]:
            d_young = yng_u[col].mean() - old_u[col].mean()
            d_trt = old_t[col].mean() - old_u[col].mean()
            R = -d_trt / d_young if abs(d_young) > 1e-9 else np.nan
            p_age = stats.ttest_ind(old_u[col], yng_u[col], equal_var=False).pvalue
            p_trt = stats.ttest_ind(old_t[col], old_u[col], equal_var=False).pvalue
            rows.append({"treatment": trt, "score": col,
                         "young_untreated": round(float(yng_u[col].mean()), 4),
                         "old_untreated": round(float(old_u[col].mean()), 4),
                         "old_treated": round(float(old_t[col].mean()), 4),
                         "delta_old_young": round(float(d_young), 4),
                         "delta_treat_old": round(float(d_trt), 4),
                         "R_SM": round(float(R), 3) if np.isfinite(R) else np.nan,
                         "p_age": float(p_age), "p_treat": float(p_trt)})
    summ = pd.DataFrame(rows)
    summ.to_csv(f"{W}/gse246954_summary.csv", index=False)
    print(summ.to_string(index=False), flush=True)
except Exception as e:
    import traceback; traceback.print_exc()

# ================= B. GSE176206 scRNA SOKM =================
print("=== GSE176206 ===", flush=True)
try:
    import anndata as ad
    D2 = "/tmp/gse176206"; os.makedirs(D2, exist_ok=True)
    all_rows = []
    for fn in ["GSE176206_adipo_sokm.h5ad.gz", "GSE176206_msc_sokm.h5ad.gz"]:
        p = f"{D2}/{fn}"
        if not os.path.exists(p) or os.path.getsize(p) < 1000:
            print("downloading", fn, flush=True)
            fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176206/suppl/{fn}", p)
        print(fn, os.path.getsize(p), flush=True)
        # adata read gz
        a = ad.read_h5ad(p)
        print("shape", a.shape, "obs cols", list(a.obs.columns), flush=True)
        print(a.obs.head().to_string(), flush=True)
        # determine age/condition columns
        obs = a.obs.copy()
        age_col = next((c for c in obs.columns if any(k in c.lower() for k in ["age", "young", "old", "condition"])), None)
        print("age_col", age_col, obs[age_col].astype(str).value_counts().head(10) if age_col else None, flush=True)
        # score genes: use raw X if counts; normalize log if needed
        X = a.X
        if hasattr(X, "toarray"):
            X = X.toarray()
        X = np.asarray(X, dtype=np.float32)
        # if max > 100, log2(x+1) before z; if already log, keep
        if X.max() > 100:
            X = np.log2(X + 1.0)
        # gene x cell z (subsample cells to 20k per dataset for speed if huge)
        n = X.shape[0]
        rng = np.random.default_rng(0)
        take = np.arange(n) if n <= 20000 else rng.choice(n, 20000, replace=False)
        Xs = X[take]
        mu = Xs.mean(0); sd = Xs.std(0, ddof=0); sd[sd == 0] = np.nan
        Z = (Xs - mu) / sd
        genes = np.array([str(g).upper() for g in a.var_names])
        gidx = {g: i for i, g in enumerate(genes)}
        def pick(gs):
            return [gidx[g.upper()] for g in gs if g.upper() in gidx]
        sets = {k: pick(v) for k, v in sigs.items()}
        print("hits", {k: len(v) for k, v in sets.items()}, flush=True)
        def score_set(k):
            if not sets[k]: return np.full(len(take), np.nan)
            return Z[:, sets[k]].mean(1)
        scores = pd.DataFrame({
            "A_pan": score_set("a_pan_up") - score_set("a_pan_dn"),
            "A_kid": score_set("a_kid_up") - score_set("a_kid_dn"),
            "Mmat": score_set("m_mat") - score_set("m_imm"),
            "Mimm": score_set("m_imm"),
        })
        obs_t = obs.iloc[take].reset_index(drop=True)
        scores["dataset"] = fn
        for c in obs_t.columns:
            if c.lower() in ["age", "condition", "timepoint", "time", "celltype", "cell_type", "orig.ident", "sample", "treatment"] or "age" in c.lower() or "condition" in c.lower() or "time" in c.lower():
                scores[c] = obs_t[c].astype(str).values
        all_rows.append(scores)
        del a, X, Xs, Z
    if all_rows:
        allc = pd.concat(all_rows, ignore_index=True)
        allc.to_csv(f"{W}/gse176206_cell_scores.csv.gz", index=False, compression="gzip")
        # summarize by dataset × likely grouping columns
        grp_cols = [c for c in ["dataset", "age", "condition", "timepoint", "time", "celltype", "cell_type", "treatment"] if c in allc.columns]
        print("group cols", grp_cols, flush=True)
        if grp_cols:
            g = allc.groupby(grp_cols, observed=True)[["A_pan", "A_kid", "Mmat", "Mimm"]].agg(["mean", "size"]).reset_index()
            g.to_csv(f"{W}/gse176206_group_summary.csv", index=False)
            print(g.to_string(index=False)[:3000], flush=True)
except Exception as e:
    import traceback; traceback.print_exc()
print("DONE", flush=True)
