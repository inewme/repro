"""task36 阶段1：PNAS 2025 单 TF perturb-seq —— schema 发现（机械性）。
只打印结构，不做生物学结论。预注册
results/preregistered_pnas2025_perturbseq.md。
"""
import json, os, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "pyreadr", "h5py"], check=False)
import numpy as np
import pandas as pd
import urllib.request

W = "/kaggle/working"
os.makedirs(f"{W}/fs", exist_ok=True)


def fetch_json(url):
    req = urllib.request.Request(
        url, headers={"User-Agent": "Mozilla/5.0 (X11; Linux x86_64)"})
    return json.load(urllib.request.urlopen(req, timeout=120))


plans = []
for aid in ["30898748", "30899018"]:
    try:
        d = fetch_json(f"https://api.figshare.com/v2/articles/{aid}")
    except Exception as e:
        print("META FAIL", aid, repr(e), flush=True)
        continue
    print("== ARTICLE", aid, "|", d.get("title"), flush=True)
    desc = (d.get("description") or "")[:500].replace("\n", " ")
    print("   desc:", desc, flush=True)
    for f in d.get("files", []):
        dst = f"{W}/fs/{f['name']}"
        print("  FILE", f["name"], f["size"], flush=True)
        if f["size"] > 15 * (1 << 30):
            print("   -> SKIP (>15GB)", flush=True)
            continue
        if not (os.path.exists(dst) and os.path.getsize(dst) == f["size"]):
            subprocess.run(["curl", "-sS", "-L", "--retry", "8", "-o", dst,
                            f["download_url"]], check=False)
        ok = os.path.exists(dst) and os.path.getsize(dst) > 0
        print("   ->", os.path.getsize(dst) if ok else "FAIL", flush=True)
        if ok:
            plans.append((aid, dst, f["name"]))


def peek(path):
    ext = path.lower()
    try:
        if ext.endswith(".h5ad"):
            import anndata as ad
            a = ad.read_h5ad(path)
            print("  h5ad:", a, flush=True)
            for c in a.obs.columns:
                u = a.obs[c].astype(str)
                if u.nunique() <= 40:
                    print("   obs", c, dict(u.value_counts().head(40)), flush=True)
                else:
                    print("   obs", c, "nuniq", u.nunique(),
                          "ex", u.iloc[:5].tolist(), flush=True)
            print("   n_var", a.n_var, "var head",
                  a.var_names[:10].tolist(), flush=True)
            frac = float(np.mean([g.isupper() for g in a.var_names[:1000]]))
            print("   upper_frac(first1000)", round(frac, 3), flush=True)
        elif ext.endswith(".h5"):
            import h5py
            with h5py.File(path, "r") as f:
                print("  h5 keys", list(f.keys()), flush=True)
        elif ext.endswith(".rds"):
            import pyreadr
            for k, v in pyreadr.read_r(path).items():
                cols = v.columns.tolist()[:40] if hasattr(v, "columns") else "-"
                print("  rds", k, v.shape, "cols", cols, flush=True)
        elif ext.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz",
                           ".txt", ".txt.gz")):
            sep = "\t" if (".tsv" in ext or ".txt" in ext) else ","
            head = pd.read_csv(path, sep=sep, nrows=3)
            print("  tabular cols(head3):", head.columns.tolist()[:50], flush=True)
            for c in head.columns:
                if head[c].dtype == object:
                    print("   obj col", c, "ex", head[c].tolist()[:3], flush=True)
        else:
            print("  unknown ext, bytes:", open(path, "rb").read(120), flush=True)
    except Exception as e:
        print("  peek fail:", repr(e), flush=True)


for aid, dst, name in plans:
    print("== PEEK", aid, name, flush=True)
    peek(dst)
    print(flush=True)
print("STAGE1 DONE", flush=True)
