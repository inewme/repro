# GSE325735 positive hunt: human fibroblast OSKM/SRSF1 + mouse AAV-SRSF1
import base64, gzip, io, json, os, re, urllib.request, zlib
import numpy as np
import pandas as pd
from scipy import stats

OUT = "/kaggle/working"
os.makedirs(OUT, exist_ok=True)
BLOB = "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"
SIG = json.loads(zlib.decompress(base64.b64decode(BLOB)).decode())

def fetch(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        print("cached", path, os.path.getsize(path)); return path
    print("fetch", url)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=300) as r, open(path, "wb") as f:
        while True:
            chunk = r.read(1024 * 1024)
            if not chunk: break
            f.write(chunk)
    print("saved", path, os.path.getsize(path))
    return path

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325735"
urls = {
    "human_counts": BASE + "/suppl/GSE325735_human_raw_counts.txt.gz",
    "mouse_counts": BASE + "/suppl/GSE325735_mouse_raw_counts.txt.gz",
    "sm_gpl18573": BASE + "/matrix/GSE325735-GPL18573_series_matrix.txt.gz",
    "sm_gpl24676": BASE + "/matrix/GSE325735-GPL24676_series_matrix.txt.gz",
    "sm_gpl34284": BASE + "/matrix/GSE325735-GPL34284_series_matrix.txt.gz",
    "sm_gpl34290": BASE + "/matrix/GSE325735-GPL34290_series_matrix.txt.gz",
    "human_info": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "mouse_info": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz",
}
os.makedirs("/tmp/gse325735_cache", exist_ok=True)
paths = {}
for k, u in urls.items():
    paths[k] = fetch(u, os.path.join("/tmp/gse325735_cache", os.path.basename(u)))

# ---- metadata parsing ----
records = []
for key in ["sm_gpl18573", "sm_gpl24676", "sm_gpl34284", "sm_gpl34290"]:
    p = paths[key]
    descs, header, char_rows = [], {}, []
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("!Sample_"): continue
            parts = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            k, vals = parts[0], parts[1:]
            if k == "!Sample_description": descs.append(vals)
            elif k == "!Sample_characteristics_ch1": char_rows.append(vals)
            else: header[k] = vals
    n = len(header["!Sample_geo_accession"])
    cols = {k: header[k] for k in ["!Sample_geo_accession", "!Sample_title", "!Sample_platform_id", "!Sample_organism_ch1"] if k in header}
    for row in descs:
        if len(row) != n: continue
        if any(str(x).startswith("Library name") for x in row[:5]):
            cols["library_name"] = [str(x).replace("Library name:", "").strip() for x in row]
        else:
            cols["donor_passage"] = row
    df = pd.DataFrame(cols)
    for row in char_rows:
        if len(row) != n: continue
        prefixes = [x.split(":", 1)[0].strip() if ":" in x else "" for x in row[:5]]
        name = prefixes[0] if prefixes and all(prefixes[0] == x for x in prefixes) else "char"
        df[name] = [x.split(":", 1)[1].strip() if ":" in x else x for x in row]
    df["matrix_file"] = key
    records.append(df)
meta = pd.concat(records, ignore_index=True)
print("meta shape", meta.shape, meta.columns.tolist())
meta["library_name"] = meta["library_name"].astype(str)
# donor age/passage parse
def parse_dp(x):
    age = np.nan; pas = np.nan
    m = re.search(r"Donor age\s+(\d+)", str(x))
    if m: age = float(m.group(1))
    m = re.search(r"Passage\s+(\d+)", str(x))
    if m: pas = float(m.group(1))
    return pd.Series({"donor_age": age, "passage": pas})
meta[["donor_age", "passage"]] = meta["donor_passage"].apply(parse_dp)
# treatment split
def split_treat(x):
    x = str(x)
    if "," in x:
        d, rest = x.split(",", 1)
        return pd.Series({"dose": d.strip(), "duration": rest.strip()})
    return pd.Series({"dose": x.strip(), "duration": ""})
meta[["dose", "duration"]] = meta["treatment"].apply(split_treat)

# ---- Ensembl -> symbol ----
def load_map(path):
    m = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        next(f, None)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6: continue
            sym = parts[2]; xrefs = parts[5]
            for eid in re.findall(r"Ensembl:((?:ENS[A-Z]*G)\d+)", xrefs):
                m.setdefault(eid, sym)
    print("ens map size", len(m), "example", list(m.items())[:2])
    return m

def score_matrix(counts_path, map_path, upper=True):
    print("loading counts", counts_path)
    df = pd.read_csv(counts_path, sep="\t", index_col=0)
    print("raw shape", df.shape, "cols head", list(df.columns[:5]))
    emap = load_map(map_path)
    base_ids = pd.Series(df.index.astype(str)).str.split(".").str[0]
    syms = base_ids.map(emap).values
    df["__sym__"] = syms
    df = df[df["__sym__"].notna() & (df["__sym__"] != "")]
    # aggregate duplicate symbols by sum
    df = df.groupby("__sym__").sum()
    df.index = df.index.astype(str)
    print("mapped shape", df.shape, "index head", list(df.index[:5]))
    X = df.astype(np.float32)
    tot = X.sum(axis=0).replace(0, np.nan)
    X = np.log1p(X.div(tot, axis=1) * 1e6)
    # block-wise z for selected genes only
    def zsub(genes, upper=True):
        lookup = {g.upper(): g for g in X.index} if upper else {g: g for g in X.index}
        hits = []
        for g in genes:
            gg = g.upper() if upper else g
            if gg in lookup: hits.append(lookup[gg])
        if not hits:
            return None, 0
        sub = X.loc[hits]
        mu = sub.mean(axis=1)
        sd = sub.std(axis=1, ddof=0).replace(0, np.nan)
        Z = sub.sub(mu, axis=0).div(sd, axis=0)
        return Z, len(hits)
    Z_aup, n_aup = zsub(SIG["a_up"]); Z_adn, n_adn = zsub(SIG["a_dn"])
    Z_kup, n_kup = zsub(SIG["k_up"]); Z_kdn, n_kdn = zsub(SIG["k_dn"])
    Z_mimm, n_mimm = zsub(SIG["m_imm"]); Z_mmat, n_mmat = zsub(SIG["m_mat"])
    Z_own, n_own = zsub(SIG["fibro_own"], upper=upper)
    Z_prog, n_prog = zsub(SIG["pluri"] + SIG["prog_extra"], upper=upper)
    out = pd.DataFrame(index=X.columns)
    out["A_pan"] = (Z_aup.mean(axis=0) if Z_aup is not None else 0) - (Z_adn.mean(axis=0) if Z_adn is not None else 0)
    out["A_kid"] = (Z_kup.mean(axis=0) if Z_kup is not None else 0) - (Z_kdn.mean(axis=0) if Z_kdn is not None else 0)
    out["Mmat"] = (Z_mmat.mean(axis=0) if Z_mmat is not None else 0) - (Z_mimm.mean(axis=0) if Z_mimm is not None else 0)
    out["own"] = Z_own.mean(axis=0) if Z_own is not None else np.nan
    out["prog"] = Z_prog.mean(axis=0) if Z_prog is not None else np.nan
    hits = dict(a_up=n_aup, a_dn=n_adn, k_up=n_kup, k_dn=n_kdn, m_imm=n_mimm, m_mat=n_mmat, own=n_own, prog=n_prog)
    print("hits", hits)
    return out, hits

human_scores, human_hits = score_matrix(paths["human_counts"], paths["human_info"], upper=True)
mouse_scores, mouse_hits = score_matrix(paths["mouse_counts"], paths["mouse_info"], upper=False)

# merge human
hmeta = meta[meta["!Sample_organism_ch1"] == "Homo sapiens"].copy()
hmeta = hmeta.set_index("library_name")
common = [c for c in human_scores.index if c in hmeta.index]
print("human matched", len(common), "of", len(human_scores), "meta", len(hmeta))
hs = human_scores.loc[common].join(hmeta, how="left")
hs.to_csv(os.path.join(OUT, "gse325735_human_scores.csv"))
mmeta = meta[meta["!Sample_organism_ch1"] == "Mus musculus"].copy().set_index("library_name")
common_m = [c for c in mouse_scores.index if c in mmeta.index]
print("mouse matched", len(common_m), "of", len(mouse_scores), "meta", len(mmeta))
ms = mouse_scores.loc[common_m].join(mmeta, how="left")
ms.to_csv(os.path.join(OUT, "gse325735_mouse_scores.csv"))

# ---- human analyses ----
lines = []
# donor age validation in WT fibroblasts
wt = hs[(hs["genotype"] == "WT") & (hs["cell type"].astype(str).str.contains("Fibroblast", case=False, na=False)) & (hs["treatment"] == "NT")].copy()
print("WT fibroblast rows", len(wt), wt["donor_age"].dropna().unique())
for score in ["A_pan", "A_kid", "Mmat"]:
    sub = wt.dropna(subset=["donor_age", score])
    if len(sub) >= 4 and sub["donor_age"].nunique() >= 3:
        rho, p = stats.spearmanr(sub["donor_age"], sub[score])
        print(f"WT donor_age vs {score}: n={len(sub)} rho={rho:.3f} p={p:.4g}")

# matched 3days arms
for geno in ["OSKM", "SRSF1"]:
    rows = []
    tr = hs[(hs["genotype"] == geno) & (hs["duration"] == "3days")].copy()
    for (line, dose), g in tr.groupby(["cell line", "dose"]):
        ctrl = hs[(hs["genotype"] == "mTagBFP2") & (hs["cell line"] == line) & (hs["dose"] == dose) & (hs["duration"] == "3days")]
        if len(g) == 0 or len(ctrl) == 0:
            continue
        d = {"genotype": geno, "line": line, "dose": dose, "n_treat": len(g), "n_ctrl": len(ctrl),
             "donor_age": g["donor_age"].iloc[0], "passage_treat": g["passage"].iloc[0], "passage_ctrl": ctrl["passage"].iloc[0]}
        for s in ["A_pan", "A_kid", "Mmat", "own", "prog"]:
            d[s + "_treat"] = g[s].mean(); d[s + "_ctrl"] = ctrl[s].mean(); d["d_" + s] = d[s + "_treat"] - d[s + "_ctrl"]
        rows.append(d)
    if not rows:
        print("no contrasts for", geno); continue
    dfc = pd.DataFrame(rows)
    # identity cost per line+dose
    glob_own_sd = hs.loc[hs["genotype"] == "mTagBFP2", "own"].std(ddof=1)
    glob_prog_sd = hs.loc[hs["genotype"] == "mTagBFP2", "prog"].std(ddof=1)
    def idcost(row):
        ctrl = hs[(hs["genotype"] == "mTagBFP2") & (hs["cell line"] == row["line"]) & (hs["dose"] == row["dose"]) & (hs["duration"] == "3days")]
        sd_own = ctrl["own"].std(ddof=1) if len(ctrl) >= 2 else glob_own_sd
        sd_prog = ctrl["prog"].std(ddof=1) if len(ctrl) >= 2 else glob_prog_sd
        sd_own = sd_own if (pd.notna(sd_own) and sd_own > 0) else glob_own_sd
        sd_prog = sd_prog if (pd.notna(sd_prog) and sd_prog > 0) else glob_prog_sd
        own_loss = max(0.0, (row["own_ctrl"] - row["own_treat"]) / sd_own)
        prog_gain = max(0.0, (row["prog_treat"] - row["prog_ctrl"]) / sd_prog)
        return max(own_loss, prog_gain)
    dfc["identity_cost"] = dfc.apply(idcost, axis=1)
    dfc.to_csv(os.path.join(OUT, f"gse325735_human_{geno}_contrasts.csv"), index=False)
    print(f"\n=== {geno} 3days matched contrasts ===")
    print(dfc.to_string(index=False))
    # line-level average across doses
    line_df = dfc.groupby("line")[["d_A_pan", "d_A_kid", "d_Mmat", "identity_cost"]].mean().reset_index()
    line_df["donor_age"] = dfc.groupby("line")["donor_age"].first().values
    line_df.to_csv(os.path.join(OUT, f"gse325735_human_{geno}_line_level.csv"), index=False)
    print("line-level:")
    print(line_df.to_string(index=False))
    for s in ["d_A_pan", "d_A_kid", "d_Mmat", "identity_cost"]:
        vals = line_df[s].dropna().values
        if len(vals) >= 2:
            t, p = stats.ttest_1samp(vals, 0.0)
            n_pos = int((vals > 0).sum()); n_neg = int((vals < 0).sum())
            print(f"{geno} line-level {s}: mean={vals.mean():.4f} sd={vals.std(ddof=1):.4f} t={t:.3f} p={p:.4g} n_lines={len(vals)} pos={n_pos} neg={n_neg}")
    # sign test for A
    for s in ["d_A_pan", "d_A_kid"]:
        vals = line_df[s].dropna().values
        if len(vals) >= 2:
            n_neg = int((vals < 0).sum())
            p_sign = stats.binomtest(n_neg, len(vals), 0.5, alternative="greater").pvalue
            print(f"{geno} sign test {s} youngward (neg): {n_neg}/{len(vals)} p={p_sign:.4g}")

# time-course descriptive for OSKM/SRSF1
for geno in ["OSKM", "SRSF1"]:
    tr = hs[(hs["genotype"] == geno) & (hs["duration"] != "3days")].copy()
    rows = []
    for (line, dose, dur), g in tr.groupby(["cell line", "dose", "duration"]):
        ctrl = hs[(hs["genotype"] == "mTagBFP2") & (hs["cell line"] == line) & (hs["dose"] == dose) & (hs["duration"] == dur)]
        if len(ctrl) == 0: continue
        rows.append({"genotype": geno, "line": line, "dose": dose, "duration": dur, "n_treat": len(g), "n_ctrl": len(ctrl),
                     "d_A_pan": g["A_pan"].mean() - ctrl["A_pan"].mean(),
                     "d_A_kid": g["A_kid"].mean() - ctrl["A_kid"].mean(),
                     "d_Mmat": g["Mmat"].mean() - ctrl["Mmat"].mean(),
                     "d_own": g["own"].mean() - ctrl["own"].mean(),
                     "d_prog": g["prog"].mean() - ctrl["prog"].mean()})
    if rows:
        pd.DataFrame(rows).to_csv(os.path.join(OUT, f"gse325735_human_{geno}_timecourse.csv"), index=False)

# ---- mouse analysis ----
ms["tissue"] = ms["!Sample_title"].astype(str).str.extract(r"from (Brain|Heart|Liver|Spleen)", expand=False)
ms["mouse_id"] = ms["!Sample_title"].astype(str).str.extract(r"(Mouse#\d+)", expand=False)
print("\n=== mouse summary ===")
for tissue in ["Brain", "Heart", "Liver", "Spleen"]:
    sub = ms[ms["tissue"] == tissue]
    for s in ["A_pan", "A_kid", "Mmat"]:
        g = sub.loc[sub["genotype"] == "GFP", s].dropna().values
        r = sub.loc[sub["genotype"] == "SRSF1", s].dropna().values
        if len(g) >= 2 and len(r) >= 2:
            t, p = stats.ttest_ind(r, g, equal_var=False)
            print(f"{tissue} {s}: GFP={g.mean():.4f} SRSF1={r.mean():.4f} d={r.mean()-g.mean():.4f} p={p:.4g} n={len(r)}vs{len(g)}")
        else:
            print(f"{tissue} {s}: insufficient n {len(g)} {len(r)}")
print("DONE")
