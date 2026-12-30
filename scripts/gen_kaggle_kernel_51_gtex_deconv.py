# -*- coding: utf-8 -*-
"""生成 task51 GTEx 反卷积 kernel（预注册 R2/R3 GTEx 端，判据已冻结）。

嵌入：S_z marker 并集 + Ā_k + 免疫列 + 46 单元冻结 rho（硬对照）。
打分链 = task44 v4 同款；任何 rho mismatch >1e-8 → FATAL 停判。
输出：gtex_deconv_summary.csv / gtex_deconv_composition.csv.gz /
      gtex_deconv_types.csv / gtex_deconv_verdict.txt
"""
import base64
import csv
import gzip
import io
import json
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task51_gtex_deconv")
OUT = os.path.join(DIR, "results")
os.makedirs(KDIR, exist_ok=True)


def embed(df, index=True):
    buf = io.StringIO()
    df.to_csv(buf, index=index)
    return base64.b64encode(gzip.compress(buf.getvalue().encode(), 6)).decode()


S = pd.read_csv(os.path.join(OUT, "deconv_ref_profiles.csv"), index_col=0)
TS = pd.read_csv(os.path.join(OUT, "deconv_ref_typescore.csv"))
IG = pd.read_csv(os.path.join(OUT, "deconv_ref_immunegroup.csv"))
UNITS = pd.read_csv(os.path.join(OUT, "gtex_tissue_rhos.csv"))

EMB_S = embed(S)
EMB_TS = embed(TS, index=False)
EMB_IG = embed(IG, index=False)
EMB_UNITS = embed(UNITS, index=False)

sig = {"up": [], "dn": []}
with open(os.path.join(OUT, "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])
print("sig up/dn:", len(sig["up"]), len(sig["dn"]),
      "| S:", S.shape, "| units:", len(UNITS))

# 覆盖分诊（预注册 R2.2）
COVERED = ["Liver", "Lung", "Muscle - Skeletal", "Artery - Tibial",
           "Artery - Aorta", "Artery - Coronary", "Nerve - Tibial"]

SCRIPT = '''"""task51：GTEx 正式反卷积——A 轴组成/固有分解（预注册冻结口径）。

参考 = TMS pan-organ young 锚（gzip+base64 嵌入）；NNLS = 逐基因 z 空间
（bulk 侧 = 本文件 log1p TPM 逐基因 z，与 A_obs 同一基准，预注册 R2）。
硬对照：46 单元 rho vs task44 v4 冻结值 >1e-8 → FATAL。
"""
import base64
import gzip
import io
import json
import re
import urllib.request
from collections import Counter
from math import comb

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import nnls

BASE = "https://storage.googleapis.com/adult-gtex"
ANNO = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
SUBJ = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
TPM_DIR = BASE + "/bulk-gex/v8/rna-seq/tpms-by-tissue/"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}
COVERED = __COVERED__
EMB = {
    "S": "__EMB_S__",
    "TS": "__EMB_TS__",
    "IG": "__EMB_IG__",
    "UNITS": "__EMB_UNITS__",
}


def dcsv(key):
    raw = gzip.decompress(base64.b64decode(EMB[key]))
    return pd.read_csv(io.BytesIO(raw))


S = dcsv("S")
S_idx = S.columns[0]
S = S.set_index(S_idx)
TS = dcsv("TS")
IG = dcsv("IG")
UNITS = dcsv("UNITS")
COLUMNS = list(S.columns)
K = len(COLUMNS)
IMMUNE_COLS = IG[IG["immune"]]["column"].tolist()
IMM_IDX = [COLUMNS.index(c) for c in IMMUNE_COLS]
A_k = TS.set_index("column").loc[COLUMNS]["a_score"].values.astype(float)
print(f"ref: {S.shape[0]} genes x {K} cols; immune {len(IMM_IDX)}", flush=True)

# 参考基因大写映射
S_upper = S.copy()
S_upper.index = S_upper.index.astype(str).str.upper()
S_upper = S_upper[~S_upper.index.duplicated(keep="first")]
MARKERS = set(S_upper.index)

# 硬对照基准
FROZEN = {r["smtsd"]: (float(r["rho"]), int(r["n"]))
          for _, r in UNITS.iterrows()}
UNITS_LIST = list(FROZEN.keys())
print("units:", len(UNITS_LIST), flush=True)


def fetch(url):
    req = urllib.request.Request(url)
    return urllib.request.urlopen(req, timeout=1800)


# ---- 注释 join（v4 同款）----
stxt = fetch(SUBJ).read().decode("utf-8").rstrip("\\n").split("\\n")
shdr = stxt[0].split("\\t")
j_sub, j_age = shdr.index("SUBJID"), shdr.index("AGE")
subj = {}
for ln in stxt[1:]:
    p = ln.split("\\t")
    subj[p[j_sub]] = p[j_age]
txt = fetch(ANNO).read().decode("utf-8").rstrip("\\n").split("\\n")
hdr = txt[0].split("\\t")
i_smpl, i_smts, i_smsd, i_bch = (hdr.index("SAMPID"), hdr.index("SMTS"),
                                 hdr.index("SMTSD"), hdr.index("SMNABTCH"))
smeta = {}
for ln in txt[1:]:
    p = ln.split("\\t")
    sid = p[i_smpl]
    a = subj.get("-".join(sid.split("-")[:2]), "NA")
    if a in AGE_BINS:
        smeta[sid] = (p[i_smts], p[i_smsd], a, p[i_bch])
print("annotated samples:", len(smeta), flush=True)

SPECIAL = {"brain_spinal_cord_cervical_c_1": "brain_spinal_cord_cervical_c-1",
           "cells_ebv_transformed_lymphocytes":
               "cells_ebv-transformed_lymphocytes"}


def norm_slug(smtsd):
    key = re.sub(r"[^a-z0-9]+", "_", smtsd.lower()).strip("_")
    return SPECIAL.get(key, key)


def fetch_expr(smtsd):
    """下载 gct，收集签名+marker 基因的 log1p TPM 行。返回 (cols, rows, kind)。"""
    slug = norm_slug(smtsd)
    url = f"{TPM_DIR}gene_tpm_2017-06-05_v8_{slug}.gct.gz"
    op = fetch(url)
    gz = gzip.GzipFile(fileobj=op)
    gz.readline()
    gz.readline()
    h = gz.readline().decode().rstrip("\\n").split("\\t")
    sym_i = h.index("Description")
    cols = h[sym_i + 1:]
    want = {}   # sym -> list of arrays
    n_up = n_dn = 0
    for line in gz:
        pos = -1
        for _ in range(sym_i):
            pos = line.find(b"\\t", pos + 1)
        p2 = line.find(b"\\t", pos + 1)
        sym = line[pos + 1:p2].decode().upper()
        if sym in SIG_UP or sym in SIG_DN or sym in MARKERS:
            want.setdefault(sym, []).append(
                np.log1p(np.fromstring(line[p2 + 1:].decode(), sep="\\t")))
            if sym in SIG_UP:
                n_up += 1
            elif sym in SIG_DN:
                n_dn += 1
    op.close()
    return cols, want, n_up, n_dn


def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r, i in enumerate(idx[::-1]):
        rank = n - r
        prev = min(prev, ps[i] * n / rank)
        qs[i] = prev
    return qs


sum_rows, comp_rows, type_rows = [], [], []
fatal = []
for k, smtsd in enumerate(UNITS_LIST):
    frozen_rho, frozen_n = FROZEN[smtsd]
    try:
        cols, want, n_up, n_dn = fetch_expr(smtsd)
    except Exception as ex:
        print(f"[{k+1}] {smtsd} FETCH-ERR {ex!r}", flush=True)
        continue
    keep = [j for j, sid in enumerate(cols) if sid in smeta]
    ages = [smeta[cols[j]][2] for j in keep]
    n = len(keep)
    if n != frozen_n:
        fatal.append((smtsd, "n", frozen_n, n))
        continue
    # 签名 z → A_obs（v4 同链）
    up_mat = np.vstack([want[s] for s in sorted(SIG_UP & set(want))]
                       ) if SIG_UP & set(want) else None
    dn_mat = np.vstack([want[s] for s in sorted(SIG_DN & set(want))]
                       ) if SIG_DN & set(want) else None
    if up_mat is None or dn_mat is None:
        fatal.append((smtsd, "sig_empty"))
        continue
    up_mat = up_mat[:, keep]
    dn_mat = dn_mat[:, keep]

    def zscore(M):
        mu = M.mean(axis=1, keepdims=True)
        sd = M.std(axis=1, ddof=0, keepdims=True)
        sd[sd == 0] = 1.0
        return (M - mu) / sd

    a_obs = zscore(up_mat).mean(axis=0) - zscore(dn_mat).mean(axis=0)
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(ai, a_obs)
    if abs(rho - frozen_rho) > 1e-8:
        fatal.append((smtsd, "rho", frozen_rho, float(rho)))
        continue
    # marker z 矩阵（对齐 S_upper 行序中命中的行）
    hit_syms = [s for s in S_upper.index if s in want]
    if len(hit_syms) < 100:
        print(f"[{k+1}] {smtsd} marker hit={len(hit_syms)} 过低，如实跳过",
              flush=True)
        continue
    S_hit = S_upper.loc[hit_syms]
    B = zscore(np.vstack([np.mean(want[s], axis=0)[keep]
                          for s in hit_syms]))          # G x n
    Smat = S_hit.values                                  # G x K
    P = np.zeros((n, K))
    rel = np.zeros(n)
    for j in range(n):
        pj, rnorm = nnls(Smat, B[:, j])
        ssum = pj.sum()
        P[j] = pj / ssum if ssum > 0 else pj
        rel[j] = rnorm / (np.linalg.norm(B[:, j]) + 1e-12)
    a_pred = P @ A_k
    sl, ic = np.polyfit(a_pred, a_obs, 1)
    fitted = sl * a_pred + ic
    resid = a_obs - fitted
    r_fit, p_fit = stats.spearmanr(fitted, ai)
    r_res, p_res = stats.spearmanr(resid, ai)
    R2 = float(np.corrcoef(a_obs, a_pred)[0, 1] ** 2)
    p_imm = P[:, IMM_IDX].sum(axis=1)
    r_imm, p_immage = stats.spearmanr(p_imm, ai)
    tag = "covered" if smtsd in COVERED else "coverage_limited"
    sum_rows.append(dict(
        smtsd=smtsd, smts=smeta[cols[keep[0]]][0], n=n, coverage=tag,
        marker_hit=len(hit_syms), up_hit=n_up, dn_hit=n_dn,
        rho_age_a_obs=float(rho), p_a_obs=float(p),
        rho_age_fitted=float(r_fit), p_fitted=float(p_fit),
        rho_age_resid=float(r_res), p_resid=float(p_res),
        R2_a_obs_a_pred=R2,
        ratio=abs(r_fit) / (abs(rho) + 1e-12),
        rho_age_immune=float(r_imm), p_immune=float(p_immage),
        rel_resid_med=float(np.median(rel)),
        sd_pred_over_obs=float(a_pred.std() / (a_obs.std() + 1e-12))))
    sname_meta = smeta[cols[keep[0]]]
    for j, sid in enumerate([cols[c] for c in keep]):
        comp_rows.append(dict(
            smtsd=smtsd, sample=sid, age=ages[j],
            a_obs=float(a_obs[j]), a_pred=float(a_pred[j]),
            fitted=float(fitted[j]), resid=float(resid[j]),
            p_immune=float(p_imm[j]), rel_resid=float(rel[j])))
    for j, col in enumerate(COLUMNS):
        if P[:, j].std() > 0:
            tr = stats.spearmanr(P[:, j], ai)
            type_rows.append(dict(smtsd=smtsd, column=col,
                                  p_mean=float(P[:, j].mean()),
                                  rho_age_type=float(tr[0]),
                                  p_type=float(tr[1])))
    print(f"[{k+1}/{len(UNITS_LIST)}] {smtsd} n={n} hit={len(hit_syms)} "
          f"rho_obs={rho:.3f} rho_fit={r_fit:.3f} resid={r_res:.3f} "
          f"R2={R2:.2f} imm={r_imm:+.3f} relres={np.median(rel):.2f} "
          f"[{tag}]", flush=True)

if fatal:
    print("\\n*** FATAL: hard-control mismatch ***", flush=True)
    for f_ in fatal:
        print("  ", f_, flush=True)
    with open("/kaggle/working/gtex_deconv_verdict.txt", "w") as fh:
        fh.write("FATAL\\n" + json.dumps([str(x) for x in fatal]))
    raise SystemExit(0)

S_df = pd.DataFrame(sum_rows)
S_df.to_csv("/kaggle/working/gtex_deconv_summary.csv", index=False)
pd.DataFrame(comp_rows).to_csv(
    "/kaggle/working/gtex_deconv_composition.csv.gz", index=False,
    compression="gzip")
pd.DataFrame(type_rows).to_csv("/kaggle/working/gtex_deconv_types.csv",
                               index=False)

# ---- 冻结判据 ----
fit = S_df[(S_df["rel_resid_med"] <= 0.5) &
           (S_df["sd_pred_over_obs"] >= 0.1)].copy()
verdicts = {}
verdicts["N_fit"] = len(fit)
if len(fit) >= 1:
    same = fit[np.sign(fit["rho_age_fitted"]) ==
               np.sign(fit["rho_age_a_obs"])]
    ok_d1 = same[abs(same["rho_age_fitted"]) >=
                 0.5 * abs(same["rho_age_a_obs"])]
    frac_d1 = len(ok_d1) / len(fit)
    if len(fit) < 10:
        verdicts["D1"] = f"DOWNGRADED(N_fit<10) frac={frac_d1:.2f}"
    elif frac_d1 >= 1 / 3:
        verdicts["D1"] = f"SUPPORTED frac={frac_d1:.2f} ({len(ok_d1)}/{len(fit)})"
    elif frac_d1 >= 3 / 8:
        verdicts["D1"] = f"PARTIAL frac={frac_d1:.2f}"
    else:
        verdicts["D1"] = f"NOT SUPPORTED frac={frac_d1:.2f}"
    pos = int((fit["rho_age_immune"] > 0).sum())
    neg = int((fit["rho_age_immune"] < 0).sum())
    nT = pos + neg
    p_bin = sum(comb(nT, i) for i in range(max(pos, neg), nT + 1)) / 2**nT * 2
    fp = pos / nT if nT else np.nan
    if fp > 0.5 and p_bin < 0.05:
        verdicts["D2"] = f"SUPPORTED pos={pos}/neg={neg} p={p_bin:.3g}"
    elif fp >= 0.40:
        verdicts["D2"] = f"PARTIAL pos={pos}/neg={neg} p={p_bin:.3g}"
    else:
        verdicts["D2"] = f"NOT SUPPORTED pos={pos}/neg={neg} p={p_bin:.3g}"
    n_intrinsic = int((fit["rho_age_resid"].abs() >= 0.4).sum())
    verdicts["D3"] = ("DETECTED" if n_intrinsic >= 3 else "NOT DETECTED") + \
        f" n_resid>=0.4={n_intrinsic}/{len(fit)}"
else:
    verdicts.update({"D1": "NO-FIT-UNITS", "D2": "NO-FIT-UNITS",
                     "D3": "NO-FIT-UNITS"})

print("\\n=== VERDICTS ===", flush=True)
for k2, v in verdicts.items():
    print(f"{k2}: {v}", flush=True)
with open("/kaggle/working/gtex_deconv_verdict.txt", "w") as fh:
    json.dump(verdicts, fh, indent=1)
print("DONE", flush=True)
'''

SCRIPT = (SCRIPT
          .replace("__SIG_UP__", SIG_UP)
          .replace("__SIG_DN__", SIG_DN)
          .replace("__COVERED__", json.dumps(COVERED))
          .replace("__EMB_S__", EMB_S)
          .replace("__EMB_TS__", EMB_TS)
          .replace("__EMB_IG__", EMB_IG)
          .replace("__EMB_UNITS__", EMB_UNITS))

with open(os.path.join(KDIR, "task51_gtex_deconv.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task51-gtex-deconv",
    "title": "Task51 gtex deconv",
    "code_file": "task51_gtex_deconv.py",
    "language": "python",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": True,
    "competition_sources": [],
    "kernel_sources": [],
    "dataset_sources": [],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
