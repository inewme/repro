# -*- coding: utf-8 -*-
"""生成 task44 GTEx 补丁 kernel：批次残差化敏感性 + GI 组成分解。

预注册：results/preregistered_gtex_age_gradient.md 补丁节（2026-12-09 冻结）。
打分路径与 v4 完全一致；额外捕获 marker 基因组、逐样本 A_sig 落盘。
P18s1 = 批次 SMNABTCH 类别均值中心化残差后重算 Spearman。
P18s2 = 5 个负显著单元组成得分 vs 年龄 + 偏 Spearman 控制组成。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task44_gtex_patch")
os.makedirs(KDIR, exist_ok=True)

# ---- 签名（panorgan core，大写嵌入）----
sig = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig[row["direction"]].append(row["gene"].upper())
print("sig up/dn:", len(sig["up"]), len(sig["dn"]))

SIG_UP = ", ".join(f'"{g}"' for g in sig["up"])
SIG_DN = ", ".join(f'"{g}"' for g in sig["dn"])

# ---- v4 主表嵌入（逐位对照基准）----
v4 = {}
with open(os.path.join(DIR, "results", "gtex_tissue_rhos.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        v4[row["smtsd"]] = (float(row["rho"]),
                            row["sig_pos"] == "True",
                            row["sig_neg"] == "True")
print("v4 units embedded:", len(v4))

V4_MAP = "{" + ", ".join(
    f'"{k}": ({r}, {sp}, {sn})' for k, (r, sp, sn) in sorted(v4.items())) + "}"

SCRIPT = r'''"""task44 补丁：批次残差化敏感性（P18s1）+ GI 组成分解（P18s2）。

预注册补丁节（2026-12-09 冻结）：敏感性分析判据冻结，非新假设检验。
打分路径与 v4 完全一致（同流式过滤、同 z 基准），额外捕获 marker
基因组并保存逐样本 A_sig。
"""
import gzip
import re
import urllib.request

import numpy as np
from scipy import stats
from scipy.stats import t as tdist

BASE = "https://storage.googleapis.com/adult-gtex"
ANNO = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
SUBJ = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
TPM_DIR = BASE + "/bulk-gex/v8/rna-seq/tpms-by-tissue/"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]

SIG_UP = {__SIG_UP__}
SIG_DN = {__SIG_DN__}

# v4 主表逐位对照基准 {smtsd: (rho, sig_pos, sig_neg)}
V4 = __V4_MAP__

# P18s2 marker 组（预注册冻结）
MARKERS = {
    "immune": ["PTPRC", "CD3E", "CD68", "MS4A1"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
    "proliferation": ["MKI67", "TOP2A", "PCNA"],
    "stroma": ["COL1A1", "VIM", "FAP"],
    "goblet": ["MUC2", "TFF3"],
}
# P18s2 负显著单元（v4 冻结名单）
GI_UNITS = ["Colon - Transverse", "Colon - Sigmoid", "Esophagus - Mucosa",
            "Small Intestine - Terminal Ileum", "Cells - Cultured fibroblasts"]

# 捕获表：symbol -> [sig_role("up"/"dn"/None), mk_group(组名/None)]
# 重叠基因（CD3E/CD68/PTPRC/COL1A1）双角色并存——marker 不得覆盖签名角色
CAP = {}
for g in SIG_UP:
    CAP[g] = ["up", None]
for g in SIG_DN:
    CAP[g] = ["dn", None]
for grp, genes in MARKERS.items():
    for g in genes:
        CAP.setdefault(g, [None, None])[1] = grp


def fetch(url):
    req = urllib.request.Request(url)
    return urllib.request.urlopen(req, timeout=600).read()


# ---- 0. 注释 join（与 v4 相同）----
stxt = fetch(SUBJ).decode("utf-8").rstrip("\n").split("\n")
shdr = stxt[0].split("\t")
j_sub, j_age, j_sex, j_dth = (shdr.index("SUBJID"), shdr.index("AGE"),
                              shdr.index("SEX"), shdr.index("DTHHRDY"))
subj = {}
for ln in stxt[1:]:
    p = ln.split("\t")
    subj[p[j_sub]] = (p[j_age], p[j_sex], p[j_dth])

txt = fetch(ANNO).decode("utf-8").rstrip("\n").split("\n")
hdr = txt[0].split("\t")
i_smpl, i_smts, i_smsd, i_bch = (hdr.index("SAMPID"), hdr.index("SMTS"),
                                 hdr.index("SMTSD"), hdr.index("SMNABTCH"))
smeta = {}
for ln in txt[1:]:
    p = ln.split("\t")
    sid = p[i_smpl]
    sub = "-".join(sid.split("-")[:2])
    a, s, d = subj.get(sub, ("NA", "NA", "NA"))
    if a in AGE_BINS:
        smeta[sid] = (p[i_smts], p[i_smsd], a, s, d, p[i_bch])
print("annotated RNA samples with age:", len(smeta), flush=True)

SPECIAL = {"brain_spinal_cord_cervical_c_1": "brain_spinal_cord_cervical_c-1",
           "cells_ebv_transformed_lymphocytes":
               "cells_ebv-transformed_lymphocytes"}


def norm_slug(smtsd):
    key = re.sub(r"[^a-z0-9]+", "_", smtsd.lower()).strip("_")
    return SPECIAL.get(key, key)


from collections import Counter, defaultdict
cnt = defaultdict(Counter)
for sid, (smts, smsd, a, s, d, b) in smeta.items():
    cnt[smsd][a] += 1


def admissible(cc):
    tot = sum(cc.values())
    nb = sum(1 for a in AGE_BINS if cc.get(a, 0) >= 5)
    return tot >= 100 and nb >= 5, tot, nb


cand, excl = [], {}
for smsd, cc in cnt.items():
    ok, tot, nb = admissible(cc)
    if ok:
        cand.append(smsd)
    else:
        excl[smsd] = (tot, nb)
cand.sort()
print("candidate units (annotation prefilter):", len(cand), flush=True)


def score_unit(smtsd):
    """与 v4 相同的流式打分，额外捕获 marker 组。

    返回 (cols, a_sig, comp{组: 向量或 None}, n_up, n_dn, mk_hit{组: n})。
    """
    slug = norm_slug(smtsd)
    url = f"{TPM_DIR}gene_tpm_2017-06-05_v8_{slug}.gct.gz"
    req = urllib.request.Request(url)
    op = urllib.request.urlopen(req, timeout=1800)
    gz = gzip.GzipFile(fileobj=op)
    gz.readline()
    gz.readline()
    h = gz.readline().decode().rstrip("\n").split("\t")
    sym_idx = h.index("Description")
    cols = h[sym_idx + 1:]
    rows = {"sig_up": [], "sig_dn": [], "mk": defaultdict(list)}
    for line in gz:
        pos = -1
        for _ in range(sym_idx):
            pos = line.find(b"\t", pos + 1)
        p2 = line.find(b"\t", pos + 1)
        sym = line[pos + 1:p2].decode().upper()
        tag = CAP.get(sym)
        if tag is None:
            continue
        vals = np.fromstring(line[p2 + 1:].decode(), sep="\t")
        if tag[0] is not None:
            rows["sig_up" if tag[0] == "up" else "sig_dn"].append(vals)
        if tag[1] is not None:
            rows["mk"][tag[1]].append(vals)
    op.close()
    nu, nd = len(rows["sig_up"]), len(rows["sig_dn"])
    allm = rows["sig_up"] + rows["sig_dn"]
    for v in rows["mk"].values():
        allm.extend(v)
    X = np.vstack(allm).astype(np.float64)
    Z = np.log1p(X)
    mu = Z.mean(axis=1, keepdims=True)
    sd = Z.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (Z - mu) / sd
    a_sig = Z[:nu].mean(axis=0) - Z[nu:nu + nd].mean(axis=0)
    comp, mk_hit = {}, {}
    off = nu + nd
    for grp in MARKERS:
        k = len(rows["mk"].get(grp, []))
        mk_hit[grp] = k
        comp[grp] = Z[off:off + k].mean(axis=0) if k > 0 else None
        off += k
    return cols, a_sig, comp, nu, nd, mk_hit


# ---- 1. 逐单元打分（同 v4 路径）+ 逐样本落盘 ----
unit_scores = {}
mismatch = []
for k, smsd in enumerate(cand):
    try:
        cols, a_sig, comp, n_up, n_dn, mk_hit = score_unit(smsd)
    except Exception as ex:
        print(f"[{k+1}/{len(cand)}] {smsd} FETCH-ERR {ex!r}", flush=True)
        continue
    ages, sexes, batch, sampids = [], [], [], []
    keep = []
    for j, sid in enumerate(cols):
        m = smeta.get(sid)
        if m is None:
            continue
        keep.append(j)
        ages.append(m[2]); sexes.append(m[3]); batch.append(m[4])
        sampids.append(sid)
    a_sig = a_sig[keep]
    comp = {g: (None if v is None else v[keep]) for g, v in comp.items()}
    n_eff = len(keep)
    ok, tot, nb = admissible(Counter(ages))
    smts = smeta[cols[keep[0]]][0]
    if not ok:
        print(f"[{k+1}/{len(cand)}] {smsd} n={n_eff} excl (final stage)",
              flush=True)
        continue
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(ai, a_sig)
    # v4 逐位对照
    if smsd in V4:
        r4, _, _ = V4[smsd]
        if abs(rho - r4) > 1e-9:
            mismatch.append((smsd, rho, r4))
    unit_scores[smsd] = dict(smts=smts, a_sig=a_sig, comp=comp, ages=ages,
                             sexes=sexes, batch=batch, sampids=sampids,
                             ai=ai, rho=float(rho),
                             p=float(p), mk_hit=mk_hit)
    print(f"[{k+1}/{len(cand)}] {smsd} n={n_eff} up_hit={n_up} "
          f"dn_hit={n_dn} mk_hit={mk_hit} rho={rho:.4f}", flush=True)

print("\nv4 rho mismatch:", mismatch if mismatch else "NONE (逐位一致)",
      flush=True)
if mismatch:
    raise SystemExit("FATAL: 打分路径与 v4 不一致，停止判读")


def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r, i in enumerate(idx[::-1]):
        rank = n - r
        val = ps[i] * n / rank
        prev = min(prev, val)
        qs[i] = prev
    return qs


# ---- 2. 逐样本 CSV ----
import gzip as _gzip
import io as _io

buf = _io.StringIO()
import csv as _csv
wr = _csv.writer(buf)
wr.writerow(["smtsd", "smts", "sampid", "a_sig_raw", "a_sig_resid",
             "age", "sex", "batch", "comp_immune", "comp_epithelial",
             "comp_proliferation", "comp_stroma", "comp_goblet"])
for smsd in sorted(unit_scores):
    u = unit_scores[smsd]
    # P18s1：批次类别均值中心化残差
    bat = np.array(u["batch"])
    a = u["a_sig"].copy()
    resid = a.copy()
    for b in np.unique(bat):
        m = bat == b
        resid[m] = a[m] - a[m].mean()
    u["resid"] = resid
    comp = u["comp"]
    for j in range(len(u["a_sig"])):
        wr.writerow([
            smsd, u["smts"], u["sampids"][j],
            f"{u['a_sig'][j]:.6f}", f"{u['resid'][j]:.6f}",
            u["ages"][j], u["sexes"][j], u["batch"][j],
            *[(f"{comp[g][j]:.6f}" if comp[g] is not None else "")
              for g in MARKERS]])
with open("/kaggle/working/gtex_unit_scores.csv.gz", "wb") as f:
    f.write(_gzip.compress(buf.getvalue().encode("utf-8")))
print("per-sample scores written:", sum(len(u["a_sig"])
                                        for u in unit_scores.values()),
      flush=True)

# ---- 3. P18s1 批次敏感性 ----
units = sorted(unit_scores)
rho_r, p_r = [], []
for smsd in units:
    u = unit_scores[smsd]
    r, pp = stats.spearmanr(u["ai"], u["resid"])
    rho_r.append(float(r))
    p_r.append(float(pp))
q = bh_fdr(p_r)
rows_s1 = []
for smsd, r, pp, qq in zip(units, rho_r, p_r, q):
    u = unit_scores[smsd]
    r4, sp4, sn4 = V4[smsd]
    rows_s1.append(dict(
        smtsd=smsd, n=len(u["a_sig"]),
        n_batches=len(np.unique(np.array(u["batch"]))),
        rho_raw=u["rho"], sig_pos_raw=sp4,
        rho_resid=r, p_resid=pp, q_resid=qq,
        sig_pos_resid=bool(r > 0 and qq < 0.05),
        sig_neg_resid=bool(r < 0 and qq < 0.05)))
with open("/kaggle/working/gtex_patch_batch_sensitivity.csv", "w",
          newline="") as f:
    w_ = _csv.DictWriter(f, fieldnames=list(rows_s1[0].keys()))
    w_.writeheader()
    w_.writerows(rows_s1)

n_pos_raw = sum(1 for r in rows_s1 if r["sig_pos_raw"])
n_pos_resid = sum(r["sig_pos_resid"] for r in rows_s1)
n_neg_resid = sum(r["sig_neg_resid"] for r in rows_s1)


def verdict_of(n_pos, n_neg):
    if n_pos >= 6 and n_pos > n_neg:
        return "SUPPORTED"
    elif n_pos >= 3:
        return "PARTIAL"
    return "NOT SUPPORTED"


# 原始判定格：v4 已判 SUPPORTED（预注册主检验结论）
v_resid = verdict_of(n_pos_resid, n_neg_resid)
delta = n_pos_resid - n_pos_raw
print("\n=== P18s1 BATCH SENSITIVITY ===", flush=True)
print(f"sig_pos: raw(v4)={n_pos_raw} -> resid={n_pos_resid} "
      f"(delta={delta:+d}); sig_neg_resid={n_neg_resid}", flush=True)
print(f"verdict: v4=SUPPORTED -> resid={v_resid}", flush=True)
if abs(delta) <= 3 and v_resid == "SUPPORTED":
    s1_verdict = "ROBUST（正显著变化<=±3 且判定格不变）"
else:
    s1_verdict = f"DOWNGRADED（delta={delta:+d} / 格 {v_resid}）如实降级"
print("P18s1 VERDICT:", s1_verdict, flush=True)

# ---- 4. P18s2 GI 组成分解 ----
def partial_spearman(x, y, zc):
    """三变量秩变换 + Pearson 偏相关公式；返回 (r, p)。"""
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rz = stats.rankdata(zc)
    rxy = np.corrcoef(rx, ry)[0, 1]
    rxz = np.corrcoef(rx, rz)[0, 1]
    ryz = np.corrcoef(ry, rz)[0, 1]
    den = np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    if den == 0:
        return float("nan"), float("nan")
    r = (rxy - rxz * ryz) / den
    n = len(x)
    df = n - 3
    tt = r * np.sqrt(df / max(1e-12, 1 - r ** 2))
    pv = 2 * (1 - tdist.cdf(abs(tt), df))
    return float(r), float(pv)


rows_cage = []
rows_part = []
for smsd in GI_UNITS:
    u = unit_scores[smsd]
    ai = u["ai"]
    a = u["a_sig"]
    rho_raw, p_raw = u["rho"], u["p"]
    rec = dict(smtsd=smsd, n=len(a), rho_age_raw=rho_raw, p_age_raw=p_raw)
    for grp in MARKERS:
        c = u["comp"][grp]
        if c is None:
            rec[f"rho_partial_{grp}"] = ""
            rec[f"p_partial_{grp}"] = ""
            rec[f"drop_pct_{grp}"] = ""
            continue
        rc, pc = stats.spearmanr(c, ai)
        rows_cage.append(dict(smtsd=smsd, group=grp,
                              n_genes=u["mk_hit"][grp],
                              rho_comp_age=float(rc), p=float(pc)))
        rp, pp = partial_spearman(ai, a, c)
        drop = ((abs(rho_raw) - abs(rp)) / abs(rho_raw) * 100
                if np.isfinite(rp) else float("nan"))
        rec[f"rho_partial_{grp}"] = rp
        rec[f"p_partial_{grp}"] = pp
        rec[f"drop_pct_{grp}"] = drop
    rows_part.append(rec)
with open("/kaggle/working/gtex_patch_gi_comp_age.csv", "w",
          newline="") as f:
    w_ = _csv.DictWriter(f, fieldnames=["smtsd", "group", "n_genes",
                                        "rho_comp_age", "p"])
    w_.writeheader()
    w_.writerows(rows_cage)
with open("/kaggle/working/gtex_patch_gi_partial.csv", "w",
          newline="") as f:
    w_ = _csv.DictWriter(f, fieldnames=list(rows_part[0].keys()))
    w_.writeheader()
    w_.writerows(rows_part)

print("\n=== P18s2 GI COMPOSITION DECOMPOSITION ===", flush=True)
for rec in rows_part:
    print(f"\n{rec['smtsd']}  rho_age_raw={rec['rho_age_raw']:.4f}",
          flush=True)
    rc_age = {r["group"]: r for r in rows_cage
              if r["smtsd"] == rec["smtsd"]}
    for grp in MARKERS:
        rp = rec[f"rho_partial_{grp}"]
        if rp == "":
            print(f"  {grp:<13} no-genes-hit (skip)", flush=True)
            continue
        drop = rec[f"drop_pct_{grp}"]
        rc = rc_age[grp]
        comp_tag = ("COMPOSITION-DOMINANT"
                    if (abs(rp) <= 0.5 * abs(rec["rho_age_raw"])
                        or rec[f"p_partial_{grp}"] >= 0.05)
                    else ("MIXED" if drop >= 30 else "INTRINSIC"))
        print(f"  {grp:<13} comp~age rho={rc['rho_comp_age']:+.3f} "
              f"(p={rc['p']:.2e}) | partial rho={rp:+.4f} "
              f"(p={rec[f'p_partial_{grp}']:.2e}) drop={drop:.0f}% "
              f"-> {comp_tag}", flush=True)

print("\nFINAL:", "P18s1", s1_verdict, flush=True)
print("DONE", flush=True)
'''

SCRIPT = SCRIPT.replace("__SIG_UP__", SIG_UP).replace("__SIG_DN__", SIG_DN)
SCRIPT = SCRIPT.replace("__V4_MAP__", V4_MAP)

with open(os.path.join(KDIR, "task44_gtex_patch.py"), "w",
          encoding="utf-8") as f:
    f.write(SCRIPT)

meta = {
    "id": "williamhlq/task44-gtex-patch",
    "title": "Task44 gtex patch",
    "code_file": "task44_gtex_patch.py",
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
