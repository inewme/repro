# -*- coding: utf-8 -*-
"""生成 task45/46 冻结 kernel（P19 小鼠 DR 复位 + P20 人 MPTR 复刻）。

判据见 results/preregistered_prediction_cards_p19_p20_p21.md（已冻结）。
注意：task45 为鼠源数据，签名用原始大小写（非大写直配）。
"""
import csv
import json
import os

DIR = r"D:\code\bioinformatics\repro"
OUT = os.path.join(DIR, "kaggle_kernel")

# task45 用原始大小写（mm9 小鼠 symbol）；task46 用大写（HGNC）
sig_raw = {"up": [], "dn": []}
sig_up_case = {"up": [], "dn": []}
with open(os.path.join(DIR, "results", "panorgan_core_shell.csv"),
          encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "core":
            sig_raw[row["direction"]].append(row["gene"])
            sig_up_case[row["direction"]].append(row["gene"].upper())

SIG_RAW_UP = ", ".join(f'"{g}"' for g in sig_raw["up"])
SIG_RAW_DN = ", ".join(f'"{g}"' for g in sig_raw["dn"])
SIG_UPUP = ", ".join(f'"{g}"' for g in sig_up_case["up"])
SIG_UPDN = ", ".join(f'"{g}"' for g in sig_up_case["dn"])
print("sig raw:", len(sig_raw["up"]), len(sig_raw["dn"]),
      "| upper:", len(sig_up_case["up"]), len(sig_up_case["dn"]))


def write_pkg(name, code_file, script):
    kdir = os.path.join(OUT, name)
    os.makedirs(kdir, exist_ok=True)
    with open(os.path.join(kdir, code_file), "w", encoding="utf-8") as f:
        f.write(script)
    meta = {
        "id": f"williamhlq/{name}",
        "title": name.replace("-", " "),
        "code_file": code_file,
        "language": "python",
        "kernel_type": "script",
        "enable_gpu": False,
        "enable_internet": True,
        "competition_sources": [],
        "kernel_sources": [],
        "dataset_sources": [],
    }
    with open(os.path.join(kdir, "kernel-metadata.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print("kernel package ready:", kdir, "| title:", meta["title"])


# ================= task45-dr-frozen（P19） =================
S45 = r'''"""task45 冻结 kernel：P19 热量限制复位小鼠 8 组织 A 轴（预注册判据）。

GSE162802，4 组（Young/Old/LTDR/STDR）x 8 组织 htseq-count。
判据见 preregistered_prediction_cards_p19_p20_p21.md。
机械适配（审计如实）：该系列文件逐 GSM 上传（series suppl/ 为空），
从 SOFT family 解析 !Sample_title 与 !Sample_supplementary_file_1。
"""
import gzip
import re
import urllib.request

import numpy as np
from scipy import stats

SIG_UP = {__SIG_RAW_UP__}   # 原始大小写鼠源 symbol
SIG_DN = {__SIG_RAW_DN__}

SOFT = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/"
        "GSE162802/soft/GSE162802_family.soft.gz")
soft = gzip.decompress(urllib.request.urlopen(SOFT,
                                              timeout=600).read()).decode()

# 解析逐 GSM：title -> (tissue, group, rep)，supp 链接
entries = []
cur_title = None
for ln in soft.split("\n"):
    if ln.startswith("!Sample_title"):
        t = ln.split("= ", 1)[1].strip()
        cur_title = t.split(" [")[0]
    elif ln.startswith("!Sample_supplementary_file_1") and cur_title:
        url = ln.split("= ", 1)[1].strip().replace("ftp://", "https://")
        m = re.match(r"(.+?)_(Young|Old|LTDR|STDR)_rep(\d+)$", cur_title)
        if m:
            entries.append((url, m.group(1), m.group(2),
                            int(m.group(3))))
        else:
            print("UNPARSED title:", cur_title, flush=True)
        cur_title = None
print("entries:", len(entries), flush=True)

from collections import defaultdict, Counter
gc_all = Counter((t, g) for _, t, g, _ in entries)
print("grid:", {f"{t}/{g}": n for (t, g), n in sorted(gc_all.items())},
      flush=True)

tissue_samples = {}   # tissue -> list of (group, {sym: count})
for k, (url, tissue, group, rep) in enumerate(entries):
    data = gzip.decompress(urllib.request.urlopen(url,
                                                  timeout=600).read())
    d = {}
    for ln in data.decode().rstrip("\n").split("\n"):
        p = ln.split("\t")
        sym, cnt = p[0], p[1]
        if sym == "." or sym.startswith("__"):
            continue
        d[sym] = int(cnt)
    tissue_samples.setdefault(tissue, []).append((group, d))
    if (k + 1) % 10 == 0:
        print(f"  downloaded {k+1}/{len(entries)}", flush=True)
print("all downloaded", flush=True)

print("\nsample grid:", flush=True)
for t, ss in sorted(tissue_samples.items()):
    gc = Counter(g for g, _ in ss)
    print(f"  {t}: {dict(gc)} (n={len(ss)})", flush=True)

HIT_LOG = []


def score_tissue(tissue, samples):
    """组织内 CPM/log1p/逐基因 z -> 逐样本 A_sig。"""
    syms_hit_up = sorted({s for _, d in samples for s in d
                          if s in SIG_UP})
    syms_hit_dn = sorted({s for _, d in samples for s in d
                          if s in SIG_DN})
    allsyms = sorted({s for _, d in samples for s in d})
    groups = [g for g, _ in samples]
    mat = []
    for s in allsyms:
        vec = []
        for _, d in samples:
            vec.append(d.get(s, 0))
        mat.append(vec)
    X = np.array(mat, dtype=np.float64)
    lib = X.sum(axis=0)
    lib[lib == 0] = 1
    C = np.log1p(X / lib * 1e6)
    mu = C.mean(axis=1, keepdims=True)
    sd = C.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (C - mu) / sd
    iu = [i for i, s in enumerate(allsyms) if s in SIG_UP]
    idn = [i for i, s in enumerate(allsyms) if s in SIG_DN]
    a_sig = Z[iu].mean(axis=0) - Z[idn].mean(axis=0)
    hit = dict(tissue=tissue, up_hit=len(iu), dn_hit=len(idn))
    HIT_LOG.append(hit)
    return groups, a_sig


def group_mean(a_sig, groups, g):
    m = np.array([x == g for x in groups])
    return a_sig[m]


def one_sided_lower_p(x0, x1):
    """H1: x1 < x0 的单侧 Welch t p 值。"""
    t, p2 = stats.ttest_ind(x1, x0, equal_var=False)
    return p2 / 2 if t < 0 else 1 - p2 / 2


rows = []
st_lt, st_st = [], []
for tissue in sorted(tissue_samples):
    samples = tissue_samples[tissue]
    groups, a_sig = score_tissue(tissue, samples)
    gc = defaultdict(list)
    for g, a in zip(groups, a_sig):
        gc[g].append(float(a))
    n = {g: len(v) for g, v in gc.items()}
    mu = {g: float(np.mean(v)) for g, v in gc.items()}
    d_oy = mu.get("Old", np.nan) - mu.get("Young", np.nan)
    d_lt = mu.get("LTDR", np.nan) - mu.get("Old", np.nan)
    d_st = mu.get("STDR", np.nan) - mu.get("Old", np.nan)
    # 单侧 p（H1: DR < Old）
    p_lt = p_st = np.nan
    if n.get("LTDR", 0) >= 2 and n.get("Old", 0) >= 2:
        p_lt = one_sided_lower_p(np.array(gc["Old"]),
                                 np.array(gc["LTDR"]))
        st_lt.append((d_lt, p_lt))
    if n.get("STDR", 0) >= 2 and n.get("Old", 0) >= 2:
        p_st = one_sided_lower_p(np.array(gc["Old"]),
                                 np.array(gc["STDR"]))
        st_st.append((d_st, p_st))
    rows.append(dict(tissue=tissue, n_young=n.get("Young", 0),
                     n_old=n.get("Old", 0), n_ltdr=n.get("LTDR", 0),
                     n_stdr=n.get("STDR", 0), a_young=mu.get("Young"),
                     a_old=mu.get("Old"), a_ltdr=mu.get("LTDR"),
                     a_stdr=mu.get("STDR"), d_oy=d_oy, d_lt=d_lt,
                     d_st=d_st, p_lt=p_lt, p_st=p_st))
    print(f"{tissue}: d_oy={d_oy:+.3f} d_lt={d_lt:+.3f} (p={p_lt}) "
          f"d_st={d_st:+.3f} (p={p_st})", flush=True)

import csv as _csv
with open("/kaggle/working/task45_tissue_deltas.csv", "w",
          newline="") as f:
    w = _csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
with open("/kaggle/working/task45_hit_log.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["tissue", "up_hit", "dn_hit"])
    w.writeheader()
    w.writerows(HIT_LOG)


def stouffer(ps):
    """方向合并：单侧 p -> z，正 = 支持预测方向。"""
    zs = [stats.norm.ppf(1 - min(max(p, 1e-300), 1.0)) for p in ps]
    zs = np.array(zs)
    return float(zs.sum() / np.sqrt(len(zs)))


z_lt = stouffer([p for _, p in st_lt])
z_st = stouffer([p for _, p in st_st])
mean_d_lt = float(np.mean([d for d, _ in st_lt]))
mean_d_st = float(np.mean([d for d, _ in st_st]))
n_pos_oy = sum(1 for r in rows if r["d_oy"] > 0)

print("\n=== P19 VERDICT ===", flush=True)
print(f"pred1 aging recapture: pos tissues {n_pos_oy}/8 (>=5 needed)",
      flush=True)
print(f"pred2 LTDR: merged z={z_lt:+.3f} (one-sided p={1-stats.norm.cdf(z_lt):.4f}; "
      f"need z>=1.96) mean_d={mean_d_lt:+.3f}", flush=True)
print(f"pred2 STDR: merged z={z_st:+.3f} mean_d={mean_d_st:+.3f} "
      f"(same-direction needed: mean_d<0)", flush=True)
print(f"pred2 depth: |d_lt|={abs(mean_d_lt):.3f} vs |d_st|="
      f"{abs(mean_d_st):.3f} (need LTDR>=STDR)", flush=True)

p1 = n_pos_oy >= 5
p2 = (z_lt >= 1.96 and mean_d_st < 0 and abs(mean_d_lt) >= abs(mean_d_st))
p2_dir = mean_d_lt < 0
p2_weak = 0.05 < (1 - stats.norm.cdf(z_lt)) < 0.5
if p1 and p2:
    verdict = "SUPPORTED"
elif p1 and p2_dir and p2_weak:
    verdict = "PARTIAL"
else:
    verdict = "NOT SUPPORTED"
print(f"pred1={p1} pred2={p2} (dir={p2_dir} weak-band={p2_weak})",
      flush=True)
print("VERDICT:", verdict, flush=True)
with open("/kaggle/working/task45_verdict.txt", "w") as f:
    f.write(f"{verdict}\nn_pos_oy={n_pos_oy}\nz_lt={z_lt}\n"
            f"mean_d_lt={mean_d_lt}\nz_st={z_st}\nmean_d_st={mean_d_st}\n")
print("DONE", flush=True)
'''
S45 = S45.replace("__SIG_RAW_UP__", SIG_RAW_UP).replace(
    "__SIG_RAW_DN__", SIG_RAW_DN)
write_pkg("task45_dr_frozen", "task45_dr_frozen.py", S45)

# ================= task46-mptr-frozen（P20） =================
S46 = r'''"""task46 冻结 kernel：P20 人 MPTR 复刻"复位≠全重编程"（预注册判据）。

GSE165177 两矩阵（exp1 + part2/ex2），HGNC symbol log2 RPM。
判据见 preregistered_prediction_cards_p19_p20_p21.md。
主队列 = part2；exp1 = 复刻队列。
"""
import gzip
import re
import urllib.request
from collections import defaultdict

import numpy as np
from scipy import stats

SIG_UP = {__SIG_UPUP__}
SIG_DN = {__SIG_UPDN__}

M1 = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165177/"
      "suppl/GSE165177%5FLog2%5FRPM%5FTransient%5Freprogramming.txt.gz")
M2 = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165177/"
      "suppl/GSE165177%5FLog2%5FRPM%5FTransient%5Freprogramming_"
      "part2%5F170621.txt.gz")

NCOLS = 12  # 前 12 列为注释（Probe..Distance）


def parse_group(name):
    """样本名 -> (donor, group, day)。

    v1 bug 修复（如实）：part2 的 Fib 名为空格分隔（"O1 Fib"），
    donor 须按空白/下划线统一切分，否则配对键不齐。
    """
    donor = re.split(r"[\s_]+", name)[0]
    if "iPSC" in name:
        return ("iPSC", "iPSC", None)
    if "intermediate" in name:
        return (donor, "intermediate", None)
    if "Fib" in name:
        return (donor, "Fib", None)
    m = re.search(r"_(\d+)days", name)
    day = int(m.group(1)) if m else None
    if "transiently_reprogrammed" in name:
        return (donor, "MPTR", day)
    if "failed" in name:
        return (donor, "failed", day)
    if "negative_control" in name:
        return (donor, "NC", day)
    return (donor, "OTHER", day)


def load_matrix(url, tag):
    data = gzip.decompress(urllib.request.urlopen(url,
                                                  timeout=1800).read())
    lines = data.decode().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    samples = hdr[NCOLS:]
    meta = [parse_group(s) for s in samples]
    print(f"[{tag}] samples={len(samples)} "
          f"groups={defaultdict(int, {g: sum(1 for m in meta if m[1]==g)
                                          for g in set(m[1] for m in meta)})}",
          flush=True)
    rows = {}
    hits = set()
    for ln in lines[1:]:
        p = ln.split("\t")
        sym = p[0].upper()
        if sym in SIG_UP or sym in SIG_DN:
            hits.add(sym)
            # 预注册冻结：同 symbol 多行取均值（log2 RPM 不可加）
            rows.setdefault(sym, []).append(
                np.array(p[NCOLS:], dtype=np.float64))
    print(f"[{tag}] hit up={len(hits & SIG_UP)}/363 "
          f"dn={len(hits & SIG_DN)}/227", flush=True)
    syms = sorted(rows)
    X = np.vstack([np.mean(rows[s], axis=0) for s in syms])
    mu = X.mean(axis=1, keepdims=True)
    sd = X.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    iu = [i for i, s in enumerate(syms) if s in SIG_UP]
    idn = [i for i, s in enumerate(syms) if s in SIG_DN]
    a_sig = Z[iu].mean(axis=0) - Z[idn].mean(axis=0)
    return samples, meta, a_sig


def one_sided_lower_p(x0, x1):
    t, p2 = stats.ttest_ind(x1, x0, equal_var=False)
    return p2 / 2 if t < 0 else 1 - p2 / 2


def analyze(tag, samples, meta, a_sig, ref="Fib",
            compare=("MPTR", "NC", "failed")):
    """主分析：逐供体 grp vs ref + iPSC 锚。

    exp1 矩阵无 Fib 基线（审计确认），复刻队列 ref=NC
    （同批 Sendai 空载诱导对照）仅比较 MPTR。
    """
    idx = {"Fib": defaultdict(list), "MPTR": defaultdict(list),
           "NC": defaultdict(list), "failed": defaultdict(list),
           "intermediate": defaultdict(list), "iPSC": []}
    for i, (donor, grp, day) in enumerate(meta):
        if grp == "iPSC":
            idx["iPSC"].append(i)
        else:
            idx[grp][donor].append(i)
    rows = []
    ref_all = np.array([a_sig[i] for d, ii in idx[ref].items()
                        for i in ii])
    for grp in compare:
        for donor, ii in sorted(idx[grp].items()):
            ref_d = np.array([a_sig[i] for i in idx[ref].get(donor, [])])
            x1 = a_sig[np.array(ii)]
            if len(ref_d) == 0:
                continue
            d = float(x1.mean() - ref_d.mean())
            p = one_sided_lower_p(ref_d, x1) if (len(x1) >= 2 and
                                                 len(ref_d) >= 2) else np.nan
            rows.append(dict(matrix=tag, group=grp, donor=donor,
                             ref=ref, n_grp=len(ii), n_ref=len(ref_d),
                             a_grp=float(x1.mean()),
                             a_ref=float(ref_d.mean()),
                             delta=d, p_onesided=p))
            print(f"  [{tag}] {grp} {donor}: n={len(ii)} "
                  f"d={d:+.3f} p={p}", flush=True)
    # 合并（全部供体）
    out = {}
    for grp in compare:
        ii = [i for d, lis in idx[grp].items() for i in lis]
        if ii and len(ref_all):
            out[grp] = float(a_sig[np.array(ii)].mean()
                             - ref_all.mean())
            print(f"  [{tag}] POOLED {grp} vs {ref}: delta={out[grp]:+.3f}",
                  flush=True)
    # iPSC 锚（仅 part2 主队列）
    if idx["iPSC"] and len(ref_all) and ref == "Fib":
        ip = float(a_sig[np.array(idx["iPSC"])].mean())
        out["iPSC"] = ip - float(ref_all.mean())
        print(f"  [{tag}] POOLED iPSC: delta={out['iPSC']:+.3f}",
              flush=True)
    # 供体级 MPTR 方向
    mptr_dirs = [r for r in rows if r["group"] == "MPTR"]
    n_sig = sum(1 for r in mptr_dirs
                if np.isfinite(r["p_onesided"]) and r["p_onesided"] < 0.05)
    n_neg = sum(1 for r in mptr_dirs if r["delta"] < 0)
    print(f"  [{tag}] MPTR donors: neg={n_neg}/{len(mptr_dirs)} "
          f"sig={n_sig}/{len(mptr_dirs)}", flush=True)
    return rows, out, n_sig, len(mptr_dirs)


s2, m2, a2 = load_matrix(M2, "part2-PRIMARY")
rows2, pooled2, n_sig2, n_don2 = analyze("part2", s2, m2, a2)
s1, m1, a1 = load_matrix(M1, "exp1-REPL")
rows1, pooled1, n_sig1, n_don1 = analyze("exp1", s1, m1, a1,
                                         ref="NC", compare=("MPTR",))

import csv as _csv
allrows = rows2 + rows1
if allrows:
    with open("/kaggle/working/task46_deltas.csv", "w",
              newline="") as f:
        w = _csv.DictWriter(f, fieldnames=list(allrows[0].keys()))
        w.writeheader()
        w.writerows(allrows)
with open("/kaggle/working/task46_pooled.csv", "w", newline="") as f:
    w = _csv.writer(f)
    w.writerow(["matrix"] + ["delta_" + k for k in
                             sorted(set(list(pooled2) + list(pooled1)))])
    w.writerow(["part2"] + [pooled2.get(k, "") for k in
                            sorted(set(list(pooled2) + list(pooled1)))])
    w.writerow(["exp1"] + [pooled1.get(k, "") for k in
                           sorted(set(list(pooled2) + list(pooled1)))])

print("\n=== P20 VERDICT (primary=part2) ===", flush=True)
d_mptr = pooled2.get("MPTR", np.nan)
d_nc = pooled2.get("NC", np.nan)
d_fail = pooled2.get("failed", np.nan)
d_ipsc = pooled2.get("iPSC", np.nan)
# 降级如实：part2 每供体 Fib 仅 1 例 -> 逐供体 Welch p 不可测
# （NOT-TESTABLE），供体判据降级为方向计数（≥2/3 负向）
n_neg2 = sum(1 for r in rows2 if r["group"] == "MPTR" and r["delta"] < 0)
n_don2_rows = sum(1 for r in rows2 if r["group"] == "MPTR")
pred1 = (n_sig2 >= 2 or n_neg2 >= 2) and -2.2 <= d_mptr <= -0.3
pred2 = (abs(d_nc) <= 0.15 and abs(d_fail) <= 0.15)
pred3 = (abs(d_ipsc) <= 0.5)
rep = pooled1.get("MPTR", np.nan) < 0
print(f"pred1 MPTR reset: pooled d={d_mptr:+.3f} in [-2.2,-0.3]; "
      f"donor sig={n_sig2} / neg-dir={n_neg2}/{n_don2_rows} "
      f"(donor p NOT-TESTABLE: Fib n=1/donor -> 方向计数降级) -> {pred1}",
      flush=True)
print(f"pred2 controls flat: NC d={d_nc:+.3f} fail d={d_fail:+.3f} "
      f"(|d|<=0.15) -> {pred2}", flush=True)
print(f"pred3 iPSC no-reset: iPSC d={d_ipsc:+.3f} (|d|<=0.5) -> {pred3}",
      flush=True)
print(f"exp1 replication: d={pooled1.get('MPTR', np.nan):+.3f} <0 -> {rep}",
      flush=True)
if pred1 and pred2 and pred3:
    verdict = "SUPPORTED"
elif pred1:
    verdict = "PARTIAL"
else:
    verdict = "NOT SUPPORTED"
print("VERDICT:", verdict, flush=True)
with open("/kaggle/working/task46_verdict.txt", "w") as f:
    f.write(f"{verdict}\npred1={pred1}\npred2={pred2}\npred3={pred3}\n"
            f"exp1_rep={rep}\nd_mptr={d_mptr}\n")
print("DONE", flush=True)
'''
S46 = S46.replace("__SIG_UPUP__", SIG_UPUP).replace(
    "__SIG_UPDN__", SIG_UPDN)
write_pkg("task46_mptr_frozen", "task46_mptr_frozen.py", S46)
