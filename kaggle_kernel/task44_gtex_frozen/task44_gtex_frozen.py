"""task44：GTEx V8 人体年龄梯度 A 轴检验（预注册冻结口径）。

单元 = SMTSD 逐 gct 文件；A_sig = mean(z_up) - mean(z_dn)（log1p TPM，
文件内逐基因 z）。主检验判据见 preregistered_gtex_age_gradient.md。
"""
import gzip
import re
import urllib.request

import numpy as np
from scipy import stats

BASE = "https://storage.googleapis.com/adult-gtex"
ANNO = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
SUBJ = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
TPM_DIR = BASE + "/bulk-gex/v8/rna-seq/tpms-by-tissue/"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]

SIG_UP = {"1700030C10RIK", "6530402F18RIK", "A530032D15RIK", "A530040E14RIK", "ABAT", "ABCA8A", "ABCB1B", "ACER2", "ACTR3B", "ADCYAP1R1", "AKNA", "AKR1B8", "AKR1C13", "ALDH1A1", "ALOX12", "AMHR2", "AMY1", "ANKRD1", "ANKRD12", "ANKRD6", "AOAH", "APOD", "APOL10B", "APOL11A", "AR", "ARHGAP15", "ARHGAP30", "ARHGAP45", "ASS1", "ATP2A3", "B2M", "BC051142", "BC064078", "BANK1", "BCL11B", "BHLHE40", "BHLHE41", "BICD1", "BIN2", "BLNK", "BMP3", "BNC2", "C130026I21RIK", "C1QA", "C1QB", "C1QC", "C3AR1", "C4B", "C7", "CACNA1A", "CACNA1H", "CACNA2D3", "CADM1", "CAMK2B", "CASP1", "CASP12", "CASP4", "CCL5", "CCL8", "CCR2", "CCR5", "CD163L1", "CD19", "CD200R4", "CD209F", "CD22", "CD37", "CD3E", "CD44", "CD52", "CD6", "CD68", "CD72", "CD74", "CD79A", "CD80", "CD83", "CD84", "CD96", "CDS1", "CELA1", "CIART", "CIITA", "CIRBP", "CLCA3A1", "CLEC10A", "CLEC12A", "CLEC2G", "CLEC7A", "CORO1A", "CPEB1", "CPEB2", "CPNE7", "CPNE8", "CPXM2", "CSF2RB", "CTSS", "CXCL13", "CXCL14", "CXCL16", "CXCR3", "CXCR6", "CYBB", "CYFIP2", "CYGB", "CYSTM1", "CYTH4", "CYTIP", "DBP", "DERL3", "DKK3", "DLG2", "DNAJB13", "DNASE1L3", "DOCK2", "DOK3", "DPYD", "DUSP8", "EAF2", "EFEMP1", "EGR1", "ENPP1", "ENPP5", "FCGR2B", "FGF13", "FGGY", "FMN1", "FMO2", "FOLH1", "FOXRED2", "FXYD5", "GIMAP3", "GLDC", "GM10451", "GM15433", "GM15519", "GM2619", "GM36816", "GM45716", "GM4759", "GM7609", "GM8369", "GPNMB", "GPR183", "GRID1", "H2-AA", "H2-AB1", "H2-D1", "H2-DMB1", "H2-DMB2", "H2-EB1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "HCLS1", "HPGDS", "HPSE", "HSPA2", "HSPB7", "IER3", "IGHA", "IGHG1", "IGHG2B", "IGHG2C", "IGHM", "IGHV1-26", "IGHV1-53", "IGHV1-55", "IGHV1-9", "IGHV11-2", "IGHV5-17", "IGKC", "IGKV1-117", "IGKV12-44", "IGKV14-126", "IGKV3-2", "IGKV4-55", "IGKV4-59", "IGKV5-39", "IGKV6-20", "IGLC1", "IGLC2", "IGLV1", "IGLV3", "IKZF1", "IKZF2", "IKZF3", "IL17RE", "IL21R", "IL5RA", "IL7R", "INMT", "ITGAL", "ITGB2", "ITGB5", "ITGB7", "JCHAIN", "JUNB", "KCNJ15", "KIF1A", "KIF21B", "KLF14", "LAG3", "LAIR1", "LAPTM5", "LAT", "LAT2", "LAX1", "LCP1", "LEP", "LILR4B", "LILRB4A", "LMNTD1", "LPCAT2", "LRRC3", "LTBP2", "LY6D", "LY86", "LY9", "LYZ2", "MAP4K1", "MBLAC2", "MCOLN2", "MMP12", "MPEG1", "MPL", "MR1", "MRVI1", "MS4A4B", "MS4A7", "MYL4", "MYO1F", "MYOM3", "MYOT", "MZB1", "NAIP2", "NBEA", "NCF4", "NCKAP1L", "NDNF", "NLRC5", "NPHP3", "NPR3", "NQO1", "NR4A1", "NTNG2", "OBSCN", "OCIAD2", "OSBPL3", "OTULINL", "PAQR7", "PARP3", "PENK", "PER2", "PER3", "PHACTR1", "PHLDA3", "PIK3AP1", "PIRB", "PISD-PS1", "PKP2", "PLA2G2D", "PLD4", "PLEK", "PLEKHB1", "PLSCR2", "PLTP", "POU2AF1", "POU2F2", "PRDM1", "PRKAG3", "PRKCZ", "PRR32", "PRUNE2", "PSD4", "PTPN18", "PTPN22", "PTPRC", "RAB11FIP4", "RAC2", "RASAL3", "RASGRF2", "RASGRP1", "RBM3", "RHOH", "RIC3", "RIPK4", "RIPOR2", "RNF180", "RORC", "RRAGC", "RUBCNL", "RYR1", "SAMD3", "SASH3", "SCN1B", "SDC1", "SELPLG", "SEMA4D", "SERPINA3G", "SERPINB6A", "SERPINE2", "SERPINI1", "SH2D4A", "SH3RF2", "SHISA3", "SLA", "SLAMF1", "SLAMF6", "SLAMF7", "SLAMF8", "SLC11A1", "SLC12A5", "SLC2A3", "SLPI", "SMPDL3B", "SNCG", "SNHG11", "SP110", "SP140", "SPACA1", "SREBF1", "SYNGR1", "TANC2", "TAP1", "TCAP", "TENM4", "TFR2", "THSD7A", "TIGIT", "TIMP4", "TMEM45B", "TNFAIP2", "TNFRSF13B", "TNFRSF26", "TNFSF8", "TPM2", "TRABD2B", "TRPC1", "TRPS1", "TSPAN17", "TTN", "UBE2E2", "UFSP1", "UNC13D", "UNC79", "UNC93B1", "VCAM1", "VGLL3", "VIPR2", "VPS13A", "VSIG4", "VWC2", "VWF", "WDFY4", "WFDC17", "ZAP70", "ZBTB32", "ZEB2", "ZFP773", "ZFYVE28"}
SIG_DN = {"1810055G02RIK", "AI506816", "ACRBP", "ADAM12", "ADAMTS12", "ADAMTS2", "ADAMTSL2", "AHSA1", "AHSA2", "ALS2CL", "ANGPTL4", "ANTXR1", "APBA3", "APLNR", "ARMCX3", "ARNTL", "ASPN", "ATP1B2", "BCL7A", "BMP1", "BVES", "C1QTNF6", "CALR", "CAPN6", "CAR2", "CAR4", "CAVIN2", "CCDC28B", "CCDC69", "CCDC80", "CCNJL", "CCNL1", "CCNL2", "CD34", "CDKN1B", "CDKN1C", "CEP57L1", "CHCHD10", "CHCHD7", "CHD3", "CLDN1", "CNN1", "COCH", "COL15A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A3", "CPM", "DBI", "DCAKD", "DCBLD1", "DCUN1D5", "DGKA", "DIO1", "DOCK9", "DPP4", "DPYSL3", "DYRK2", "ECHDC1", "ECM2", "EDARADD", "EIF4A2", "ELN", "ELOVL5", "ELOVL6", "EMID1", "ESAM", "FAM210B", "FBN1", "FIBIN", "FKBP4", "FRAT1", "FSTL1", "GLRX5", "GM17709", "GM28370", "GM42547", "GM47585", "GMCL1", "GON7", "GPSM2", "GPX7", "GPX8", "GTF2E2", "GZMA", "HACD1", "HADHA", "HEPH", "HEYL", "HIST2H2BE", "HIST2H4", "HSP90B1", "HSPA4L", "HSPD1", "HSPE1", "HSPH1", "IFI206", "IFI209", "IFI213", "IFI214", "IFI44", "IFRD2", "IGF1", "IGFBP3", "IGSF10", "IMPA2", "IP6K3", "ISG15", "ISLR", "ITM2A", "JOSD2", "KDELR2", "KDELR3", "KLK1", "KLRB1C", "KMT5C", "LAMB1", "LAMC1", "LEF1", "LIPG", "LMAN2L", "LOX", "LPAR6", "LRRC1", "LUM", "MALAT1", "MAP10", "MCOLN3", "MEG3", "MFAP2", "MFAP4", "MFAP5", "MMP2", "MOB1B", "MPC2", "MPZL1", "MX2", "MYO1B", "NCBP2", "NCR1", "NDUFA4L2", "NDUFV2", "NID2", "NMT2", "NPNT", "NREP", "OAS1A", "OAS2", "OAS3", "OBSL1", "OLFML2B", "OPN3", "P3H1", "P4HA1", "PANK1", "PCDH18", "PCSK5", "PCYOX1L", "PDGFRL", "PDIA6", "PEG3", "PLOD2", "PNISR", "PNKD", "POSTN", "PPM1K", "RAPGEFL1", "RCN1", "RCN3", "RFLNB", "RFTN2", "RGS4", "RGS5", "RHOU", "RMND1", "RNF122", "RNF125", "RPS4L", "RRBP1", "RSRP1", "S100A10", "SCARB1", "SCHIP1", "SCUBE2", "SERPINA3K", "SERPINH1", "SESN1", "SH3PXD2A", "SLC16A1", "SLC26A6", "SLC36A2", "SMC4", "SORCS2", "SOX4", "SPARC", "SPON2", "SRPX", "STMN1", "SYT12", "TCEAL9", "TCIM", "TEAD2", "TET1", "THBS3", "THY1", "TIMM44", "TMEM208", "TMEM229B", "TNC", "TRP53INP2", "TSPAN7", "UQCRFS1", "UQCRH", "VPREB3", "WIF1", "XRCC6", "YBEY", "ZFP57", "ZKSCAN3"}


def fetch(url):
    req = urllib.request.Request(url)
    return urllib.request.urlopen(req, timeout=600).read()


# ---- 0. 注释 join ----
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

# SMTSD -> 文件 slug（机械规范化 + 2 个特例）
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
print("SMTSD units:", len(cnt), flush=True)


def admissible(cc):
    """冻结规则：总样本>=100 且 >=5 档每档>=5。"""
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
for u in cand:
    print("  CAND", u, dict(cnt[u]), flush=True)
print("excluded units:", len(excl), flush=True)
for u, (tot, nb) in sorted(excl.items()):
    print(f"  EXCL {u} tot={tot} nbins>=5={nb}", flush=True)

# ---- 1. 逐单元下载 gct 并打分 ----


def score_unit(smtsd):
    """下载逐组织 gct，流式过滤签名基因，返回 (cols, A_sig, n_up, n_dn)。"""
    slug = norm_slug(smtsd)
    url = f"{TPM_DIR}gene_tpm_2017-06-05_v8_{slug}.gct.gz"
    req = urllib.request.Request(url)
    op = urllib.request.urlopen(req, timeout=1800)
    gz = gzip.GzipFile(fileobj=op)
    gz.readline()  # #1.2/#1.3
    gz.readline()  # 维度行
    h = gz.readline().decode().rstrip("\n").split("\t")
    # symbol 列机械定位：v1.2 全量 = Name/Description（列 1）；
    # v1.3 逐组织 = id/Name/Description（列 2）
    sym_idx = h.index("Description")
    cols = h[sym_idx + 1:]
    want_up, want_dn = [], []
    n_up, n_dn = 0, 0
    for line in gz:
        # 定位第 sym_idx 个 tab，symbol 在其后一段
        pos = -1
        for _ in range(sym_idx):
            pos = line.find(b"\t", pos + 1)
        p2 = line.find(b"\t", pos + 1)
        sym = line[pos + 1:p2].decode().upper()
        if sym in SIG_UP:
            n_up += 1
            want_up.append(np.fromstring(line[p2 + 1:].decode(), sep="\t"))
        elif sym in SIG_DN:
            n_dn += 1
            want_dn.append(np.fromstring(line[p2 + 1:].decode(), sep="\t"))
    op.close()
    X = np.vstack(want_up + want_dn).astype(np.float64)
    Z = np.log1p(X)
    mu = Z.mean(axis=1, keepdims=True)
    sd = Z.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (Z - mu) / sd
    nu = len(want_up)
    a_sig = Z[:nu].mean(axis=0) - Z[nu:].mean(axis=0)
    return cols, a_sig, n_up, n_dn


rows_main = []
rows_bins = []
unit_scores = {}
for k, smsd in enumerate(cand):
    try:
        cols, a_sig, n_up, n_dn = score_unit(smsd)
    except Exception as ex:
        print(f"[{k+1}/{len(cand)}] {smsd} FETCH-ERR {ex!r}", flush=True)
        continue
    ages, sexes, dths, batch = [], [], [], []
    keep = []
    for j, sid in enumerate(cols):
        m = smeta.get(sid)
        if m is None:
            continue
        keep.append(j)
        ages.append(m[2]); sexes.append(m[3]); dths.append(m[4])
        batch.append(m[5])
    a_sig = a_sig[keep]
    n_eff = len(keep)
    ok, tot, nb = admissible(Counter(ages))
    smts = smeta[cols[keep[0]]][0]
    print(f"[{k+1}/{len(cand)}] {smsd} n={n_eff}/{tot} up_hit={n_up} "
          f"dn_hit={n_dn} adm={ok}", flush=True)
    if not ok:
        print(f"  -> excluded at final stage (bins={dict(Counter(ages))})",
              flush=True)
        continue
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(ai, a_sig)
    rows_main.append(dict(smtsd=smsd, smts=smts, n=n_eff, up_hit=n_up,
                          dn_hit=n_dn, rho=float(rho), p=float(p)))
    unit_scores[smsd] = (a_sig, ages, sexes, dths, batch, smts)
    for a in AGE_BINS:
        m = np.array([x == a for x in ages])
        if m.sum() > 0:
            rows_bins.append(dict(smtsd=smsd, age=a, n=int(m.sum()),
                                  mean=float(a_sig[m].mean()),
                                  sd=float(a_sig[m].std())))
    print(f"  rho={rho:.4f} p={p:.3e}", flush=True)

# BH FDR（主检验单元集）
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

if rows_main:
    q = bh_fdr([r["p"] for r in rows_main])
    for r, qq in zip(rows_main, q):
        r["q"] = float(qq)
        r["rho_dir"] = "pos" if r["rho"] > 0 else "neg"
        r["sig_pos"] = (r["rho"] > 0 and qq < 0.05)
        r["sig_neg"] = (r["rho"] < 0 and qq < 0.05)
    import csv as _csv
    with open("/kaggle/working/gtex_tissue_rhos.csv", "w", newline="") as f:
        w = _csv.DictWriter(f, fieldnames=list(rows_main[0].keys()))
        w.writeheader()
        w.writerows(rows_main)
    with open("/kaggle/working/gtex_age_bin_means.csv", "w",
              newline="") as f:
        w = _csv.DictWriter(f, fieldnames=["smtsd", "age", "n", "mean", "sd"])
        w.writeheader()
        w.writerows(rows_bins)

    n_t = len(rows_main)
    n_pos = sum(r["sig_pos"] for r in rows_main)
    n_neg = sum(r["sig_neg"] for r in rows_main)
    n_posdir = sum(r["rho"] > 0 for r in rows_main)
    print("\n=== MAIN VERDICT ===", flush=True)
    print(f"N_t={n_t}  sig_pos(q<0.05)={n_pos}  sig_neg={n_neg}  "
          f"pos_dir={n_posdir}/{n_t}", flush=True)
    if n_t < 10:
        verdict = "DOWNGRADED(N_t<10)"
    elif n_pos >= 6 and n_pos > n_neg:
        verdict = "SUPPORTED"
    elif n_pos >= 3:
        verdict = "PARTIAL"
    else:
        verdict = "NOT SUPPORTED"
    print("VERDICT:", verdict, flush=True)

# ---- 2. 次检验 ----
import csv as _csv

# a. SMTS Stouffer 合并
bysmts = defaultdict(list)
for r in rows_main:
    bysmts[r["smts"]].append(r)
with open("/kaggle/working/gtex_smts_stouffer.csv", "w",
          newline="") as f:
    w = _csv.writer(f)
    w.writerow(["smts", "n_units", "stouffer_z", "stouffer_p",
                "rho_min", "rho_max", "n_sig_pos"])
    for smts, rs in sorted(bysmts.items()):
        zs = [stats.norm.ppf(1 - r["p"]) * (1 if r["rho"] > 0 else -1)
              for r in rs]
        z = np.sum(zs) / np.sqrt(len(zs))
        w.writerow([smts, len(rs), float(z),
                    float(1 - stats.norm.cdf(z)),
                    min(r["rho"] for r in rs),
                    max(r["rho"] for r in rs),
                    sum(r["sig_pos"] for r in rs)])

# b. 性别分层（每性别 >=30 的单元）
rows_sex = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    for sex in ("1", "2"):
        m = np.array([s == sex for s in sexes])
        if m.sum() < 30:
            continue
        ai = np.array([AGE_BINS.index(a) for a in ages])[m]
        rho, p = stats.spearmanr(ai, a_sig[m])
        rows_sex.append(dict(smtsd=smsd, smts=smts, sex=sex, n=int(m.sum()),
                             rho=float(rho), p=float(p)))
with open("/kaggle/working/gtex_sex_split.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "smts", "sex", "n",
                                       "rho", "p"])
    w.writeheader()
    w.writerows(rows_sex)
both = defaultdict(dict)
for r in rows_sex:
    both[r["smtsd"]][r["sex"]] = r
n_same_dir = sum(1 for d in both.values() if len(d) == 2 and
                 d["1"]["rho"] > 0 and d["2"]["rho"] > 0)
print(f"sex split: units both-sex={len(both)} same-positive-dir="
      f"{n_same_dir}", flush=True)

# c. 脑区专项
with open("/kaggle/working/gtex_brain_regions.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "n", "rho", "p", "q"])
    w.writeheader()
    qmap = {r["smtsd"]: r["q"] for r in rows_main}
    for r in rows_main:
        if r["smtsd"].startswith("Brain"):
            w.writerow({k: r[k] for k in ["smtsd", "n", "rho", "p"]} |
                       {"q": qmap[r["smtsd"]]})

# d. 批次-年龄警示（SMNABTCH 含非数字如 BP-43693，类别码化）
import pandas as _pd
rows_b = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    bi = _pd.factorize(batch)[0].astype(np.float64)
    ai = np.array([AGE_BINS.index(a) for a in ages])
    rho, p = stats.spearmanr(bi, ai)
    rows_b.append(dict(smtsd=smsd, rho_batch_age=float(rho), p=float(p)))
with open("/kaggle/working/gtex_batch_age.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "rho_batch_age", "p"])
    w.writeheader()
    w.writerows(rows_b)

# e. DTHHRDY 弱参照
rows_d = []
for smsd, (a_sig, ages, sexes, dths, batch, smts) in unit_scores.items():
    di = np.array([int(d) if d.isdigit() else -1 for d in dths])
    m = di > 0
    if m.sum() < 30:
        continue
    rho, p = stats.spearmanr(di[m], a_sig[m])
    rows_d.append(dict(smtsd=smsd, n=int(m.sum()), rho=float(rho),
                       p=float(p)))
with open("/kaggle/working/gtex_dthhrdy.csv", "w", newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["smtsd", "n", "rho", "p"])
    w.writeheader()
    w.writerows(rows_d)

print("\nFINAL VERDICT:", verdict if rows_main else "NO-UNITS", flush=True)
print("DONE", flush=True)
