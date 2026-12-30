"""task44 补丁：批次残差化敏感性（P18s1）+ GI 组成分解（P18s2）。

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

SIG_UP = {"1700030C10RIK", "6530402F18RIK", "A530032D15RIK", "A530040E14RIK", "ABAT", "ABCA8A", "ABCB1B", "ACER2", "ACTR3B", "ADCYAP1R1", "AKNA", "AKR1B8", "AKR1C13", "ALDH1A1", "ALOX12", "AMHR2", "AMY1", "ANKRD1", "ANKRD12", "ANKRD6", "AOAH", "APOD", "APOL10B", "APOL11A", "AR", "ARHGAP15", "ARHGAP30", "ARHGAP45", "ASS1", "ATP2A3", "B2M", "BC051142", "BC064078", "BANK1", "BCL11B", "BHLHE40", "BHLHE41", "BICD1", "BIN2", "BLNK", "BMP3", "BNC2", "C130026I21RIK", "C1QA", "C1QB", "C1QC", "C3AR1", "C4B", "C7", "CACNA1A", "CACNA1H", "CACNA2D3", "CADM1", "CAMK2B", "CASP1", "CASP12", "CASP4", "CCL5", "CCL8", "CCR2", "CCR5", "CD163L1", "CD19", "CD200R4", "CD209F", "CD22", "CD37", "CD3E", "CD44", "CD52", "CD6", "CD68", "CD72", "CD74", "CD79A", "CD80", "CD83", "CD84", "CD96", "CDS1", "CELA1", "CIART", "CIITA", "CIRBP", "CLCA3A1", "CLEC10A", "CLEC12A", "CLEC2G", "CLEC7A", "CORO1A", "CPEB1", "CPEB2", "CPNE7", "CPNE8", "CPXM2", "CSF2RB", "CTSS", "CXCL13", "CXCL14", "CXCL16", "CXCR3", "CXCR6", "CYBB", "CYFIP2", "CYGB", "CYSTM1", "CYTH4", "CYTIP", "DBP", "DERL3", "DKK3", "DLG2", "DNAJB13", "DNASE1L3", "DOCK2", "DOK3", "DPYD", "DUSP8", "EAF2", "EFEMP1", "EGR1", "ENPP1", "ENPP5", "FCGR2B", "FGF13", "FGGY", "FMN1", "FMO2", "FOLH1", "FOXRED2", "FXYD5", "GIMAP3", "GLDC", "GM10451", "GM15433", "GM15519", "GM2619", "GM36816", "GM45716", "GM4759", "GM7609", "GM8369", "GPNMB", "GPR183", "GRID1", "H2-AA", "H2-AB1", "H2-D1", "H2-DMB1", "H2-DMB2", "H2-EB1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "HCLS1", "HPGDS", "HPSE", "HSPA2", "HSPB7", "IER3", "IGHA", "IGHG1", "IGHG2B", "IGHG2C", "IGHM", "IGHV1-26", "IGHV1-53", "IGHV1-55", "IGHV1-9", "IGHV11-2", "IGHV5-17", "IGKC", "IGKV1-117", "IGKV12-44", "IGKV14-126", "IGKV3-2", "IGKV4-55", "IGKV4-59", "IGKV5-39", "IGKV6-20", "IGLC1", "IGLC2", "IGLV1", "IGLV3", "IKZF1", "IKZF2", "IKZF3", "IL17RE", "IL21R", "IL5RA", "IL7R", "INMT", "ITGAL", "ITGB2", "ITGB5", "ITGB7", "JCHAIN", "JUNB", "KCNJ15", "KIF1A", "KIF21B", "KLF14", "LAG3", "LAIR1", "LAPTM5", "LAT", "LAT2", "LAX1", "LCP1", "LEP", "LILR4B", "LILRB4A", "LMNTD1", "LPCAT2", "LRRC3", "LTBP2", "LY6D", "LY86", "LY9", "LYZ2", "MAP4K1", "MBLAC2", "MCOLN2", "MMP12", "MPEG1", "MPL", "MR1", "MRVI1", "MS4A4B", "MS4A7", "MYL4", "MYO1F", "MYOM3", "MYOT", "MZB1", "NAIP2", "NBEA", "NCF4", "NCKAP1L", "NDNF", "NLRC5", "NPHP3", "NPR3", "NQO1", "NR4A1", "NTNG2", "OBSCN", "OCIAD2", "OSBPL3", "OTULINL", "PAQR7", "PARP3", "PENK", "PER2", "PER3", "PHACTR1", "PHLDA3", "PIK3AP1", "PIRB", "PISD-PS1", "PKP2", "PLA2G2D", "PLD4", "PLEK", "PLEKHB1", "PLSCR2", "PLTP", "POU2AF1", "POU2F2", "PRDM1", "PRKAG3", "PRKCZ", "PRR32", "PRUNE2", "PSD4", "PTPN18", "PTPN22", "PTPRC", "RAB11FIP4", "RAC2", "RASAL3", "RASGRF2", "RASGRP1", "RBM3", "RHOH", "RIC3", "RIPK4", "RIPOR2", "RNF180", "RORC", "RRAGC", "RUBCNL", "RYR1", "SAMD3", "SASH3", "SCN1B", "SDC1", "SELPLG", "SEMA4D", "SERPINA3G", "SERPINB6A", "SERPINE2", "SERPINI1", "SH2D4A", "SH3RF2", "SHISA3", "SLA", "SLAMF1", "SLAMF6", "SLAMF7", "SLAMF8", "SLC11A1", "SLC12A5", "SLC2A3", "SLPI", "SMPDL3B", "SNCG", "SNHG11", "SP110", "SP140", "SPACA1", "SREBF1", "SYNGR1", "TANC2", "TAP1", "TCAP", "TENM4", "TFR2", "THSD7A", "TIGIT", "TIMP4", "TMEM45B", "TNFAIP2", "TNFRSF13B", "TNFRSF26", "TNFSF8", "TPM2", "TRABD2B", "TRPC1", "TRPS1", "TSPAN17", "TTN", "UBE2E2", "UFSP1", "UNC13D", "UNC79", "UNC93B1", "VCAM1", "VGLL3", "VIPR2", "VPS13A", "VSIG4", "VWC2", "VWF", "WDFY4", "WFDC17", "ZAP70", "ZBTB32", "ZEB2", "ZFP773", "ZFYVE28"}
SIG_DN = {"1810055G02RIK", "AI506816", "ACRBP", "ADAM12", "ADAMTS12", "ADAMTS2", "ADAMTSL2", "AHSA1", "AHSA2", "ALS2CL", "ANGPTL4", "ANTXR1", "APBA3", "APLNR", "ARMCX3", "ARNTL", "ASPN", "ATP1B2", "BCL7A", "BMP1", "BVES", "C1QTNF6", "CALR", "CAPN6", "CAR2", "CAR4", "CAVIN2", "CCDC28B", "CCDC69", "CCDC80", "CCNJL", "CCNL1", "CCNL2", "CD34", "CDKN1B", "CDKN1C", "CEP57L1", "CHCHD10", "CHCHD7", "CHD3", "CLDN1", "CNN1", "COCH", "COL15A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A3", "CPM", "DBI", "DCAKD", "DCBLD1", "DCUN1D5", "DGKA", "DIO1", "DOCK9", "DPP4", "DPYSL3", "DYRK2", "ECHDC1", "ECM2", "EDARADD", "EIF4A2", "ELN", "ELOVL5", "ELOVL6", "EMID1", "ESAM", "FAM210B", "FBN1", "FIBIN", "FKBP4", "FRAT1", "FSTL1", "GLRX5", "GM17709", "GM28370", "GM42547", "GM47585", "GMCL1", "GON7", "GPSM2", "GPX7", "GPX8", "GTF2E2", "GZMA", "HACD1", "HADHA", "HEPH", "HEYL", "HIST2H2BE", "HIST2H4", "HSP90B1", "HSPA4L", "HSPD1", "HSPE1", "HSPH1", "IFI206", "IFI209", "IFI213", "IFI214", "IFI44", "IFRD2", "IGF1", "IGFBP3", "IGSF10", "IMPA2", "IP6K3", "ISG15", "ISLR", "ITM2A", "JOSD2", "KDELR2", "KDELR3", "KLK1", "KLRB1C", "KMT5C", "LAMB1", "LAMC1", "LEF1", "LIPG", "LMAN2L", "LOX", "LPAR6", "LRRC1", "LUM", "MALAT1", "MAP10", "MCOLN3", "MEG3", "MFAP2", "MFAP4", "MFAP5", "MMP2", "MOB1B", "MPC2", "MPZL1", "MX2", "MYO1B", "NCBP2", "NCR1", "NDUFA4L2", "NDUFV2", "NID2", "NMT2", "NPNT", "NREP", "OAS1A", "OAS2", "OAS3", "OBSL1", "OLFML2B", "OPN3", "P3H1", "P4HA1", "PANK1", "PCDH18", "PCSK5", "PCYOX1L", "PDGFRL", "PDIA6", "PEG3", "PLOD2", "PNISR", "PNKD", "POSTN", "PPM1K", "RAPGEFL1", "RCN1", "RCN3", "RFLNB", "RFTN2", "RGS4", "RGS5", "RHOU", "RMND1", "RNF122", "RNF125", "RPS4L", "RRBP1", "RSRP1", "S100A10", "SCARB1", "SCHIP1", "SCUBE2", "SERPINA3K", "SERPINH1", "SESN1", "SH3PXD2A", "SLC16A1", "SLC26A6", "SLC36A2", "SMC4", "SORCS2", "SOX4", "SPARC", "SPON2", "SRPX", "STMN1", "SYT12", "TCEAL9", "TCIM", "TEAD2", "TET1", "THBS3", "THY1", "TIMM44", "TMEM208", "TMEM229B", "TNC", "TRP53INP2", "TSPAN7", "UQCRFS1", "UQCRH", "VPREB3", "WIF1", "XRCC6", "YBEY", "ZFP57", "ZKSCAN3"}

# v4 主表逐位对照基准 {smtsd: (rho, sig_pos, sig_neg)}
V4 = {"Adipose - Subcutaneous": (0.09425205882894937, True, False), "Adipose - Visceral (Omentum)": (-0.0776118816682689, False, False), "Adrenal Gland": (0.23298427285182716, True, False), "Artery - Aorta": (0.0440078345665832, False, False), "Artery - Coronary": (0.051808064340831926, False, False), "Artery - Tibial": (0.24226197043373102, True, False), "Brain - Amygdala": (0.3332714534264437, True, False), "Brain - Caudate (basal ganglia)": (0.24460933671022875, True, False), "Brain - Cerebellar Hemisphere": (0.28462157926556286, True, False), "Brain - Cerebellum": (0.33236851472817686, True, False), "Brain - Cortex": (0.07455053544165047, False, False), "Brain - Frontal Cortex (BA9)": (0.1292315741514156, False, False), "Brain - Hippocampus": (0.1984648170294104, True, False), "Brain - Hypothalamus": (0.36141149784824317, True, False), "Brain - Nucleus accumbens (basal ganglia)": (0.18623257881875474, True, False), "Brain - Putamen (basal ganglia)": (0.2514256716234587, True, False), "Brain - Substantia nigra": (0.20792076300993945, True, False), "Breast - Mammary Tissue": (0.08728355787187762, False, False), "Cells - Cultured fibroblasts": (-0.10703700555000542, False, True), "Cells - EBV-transformed lymphocytes": (-0.03144556461996563, False, False), "Colon - Sigmoid": (-0.16479432936514707, False, True), "Colon - Transverse": (-0.22519796808600223, False, True), "Esophagus - Gastroesophageal Junction": (-0.034122311344061025, False, False), "Esophagus - Mucosa": (-0.2946301717938422, False, True), "Esophagus - Muscularis": (0.006585315190249366, False, False), "Heart - Atrial Appendage": (-0.061150592725123444, False, False), "Heart - Left Ventricle": (0.06844582018706638, False, False), "Liver": (-0.13624429904155574, False, False), "Lung": (-0.08664709576227997, False, False), "Minor Salivary Gland": (-0.08742233561596532, False, False), "Muscle - Skeletal": (-0.01947631578888213, False, False), "Nerve - Tibial": (0.1711076561635162, True, False), "Ovary": (0.10136100740458322, False, False), "Pancreas": (0.12224543128318759, False, False), "Pituitary": (0.16354988534687806, True, False), "Prostate": (0.12634202650688514, False, False), "Skin - Not Sun Exposed (Suprapubic)": (-0.09141434118090214, False, False), "Skin - Sun Exposed (Lower leg)": (-0.0571098319314922, False, False), "Small Intestine - Terminal Ileum": (-0.20479239625330817, False, True), "Spleen": (-0.01237917005381735, False, False), "Stomach": (-0.013487098335935572, False, False), "Testis": (0.17295172214201235, True, False), "Thyroid": (-0.024717677055939382, False, False), "Uterus": (0.11144172086190829, False, False), "Vagina": (-0.06977096212797013, False, False), "Whole Blood": (-0.012505442003960974, False, False)}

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
