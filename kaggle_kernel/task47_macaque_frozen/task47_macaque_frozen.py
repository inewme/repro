"""task47 冻结 kernel：P21 恒河猴 30 组织 A 轴年龄梯度（预注册判据）。

Li/Kong et al., Nature Methods 2025（figshare 26963386，MIT）。
判据见 preregistered_prediction_cards_p19_p20_p21.md。
"""
import subprocess

subprocess.run(["pip", "install", "-q", "rdata"], check=True)
import glob

import numpy as np
import pandas as pd
import rdata
from scipy import stats

SIG_UP = {"1700030C10RIK", "6530402F18RIK", "A530032D15RIK", "A530040E14RIK", "ABAT", "ABCA8A", "ABCB1B", "ACER2", "ACTR3B", "ADCYAP1R1", "AKNA", "AKR1B8", "AKR1C13", "ALDH1A1", "ALOX12", "AMHR2", "AMY1", "ANKRD1", "ANKRD12", "ANKRD6", "AOAH", "APOD", "APOL10B", "APOL11A", "AR", "ARHGAP15", "ARHGAP30", "ARHGAP45", "ASS1", "ATP2A3", "B2M", "BC051142", "BC064078", "BANK1", "BCL11B", "BHLHE40", "BHLHE41", "BICD1", "BIN2", "BLNK", "BMP3", "BNC2", "C130026I21RIK", "C1QA", "C1QB", "C1QC", "C3AR1", "C4B", "C7", "CACNA1A", "CACNA1H", "CACNA2D3", "CADM1", "CAMK2B", "CASP1", "CASP12", "CASP4", "CCL5", "CCL8", "CCR2", "CCR5", "CD163L1", "CD19", "CD200R4", "CD209F", "CD22", "CD37", "CD3E", "CD44", "CD52", "CD6", "CD68", "CD72", "CD74", "CD79A", "CD80", "CD83", "CD84", "CD96", "CDS1", "CELA1", "CIART", "CIITA", "CIRBP", "CLCA3A1", "CLEC10A", "CLEC12A", "CLEC2G", "CLEC7A", "CORO1A", "CPEB1", "CPEB2", "CPNE7", "CPNE8", "CPXM2", "CSF2RB", "CTSS", "CXCL13", "CXCL14", "CXCL16", "CXCR3", "CXCR6", "CYBB", "CYFIP2", "CYGB", "CYSTM1", "CYTH4", "CYTIP", "DBP", "DERL3", "DKK3", "DLG2", "DNAJB13", "DNASE1L3", "DOCK2", "DOK3", "DPYD", "DUSP8", "EAF2", "EFEMP1", "EGR1", "ENPP1", "ENPP5", "FCGR2B", "FGF13", "FGGY", "FMN1", "FMO2", "FOLH1", "FOXRED2", "FXYD5", "GIMAP3", "GLDC", "GM10451", "GM15433", "GM15519", "GM2619", "GM36816", "GM45716", "GM4759", "GM7609", "GM8369", "GPNMB", "GPR183", "GRID1", "H2-AA", "H2-AB1", "H2-D1", "H2-DMB1", "H2-DMB2", "H2-EB1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "HCLS1", "HPGDS", "HPSE", "HSPA2", "HSPB7", "IER3", "IGHA", "IGHG1", "IGHG2B", "IGHG2C", "IGHM", "IGHV1-26", "IGHV1-53", "IGHV1-55", "IGHV1-9", "IGHV11-2", "IGHV5-17", "IGKC", "IGKV1-117", "IGKV12-44", "IGKV14-126", "IGKV3-2", "IGKV4-55", "IGKV4-59", "IGKV5-39", "IGKV6-20", "IGLC1", "IGLC2", "IGLV1", "IGLV3", "IKZF1", "IKZF2", "IKZF3", "IL17RE", "IL21R", "IL5RA", "IL7R", "INMT", "ITGAL", "ITGB2", "ITGB5", "ITGB7", "JCHAIN", "JUNB", "KCNJ15", "KIF1A", "KIF21B", "KLF14", "LAG3", "LAIR1", "LAPTM5", "LAT", "LAT2", "LAX1", "LCP1", "LEP", "LILR4B", "LILRB4A", "LMNTD1", "LPCAT2", "LRRC3", "LTBP2", "LY6D", "LY86", "LY9", "LYZ2", "MAP4K1", "MBLAC2", "MCOLN2", "MMP12", "MPEG1", "MPL", "MR1", "MRVI1", "MS4A4B", "MS4A7", "MYL4", "MYO1F", "MYOM3", "MYOT", "MZB1", "NAIP2", "NBEA", "NCF4", "NCKAP1L", "NDNF", "NLRC5", "NPHP3", "NPR3", "NQO1", "NR4A1", "NTNG2", "OBSCN", "OCIAD2", "OSBPL3", "OTULINL", "PAQR7", "PARP3", "PENK", "PER2", "PER3", "PHACTR1", "PHLDA3", "PIK3AP1", "PIRB", "PISD-PS1", "PKP2", "PLA2G2D", "PLD4", "PLEK", "PLEKHB1", "PLSCR2", "PLTP", "POU2AF1", "POU2F2", "PRDM1", "PRKAG3", "PRKCZ", "PRR32", "PRUNE2", "PSD4", "PTPN18", "PTPN22", "PTPRC", "RAB11FIP4", "RAC2", "RASAL3", "RASGRF2", "RASGRP1", "RBM3", "RHOH", "RIC3", "RIPK4", "RIPOR2", "RNF180", "RORC", "RRAGC", "RUBCNL", "RYR1", "SAMD3", "SASH3", "SCN1B", "SDC1", "SELPLG", "SEMA4D", "SERPINA3G", "SERPINB6A", "SERPINE2", "SERPINI1", "SH2D4A", "SH3RF2", "SHISA3", "SLA", "SLAMF1", "SLAMF6", "SLAMF7", "SLAMF8", "SLC11A1", "SLC12A5", "SLC2A3", "SLPI", "SMPDL3B", "SNCG", "SNHG11", "SP110", "SP140", "SPACA1", "SREBF1", "SYNGR1", "TANC2", "TAP1", "TCAP", "TENM4", "TFR2", "THSD7A", "TIGIT", "TIMP4", "TMEM45B", "TNFAIP2", "TNFRSF13B", "TNFRSF26", "TNFSF8", "TPM2", "TRABD2B", "TRPC1", "TRPS1", "TSPAN17", "TTN", "UBE2E2", "UFSP1", "UNC13D", "UNC79", "UNC93B1", "VCAM1", "VGLL3", "VIPR2", "VPS13A", "VSIG4", "VWC2", "VWF", "WDFY4", "WFDC17", "ZAP70", "ZBTB32", "ZEB2", "ZFP773", "ZFYVE28"}
SIG_DN = {"1810055G02RIK", "AI506816", "ACRBP", "ADAM12", "ADAMTS12", "ADAMTS2", "ADAMTSL2", "AHSA1", "AHSA2", "ALS2CL", "ANGPTL4", "ANTXR1", "APBA3", "APLNR", "ARMCX3", "ARNTL", "ASPN", "ATP1B2", "BCL7A", "BMP1", "BVES", "C1QTNF6", "CALR", "CAPN6", "CAR2", "CAR4", "CAVIN2", "CCDC28B", "CCDC69", "CCDC80", "CCNJL", "CCNL1", "CCNL2", "CD34", "CDKN1B", "CDKN1C", "CEP57L1", "CHCHD10", "CHCHD7", "CHD3", "CLDN1", "CNN1", "COCH", "COL15A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A3", "CPM", "DBI", "DCAKD", "DCBLD1", "DCUN1D5", "DGKA", "DIO1", "DOCK9", "DPP4", "DPYSL3", "DYRK2", "ECHDC1", "ECM2", "EDARADD", "EIF4A2", "ELN", "ELOVL5", "ELOVL6", "EMID1", "ESAM", "FAM210B", "FBN1", "FIBIN", "FKBP4", "FRAT1", "FSTL1", "GLRX5", "GM17709", "GM28370", "GM42547", "GM47585", "GMCL1", "GON7", "GPSM2", "GPX7", "GPX8", "GTF2E2", "GZMA", "HACD1", "HADHA", "HEPH", "HEYL", "HIST2H2BE", "HIST2H4", "HSP90B1", "HSPA4L", "HSPD1", "HSPE1", "HSPH1", "IFI206", "IFI209", "IFI213", "IFI214", "IFI44", "IFRD2", "IGF1", "IGFBP3", "IGSF10", "IMPA2", "IP6K3", "ISG15", "ISLR", "ITM2A", "JOSD2", "KDELR2", "KDELR3", "KLK1", "KLRB1C", "KMT5C", "LAMB1", "LAMC1", "LEF1", "LIPG", "LMAN2L", "LOX", "LPAR6", "LRRC1", "LUM", "MALAT1", "MAP10", "MCOLN3", "MEG3", "MFAP2", "MFAP4", "MFAP5", "MMP2", "MOB1B", "MPC2", "MPZL1", "MX2", "MYO1B", "NCBP2", "NCR1", "NDUFA4L2", "NDUFV2", "NID2", "NMT2", "NPNT", "NREP", "OAS1A", "OAS2", "OAS3", "OBSL1", "OLFML2B", "OPN3", "P3H1", "P4HA1", "PANK1", "PCDH18", "PCSK5", "PCYOX1L", "PDGFRL", "PDIA6", "PEG3", "PLOD2", "PNISR", "PNKD", "POSTN", "PPM1K", "RAPGEFL1", "RCN1", "RCN3", "RFLNB", "RFTN2", "RGS4", "RGS5", "RHOU", "RMND1", "RNF122", "RNF125", "RPS4L", "RRBP1", "RSRP1", "S100A10", "SCARB1", "SCHIP1", "SCUBE2", "SERPINA3K", "SERPINH1", "SESN1", "SH3PXD2A", "SLC16A1", "SLC26A6", "SLC36A2", "SMC4", "SORCS2", "SOX4", "SPARC", "SPON2", "SRPX", "STMN1", "SYT12", "TCEAL9", "TCIM", "TEAD2", "TET1", "THBS3", "THY1", "TIMM44", "TMEM208", "TMEM229B", "TNC", "TRP53INP2", "TSPAN7", "UQCRFS1", "UQCRH", "VPREB3", "WIF1", "XRCC6", "YBEY", "ZFP57", "ZKSCAN3"}

# GO/NO-GO 前置条件（冻结阈值：up/dn 任一 >=60% 且两方向均 >=50%）
files = glob.glob("/kaggle/input/**/rnaData.Rdata", recursive=True)
print("mounted rnaData:", files, flush=True)
assert files, "rnaData.Rdata 未挂载"
conv = rdata.read_rda(files[0])
rd = conv["rnaData"]
hdr = conv["headers"]
syms = set(str(s).upper() for s in hdr["gene_name"])
hu = len(syms & SIG_UP)
hd = len(syms & SIG_DN)
print(f"mapping hit: up={hu}/363 ({hu/363:.0%}) "
      f"dn={hd}/227 ({hd/227:.0%})", flush=True)
GO = (hu / 363 >= 0.5 and hd / 227 >= 0.5 and
      (hu / 363 >= 0.6 or hd / 227 >= 0.6))
print("GO/NO-GO:", "GO" if GO else "NO-GO -> NOT-TESTABLE", flush=True)
if not GO:
    with open("/kaggle/working/task47_verdict.txt", "w") as f:
        f.write("NOT TESTABLE\nmapping: up=%d/363 dn=%d/227\n" % (hu, hd))
    raise SystemExit(0)

# counts 矩阵 + 元数据
arr = rd["rawCounts.whole"]
info = rd["rawCounts.whole.info"]
X = np.asarray(arr.values)          # 22507 genes x 500 samples
genes = np.asarray(arr.coords["dim_0"].values)
samples = np.asarray(arr.coords["dim_1"].values)
print("counts:", X.shape, "genes:", len(genes), flush=True)

# ENSMMUG -> symbol（headers 索引 = gene_id）
hdr_i = hdr.set_index("gene_id")
gid_series = pd.Series(genes)
merged = gid_series.map(hdr.set_index("gene_id")["gene_name"])
sym_arr = merged.fillna("").astype(str).str.upper().values
iu = [i for i, s in enumerate(sym_arr) if s in SIG_UP]
idn = [i for i, s in enumerate(sym_arr) if s in SIG_DN]
print(f"hit in matrix: up={len(iu)} dn={len(idn)}", flush=True)

info = info.set_index("Samplename")
sidx = {s: i for i, s in enumerate(samples)}
ages = info["age"].astype(float)
tis = info["tissues"].astype(str)

# 逐组织打分
rows = []
for tissue in sorted(set(tis)):
    m = tis == tissue
    subs = [sidx[s] for s in info.index[m]]
    n = len(subs)
    ages_t = ages[m].values.astype(float)
    if n < 5:
        print(f"  {tissue}: n={n} <5 -> 如实跳过（不入 BH 判据集）",
              flush=True)
        rows.append(dict(tissue=tissue, n=n, rho=np.nan, p=np.nan,
                         q=np.nan, measurable=False))
        continue
    Xs = X[iu + idn][:, subs].astype(np.float64)
    lib = Xs.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(Xs / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (L - mu) / sd
    nu = len(iu)
    a_sig = Z[:nu].mean(axis=0) - Z[nu:].mean(axis=0)
    rho, p = stats.spearmanr(ages_t, a_sig)
    rows.append(dict(tissue=tissue, n=n, rho=float(rho), p=float(p),
                     q=np.nan, measurable=True))
    print(f"  {tissue}: n={n} rho={rho:+.3f} p={p:.2e}", flush=True)

meas = [r for r in rows if r["measurable"]]

# BH FDR（机械规则：仅可测组织 n>=5）
def bh_fdr(ps):
    n = len(ps)
    idx = np.argsort(ps)
    qs = np.empty(n)
    prev = 1.0
    for r_, i in enumerate(idx[::-1]):
        rank = n - r_
        val = ps[i] * n / rank
        prev = min(prev, val)
        qs[i] = prev
    return qs

q = bh_fdr([r["p"] for r in meas])
for r_, qq in zip(meas, q):
    r_["q"] = float(qq)

import csv as _csv
with open("/kaggle/working/task47_tissue_rhos.csv", "w",
          newline="") as f:
    w = _csv.DictWriter(f, fieldnames=["tissue", "n", "rho", "p", "q",
                                       "measurable"])
    w.writeheader()
    w.writerows(rows)

n_meas = len(meas)
n_pos = sum(1 for r_ in meas if r_["rho"] > 0)
n_sigpos = sum(1 for r_ in meas if r_["rho"] > 0 and r_["q"] < 0.05)
# 脑区 = 数据中实际出现的脑区分区名（机械名单；冒烟时按名称核对，
# 含 Frontal_pole/Hippocampus/Hypothalamus/颞上回/缘上回 5 区）
BRAIN_NAMES = {"Frontal_pole", "Hippocampus", "Hypothalamus",
               "Superior_temporal_gyrus", "Supramarginal_gyrus"}
brain = [r_ for r_ in meas if r_["tissue"] in BRAIN_NAMES]
b_pos = sum(1 for r_ in brain if r_["rho"] > 0)
b_sig = sum(1 for r_ in brain if r_["rho"] > 0 and r_["q"] < 0.05)
print("\nbrain tissues:", [(r_["tissue"], round(r_["rho"], 3),
                            round(r_["q"], 4)) for r_ in brain],
      flush=True)

print("\n=== P21 VERDICT ===", flush=True)
print(f"N_measurable={n_meas}/32 pos_dir={n_pos} "
      f"sig_pos={n_sigpos}", flush=True)
print(f"pred1 (pos>=15/30): {n_pos} -> {n_pos >= 15}", flush=True)
print(f"pred2 (brain majority pos & >=1 sig): b_pos={b_pos}/"
      f"{len(brain)} b_sig={b_sig} -> "
      f"{len(brain) > 0 and b_pos > len(brain) / 2 and b_sig >= 1}",
      flush=True)
p1 = n_pos >= 15
p2 = len(brain) > 0 and b_pos > len(brain) / 2 and b_sig >= 1
if p1 and p2:
    verdict = "SUPPORTED"
elif n_pos >= 8:
    verdict = "PARTIAL"
else:
    verdict = "NOT SUPPORTED"
print("VERDICT:", verdict, flush=True)
with open("/kaggle/working/task47_verdict.txt", "w") as f:
    f.write(f"{verdict}\nn_meas={n_meas}\nn_pos={n_pos}\n"
            f"n_sigpos={n_sigpos}\nbrain_pos={b_pos}/{len(brain)}\n"
            f"brain_sig={b_sig}\n")
print("DONE", flush=True)
