"""task50 T2：GTEx 46 单元独立重算（复现审计）。

独立实现声明：本 kernel 不复用冻结 kernel（task44/task47 系列）
代码路径；仅按预注册文本（preregistered_gtex_age_gradient.md）
重新实现——pandas read_csv 全表读取（替代流式字节定位）、
向量化打分、独立 BH。单元内逐基因 z 基准（T1 审计已证其为
结论必要组成）。对照 = 本地 results/gtex_tissue_rhos.csv。
"""
import io
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats

BASE = "https://storage.googleapis.com/adult-gtex"
AGE_BINS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
SIG_UP = {"1700030C10RIK", "6530402F18RIK", "A530032D15RIK", "A530040E14RIK", "ABAT", "ABCA8A", "ABCB1B", "ACER2", "ACTR3B", "ADCYAP1R1", "AKNA", "AKR1B8", "AKR1C13", "ALDH1A1", "ALOX12", "AMHR2", "AMY1", "ANKRD1", "ANKRD12", "ANKRD6", "AOAH", "APOD", "APOL10B", "APOL11A", "AR", "ARHGAP15", "ARHGAP30", "ARHGAP45", "ASS1", "ATP2A3", "B2M", "BC051142", "BC064078", "BANK1", "BCL11B", "BHLHE40", "BHLHE41", "BICD1", "BIN2", "BLNK", "BMP3", "BNC2", "C130026I21RIK", "C1QA", "C1QB", "C1QC", "C3AR1", "C4B", "C7", "CACNA1A", "CACNA1H", "CACNA2D3", "CADM1", "CAMK2B", "CASP1", "CASP12", "CASP4", "CCL5", "CCL8", "CCR2", "CCR5", "CD163L1", "CD19", "CD200R4", "CD209F", "CD22", "CD37", "CD3E", "CD44", "CD52", "CD6", "CD68", "CD72", "CD74", "CD79A", "CD80", "CD83", "CD84", "CD96", "CDS1", "CELA1", "CIART", "CIITA", "CIRBP", "CLCA3A1", "CLEC10A", "CLEC12A", "CLEC2G", "CLEC7A", "CORO1A", "CPEB1", "CPEB2", "CPNE7", "CPNE8", "CPXM2", "CSF2RB", "CTSS", "CXCL13", "CXCL14", "CXCL16", "CXCR3", "CXCR6", "CYBB", "CYFIP2", "CYGB", "CYSTM1", "CYTH4", "CYTIP", "DBP", "DERL3", "DKK3", "DLG2", "DNAJB13", "DNASE1L3", "DOCK2", "DOK3", "DPYD", "DUSP8", "EAF2", "EFEMP1", "EGR1", "ENPP1", "ENPP5", "FCGR2B", "FGF13", "FGGY", "FMN1", "FMO2", "FOLH1", "FOXRED2", "FXYD5", "GIMAP3", "GLDC", "GM10451", "GM15433", "GM15519", "GM2619", "GM36816", "GM45716", "GM4759", "GM7609", "GM8369", "GPNMB", "GPR183", "GRID1", "H2-AA", "H2-AB1", "H2-D1", "H2-DMB1", "H2-DMB2", "H2-EB1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "HCLS1", "HPGDS", "HPSE", "HSPA2", "HSPB7", "IER3", "IGHA", "IGHG1", "IGHG2B", "IGHG2C", "IGHM", "IGHV1-26", "IGHV1-53", "IGHV1-55", "IGHV1-9", "IGHV11-2", "IGHV5-17", "IGKC", "IGKV1-117", "IGKV12-44", "IGKV14-126", "IGKV3-2", "IGKV4-55", "IGKV4-59", "IGKV5-39", "IGKV6-20", "IGLC1", "IGLC2", "IGLV1", "IGLV3", "IKZF1", "IKZF2", "IKZF3", "IL17RE", "IL21R", "IL5RA", "IL7R", "INMT", "ITGAL", "ITGB2", "ITGB5", "ITGB7", "JCHAIN", "JUNB", "KCNJ15", "KIF1A", "KIF21B", "KLF14", "LAG3", "LAIR1", "LAPTM5", "LAT", "LAT2", "LAX1", "LCP1", "LEP", "LILR4B", "LILRB4A", "LMNTD1", "LPCAT2", "LRRC3", "LTBP2", "LY6D", "LY86", "LY9", "LYZ2", "MAP4K1", "MBLAC2", "MCOLN2", "MMP12", "MPEG1", "MPL", "MR1", "MRVI1", "MS4A4B", "MS4A7", "MYL4", "MYO1F", "MYOM3", "MYOT", "MZB1", "NAIP2", "NBEA", "NCF4", "NCKAP1L", "NDNF", "NLRC5", "NPHP3", "NPR3", "NQO1", "NR4A1", "NTNG2", "OBSCN", "OCIAD2", "OSBPL3", "OTULINL", "PAQR7", "PARP3", "PENK", "PER2", "PER3", "PHACTR1", "PHLDA3", "PIK3AP1", "PIRB", "PISD-PS1", "PKP2", "PLA2G2D", "PLD4", "PLEK", "PLEKHB1", "PLSCR2", "PLTP", "POU2AF1", "POU2F2", "PRDM1", "PRKAG3", "PRKCZ", "PRR32", "PRUNE2", "PSD4", "PTPN18", "PTPN22", "PTPRC", "RAB11FIP4", "RAC2", "RASAL3", "RASGRF2", "RASGRP1", "RBM3", "RHOH", "RIC3", "RIPK4", "RIPOR2", "RNF180", "RORC", "RRAGC", "RUBCNL", "RYR1", "SAMD3", "SASH3", "SCN1B", "SDC1", "SELPLG", "SEMA4D", "SERPINA3G", "SERPINB6A", "SERPINE2", "SERPINI1", "SH2D4A", "SH3RF2", "SHISA3", "SLA", "SLAMF1", "SLAMF6", "SLAMF7", "SLAMF8", "SLC11A1", "SLC12A5", "SLC2A3", "SLPI", "SMPDL3B", "SNCG", "SNHG11", "SP110", "SP140", "SPACA1", "SREBF1", "SYNGR1", "TANC2", "TAP1", "TCAP", "TENM4", "TFR2", "THSD7A", "TIGIT", "TIMP4", "TMEM45B", "TNFAIP2", "TNFRSF13B", "TNFRSF26", "TNFSF8", "TPM2", "TRABD2B", "TRPC1", "TRPS1", "TSPAN17", "TTN", "UBE2E2", "UFSP1", "UNC13D", "UNC79", "UNC93B1", "VCAM1", "VGLL3", "VIPR2", "VPS13A", "VSIG4", "VWC2", "VWF", "WDFY4", "WFDC17", "ZAP70", "ZBTB32", "ZEB2", "ZFP773", "ZFYVE28"}
SIG_DN = {"1810055G02RIK", "AI506816", "ACRBP", "ADAM12", "ADAMTS12", "ADAMTS2", "ADAMTSL2", "AHSA1", "AHSA2", "ALS2CL", "ANGPTL4", "ANTXR1", "APBA3", "APLNR", "ARMCX3", "ARNTL", "ASPN", "ATP1B2", "BCL7A", "BMP1", "BVES", "C1QTNF6", "CALR", "CAPN6", "CAR2", "CAR4", "CAVIN2", "CCDC28B", "CCDC69", "CCDC80", "CCNJL", "CCNL1", "CCNL2", "CD34", "CDKN1B", "CDKN1C", "CEP57L1", "CHCHD10", "CHCHD7", "CHD3", "CLDN1", "CNN1", "COCH", "COL15A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A3", "CPM", "DBI", "DCAKD", "DCBLD1", "DCUN1D5", "DGKA", "DIO1", "DOCK9", "DPP4", "DPYSL3", "DYRK2", "ECHDC1", "ECM2", "EDARADD", "EIF4A2", "ELN", "ELOVL5", "ELOVL6", "EMID1", "ESAM", "FAM210B", "FBN1", "FIBIN", "FKBP4", "FRAT1", "FSTL1", "GLRX5", "GM17709", "GM28370", "GM42547", "GM47585", "GMCL1", "GON7", "GPSM2", "GPX7", "GPX8", "GTF2E2", "GZMA", "HACD1", "HADHA", "HEPH", "HEYL", "HIST2H2BE", "HIST2H4", "HSP90B1", "HSPA4L", "HSPD1", "HSPE1", "HSPH1", "IFI206", "IFI209", "IFI213", "IFI214", "IFI44", "IFRD2", "IGF1", "IGFBP3", "IGSF10", "IMPA2", "IP6K3", "ISG15", "ISLR", "ITM2A", "JOSD2", "KDELR2", "KDELR3", "KLK1", "KLRB1C", "KMT5C", "LAMB1", "LAMC1", "LEF1", "LIPG", "LMAN2L", "LOX", "LPAR6", "LRRC1", "LUM", "MALAT1", "MAP10", "MCOLN3", "MEG3", "MFAP2", "MFAP4", "MFAP5", "MMP2", "MOB1B", "MPC2", "MPZL1", "MX2", "MYO1B", "NCBP2", "NCR1", "NDUFA4L2", "NDUFV2", "NID2", "NMT2", "NPNT", "NREP", "OAS1A", "OAS2", "OAS3", "OBSL1", "OLFML2B", "OPN3", "P3H1", "P4HA1", "PANK1", "PCDH18", "PCSK5", "PCYOX1L", "PDGFRL", "PDIA6", "PEG3", "PLOD2", "PNISR", "PNKD", "POSTN", "PPM1K", "RAPGEFL1", "RCN1", "RCN3", "RFLNB", "RFTN2", "RGS4", "RGS5", "RHOU", "RMND1", "RNF122", "RNF125", "RPS4L", "RRBP1", "RSRP1", "S100A10", "SCARB1", "SCHIP1", "SCUBE2", "SERPINA3K", "SERPINH1", "SESN1", "SH3PXD2A", "SLC16A1", "SLC26A6", "SLC36A2", "SMC4", "SORCS2", "SOX4", "SPARC", "SPON2", "SRPX", "STMN1", "SYT12", "TCEAL9", "TCIM", "TEAD2", "TET1", "THBS3", "THY1", "TIMM44", "TMEM208", "TMEM229B", "TNC", "TRP53INP2", "TSPAN7", "UQCRFS1", "UQCRH", "VPREB3", "WIF1", "XRCC6", "YBEY", "ZFP57", "ZKSCAN3"}


def fetch(url):
    return urllib.request.urlopen(
        urllib.request.Request(url), timeout=900).read()


pheno = pd.read_csv(io.BytesIO(fetch(
    BASE + "/annotations/v8/metadata-files/"
           "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")),
    sep="\t")
attrs = pd.read_csv(io.BytesIO(fetch(
    BASE + "/annotations/v8/metadata-files/"
           "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")),
    sep="\t")
meta = attrs.merge(pheno[["SUBJID", "AGE", "SEX"]],
                   # SUBJID = SAMPID 前 2 段（GTEX-1117F）；v1 用
                   # rsplit 取到第 4 段导致 join 全空（0 样本），
                   # v2 修复如实
                   left_on=attrs["SAMPID"].str.split("-")
                   .str[:2].str.join("-"),
                   right_on="SUBJID", how="left")
meta = meta[meta["AGE"].isin(AGE_BINS)]
print("samples with age:", len(meta), flush=True)

counts = meta.groupby(["SMTSD", "AGE"]).size().unstack(fill_value=0)
adm = counts[(counts.sum(axis=1) >= 100) &
             (counts[AGE_BINS].ge(5).sum(axis=1) >= 5)]
units = sorted(adm.index)
print("admissible units:", len(units), flush=True)

SPECIAL = {"brain_spinal_cord_cervical_c_1":
           "brain_spinal_cord_cervical_c-1",
           "cells_ebv_transformed_lymphocytes":
           "cells_ebv-transformed_lymphocytes"}


def slug(u):
    import re
    k = re.sub(r"[^a-z0-9]+", "_", u.lower()).strip("_")
    return SPECIAL.get(k, k)


rows = []
for k, u in enumerate(units):
    url = (f"{BASE}/bulk-gex/v8/rna-seq/tpms-by-tissue/"
           f"gene_tpm_2017-06-05_v8_{slug(u)}.gct.gz")
    try:
        raw = fetch(url)
        df = pd.read_csv(io.BytesIO(raw), sep="\t", skiprows=2,
                         compression="gzip")
    except Exception as ex:
        print(f"[{k+1}/{len(units)}] {u} FETCH-ERR {ex!r}", flush=True)
        continue
    symcol = "Description"
    df[symcol] = df[symcol].astype(str).str.upper()
    sub = df[df[symcol].isin(SIG_UP) | df[symcol].isin(SIG_DN)]
    sub = sub.drop_duplicates(subset=[symcol])
    X = sub.iloc[:, 3:].T.astype(float)   # samples x genes
    is_up = sub[symcol].isin(SIG_UP).values
    meta_u = meta[meta["SMTSD"] == u].set_index("SAMPID")
    X = X[X.index.isin(meta_u.index)]
    ag = meta_u.loc[X.index, "AGE"].map(AGE_BINS.index).values
    if len(ag) < 100 or pd.Series(ag).value_counts().ge(5).sum() < 5:
        print(f"[{k+1}/{len(units)}] {u} excluded at final "
              f"(n={len(ag)})", flush=True)
        continue
    L = np.log1p(X.values)
    mu = L.mean(axis=0, keepdims=True)
    sd = L.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = 1
    Z = (L - mu) / sd
    a_sig = Z[:, is_up].mean(axis=1) - Z[:, ~is_up].mean(axis=1)
    rho, p = stats.spearmanr(ag, a_sig)
    rows.append(dict(smtsd=u, n=len(ag), rho=float(rho), p=float(p)))
    print(f"[{k+1}/{len(units)}] {u} n={len(ag)} rho={rho:+.4f} "
          f"p={p:.3e}", flush=True)


def bh(ps):
    n = len(ps)
    idx = np.argsort(ps)
    q = np.empty(n)
    prev = 1.0
    for r_, i in enumerate(idx[::-1]):
        prev = min(prev, ps[i] * n / (n - r_))
        q[i] = prev
    return q


qs = bh([r["p"] for r in rows])
for r_, qq in zip(rows, qs):
    r_["q"] = float(qq)
pd.DataFrame(rows).to_csv("/kaggle/working/task50_gtex_recompute.csv",
                          index=False)
n_pos = sum(r_["rho"] > 0 and r_["q"] < 0.05 for r_ in rows)
n_neg = sum(r_["rho"] < 0 and r_["q"] < 0.05 for r_ in rows)
print("\n=== T2 VERDICT ===", flush=True)
print(f"N={len(rows)} sig_pos={n_pos} sig_neg={n_neg}", flush=True)
print("SUPPORTED" if (len(rows) >= 10 and n_pos >= 6 and n_pos > n_neg)
      else "OTHER", flush=True)
print("T2-DONE", flush=True)
