"""task46 冻结 kernel：P20 人 MPTR 复刻"复位≠全重编程"（预注册判据）。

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

SIG_UP = {"1700030C10RIK", "6530402F18RIK", "A530032D15RIK", "A530040E14RIK", "ABAT", "ABCA8A", "ABCB1B", "ACER2", "ACTR3B", "ADCYAP1R1", "AKNA", "AKR1B8", "AKR1C13", "ALDH1A1", "ALOX12", "AMHR2", "AMY1", "ANKRD1", "ANKRD12", "ANKRD6", "AOAH", "APOD", "APOL10B", "APOL11A", "AR", "ARHGAP15", "ARHGAP30", "ARHGAP45", "ASS1", "ATP2A3", "B2M", "BC051142", "BC064078", "BANK1", "BCL11B", "BHLHE40", "BHLHE41", "BICD1", "BIN2", "BLNK", "BMP3", "BNC2", "C130026I21RIK", "C1QA", "C1QB", "C1QC", "C3AR1", "C4B", "C7", "CACNA1A", "CACNA1H", "CACNA2D3", "CADM1", "CAMK2B", "CASP1", "CASP12", "CASP4", "CCL5", "CCL8", "CCR2", "CCR5", "CD163L1", "CD19", "CD200R4", "CD209F", "CD22", "CD37", "CD3E", "CD44", "CD52", "CD6", "CD68", "CD72", "CD74", "CD79A", "CD80", "CD83", "CD84", "CD96", "CDS1", "CELA1", "CIART", "CIITA", "CIRBP", "CLCA3A1", "CLEC10A", "CLEC12A", "CLEC2G", "CLEC7A", "CORO1A", "CPEB1", "CPEB2", "CPNE7", "CPNE8", "CPXM2", "CSF2RB", "CTSS", "CXCL13", "CXCL14", "CXCL16", "CXCR3", "CXCR6", "CYBB", "CYFIP2", "CYGB", "CYSTM1", "CYTH4", "CYTIP", "DBP", "DERL3", "DKK3", "DLG2", "DNAJB13", "DNASE1L3", "DOCK2", "DOK3", "DPYD", "DUSP8", "EAF2", "EFEMP1", "EGR1", "ENPP1", "ENPP5", "FCGR2B", "FGF13", "FGGY", "FMN1", "FMO2", "FOLH1", "FOXRED2", "FXYD5", "GIMAP3", "GLDC", "GM10451", "GM15433", "GM15519", "GM2619", "GM36816", "GM45716", "GM4759", "GM7609", "GM8369", "GPNMB", "GPR183", "GRID1", "H2-AA", "H2-AB1", "H2-D1", "H2-DMB1", "H2-DMB2", "H2-EB1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "HCLS1", "HPGDS", "HPSE", "HSPA2", "HSPB7", "IER3", "IGHA", "IGHG1", "IGHG2B", "IGHG2C", "IGHM", "IGHV1-26", "IGHV1-53", "IGHV1-55", "IGHV1-9", "IGHV11-2", "IGHV5-17", "IGKC", "IGKV1-117", "IGKV12-44", "IGKV14-126", "IGKV3-2", "IGKV4-55", "IGKV4-59", "IGKV5-39", "IGKV6-20", "IGLC1", "IGLC2", "IGLV1", "IGLV3", "IKZF1", "IKZF2", "IKZF3", "IL17RE", "IL21R", "IL5RA", "IL7R", "INMT", "ITGAL", "ITGB2", "ITGB5", "ITGB7", "JCHAIN", "JUNB", "KCNJ15", "KIF1A", "KIF21B", "KLF14", "LAG3", "LAIR1", "LAPTM5", "LAT", "LAT2", "LAX1", "LCP1", "LEP", "LILR4B", "LILRB4A", "LMNTD1", "LPCAT2", "LRRC3", "LTBP2", "LY6D", "LY86", "LY9", "LYZ2", "MAP4K1", "MBLAC2", "MCOLN2", "MMP12", "MPEG1", "MPL", "MR1", "MRVI1", "MS4A4B", "MS4A7", "MYL4", "MYO1F", "MYOM3", "MYOT", "MZB1", "NAIP2", "NBEA", "NCF4", "NCKAP1L", "NDNF", "NLRC5", "NPHP3", "NPR3", "NQO1", "NR4A1", "NTNG2", "OBSCN", "OCIAD2", "OSBPL3", "OTULINL", "PAQR7", "PARP3", "PENK", "PER2", "PER3", "PHACTR1", "PHLDA3", "PIK3AP1", "PIRB", "PISD-PS1", "PKP2", "PLA2G2D", "PLD4", "PLEK", "PLEKHB1", "PLSCR2", "PLTP", "POU2AF1", "POU2F2", "PRDM1", "PRKAG3", "PRKCZ", "PRR32", "PRUNE2", "PSD4", "PTPN18", "PTPN22", "PTPRC", "RAB11FIP4", "RAC2", "RASAL3", "RASGRF2", "RASGRP1", "RBM3", "RHOH", "RIC3", "RIPK4", "RIPOR2", "RNF180", "RORC", "RRAGC", "RUBCNL", "RYR1", "SAMD3", "SASH3", "SCN1B", "SDC1", "SELPLG", "SEMA4D", "SERPINA3G", "SERPINB6A", "SERPINE2", "SERPINI1", "SH2D4A", "SH3RF2", "SHISA3", "SLA", "SLAMF1", "SLAMF6", "SLAMF7", "SLAMF8", "SLC11A1", "SLC12A5", "SLC2A3", "SLPI", "SMPDL3B", "SNCG", "SNHG11", "SP110", "SP140", "SPACA1", "SREBF1", "SYNGR1", "TANC2", "TAP1", "TCAP", "TENM4", "TFR2", "THSD7A", "TIGIT", "TIMP4", "TMEM45B", "TNFAIP2", "TNFRSF13B", "TNFRSF26", "TNFSF8", "TPM2", "TRABD2B", "TRPC1", "TRPS1", "TSPAN17", "TTN", "UBE2E2", "UFSP1", "UNC13D", "UNC79", "UNC93B1", "VCAM1", "VGLL3", "VIPR2", "VPS13A", "VSIG4", "VWC2", "VWF", "WDFY4", "WFDC17", "ZAP70", "ZBTB32", "ZEB2", "ZFP773", "ZFYVE28"}
SIG_DN = {"1810055G02RIK", "AI506816", "ACRBP", "ADAM12", "ADAMTS12", "ADAMTS2", "ADAMTSL2", "AHSA1", "AHSA2", "ALS2CL", "ANGPTL4", "ANTXR1", "APBA3", "APLNR", "ARMCX3", "ARNTL", "ASPN", "ATP1B2", "BCL7A", "BMP1", "BVES", "C1QTNF6", "CALR", "CAPN6", "CAR2", "CAR4", "CAVIN2", "CCDC28B", "CCDC69", "CCDC80", "CCNJL", "CCNL1", "CCNL2", "CD34", "CDKN1B", "CDKN1C", "CEP57L1", "CHCHD10", "CHCHD7", "CHD3", "CLDN1", "CNN1", "COCH", "COL15A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A3", "CPM", "DBI", "DCAKD", "DCBLD1", "DCUN1D5", "DGKA", "DIO1", "DOCK9", "DPP4", "DPYSL3", "DYRK2", "ECHDC1", "ECM2", "EDARADD", "EIF4A2", "ELN", "ELOVL5", "ELOVL6", "EMID1", "ESAM", "FAM210B", "FBN1", "FIBIN", "FKBP4", "FRAT1", "FSTL1", "GLRX5", "GM17709", "GM28370", "GM42547", "GM47585", "GMCL1", "GON7", "GPSM2", "GPX7", "GPX8", "GTF2E2", "GZMA", "HACD1", "HADHA", "HEPH", "HEYL", "HIST2H2BE", "HIST2H4", "HSP90B1", "HSPA4L", "HSPD1", "HSPE1", "HSPH1", "IFI206", "IFI209", "IFI213", "IFI214", "IFI44", "IFRD2", "IGF1", "IGFBP3", "IGSF10", "IMPA2", "IP6K3", "ISG15", "ISLR", "ITM2A", "JOSD2", "KDELR2", "KDELR3", "KLK1", "KLRB1C", "KMT5C", "LAMB1", "LAMC1", "LEF1", "LIPG", "LMAN2L", "LOX", "LPAR6", "LRRC1", "LUM", "MALAT1", "MAP10", "MCOLN3", "MEG3", "MFAP2", "MFAP4", "MFAP5", "MMP2", "MOB1B", "MPC2", "MPZL1", "MX2", "MYO1B", "NCBP2", "NCR1", "NDUFA4L2", "NDUFV2", "NID2", "NMT2", "NPNT", "NREP", "OAS1A", "OAS2", "OAS3", "OBSL1", "OLFML2B", "OPN3", "P3H1", "P4HA1", "PANK1", "PCDH18", "PCSK5", "PCYOX1L", "PDGFRL", "PDIA6", "PEG3", "PLOD2", "PNISR", "PNKD", "POSTN", "PPM1K", "RAPGEFL1", "RCN1", "RCN3", "RFLNB", "RFTN2", "RGS4", "RGS5", "RHOU", "RMND1", "RNF122", "RNF125", "RPS4L", "RRBP1", "RSRP1", "S100A10", "SCARB1", "SCHIP1", "SCUBE2", "SERPINA3K", "SERPINH1", "SESN1", "SH3PXD2A", "SLC16A1", "SLC26A6", "SLC36A2", "SMC4", "SORCS2", "SOX4", "SPARC", "SPON2", "SRPX", "STMN1", "SYT12", "TCEAL9", "TCIM", "TEAD2", "TET1", "THBS3", "THY1", "TIMM44", "TMEM208", "TMEM229B", "TNC", "TRP53INP2", "TSPAN7", "UQCRFS1", "UQCRH", "VPREB3", "WIF1", "XRCC6", "YBEY", "ZFP57", "ZKSCAN3"}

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
