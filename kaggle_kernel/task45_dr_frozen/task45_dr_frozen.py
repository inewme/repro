"""task45 冻结 kernel：P19 热量限制复位小鼠 8 组织 A 轴（预注册判据）。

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

SIG_UP = {"1700030C10Rik", "6530402F18Rik", "A530032D15Rik", "A530040E14Rik", "Abat", "Abca8a", "Abcb1b", "Acer2", "Actr3b", "Adcyap1r1", "Akna", "Akr1b8", "Akr1c13", "Aldh1a1", "Alox12", "Amhr2", "Amy1", "Ankrd1", "Ankrd12", "Ankrd6", "Aoah", "Apod", "Apol10b", "Apol11a", "Ar", "Arhgap15", "Arhgap30", "Arhgap45", "Ass1", "Atp2a3", "B2m", "BC051142", "BC064078", "Bank1", "Bcl11b", "Bhlhe40", "Bhlhe41", "Bicd1", "Bin2", "Blnk", "Bmp3", "Bnc2", "C130026I21Rik", "C1qa", "C1qb", "C1qc", "C3ar1", "C4b", "C7", "Cacna1a", "Cacna1h", "Cacna2d3", "Cadm1", "Camk2b", "Casp1", "Casp12", "Casp4", "Ccl5", "Ccl8", "Ccr2", "Ccr5", "Cd163l1", "Cd19", "Cd200r4", "Cd209f", "Cd22", "Cd37", "Cd3e", "Cd44", "Cd52", "Cd6", "Cd68", "Cd72", "Cd74", "Cd79a", "Cd80", "Cd83", "Cd84", "Cd96", "Cds1", "Cela1", "Ciart", "Ciita", "Cirbp", "Clca3a1", "Clec10a", "Clec12a", "Clec2g", "Clec7a", "Coro1a", "Cpeb1", "Cpeb2", "Cpne7", "Cpne8", "Cpxm2", "Csf2rb", "Ctss", "Cxcl13", "Cxcl14", "Cxcl16", "Cxcr3", "Cxcr6", "Cybb", "Cyfip2", "Cygb", "Cystm1", "Cyth4", "Cytip", "Dbp", "Derl3", "Dkk3", "Dlg2", "Dnajb13", "Dnase1l3", "Dock2", "Dok3", "Dpyd", "Dusp8", "Eaf2", "Efemp1", "Egr1", "Enpp1", "Enpp5", "Fcgr2b", "Fgf13", "Fggy", "Fmn1", "Fmo2", "Folh1", "Foxred2", "Fxyd5", "Gimap3", "Gldc", "Gm10451", "Gm15433", "Gm15519", "Gm2619", "Gm36816", "Gm45716", "Gm4759", "Gm7609", "Gm8369", "Gpnmb", "Gpr183", "Grid1", "H2-Aa", "H2-Ab1", "H2-D1", "H2-DMb1", "H2-DMb2", "H2-Eb1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "Hcls1", "Hpgds", "Hpse", "Hspa2", "Hspb7", "Ier3", "Igha", "Ighg1", "Ighg2b", "Ighg2c", "Ighm", "Ighv1-26", "Ighv1-53", "Ighv1-55", "Ighv1-9", "Ighv11-2", "Ighv5-17", "Igkc", "Igkv1-117", "Igkv12-44", "Igkv14-126", "Igkv3-2", "Igkv4-55", "Igkv4-59", "Igkv5-39", "Igkv6-20", "Iglc1", "Iglc2", "Iglv1", "Iglv3", "Ikzf1", "Ikzf2", "Ikzf3", "Il17re", "Il21r", "Il5ra", "Il7r", "Inmt", "Itgal", "Itgb2", "Itgb5", "Itgb7", "Jchain", "Junb", "Kcnj15", "Kif1a", "Kif21b", "Klf14", "Lag3", "Lair1", "Laptm5", "Lat", "Lat2", "Lax1", "Lcp1", "Lep", "Lilr4b", "Lilrb4a", "Lmntd1", "Lpcat2", "Lrrc3", "Ltbp2", "Ly6d", "Ly86", "Ly9", "Lyz2", "Map4k1", "Mblac2", "Mcoln2", "Mmp12", "Mpeg1", "Mpl", "Mr1", "Mrvi1", "Ms4a4b", "Ms4a7", "Myl4", "Myo1f", "Myom3", "Myot", "Mzb1", "Naip2", "Nbea", "Ncf4", "Nckap1l", "Ndnf", "Nlrc5", "Nphp3", "Npr3", "Nqo1", "Nr4a1", "Ntng2", "Obscn", "Ociad2", "Osbpl3", "Otulinl", "Paqr7", "Parp3", "Penk", "Per2", "Per3", "Phactr1", "Phlda3", "Pik3ap1", "Pirb", "Pisd-ps1", "Pkp2", "Pla2g2d", "Pld4", "Plek", "Plekhb1", "Plscr2", "Pltp", "Pou2af1", "Pou2f2", "Prdm1", "Prkag3", "Prkcz", "Prr32", "Prune2", "Psd4", "Ptpn18", "Ptpn22", "Ptprc", "Rab11fip4", "Rac2", "Rasal3", "Rasgrf2", "Rasgrp1", "Rbm3", "Rhoh", "Ric3", "Ripk4", "Ripor2", "Rnf180", "Rorc", "Rragc", "Rubcnl", "Ryr1", "Samd3", "Sash3", "Scn1b", "Sdc1", "Selplg", "Sema4d", "Serpina3g", "Serpinb6a", "Serpine2", "Serpini1", "Sh2d4a", "Sh3rf2", "Shisa3", "Sla", "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slc11a1", "Slc12a5", "Slc2a3", "Slpi", "Smpdl3b", "Sncg", "Snhg11", "Sp110", "Sp140", "Spaca1", "Srebf1", "Syngr1", "Tanc2", "Tap1", "Tcap", "Tenm4", "Tfr2", "Thsd7a", "Tigit", "Timp4", "Tmem45b", "Tnfaip2", "Tnfrsf13b", "Tnfrsf26", "Tnfsf8", "Tpm2", "Trabd2b", "Trpc1", "Trps1", "Tspan17", "Ttn", "Ube2e2", "Ufsp1", "Unc13d", "Unc79", "Unc93b1", "Vcam1", "Vgll3", "Vipr2", "Vps13a", "Vsig4", "Vwc2", "Vwf", "Wdfy4", "Wfdc17", "Zap70", "Zbtb32", "Zeb2", "Zfp773", "Zfyve28"}   # 原始大小写鼠源 symbol
SIG_DN = {"1810055G02Rik", "AI506816", "Acrbp", "Adam12", "Adamts12", "Adamts2", "Adamtsl2", "Ahsa1", "Ahsa2", "Als2cl", "Angptl4", "Antxr1", "Apba3", "Aplnr", "Armcx3", "Arntl", "Aspn", "Atp1b2", "Bcl7a", "Bmp1", "Bves", "C1qtnf6", "Calr", "Capn6", "Car2", "Car4", "Cavin2", "Ccdc28b", "Ccdc69", "Ccdc80", "Ccnjl", "Ccnl1", "Ccnl2", "Cd34", "Cdkn1b", "Cdkn1c", "Cep57l1", "Chchd10", "Chchd7", "Chd3", "Cldn1", "Cnn1", "Coch", "Col15a1", "Col16a1", "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2", "Col5a1", "Col5a2", "Col5a3", "Col6a1", "Col6a3", "Cpm", "Dbi", "Dcakd", "Dcbld1", "Dcun1d5", "Dgka", "Dio1", "Dock9", "Dpp4", "Dpysl3", "Dyrk2", "Echdc1", "Ecm2", "Edaradd", "Eif4a2", "Eln", "Elovl5", "Elovl6", "Emid1", "Esam", "Fam210b", "Fbn1", "Fibin", "Fkbp4", "Frat1", "Fstl1", "Glrx5", "Gm17709", "Gm28370", "Gm42547", "Gm47585", "Gmcl1", "Gon7", "Gpsm2", "Gpx7", "Gpx8", "Gtf2e2", "Gzma", "Hacd1", "Hadha", "Heph", "Heyl", "Hist2h2be", "Hist2h4", "Hsp90b1", "Hspa4l", "Hspd1", "Hspe1", "Hsph1", "Ifi206", "Ifi209", "Ifi213", "Ifi214", "Ifi44", "Ifrd2", "Igf1", "Igfbp3", "Igsf10", "Impa2", "Ip6k3", "Isg15", "Islr", "Itm2a", "Josd2", "Kdelr2", "Kdelr3", "Klk1", "Klrb1c", "Kmt5c", "Lamb1", "Lamc1", "Lef1", "Lipg", "Lman2l", "Lox", "Lpar6", "Lrrc1", "Lum", "Malat1", "Map10", "Mcoln3", "Meg3", "Mfap2", "Mfap4", "Mfap5", "Mmp2", "Mob1b", "Mpc2", "Mpzl1", "Mx2", "Myo1b", "Ncbp2", "Ncr1", "Ndufa4l2", "Ndufv2", "Nid2", "Nmt2", "Npnt", "Nrep", "Oas1a", "Oas2", "Oas3", "Obsl1", "Olfml2b", "Opn3", "P3h1", "P4ha1", "Pank1", "Pcdh18", "Pcsk5", "Pcyox1l", "Pdgfrl", "Pdia6", "Peg3", "Plod2", "Pnisr", "Pnkd", "Postn", "Ppm1k", "Rapgefl1", "Rcn1", "Rcn3", "Rflnb", "Rftn2", "Rgs4", "Rgs5", "Rhou", "Rmnd1", "Rnf122", "Rnf125", "Rps4l", "Rrbp1", "Rsrp1", "S100a10", "Scarb1", "Schip1", "Scube2", "Serpina3k", "Serpinh1", "Sesn1", "Sh3pxd2a", "Slc16a1", "Slc26a6", "Slc36a2", "Smc4", "Sorcs2", "Sox4", "Sparc", "Spon2", "Srpx", "Stmn1", "Syt12", "Tceal9", "Tcim", "Tead2", "Tet1", "Thbs3", "Thy1", "Timm44", "Tmem208", "Tmem229b", "Tnc", "Trp53inp2", "Tspan7", "Uqcrfs1", "Uqcrh", "Vpreb3", "Wif1", "Xrcc6", "Ybey", "Zfp57", "Zkscan3"}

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
