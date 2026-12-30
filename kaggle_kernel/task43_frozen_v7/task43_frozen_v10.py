"""task43 v5：甲基化结果复现（读 v4 输出）+ RNA index 机械映射 + 分离判读。"""
import glob, gzip, json, os, re, sys, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

W = "/kaggle/working"
UP = set(["1700030C10Rik", "6530402F18Rik", "A530032D15Rik", "A530040E14Rik", "Abat", "Abca8a", "Abcb1b", "Acer2", "Actr3b", "Adcyap1r1", "Akna", "Akr1b8", "Akr1c13", "Aldh1a1", "Alox12", "Amhr2", "Amy1", "Ankrd1", "Ankrd12", "Ankrd6", "Aoah", "Apod", "Apol10b", "Apol11a", "Ar", "Arhgap15", "Arhgap30", "Arhgap45", "Ass1", "Atp2a3", "B2m", "BC051142", "BC064078", "Bank1", "Bcl11b", "Bhlhe40", "Bhlhe41", "Bicd1", "Bin2", "Blnk", "Bmp3", "Bnc2", "C130026I21Rik", "C1qa", "C1qb", "C1qc", "C3ar1", "C4b", "C7", "Cacna1a", "Cacna1h", "Cacna2d3", "Cadm1", "Camk2b", "Casp1", "Casp12", "Casp4", "Ccl5", "Ccl8", "Ccr2", "Ccr5", "Cd163l1", "Cd19", "Cd200r4", "Cd209f", "Cd22", "Cd37", "Cd3e", "Cd44", "Cd52", "Cd6", "Cd68", "Cd72", "Cd74", "Cd79a", "Cd80", "Cd83", "Cd84", "Cd96", "Cds1", "Cela1", "Ciart", "Ciita", "Cirbp", "Clca3a1", "Clec10a", "Clec12a", "Clec2g", "Clec7a", "Coro1a", "Cpeb1", "Cpeb2", "Cpne7", "Cpne8", "Cpxm2", "Csf2rb", "Ctss", "Cxcl13", "Cxcl14", "Cxcl16", "Cxcr3", "Cxcr6", "Cybb", "Cyfip2", "Cygb", "Cystm1", "Cyth4", "Cytip", "Dbp", "Derl3", "Dkk3", "Dlg2", "Dnajb13", "Dnase1l3", "Dock2", "Dok3", "Dpyd", "Dusp8", "Eaf2", "Efemp1", "Egr1", "Enpp1", "Enpp5", "Fcgr2b", "Fgf13", "Fggy", "Fmn1", "Fmo2", "Folh1", "Foxred2", "Fxyd5", "Gimap3", "Gldc", "Gm10451", "Gm15433", "Gm15519", "Gm2619", "Gm36816", "Gm45716", "Gm4759", "Gm7609", "Gm8369", "Gpnmb", "Gpr183", "Grid1", "H2-Aa", "H2-Ab1", "H2-D1", "H2-DMb1", "H2-DMb2", "H2-Eb1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "Hcls1", "Hpgds", "Hpse", "Hspa2", "Hspb7", "Ier3", "Igha", "Ighg1", "Ighg2b", "Ighg2c", "Ighm", "Ighv1-26", "Ighv1-53", "Ighv1-55", "Ighv1-9", "Ighv11-2", "Ighv5-17", "Igkc", "Igkv1-117", "Igkv12-44", "Igkv14-126", "Igkv3-2", "Igkv4-55", "Igkv4-59", "Igkv5-39", "Igkv6-20", "Iglc1", "Iglc2", "Iglv1", "Iglv3", "Ikzf1", "Ikzf2", "Ikzf3", "Il17re", "Il21r", "Il5ra", "Il7r", "Inmt", "Itgal", "Itgb2", "Itgb5", "Itgb7", "Jchain", "Junb", "Kcnj15", "Kif1a", "Kif21b", "Klf14", "Lag3", "Lair1", "Laptm5", "Lat", "Lat2", "Lax1", "Lcp1", "Lep", "Lilr4b", "Lilrb4a", "Lmntd1", "Lpcat2", "Lrrc3", "Ltbp2", "Ly6d", "Ly86", "Ly9", "Lyz2", "Map4k1", "Mblac2", "Mcoln2", "Mmp12", "Mpeg1", "Mpl", "Mr1", "Mrvi1", "Ms4a4b", "Ms4a7", "Myl4", "Myo1f", "Myom3", "Myot", "Mzb1", "Naip2", "Nbea", "Ncf4", "Nckap1l", "Ndnf", "Nlrc5", "Nphp3", "Npr3", "Nqo1", "Nr4a1", "Ntng2", "Obscn", "Ociad2", "Osbpl3", "Otulinl", "Paqr7", "Parp3", "Penk", "Per2", "Per3", "Phactr1", "Phlda3", "Pik3ap1", "Pirb", "Pisd-ps1", "Pkp2", "Pla2g2d", "Pld4", "Plek", "Plekhb1", "Plscr2", "Pltp", "Pou2af1", "Pou2f2", "Prdm1", "Prkag3", "Prkcz", "Prr32", "Prune2", "Psd4", "Ptpn18", "Ptpn22", "Ptprc", "Rab11fip4", "Rac2", "Rasal3", "Rasgrf2", "Rasgrp1", "Rbm3", "Rhoh", "Ric3", "Ripk4", "Ripor2", "Rnf180", "Rorc", "Rragc", "Rubcnl", "Ryr1", "Samd3", "Sash3", "Scn1b", "Sdc1", "Selplg", "Sema4d", "Serpina3g", "Serpinb6a", "Serpine2", "Serpini1", "Sh2d4a", "Sh3rf2", "Shisa3", "Sla", "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slc11a1", "Slc12a5", "Slc2a3", "Slpi", "Smpdl3b", "Sncg", "Snhg11", "Sp110", "Sp140", "Spaca1", "Srebf1", "Syngr1", "Tanc2", "Tap1", "Tcap", "Tenm4", "Tfr2", "Thsd7a", "Tigit", "Timp4", "Tmem45b", "Tnfaip2", "Tnfrsf13b", "Tnfrsf26", "Tnfsf8", "Tpm2", "Trabd2b", "Trpc1", "Trps1", "Tspan17", "Ttn", "Ube2e2", "Ufsp1", "Unc13d", "Unc79", "Unc93b1", "Vcam1", "Vgll3", "Vipr2", "Vps13a", "Vsig4", "Vwc2", "Vwf", "Wdfy4", "Wfdc17", "Zap70", "Zbtb32", "Zeb2", "Zfp773", "Zfyve28"])
DN = set(["1810055G02Rik", "AI506816", "Acrbp", "Adam12", "Adamts12", "Adamts2", "Adamtsl2", "Ahsa1", "Ahsa2", "Als2cl", "Angptl4", "Antxr1", "Apba3", "Aplnr", "Armcx3", "Arntl", "Aspn", "Atp1b2", "Bcl7a", "Bmp1", "Bves", "C1qtnf6", "Calr", "Capn6", "Car2", "Car4", "Cavin2", "Ccdc28b", "Ccdc69", "Ccdc80", "Ccnjl", "Ccnl1", "Ccnl2", "Cd34", "Cdkn1b", "Cdkn1c", "Cep57l1", "Chchd10", "Chchd7", "Chd3", "Cldn1", "Cnn1", "Coch", "Col15a1", "Col16a1", "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2", "Col5a1", "Col5a2", "Col5a3", "Col6a1", "Col6a3", "Cpm", "Dbi", "Dcakd", "Dcbld1", "Dcun1d5", "Dgka", "Dio1", "Dock9", "Dpp4", "Dpysl3", "Dyrk2", "Echdc1", "Ecm2", "Edaradd", "Eif4a2", "Eln", "Elovl5", "Elovl6", "Emid1", "Esam", "Fam210b", "Fbn1", "Fibin", "Fkbp4", "Frat1", "Fstl1", "Glrx5", "Gm17709", "Gm28370", "Gm42547", "Gm47585", "Gmcl1", "Gon7", "Gpsm2", "Gpx7", "Gpx8", "Gtf2e2", "Gzma", "Hacd1", "Hadha", "Heph", "Heyl", "Hist2h2be", "Hist2h4", "Hsp90b1", "Hspa4l", "Hspd1", "Hspe1", "Hsph1", "Ifi206", "Ifi209", "Ifi213", "Ifi214", "Ifi44", "Ifrd2", "Igf1", "Igfbp3", "Igsf10", "Impa2", "Ip6k3", "Isg15", "Islr", "Itm2a", "Josd2", "Kdelr2", "Kdelr3", "Klk1", "Klrb1c", "Kmt5c", "Lamb1", "Lamc1", "Lef1", "Lipg", "Lman2l", "Lox", "Lpar6", "Lrrc1", "Lum", "Malat1", "Map10", "Mcoln3", "Meg3", "Mfap2", "Mfap4", "Mfap5", "Mmp2", "Mob1b", "Mpc2", "Mpzl1", "Mx2", "Myo1b", "Ncbp2", "Ncr1", "Ndufa4l2", "Ndufv2", "Nid2", "Nmt2", "Npnt", "Nrep", "Oas1a", "Oas2", "Oas3", "Obsl1", "Olfml2b", "Opn3", "P3h1", "P4ha1", "Pank1", "Pcdh18", "Pcsk5", "Pcyox1l", "Pdgfrl", "Pdia6", "Peg3", "Plod2", "Pnisr", "Pnkd", "Postn", "Ppm1k", "Rapgefl1", "Rcn1", "Rcn3", "Rflnb", "Rftn2", "Rgs4", "Rgs5", "Rhou", "Rmnd1", "Rnf122", "Rnf125", "Rps4l", "Rrbp1", "Rsrp1", "S100a10", "Scarb1", "Schip1", "Scube2", "Serpina3k", "Serpinh1", "Sesn1", "Sh3pxd2a", "Slc16a1", "Slc26a6", "Slc36a2", "Smc4", "Sorcs2", "Sox4", "Sparc", "Spon2", "Srpx", "Stmn1", "Syt12", "Tceal9", "Tcim", "Tead2", "Tet1", "Thbs3", "Thy1", "Timm44", "Tmem208", "Tmem229b", "Tnc", "Trp53inp2", "Tspan7", "Uqcrfs1", "Uqcrh", "Vpreb3", "Wif1", "Xrcc6", "Ybey", "Zfp57", "Zkscan3"])

# ---- 甲基化：读 v4 输出（v4 COMPLETE，口径未变）----
by_t = glob.glob("/kaggle/input/**/task43_meth_by_tissue.csv",
                 recursive=True)
print("meth by_tissue found:", by_t, flush=True)
res = pd.read_csv(by_t[0])
print(res.to_string(), flush=True)
n_hit = int(((res["R_reset"] >= 0.30) & (res["p_welch"] < 0.05)).sum())
print(f"METHYL RESET VERDICT: {'SUPPORTED' if n_hit >= 2 else 'NOT SUPPORTED'} "
      f"(R>=0.30 & p<0.05 in {n_hit}/3 tissues)", flush=True)

# ---- RNA：GSE155740 RPKM 矩阵，index 机械映射 ----
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/suppl/"
fn = "GSE155740_Estimated_RPKM_matrix.txt.gz"
urllib.request.urlretrieve(base + fn, f"{W}/{fn}")
df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python", index_col=0)
print("RPKM shape:", df.shape, "cols:", list(df.columns)[:5], flush=True)
print("row0:", {k: str(v) for k, v in list(df.iloc[0].items())[:4]},
      flush=True)
# 符号列探测（机械适配）：某列与签名基因匹配率>0.3 → 用作 index
best, best_hit = None, 0.0
for c in df.columns:
    try:
        hit = df[c].astype(str).str.upper().isin(UP | DN).mean()
    except Exception:
        continue
    if hit > best_hit:
        best, best_hit = c, float(hit)
print("best symbol col:", best, "hit:", round(best_hit, 3), flush=True)
if best is not None and best_hit > 0.3:
    df.index = df[best].astype(str)
    df = df.drop(columns=[best])
print("index head:", list(df.index[:10]), flush=True)
print("index sample mid:", list(df.index[len(df)//2:len(df)//2+10]), flush=True)

idx = pd.Series(df.index.astype(str))
if idx.str.match(r"^\d+$").mean() > 0.5:
    style = "entrez"
elif idx.str.startswith("ENSMUS").mean() > 0.5:
    style = "ensembl"
else:
    style = "symbol"
print("index style:", style, flush=True)

gene_map = None
if style == "entrez":
    # 数字 index 实为 Ensembl 基因 ID 数字部分（ENSMUSG+11位补零）
    # → 签名 symbol 经 REST symbol-lookup 得 Ensembl ID → 数字匹配
    sig_genes = sorted(UP | DN)
    sym2num = {}
    for k in range(0, len(sig_genes), 100):
        batch = ",".join(sig_genes[k:k+100])
        try:
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/symbol/mus_musculus?"
                "syms=" + batch + ";expand=0",
                headers={"Content-Type": "application/json"})
            data = json.load(urllib.request.urlopen(req, timeout=120))
            for j, d in enumerate(data):
                if isinstance(d, dict) and d.get("id"):
                    gid = d["id"]  # ENSMUSG000xxxxx
                    sym2num[sig_genes[k + j]] = int(
                        gid.replace("ENSMUSG", "").lstrip("0") or "0")
        except Exception as ex:
            print("REST sym batch err:", repr(ex), flush=True)
    print("sig ensembl mapped:", len(sym2num), "/", len(sig_genes),
          flush=True)
    num_set = set(sym2num.values())
    hit = sum(1 for i in df.index
              if int(str(i)) in num_set)
    print("matrix index hits vs sig nums:", hit, "/", len(df.index),
          flush=True)
    df["__sym__"] = [str(sym2num.get(int(str(i)), "NA"))
                     for i in df.index]
    df.index = df["__sym__"]
    df = df.drop(columns=["__sym__"])
elif style == "ensembl":
    ids = [i.split(".")[0] for i in df.index]
    ids_u = list(dict.fromkeys(ids))
    syms = {}
    for k in range(0, len(ids_u), 100):
        batch = ",".join(ids_u[k:k+100])
        try:
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/id/mus_musculus?ids="
                + batch + ";expand=0",
                headers={"Content-Type": "application/json"})
            data = json.load(urllib.request.urlopen(req, timeout=120))
            for d in data:
                if isinstance(d, dict) and d.get("symbol"):
                    syms[d["id"]] = d["symbol"]
        except Exception as ex:
            print("REST batch err:", repr(ex), flush=True)
    print("mapped symbols:", len(syms), "/", len(ids_u), flush=True)
    df.index = [syms.get(ids[i]) for i in range(len(ids))]

df.index = [str(g) for g in df.index]
df = df.loc[[g != "nan" and g != "None" for g in df.index]]
df.index = [g.upper() for g in df.index]
df = df.loc[~df.index.duplicated()]
L = df.T  # 样本 x 基因（RPKM 已归一化，log1p 直接打分）
L = np.log1p(L.clip(lower=0))
pnl = set(L.columns)
ui = [g for g in UP if g in pnl]; di = [g for g in DN if g in pnl]
print("RNA sig overlap: up", len(ui), "dn", len(di), flush=True)

def zs(genes):
    sub = L[genes].to_numpy()
    return ((sub - sub.mean(0)) / (sub.std(0) + 1e-12)).mean(1)
A = zs(ui) - zs(di)

# 条件按 series matrix 顺序对齐（列顺序 = 样本顺序，机械核对打印）
sm = gzip.decompress(urllib.request.urlopen(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/"
    "matrix/GSE155740_series_matrix.txt.gz", timeout=60).read()
).decode(errors="replace")
titles, conds = [], []
for line in sm.splitlines():
    if line.startswith("!Sample_title"):
        titles = [t.strip('"') for t in line.rstrip().split("\t")[1:]]
    if line.startswith("!Sample_characteristics_ch1") and "condition" in line:
        conds = [t.strip('"').split(": ")[-1] for t in line.rstrip().split("\t")[1:]]
print("cond list:", conds, flush=True)
print("columns:", list(L.index), flush=True)
assert len(conds) == L.shape[0], "column/condition count mismatch"
rr = pd.DataFrame({"col": L.index, "cond": conds, "A_sig": A})
print(rr.to_string(), flush=True)
olds = rr[rr["cond"] == "Old_untreated"]["A_sig"].to_numpy()
oskm = rr[rr["cond"] == "Old_OSKM.treated"]["A_sig"].to_numpy()
yng = rr[rr["cond"] == "Young_untreated"]["A_sig"].to_numpy()
dA = float(np.median(oskm) - np.median(olds))
_, p = stats.ttest_ind(oskm, olds, equal_var=False)
band = ("NOT-RESET" if abs(dA) <= 0.05 else
        "PARTIAL" if abs(dA) <= 0.15 else "RESET")
direction = "toward-young" if dA < 0 else "toward-old"
print(f"RNA A-AXIS: dA={dA:.4f} p={p:.3g} band={band} dir={direction} "
      f"(n={len(oskm)}v{len(olds)}); young median={np.median(yng):.4f}",
      flush=True)
rr.to_csv(f"{W}/task43_rna_asig.csv", index=False)
print("SEPARATION VERDICT: methyl=", "SUPPORTED" if n_hit >= 2 else "NO",
      "| RNA A-axis=", band, direction, flush=True)
print("DONE", flush=True)
