"""task43 冻结：表观-转录层分离（预注册 gse156558_meth_sep 口径）。
阶段1 schema 确认（cov 列序/RNA suppl 结构，机械适配）→ 阶段2 冻结分析。
"""
import glob, gzip, os, re, sys, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

W = "/kaggle/working"
UP = set(["1700030C10Rik", "6530402F18Rik", "A530032D15Rik", "A530040E14Rik", "Abat", "Abca8a", "Abcb1b", "Acer2", "Actr3b", "Adcyap1r1", "Akna", "Akr1b8", "Akr1c13", "Aldh1a1", "Alox12", "Amhr2", "Amy1", "Ankrd1", "Ankrd12", "Ankrd6", "Aoah", "Apod", "Apol10b", "Apol11a", "Ar", "Arhgap15", "Arhgap30", "Arhgap45", "Ass1", "Atp2a3", "B2m", "BC051142", "BC064078", "Bank1", "Bcl11b", "Bhlhe40", "Bhlhe41", "Bicd1", "Bin2", "Blnk", "Bmp3", "Bnc2", "C130026I21Rik", "C1qa", "C1qb", "C1qc", "C3ar1", "C4b", "C7", "Cacna1a", "Cacna1h", "Cacna2d3", "Cadm1", "Camk2b", "Casp1", "Casp12", "Casp4", "Ccl5", "Ccl8", "Ccr2", "Ccr5", "Cd163l1", "Cd19", "Cd200r4", "Cd209f", "Cd22", "Cd37", "Cd3e", "Cd44", "Cd52", "Cd6", "Cd68", "Cd72", "Cd74", "Cd79a", "Cd80", "Cd83", "Cd84", "Cd96", "Cds1", "Cela1", "Ciart", "Ciita", "Cirbp", "Clca3a1", "Clec10a", "Clec12a", "Clec2g", "Clec7a", "Coro1a", "Cpeb1", "Cpeb2", "Cpne7", "Cpne8", "Cpxm2", "Csf2rb", "Ctss", "Cxcl13", "Cxcl14", "Cxcl16", "Cxcr3", "Cxcr6", "Cybb", "Cyfip2", "Cygb", "Cystm1", "Cyth4", "Cytip", "Dbp", "Derl3", "Dkk3", "Dlg2", "Dnajb13", "Dnase1l3", "Dock2", "Dok3", "Dpyd", "Dusp8", "Eaf2", "Efemp1", "Egr1", "Enpp1", "Enpp5", "Fcgr2b", "Fgf13", "Fggy", "Fmn1", "Fmo2", "Folh1", "Foxred2", "Fxyd5", "Gimap3", "Gldc", "Gm10451", "Gm15433", "Gm15519", "Gm2619", "Gm36816", "Gm45716", "Gm4759", "Gm7609", "Gm8369", "Gpnmb", "Gpr183", "Grid1", "H2-Aa", "H2-Ab1", "H2-D1", "H2-DMb1", "H2-DMb2", "H2-Eb1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "Hcls1", "Hpgds", "Hpse", "Hspa2", "Hspb7", "Ier3", "Igha", "Ighg1", "Ighg2b", "Ighg2c", "Ighm", "Ighv1-26", "Ighv1-53", "Ighv1-55", "Ighv1-9", "Ighv11-2", "Ighv5-17", "Igkc", "Igkv1-117", "Igkv12-44", "Igkv14-126", "Igkv3-2", "Igkv4-55", "Igkv4-59", "Igkv5-39", "Igkv6-20", "Iglc1", "Iglc2", "Iglv1", "Iglv3", "Ikzf1", "Ikzf2", "Ikzf3", "Il17re", "Il21r", "Il5ra", "Il7r", "Inmt", "Itgal", "Itgb2", "Itgb5", "Itgb7", "Jchain", "Junb", "Kcnj15", "Kif1a", "Kif21b", "Klf14", "Lag3", "Lair1", "Laptm5", "Lat", "Lat2", "Lax1", "Lcp1", "Lep", "Lilr4b", "Lilrb4a", "Lmntd1", "Lpcat2", "Lrrc3", "Ltbp2", "Ly6d", "Ly86", "Ly9", "Lyz2", "Map4k1", "Mblac2", "Mcoln2", "Mmp12", "Mpeg1", "Mpl", "Mr1", "Mrvi1", "Ms4a4b", "Ms4a7", "Myl4", "Myo1f", "Myom3", "Myot", "Mzb1", "Naip2", "Nbea", "Ncf4", "Nckap1l", "Ndnf", "Nlrc5", "Nphp3", "Npr3", "Nqo1", "Nr4a1", "Ntng2", "Obscn", "Ociad2", "Osbpl3", "Otulinl", "Paqr7", "Parp3", "Penk", "Per2", "Per3", "Phactr1", "Phlda3", "Pik3ap1", "Pirb", "Pisd-ps1", "Pkp2", "Pla2g2d", "Pld4", "Plek", "Plekhb1", "Plscr2", "Pltp", "Pou2af1", "Pou2f2", "Prdm1", "Prkag3", "Prkcz", "Prr32", "Prune2", "Psd4", "Ptpn18", "Ptpn22", "Ptprc", "Rab11fip4", "Rac2", "Rasal3", "Rasgrf2", "Rasgrp1", "Rbm3", "Rhoh", "Ric3", "Ripk4", "Ripor2", "Rnf180", "Rorc", "Rragc", "Rubcnl", "Ryr1", "Samd3", "Sash3", "Scn1b", "Sdc1", "Selplg", "Sema4d", "Serpina3g", "Serpinb6a", "Serpine2", "Serpini1", "Sh2d4a", "Sh3rf2", "Shisa3", "Sla", "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slc11a1", "Slc12a5", "Slc2a3", "Slpi", "Smpdl3b", "Sncg", "Snhg11", "Sp110", "Sp140", "Spaca1", "Srebf1", "Syngr1", "Tanc2", "Tap1", "Tcap", "Tenm4", "Tfr2", "Thsd7a", "Tigit", "Timp4", "Tmem45b", "Tnfaip2", "Tnfrsf13b", "Tnfrsf26", "Tnfsf8", "Tpm2", "Trabd2b", "Trpc1", "Trps1", "Tspan17", "Ttn", "Ube2e2", "Ufsp1", "Unc13d", "Unc79", "Unc93b1", "Vcam1", "Vgll3", "Vipr2", "Vps13a", "Vsig4", "Vwc2", "Vwf", "Wdfy4", "Wfdc17", "Zap70", "Zbtb32", "Zeb2", "Zfp773", "Zfyve28"])
DN = set(["1810055G02Rik", "AI506816", "Acrbp", "Adam12", "Adamts12", "Adamts2", "Adamtsl2", "Ahsa1", "Ahsa2", "Als2cl", "Angptl4", "Antxr1", "Apba3", "Aplnr", "Armcx3", "Arntl", "Aspn", "Atp1b2", "Bcl7a", "Bmp1", "Bves", "C1qtnf6", "Calr", "Capn6", "Car2", "Car4", "Cavin2", "Ccdc28b", "Ccdc69", "Ccdc80", "Ccnjl", "Ccnl1", "Ccnl2", "Cd34", "Cdkn1b", "Cdkn1c", "Cep57l1", "Chchd10", "Chchd7", "Chd3", "Cldn1", "Cnn1", "Coch", "Col15a1", "Col16a1", "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2", "Col5a1", "Col5a2", "Col5a3", "Col6a1", "Col6a3", "Cpm", "Dbi", "Dcakd", "Dcbld1", "Dcun1d5", "Dgka", "Dio1", "Dock9", "Dpp4", "Dpysl3", "Dyrk2", "Echdc1", "Ecm2", "Edaradd", "Eif4a2", "Eln", "Elovl5", "Elovl6", "Emid1", "Esam", "Fam210b", "Fbn1", "Fibin", "Fkbp4", "Frat1", "Fstl1", "Glrx5", "Gm17709", "Gm28370", "Gm42547", "Gm47585", "Gmcl1", "Gon7", "Gpsm2", "Gpx7", "Gpx8", "Gtf2e2", "Gzma", "Hacd1", "Hadha", "Heph", "Heyl", "Hist2h2be", "Hist2h4", "Hsp90b1", "Hspa4l", "Hspd1", "Hspe1", "Hsph1", "Ifi206", "Ifi209", "Ifi213", "Ifi214", "Ifi44", "Ifrd2", "Igf1", "Igfbp3", "Igsf10", "Impa2", "Ip6k3", "Isg15", "Islr", "Itm2a", "Josd2", "Kdelr2", "Kdelr3", "Klk1", "Klrb1c", "Kmt5c", "Lamb1", "Lamc1", "Lef1", "Lipg", "Lman2l", "Lox", "Lpar6", "Lrrc1", "Lum", "Malat1", "Map10", "Mcoln3", "Meg3", "Mfap2", "Mfap4", "Mfap5", "Mmp2", "Mob1b", "Mpc2", "Mpzl1", "Mx2", "Myo1b", "Ncbp2", "Ncr1", "Ndufa4l2", "Ndufv2", "Nid2", "Nmt2", "Npnt", "Nrep", "Oas1a", "Oas2", "Oas3", "Obsl1", "Olfml2b", "Opn3", "P3h1", "P4ha1", "Pank1", "Pcdh18", "Pcsk5", "Pcyox1l", "Pdgfrl", "Pdia6", "Peg3", "Plod2", "Pnisr", "Pnkd", "Postn", "Ppm1k", "Rapgefl1", "Rcn1", "Rcn3", "Rflnb", "Rftn2", "Rgs4", "Rgs5", "Rhou", "Rmnd1", "Rnf122", "Rnf125", "Rps4l", "Rrbp1", "Rsrp1", "S100a10", "Scarb1", "Schip1", "Scube2", "Serpina3k", "Serpinh1", "Sesn1", "Sh3pxd2a", "Slc16a1", "Slc26a6", "Slc36a2", "Smc4", "Sorcs2", "Sox4", "Sparc", "Spon2", "Srpx", "Stmn1", "Syt12", "Tceal9", "Tcim", "Tead2", "Tet1", "Thbs3", "Thy1", "Timm44", "Tmem208", "Tmem229b", "Tnc", "Trp53inp2", "Tspan7", "Uqcrfs1", "Uqcrh", "Vpreb3", "Wif1", "Xrcc6", "Ybey", "Zfp57", "Zkscan3"])
print("sig:", len(UP), "up", len(DN), "dn", flush=True)

# ============ 阶段1a：cov 格式确认 ============
cov_files = sorted(glob.glob("/kaggle/input/**/*.cov.gz", recursive=True))
if not cov_files:
    # 兜底：从 v3 输出直链重新下载（45 个 ~1GB）
    import subprocess
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "requests"],
                   check=False)
    import requests, json as _json
    cred = _json.load(open("/kaggle/input/kaggle-credentials/kaggle.json"))         if os.path.exists("/kaggle/input/kaggle-credentials/kaggle.json")         else None
    print("cov glob empty; trying output listing via public API", flush=True)
    # 公开 kernel 输出 API 不需鉴权（public kernel）:
    r = requests.get(
        "https://www.kaggle.com/api/v1/kernels/output?"
        "userName=williamhlq&kernelSlug=task43-meth-audit-v3", timeout=120)
    files = r.json().get("files", [])
    print("v3 output files:", len(files), flush=True)
    os.makedirs("/tmp/cov", exist_ok=True)
    for fobj in files:
        if fobj["fileName"].endswith(".cov.gz"):
            out = "/tmp/cov/" + fobj["fileName"]
            with requests.get(fobj["url"], stream=True, timeout=600) as resp:
                resp.raise_for_status()
                with open(out, "wb") as fo:
                    for ch in resp.iter_content(1 << 20):
                        fo.write(ch)
            cov_files.append(out)
    print("cov downloaded:", len(cov_files), flush=True)
cov_files = sorted(cov_files)
print("cov files:", len(cov_files), flush=True)
print("cov files:", len(cov_files), flush=True)
with gzip.GzipFile(cov_files[0], "rb") as f:
    for i, line in enumerate(f):
        print("COVHEAD:", line.decode().rstrip()[:150], flush=True)
        if i >= 2:
            break

def parse_meth(parts):
    """机械适配：bismark cov(chrom s e pct n) 或 pilot(chrom s e C T)。"""
    c4, c5 = float(parts[3]), float(parts[4]) if len(parts) > 4 else None
    if c4 <= 100 and c5 is not None and c5 >= 1 and float(c5).is_integer():
        return c4 / 100.0, c5
    if c5 is not None and c4 >= 1 and c5 >= 1:
        return c4 / (c4 + c5), c4 + c5
    return c4, 1.0

def sample_group(path):
    b = os.path.basename(path)
    if "_young_ctrl_" in b: return "young"
    if "_old_ctrl_" in b: return "old"
    return "oskm"
def sample_tissue(path):
    b = os.path.basename(path)
    for t in ["pancreas", "spleen", "liver"]:
        if t in b: return t
    return "?"

CHROMS = [str(c) for c in list(range(1, 20)) + ["X", "Y", "MT"]]
paths = cov_files
groups = [sample_group(p) for p in paths]
tissues = [sample_tissue(p) for p in paths]
meta = pd.DataFrame({"path": paths, "group": groups, "tissue": tissues})
print(meta.to_string(), flush=True)

# ============ 阶段1b+2：逐染色体分块构造 age-axis ============
# 每染色体内：矩阵 M[45, n_g]（cov>=5），共享>=40 过滤；插补列均值
# d_g = old_mean - young_mean；s_i = sum((x_i-young_mean)*d)/sum(d^2)
contrib = np.zeros(len(paths)); denom_tot = 0.0
s_loo_err = np.zeros(len(paths))          # LOO 敏感性（ctrl 样本）
chrom_stats = []
rng = np.random.default_rng(43)
half_mask_global = {}                      # 分半敏感性按 chrom 收集
proj_half = np.zeros(len(paths)); den_half_tot = 0.0

for chrom in CHROMS:
    per = {}                               # key(start) -> [45 floats + cnt]
    any_data = False
    for i, p in enumerate(paths):
        with gzip.GzipFile(p, "rb") as f:
            for line in f:
                pt = line.decode().rstrip().split("\t")
                if pt[0] != chrom:
                    continue
                frac, cov = parse_meth(pt)
                if cov < 5:
                    continue
                key = int(pt[1])
                if key not in per:
                    per[key] = [np.nan] * len(paths)
                if np.isnan(per[key][i]):
                    per[key][i] = frac
                any_data = True
    if not any_data or len(per) < 1000:
        chrom_stats.append((chrom, len(per)))
        continue
    keys = np.array(sorted(per.keys()))
    M = np.array([per[k] for k in keys], dtype=np.float32).T  # 45 x n_g
    del per
    ok = (~np.isnan(M)).sum(0) >= 40
    M = M[:, ok]
    keys = keys[ok]
    if M.shape[1] < 1000:
        chrom_stats.append((chrom, M.shape[1])); continue
    col_mu = np.nanmean(M, 0)
    idx = np.where(np.isnan(M))
    M[idx] = np.take(col_mu, idx[1])
    yi = [j for j, g in enumerate(groups) if g == "young"]
    oi = [j for j, g in enumerate(groups) if g == "old"]
    ym, om = M[yi].mean(0), M[oi].mean(0)
    d = om - ym
    dd = float((d * d).sum())
    if dd <= 0:
        chrom_stats.append((chrom, M.shape[1])); continue
    contrib += (M - ym) @ d
    denom_tot += dd
    # 分半 CpG
    hm = rng.random(M.shape[1]) < 0.5
    if hm.sum() >= 500:
        dh = d[hm]; ddh = float((dh * dh).sum())
        proj_half += (M[:, hm] - ym[hm]) @ dh
        den_half_tot += ddh
    # ctrl LOO 敏感性
    for j in yi + oi:
        ym2 = np.delete(M[yi], [k for k, x in enumerate(yi) if x == j], 0).mean(0) if j in yi else ym
        om2 = np.delete(M[oi], [k for k, x in enumerate(oi) if x == j], 0).mean(0) if j in oi else om
        d2 = om2 - ym2; dd2 = float((d2 * d2).sum())
        s2 = float((M[j] - ym2) @ d2 / dd2)
        s_full = float((M[j] - ym) @ d / dd)
        s_loo_err[j] = max(s_loo_err[j], abs(s2 - s_full))
    chrom_stats.append((chrom, M.shape[1]))
    print(f"chrom {chrom}: {M.shape[1]} CpGs kept", flush=True)

meta["s"] = contrib / max(denom_tot, 1e-12)
meta["s_half"] = proj_half / max(den_half_tot, 1e-12)
meta["loo_err"] = s_loo_err
print("chrom_stats:", chrom_stats, flush=True)
print(meta[["group", "tissue", "s", "s_half", "loo_err"]].to_string(), flush=True)
print("half-set spearman:",
      stats.spearmanr(meta["s"], meta["s_half"]).statistic, flush=True)

res = []
for t in ["pancreas", "spleen", "liver"]:
    sub = meta[meta["tissue"] == t]
    oy, oo, ox = (sub[sub["group"] == g]["s"].to_numpy()
                  for g in ["young", "old", "oskm"])
    R = (oo.mean() - ox.mean()) / max(oo.mean() - oy.mean(), 1e-12)
    _, p = stats.ttest_ind(ox, oo, equal_var=False)
    res.append({"tissue": t, "n_y": len(oy), "n_o": len(oo), "n_x": len(ox),
                "s_young": round(float(oy.mean()), 4),
                "s_old": round(float(oo.mean()), 4),
                "s_oskm": round(float(ox.mean()), 4),
                "R_reset": round(float(R), 3), "p_welch": float(p)})
res = pd.DataFrame(res)
print(res.to_string(), flush=True)
n_hit = int(((res["R_reset"] >= 0.30) & (res["p_welch"] < 0.05)).sum())
print(f"METHYL RESET VERDICT: {'SUPPORTED' if n_hit >= 2 else 'NOT SUPPORTED'} "
      f"(R>=0.30 & p<0.05 in {n_hit}/3 tissues)", flush=True)
res.to_csv(f"{W}/task43_meth_by_tissue.csv", index=False)
meta.to_csv(f"{W}/task43_meth_sample_scores.csv", index=False)

# ============ RNA：GSE155740 同批动物 A 轴 ============
base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/suppl/"
html = urllib.request.urlopen(base, timeout=60).read().decode(errors="replace")
files = re.findall(r'href="(GSE155740[^"]+)"', html)
print("RNA suppl files:", files, flush=True)
cnt = None
for fn in files:
    if fn.endswith((".txt.gz", ".tsv.gz", ".csv.gz")):
        urllib.request.urlretrieve(base + fn, f"{W}/{fn}")
        df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python",
                         index_col=0, nrows=5)
        print("RNAFILE:", fn, list(df.columns)[:6], df.shape, flush=True)
        df = pd.read_csv(f"{W}/{fn}", sep=None, engine="python", index_col=0)
        # genes x samples 或 samples x genes（机械适配）
        if df.shape[0] > df.shape[1] and df.shape[0] > 20000:
            cnt = df
        else:
            cnt = df.T
        break
if cnt is None:
    print("RNA: no counts file -> RNA part NOT-TESTABLE", flush=True)
else:
    cnt = cnt.loc[~cnt.index.duplicated()]
    L = np.log1p(cnt / cnt.sum(0).clip(lower=1) * 1e4).T  # 样本 x 基因
    pnl = set(L.columns)
    ui = [g for g in UP if g in pnl]; di = [g for g in DN if g in pnl]
    print("RNA sig overlap: up", len(ui), "dn", len(di), flush=True)
    def zs(genes):
        sub = L[genes].to_numpy()
        return ((sub - sub.mean(0)) / (sub.std(0) + 1e-12)).mean(1)
    A = zs(ui) - zs(di)
    # 样本条件：从文件名列/series matrix 映射（阶段1打印，机械适配）
    sm = gzip.decompress(urllib.request.urlopen(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155740/"
        "matrix/GSE155740_series_matrix.txt.gz", timeout=60).read()
    ).decode(errors="replace")
    titles, conds = [], []
    for line in sm.splitlines():
        if line.startswith("!Sample_title"):
            titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
        if line.startswith("!Sample_characteristics_ch1") and "condition" in line:
            conds = [t.strip('"').split(": ")[-1] for t in
                     line.rstrip("\n").split("\t")[1:]]
    print("RNA titles:", titles, flush=True)
    print("RNA conds:", conds, flush=True)
    def cond_of(name):
        for t, c in zip(titles, conds):
            gsm = re.search(r"GSM\d+", str(name))
            if gsm and gsm.group(0) in t:
                return c
        return None
    # 文件名列可能带 GSM 前缀；否则按顺序对齐（机械性，打印核对）
    labs = [cond_of(c) for c in cnt.columns]
    if all(x is None for x in labs):
        labs = conds[:len(cnt.columns)]
    rr = pd.DataFrame({"col": cnt.columns, "cond": labs, "A_sig": A})
    print(rr.to_string(), flush=True)
    grp = rr.groupby("cond")["A_sig"]
    print(grp.median(), flush=True)
    olds = rr[rr["cond"] == "Old_untreated"]["A_sig"].to_numpy()
    oskm = rr[rr["cond"] == "Old_OSKM.treated"]["A_sig"].to_numpy()
    yng = rr[rr["cond"] == "Young_untreated"]["A_sig"].to_numpy()
    if len(olds) >= 2 and len(oskm) >= 2:
        dA = float(np.median(oskm) - np.median(olds))
        _, p = stats.ttest_ind(oskm, olds, equal_var=False)
        band = ("NOT-RESET" if abs(dA) <= 0.05 else
                "PARTIAL" if abs(dA) <= 0.15 else "RESET")
        direction = "toward-young" if dA < 0 else "toward-old"
        print(f"RNA A-AXIS: dA={dA:.4f} p={p:.3g} band={band} "
              f"dir={direction} (n={len(oskm)}v{len(olds)}); "
              f"young median={np.median(yng):.4f}", flush=True)
        rr.to_csv(f"{W}/task43_rna_asig.csv", index=False)
print("DONE", flush=True)
