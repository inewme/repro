"""task36 阶段2：PNAS2025 perturb-seq 冻结分析。
预注册 results/preregistered_pnas2025_perturbseq.md 阶段2 口径：
hits={E2F3@CRA,EZH2@CRA,STAT3@CRI,ZFX@CRI}，ΔA_sig vs 同 arm NT，
MWU 单侧 less。肝 bulk：aged_EZH2 vs aged_GFP。
"""
import glob, json, os, re, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy"], check=False)
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind

UP = ["C1qa", "Napb", "1110008J03Rik", "Gltpd1", "Atp6v1g2", "Rpap1", "Armc6", "Snupn", "Rorb", "Zfp523", "Rpusd1", "Gng3", "Kif5c", "Gucy1a3", "Dkk3", "Meg3", "Msto1", "Cdh13", "Myl9", "C1qc", "Dhodh", "Stmn3", "Dgkb", "Bysl", "Chn1", "Fmo1", "Mn1", "Mrps27", "Coq4", "Id4", "Coq6", "Gnb5", "Lhfp", "Bex2", "Aen", "D2Wsu81e", "Mtg1", "Bcr", "Snap25", "Cplx2", "Fxyd1", "Muted", "Tmem59l", "Timp4", "Btrc", "Plekha5", "Ecsit", "Acer2", "Fxyd6", "Slc5a6", "Maob", "Rapgef4", "Syn2", "Kif5a", "Arhgap44", "Snca", "Fam123b", "Gcdh", "Fgfr3", "Gria4", "Uchl1", "Klhdc4", "Stmn2", "Slc4a4", "Zscan21", "Pnmal2", "Camk2a", "Ncan", "Sod3", "Acsbg1", "Kcnk1", "Sh3gl2", "Tubg1", "Nnat", "Itpr1", "Gria2", "Hspb8", "Pycrl", "Mylk", "Gadd45a", "Itih3", "Cgnl1", "Prelp", "Ntsr2", "Hey1", "2610019F03Rik", "Cox10", "Pusl1", "Cyfip2", "Mul1", "Tmem47", "Th1l", "Cyp2j9", "Nprl2", "Lmcd1", "Ntm", "Rilpl2", "Gpr37l1", "Acd", "Tspan6", "Dpysl3", "Ndrg4", "Ptprz1", "Stmn4", "Tmem51", "Gjb1", "Shmt2", "Ccdc141", "Ndn", "Nsg1", "Cdr1", "Fndc4", "Cyp2d22", "Ltbp1", "Itih5", "6430548M08Rik", "Cpt2", "1110059E24Rik", "Fads2", "Efna1", "Mblac2", "Tubb3", "Sox2", "Zcchc18", "Tagln3", "Snapc2", "Slc25a33", "Ehd2", "Aqp11", "Sfxn5", "Dner", "Wwtr1", "Alpl", "5730409E04Rik", "Cntn1", "Coq9", "Lass4", "Arxes2", "Acsl6", "Ednrb", "Bcan", "Abat", "Mvd", "Tmem119", "Tmed1", "Rnf125", "Ebf1", "Prom1", "Rasd1", "Lyz2", "Fam101b", "Uckl1", "Abhd14b", "Chchd10", "Prmt2", "Rasip1", "Tuba4a", "Nif3l1", "Pcsk1n", "Apcdd1", "Hmbs", "Tst", "Cend1", "Strbp", "Gadd45b", "Cspg5", "Prps1", "Nrxn1", "Gja1", "Sema3c", "Lsamp", "Rhoj", "Fam107a", "Mmd2", "Tie1", "Wdr18", "Pfkp", "Spsb3", "Olfml1", "Ntrk2", "Pfkm", "Slc2a5", "Dclk1", "Selplg", "S100b", "Vps16", "Cryab", "C1qb", "Net1", "Ptprb", "Acta2", "Smpd2", "Olfm1", "Tspan12", "Spock3", "Ctss", "Csrp2", "Cald1", "E4f1", "Slc25a10", "Tril", "Luzp2", "Cd97", "Stxbp1", "Gss", "Hbegf", "2810002D19Rik", "Ltbp4", "Atp1a2", "Hmgcs2", "Btd", "L3mbtl2", "Aspa", "Id1", "Plk2", "Atp1b1", "Nkx6-2", "Olfml3", "Gpm6a", "Ankrd54", "H2-DMa", "Aaas", "Lmna", "Gsta4", "Nsf", "Zfp707", "Mt3", "Slc1a2", "Chst2", "Tmem161a", "Cxcl12", "Tmem88b", "Nubp2", "Dscr3", "Spock2", "Hapln2", "Dkc1", "Haus7", "Enho", "Maoa", "Aldoc", "Id3", "Ddc", "Dnpep", "Anapc7", "Mlycd", "Ptprr", "Gjc3", "Hs3st1", "Mfsd2a", "Mobp", "Dusp26", "Snap47", "Trabd", "Scg5", "Atp1b2", "Nsun5", "4930455J16Rik", "4930451I11Rik", "4930451C15Rik", "4930449I24Rik", "4930449E01Rik", "4930448I18Rik", "4930448I06Rik", "4930441J16Rik", "4930440C22Rik", "4933408N05Rik", "4933406M09Rik", "4933406K04Rik", "4933404K08Rik", "4933403O08Rik", "4930524E20Rik", "4930523O13Rik", "4930521A18Rik", "4930519F09Rik", "4930509K18Rik", "4930503H13Rik", "4930502E18Rik", "4930500F04Rik", "4930483J18Rik", "4930480M12Rik", "4930480E11Rik", "Zfp647", "Zfp61", "Zfp599", "Zfp566", "Zfp551", "4930564B18Rik", "4930563M20Rik", "4930556G01Rik", "4930545E07Rik", "4930544O15Rik", "4930544M13Rik", "4930543E12Rik", "4930542H20Rik", "4930539M17Rik", "4930533P14Rik", "4930529L06Rik", "5033404E19Rik", "4933438B17Rik", "4933436I01Rik", "4933436E23Rik", "4933433F19Rik", "4933402C06Rik", "4933401D09Rik", "4933400B14Rik", "4932425I24Rik", "4932416K20Rik", "4932414J04Rik", "4931429P17Rik", "4931428L18Rik", "4931419H13Rik", "4930595M18Rik", "5830411N06Rik", "5730457N03Rik", "5430440P10Rik", "5430435G22Rik", "5430425J12Rik", "Zfp54", "Zfp429", "Zfp39", "Zfp389", "Zfp385c", "Zfp345", "5430401F13Rik", "5330439B14Rik", "5330413P13Rik", "5330411J11Rik", "6720468P15Rik", "6430704M03Rik", "6330527O06Rik", "6330410L21Rik", "6330403K07Rik", "4933430H15Rik", "4933429O19Rik", "4933429K18Rik", "4933425B07Rik", "4933416M06Rik", "4933411G11Rik", "4933411E08Rik", "6030498E09Rik", "5930438M14", "5830415F09Rik", "9130221H12Rik", "9130019O22Rik", "A530065N20", "A530064D06Rik", "A530050N04Rik", "A430110N23Rik", "5430419D17Rik", "5430416O09Rik", "9130014G24Rik", "9030224M15Rik", "9030204H09Rik", "8430436N08Rik", "8030423F21Rik", "7530416G11Rik", "7420701I03Rik", "7420461P10Rik", "9930023K05Rik", "AF067061", "AB124611", "AA960436", "AA545190", "A930038C07Rik", "9930012K11Rik", "9630028H03Rik", "9630013A20Rik", "9430014N10Rik", "9430007A20Rik", "9330182O14Rik", "9330162B11Rik", "9230105E05Rik", "9230102O04Rik", "9130230L23Rik", "Zfp324", "Zfp3", "Zfp119b", "Zfp108", "Zfp105", "A430089I19Rik", "A430084P05Rik", "A3galt2", "A330076C08Rik", "A330050F15Rik", "A2m", "A230057D06Rik", "A230056J06Rik", "A1bg", "A030009H04Rik", "AI428936", "AI427809", "Abpb", "Abpa", "Abcc9", "A930006I01Rik", "A830060N17", "A730085A09Rik", "A730082K24Rik", "A730046J19Rik", "A730043L09", "A730018C14Rik", "A630095E13Rik", "A530099J19Rik", "Zfp341", "Xcl1", "Wscd2", "Wnt6", "Wnt4", "Zc3h12d", "Zbtb48", "Abca14", "Aadacl2", "AU021034", "AI607873", "AI593442", "AI464131", "Wipf3", "Wfdc6b", "Wfdc3", "Wfdc2", "Wfdc13", "Wfdc12", "Abcc2", "Abcc12", "Abcb9", "Abcb6", "Abcb5", "Zbtb37", "Zap70", "Xkr9", "Xkr8", "Xkr7", "Actc1", "Acss3", "Agxt2l1", "Agt", "Acp5", "Acot12", "Ace3", "Ace2", "Accsl", "Abpg", "Wnt10b", "Wnt1", "Wdr4", "Wdr16", "Wap", "Vwa5b2", "Vtn", "Wfdc11", "Wdr86", "Wdr55", "Adck5", "Adamtsl2", "Adamts18", "Adam25", "Adam11", "Adad2", "Actg2", "Aldh1a2", "Aldh1a1", "Alas2", "Akr1c18", "Akr1b8", "Ak7", "Adra1d", "Adora2b", "Adora2a", "Adm", "Adh7", "Adh4", "Add2", "Adcyap1r1", "Adcy1", "Alpk2", "Alox15", "Alkbh4", "Alkbh1", "Ano9", "Vsx1", "Vsig8", "Vrtn", "Vpreb3", "Vnn3", "Vnn1", "Vmn2r95", "Aldh1l1", "Aldh1a7", "Angpt2", "Ang6", "Apoa2", "Apoa1", "Aplnr", "Aire", "Aifm3", "Ahsg", "Ahrr", "Agxt2l2", "Amigo3"]
DN = ["Eno3", "Nuak2", "S100a9", "Cd200r1", "Ngp", "Tnfaip3", "S100a8", "Gm962", "Glipr1", "Psd4", "C130050O18Rik", "C1rl", "Pctp", "Myo1g", "Birc3", "Fgl2", "Casp4", "Zbtb9", "9030617O03Rik", "Tstd1", "4931406H21Rik", "H2-Eb1", "Ltb", "Fcgr4", "Arl5c", "Plau", "Zfp472", "Mrm1", "Slc41a3", "Rgs1", "Cd22", "Lilra5", "Nfkbie", "Armc7", "Tubb6", "Zkscan14", "Tut1", "Siglec5", "Ptgr1", "H2-Aa", "Bank1", "Nucb2", "Rrad", "Ncaph", "Reep4", "Slc2a4rg-ps", "Ccl3", "Ppcs", "Lrmp", "Zkscan6", "1110002N22Rik", "Hps1", "Tspan33", "Slco4a1", "Pdia5", "Madd", "Ptchd1", "Dtwd1", "Tlr6", "Btbd19", "Wdr5b", "Rbm43", "Pnpo", "Clec7a", "Tspan32", "Lpl", "Slamf8", "Espl1", "Gm4902", "Slc39a11", "Nradd", "E330033B04Rik", "Arhgap9", "Kctd11", "Nt5dc2", "Itgb3", "Trmt12", "Klhl25", "Dhx58", "D730005E14Rik", "Engase", "Hmga1", "A530088E08Rik", "Rfc3", "Tmem39b", "4921531C22Rik", "Atp1a3", "Ppan", "Klhl36", "Tmem106a", "Alox5", "Lrwd1", "Ticam2", "Cd79b", "Pik3r5", "Cst7", "Srpk3", "Casp1", "5430427O19Rik", "Trp53i11", "Eepd1", "Cdca4", "Neurl1a", "9130023H24Rik", "Rnase6", "Fpgs", "1810030J14Rik", "Mcm3", "Accs", "Bcat2", "H2-Ob", "Lgals3", "Ly9", "Zdhhc16", "Arl11", "Ticam1", "Ache", "Kctd21", "Pet112l", "B4galt7", "9330133O14Rik", "Pigh", "H2-Ab1", "Umps", "Parp14", "Slamf6", "Apeh", "Slc39a12", "Rinl", "Chst14", "Txnrd2", "Irak4", "Zfp120", "Tmem177", "Gpr160", "Gm12942", "Bend6", "Slc10a3", "1110038D17Rik", "Qtrt1", "Tgif1", "Frat1", "Bco2", "Galk2", "D11Wsu47e", "Gp9", "Tmem8c", "Ms4a6c", "Igfbp4", "Rab32", "Fam176a", "Ddx28", "Slc19a1", "B3galt4", "Klhdc8b", "Rnf135", "Jph3", "Rab39", "Rnf128", "A830007P12Rik", "Mier2", "Pck2", "Pvrl2", "Ptafr", "Smyd5", "Pus3", "D030028A08Rik", "Matk", "Hmox1", "Asl", "Pkib", "Zfyve19", "Tap1", "Fam105b", "Prps1l3", "Galnt12", "Rab20", "Pvrl4", "Mob3c", "S1pr4", "Mcat", "Spon1", "Ppox", "Rpusd4", "Ggt5", "Stk10", "Tmem41a", "Arhgap30", "Ccdc6", "Arrdc1", "Pola2", "Pim2", "Usp35", "Ccdc71", "Gch1", "B3galt6", "Chid1", "Dpagt1", "Zfp866", "Zfp623", "Trim11", "Ghdc", "BC046404", "Abtb1", "Alg8", "Serpinf1", "Cysltr1", "Neurl3", "H2-Oa", "Mrps2", "Fam46c", "Cirh1a", "Liph", "Igsf6", "Pfkfb4", "Mpi", "Klc4", "Dpp7", "Mavs", "B4galnt1", "Pecam1", "Telo2", "Tmem214", "Tnfsf13b", "Naalad2", "Trpv2", "Tapbpl", "Gbp9", "Tgfbi", "Ctla2b", "Il2rg", "Dcaf13", "BC035044", "Btbd6", "Nup62", "Bid", "AW209491", "Mfsd10", "Slc9a3r1", "Fam109a", "Col6a3", "Lcmt2", "Cd74", "Klhl6", "Ormdl1", "Calhm2", "Pgcp", "Arhgap22", "Sult1a1", "Stxbp2", "Trim27", "Gimap6", "Irf7", "Myd88", "Axl", "Lrrc14", "Nudt16", "Fbxl6", "Speg", "Cyp4f13", "Uap1l1", "Prkar1b", "Gbp3", "Pddc1", "Lsr", "Retsat", "Amz1", "Cstf1", "Traf3ip3", "Ebi3", "Tk2", "Fcrl1", "Klf2", "B4galt3", "Tubb2b", "Tdp1", "Icam2", "Btbd9", "Chst8", "Nes", "AI987944", "Gnpda1", "Gmpr", "Wdr73", "1810011H11Rik", "Chst7", "Acvrl1", "Zc3hc1", "Gsn", "Frrs1", "Isg20", "Gpr107", "Meis3", "Fam49a", "Rnf25", "Slc2a8", "Ece2", "Pigc", "Glb1", "Metrnl", "Toe1", "Sox18", "Rgs7bp", "Oas1a", "Miip", "E030010A14Rik", "Farsa", "F3", "Cnnm4", "Slc52a3", "Gmppb", "Nrm", "Parp10", "Klhl22", "Gsdmd", "Camk2b", "Nostrin", "Nfkb1", "Grrp1", "Tbc1d10a", "Arhgap25", "Slc37a2", "Gimap5", "H2-M3", "Gbp2", "Gimap1", "Sgms1", "8430408G22Rik", "Tmem185b", "Plaur", "Tmem204", "D16H22S680E", "Ccrl2", "Tor3a", "Cdk5rap3", "1810011O10Rik", "Tinagl1", "Fes", "Isg15", "Degs2", "Sqrdl", "2010002N04Rik", "Atp2b2", "Kcnip3", "Nek6", "Abcg2", "Qrsl1", "Ncf4", "Trmt2a", "Atf3", "Rab34", "Sdc4", "Tor2a", "Orai3", "Psat1", "Pdlim2", "St8sia4", "Serpinb9", "Oasl2", "AW112010", "Usf1", "Setdb1", "Csf2rb", "Ly6a", "Efcab4a", "Pigz", "Ifi47", "Hpcal1", "Usp18", "Anxa2", "Gpaa1", "Adck1", "Pdp2", "Cdh5", "Ceacam1", "Mmp14", "Pcp4", "Chst1", "Sla", "Sigirr", "Cxcl16", "Pear1", "Trim47", "Fxyd5", "Omg", "Zbtb5", "Asb2", "Cnn2", "Dnase1l1", "Kank3", "Robo4", "Fam110a", "Ly6c2", "Oscp1", "Cryl1", "Eltd1", "Edn1", "Chst12", "Rsad2", "Frmd8", "AU021092", "Isyna1", "Krt18", "Tlr2", "Tmem175", "Ppap2a", "Ifit1", "Ms4a6b", "Mlph", "5430417L22Rik", "Ado", "Ctla2a", "Tmem88", "H2-Q6", "Tes", "Mag", "Ube2l6", "Ncs1", "Srd5a3", "Sash3", "Fas", "Rhbdd3", "Krt15", "Cnp", "Cdc42ep3", "Foxf2", "Ier2", "Lpxn", "Alg3", "Emcn", "Ccnd1", "Paqr5", "Ier3", "Cdkn1a", "Pdlim4", "Pisd", "Tgm2", "Ppap2c", "Cd83", "Bin3", "Krt5", "Irf9", "Sfn", "Ablim1", "Wtip", "Ocln", "Slco1c1", "Ncln", "Pglyrp1", "Leng9", "Pde2a", "Ramp1", "Rtp4", "Alb", "Irgm1", "Sh2d3c", "Naaa", "Rhoh", "Slc31a1", "Mad2l1bp", "Acot9", "Renbp", "2310035K24Rik", "Spint2", "Tm4sf1", "Clec5a", "Clec14a", "Enc1", "Hyal2", "1700017B05Rik", "Flna", "Icam1", "Tnip2", "Ssbp2", "Mus81", "Smpdl3a", "Aga", "Traf2", "Slc29a1", "Podxl", "Vwf", "Parvg", "Il21r", "D14Ertd668e", "Utrn", "Prune2", "D0H4S114", "Fuca2", "AI467606", "Tmem206", "Rtn1", "S1pr1", "A130010J15Rik", "Pltp", "Ushbp1", "BC017643", "B230120H23Rik", "Hfe", "Slfn2", "Ifitm3"]
HUMAN_MHC2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
HUMAN_IFN = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2", "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
TARGET_HOMOLOG = {"Lgals3": "LGALS3", "Gch1": "GCH1", "Rgs1": "RGS1", "Tspan33": "TSPAN33", "Tap1": "TAP1", "Ltb": "LTB"}

W = "/kaggle/working"
cands = glob.glob("/kaggle/input/**/exp3_merged_not_normalized.h5ad",
                  recursive=True)
print("h5ad found:", cands, flush=True)
a = ad.read_h5ad(cands[0])
tot = np.asarray(a.X.sum(1)).ravel()
a.X = a.X.astype(np.float32)
if sp.issparse(a.X):
    a.X.data *= np.repeat(
        (1e4 / np.maximum(tot, 1)).astype(np.float32),
        np.diff(a.X.indptr)).astype(np.float32)
    np.log1p(a.X.data, out=a.X.data)
else:
    a.X = np.log1p(a.X / np.maximum(tot[:, None], 1) * 1e4).astype(np.float32)

panel = set(a.var_names)
up_idx = a.var_names.get_indexer(
    [g.upper() for g in UP if g.upper() in panel])
dn_idx = a.var_names.get_indexer(
    [g.upper() for g in DN if g.upper() in panel])
up_idx = up_idx[up_idx >= 0]
dn_idx = dn_idx[dn_idx >= 0]
print("sig overlap: up", len(up_idx), "dn", len(dn_idx), flush=True)


def zmean(idx):
    sub = a.X[:, idx]
    sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)


a.obs["A_sig"] = (zmean(up_idx) - zmean(dn_idx)).astype(np.float32)
mhc_idx = a.var_names.get_indexer([g for g in HUMAN_MHC2 if g in panel])
ifn_idx = a.var_names.get_indexer([g for g in HUMAN_IFN if g in panel])
mhc_idx = mhc_idx[mhc_idx >= 0]
ifn_idx = ifn_idx[ifn_idx >= 0]
print("axis overlap: mhc2", len(mhc_idx), "ifn", len(ifn_idx), flush=True)
a.obs["MHC2"] = zmean(mhc_idx)
a.obs["IFN"] = zmean(ifn_idx)

# ---- guide 分配（冻结规则：全部 guide 列 argmax，max=0 → unassigned）----
gcols = [c for c in a.obs.columns
         if re.match(r"^.+_(CRA|CRI)[12]$", c) or re.match(r"^NT_\d+$", c)]
print("guide cols:", len(gcols), flush=True)
G = a.obs[gcols].to_numpy()
gi = G.argmax(1)
gmax = G[np.arange(G.shape[0]), gi]
a.obs["guide"] = [gcols[i] if m > 0 else "unassigned"
                  for i, m in zip(gi, gmax)]

def guide_group(g):
    m = re.match(r"^(.+?)_(CRA|CRI)[12]$", g)
    return f"{m.group(1)}@{m.group(2)}" if m else "NT"

a.obs["ggroup"] = [guide_group(g) for g in a.obs["guide"]]
a.obs["arm"] = np.where(a.obs["CRA"] == 1, "CRA",
                        np.where(a.obs["CRI"] == 1, "CRI", "none"))
print("arm x ggroup counts(head20):", flush=True)
print(a.obs.groupby(["arm", "ggroup"]).size().sort_values(
    ascending=False).head(20), flush=True)

# ---- 逐 TF 组 ΔA_sig（vs 同 arm NT）----
nt_mask = a.obs["ggroup"] == "NT"
deltas, rows = {}, []
for grp, sub in a.obs[a.obs["arm"].isin(["CRA", "CRI"])].groupby("ggroup"):
    arm = grp.split("@")[1] if "@" in grp else None
    if arm is None:
        continue
    nt_arm = a.obs[nt_mask & (a.obs["arm"] == arm)]["A_sig"].to_numpy()
    v = sub["A_sig"].to_numpy()
    if len(nt_arm) < 20 or len(v) < 10:
        continue
    d = float(np.median(v) - np.median(nt_arm))
    _, p = mannwhitneyu(v, nt_arm, alternative="two-sided")
    deltas[grp] = d
    rows.append({"group": grp, "n": len(v), "n_nt": len(nt_arm),
                 "med": round(float(np.median(v)), 4),
                 "med_nt": round(float(np.median(nt_arm)), 4),
                 "dA": round(d, 4), "p_mwu": float(p),
                 "low_n": len(v) < 50})
tf = pd.DataFrame(rows).sort_values("dA")
tf.to_csv(f"{W}/task36_perTF_dA.csv", index=False)
print(tf.to_string(), flush=True)

HITS = ["E2F3@CRA", "EZH2@CRA", "STAT3@CRI", "ZFX@CRI"]
missing = [h for h in HITS if h not in deltas]
hits_d = [deltas[h] for h in HITS if h in deltas]
others_d = [v for k, v in deltas.items() if k not in HITS]
if len(hits_d) == len(HITS) and len(others_d) >= 10:
    _, p_prim = mannwhitneyu(hits_d, others_d, alternative="less")
    verdict = ("SUPPORTED" if (np.median(hits_d) < 0 and p_prim < 0.05)
               else "NOT SUPPORTED")
    print(f"PREREG VERDICT: {verdict} | hits dA median="
          f"{np.median(hits_d):.4f} p(one-sided less)={p_prim:.3g} "
          f"| hits={['%.3f' % d for d in hits_d]}", flush=True)
else:
    print(f"PREREG VERDICT: NOT-TESTABLE (missing hits {missing}; "
          f"others n={len(others_d)})", flush=True)

# ---- 次级：MHC2/IFN 轴 + 候选靶点（hits vs 同 arm NT）----
sec = []
for h in HITS:
    if h not in deltas:
        continue
    arm = h.split("@")[1]
    sub = a.obs[a.obs["ggroup"] == h]
    nt = a.obs[nt_mask & (a.obs["arm"] == arm)]
    row = {"hit": h, "n": len(sub), "n_nt": len(nt)}
    for ax in ["MHC2", "IFN"]:
        row[f"{ax}_med"] = round(float(sub[ax].median()), 3)
        row[f"{ax}_nt_med"] = round(float(nt[ax].median()), 3)
        _, p = mannwhitneyu(sub[ax].to_numpy(), nt[ax].to_numpy(),
                            alternative="two-sided")
        row[f"{ax}_p"] = float(p)
    for mg, hg in TARGET_HOMOLOG.items():
        if hg in panel:
            j = a.var_names.get_loc(hg)
            x = a.X[:, j]
            x = x.toarray().ravel() if sp.issparse(x) else np.asarray(x).ravel()
            row[f"tgt_{hg}"] = round(float(x[a.obs["ggroup"] == h].mean() -
                                           x[nt_mask & (a.obs["arm"] == arm)].mean()), 4)
    sec.append(row)
sec = pd.DataFrame(sec)
sec.to_csv(f"{W}/task36_hits_axes.csv", index=False)
print(sec.to_string(), flush=True)

# ---- PD 漂移参照（WT=1 未扰动）----
wt = a.obs[a.obs["WT"] == 1]
pdmap = {"PD14": 14, "PD26": 26, "PD32": 32}
pdcol = wt["SampleName"].map(pdmap)
for name, cond in [("PD14", wt["SampleName"] == "PD14"),
                   ("PD26", wt["SampleName"] == "PD26"),
                   ("PD32", wt["SampleName"] == "PD32")]:
    print(f"WT {name}: A_sig median={wt.loc[cond, 'A_sig'].median():.4f} "
          f"n={int(cond.sum())}", flush=True)
rho = spearmanr(pdcol.astype(float), wt["A_sig"].astype(float))
print("WT PD drift spearman:", round(float(rho.statistic), 3),
      "p=", f"{rho.pvalue:.2g}", flush=True)

# ---- 肝 bulk：aged_EZH2 vs aged_GFP ----
fc = glob.glob("/kaggle/input/**/mouse_liver_raw_count_figshare.csv",
               recursive=True)[0]
sn = glob.glob("/kaggle/input/**/mouse_rnaseq_sample_name.csv",
               recursive=True)[0]
cnt = pd.read_csv(fc, index_col=0)
names = pd.read_csv(sn)
print("liver samples:", names.to_dict("records"), flush=True)
cnt.columns = [str(c) for c in cnt.columns]
names["sample_label"] = names["sample_label"].astype(str)
names = names.set_index("sample_label")
lab = {c: str(names.loc[c, "full_name"]) if c in names.index else c
       for c in cnt.columns}
groups = {}
for c, full in lab.items():
    for g in ["young_GFP", "young_EZH2", "aged_GFP", "aged_EZH2"]:
        if g in full:
            groups[c] = g
print("group map:", groups, flush=True)
L = np.log1p(cnt / cnt.sum(0) * 1e4).T  # samples x genes
pnl = set(L.columns)
def mset(genes):
    gg = [g for g in genes if g in pnl or g.upper() in pnl]
    return [g if g in pnl else g.upper() for g in gg]
def bulk_score(genes):
    gg = mset(genes)
    print("  bulk overlap:", len(gg), "/", len(genes), flush=True)
    sub = L[gg].to_numpy()
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)
bs = pd.DataFrame({"A_sig": bulk_score(UP) - bulk_score(DN),
                   "MHC2": bulk_score(mset(HUMAN_MHC2)),
                   "IFN": bulk_score(mset(HUMAN_IFN))}, index=L.index)
bs["group"] = [groups.get(s, "?") for s in bs.index]
bs.to_csv(f"{W}/task36_liver_bulk.csv")
print(bs.to_string(), flush=True)
ae = bs[bs["group"] == "aged_EZH2"]["A_sig"].to_numpy()
ag = bs[bs["group"] == "aged_GFP"]["A_sig"].to_numpy()
ye = bs[bs["group"] == "young_EZH2"]["A_sig"].to_numpy()
yg = bs[bs["group"] == "young_GFP"]["A_sig"].to_numpy()
if len(ae) >= 2 and len(ag) >= 2:
    _, p = ttest_ind(ae, ag, equal_var=False)
    print(f"LIVER aged_EZH2 vs aged_GFP: dA={np.median(ae)-np.median(ag):.4f} "
          f"p(welch)={p:.3g} (n={len(ae)}v{len(ag)}); "
          f"young_GFP median={np.median(yg):.4f}", flush=True)
print("DONE", flush=True)
