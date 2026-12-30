"""task40 冻结：AD 临床锚点（预注册 results/preregistered_ad_scna_anchors.md）。
主锚点 GSE174367 snRNA（AD vs Control，Age/Tangle/Plaque）；
次锚点 GSE138852 EC scRNA。三向判读，全部如实。
"""
import glob, gzip, io, json, subprocess, sys, warnings
warnings.filterwarnings("ignore")
subprocess.run([sys.executable, "-m", "pip", "-q", "install",
                "anndata", "scanpy", "pandas"], check=False)
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind
import urllib.request

UP_CORE = ["1700030C10Rik", "6530402F18Rik", "A530032D15Rik", "A530040E14Rik", "Abat", "Abca8a", "Abcb1b", "Acer2", "Actr3b", "Adcyap1r1", "Akna", "Akr1b8", "Akr1c13", "Aldh1a1", "Alox12", "Amhr2", "Amy1", "Ankrd1", "Ankrd12", "Ankrd6", "Aoah", "Apod", "Apol10b", "Apol11a", "Ar", "Arhgap15", "Arhgap30", "Arhgap45", "Ass1", "Atp2a3", "B2m", "BC051142", "BC064078", "Bank1", "Bcl11b", "Bhlhe40", "Bhlhe41", "Bicd1", "Bin2", "Blnk", "Bmp3", "Bnc2", "C130026I21Rik", "C1qa", "C1qb", "C1qc", "C3ar1", "C4b", "C7", "Cacna1a", "Cacna1h", "Cacna2d3", "Cadm1", "Camk2b", "Casp1", "Casp12", "Casp4", "Ccl5", "Ccl8", "Ccr2", "Ccr5", "Cd163l1", "Cd19", "Cd200r4", "Cd209f", "Cd22", "Cd37", "Cd3e", "Cd44", "Cd52", "Cd6", "Cd68", "Cd72", "Cd74", "Cd79a", "Cd80", "Cd83", "Cd84", "Cd96", "Cds1", "Cela1", "Ciart", "Ciita", "Cirbp", "Clca3a1", "Clec10a", "Clec12a", "Clec2g", "Clec7a", "Coro1a", "Cpeb1", "Cpeb2", "Cpne7", "Cpne8", "Cpxm2", "Csf2rb", "Ctss", "Cxcl13", "Cxcl14", "Cxcl16", "Cxcr3", "Cxcr6", "Cybb", "Cyfip2", "Cygb", "Cystm1", "Cyth4", "Cytip", "Dbp", "Derl3", "Dkk3", "Dlg2", "Dnajb13", "Dnase1l3", "Dock2", "Dok3", "Dpyd", "Dusp8", "Eaf2", "Efemp1", "Egr1", "Enpp1", "Enpp5", "Fcgr2b", "Fgf13", "Fggy", "Fmn1", "Fmo2", "Folh1", "Foxred2", "Fxyd5", "Gimap3", "Gldc", "Gm10451", "Gm15433", "Gm15519", "Gm2619", "Gm36816", "Gm45716", "Gm4759", "Gm7609", "Gm8369", "Gpnmb", "Gpr183", "Grid1", "H2-Aa", "H2-Ab1", "H2-D1", "H2-DMb1", "H2-DMb2", "H2-Eb1", "H2-M3", "H2-Q4", "H2-Q5", "H2-Q6", "H2-Q7", "Hcls1", "Hpgds", "Hpse", "Hspa2", "Hspb7", "Ier3", "Igha", "Ighg1", "Ighg2b", "Ighg2c", "Ighm", "Ighv1-26", "Ighv1-53", "Ighv1-55", "Ighv1-9", "Ighv11-2", "Ighv5-17", "Igkc", "Igkv1-117", "Igkv12-44", "Igkv14-126", "Igkv3-2", "Igkv4-55", "Igkv4-59", "Igkv5-39", "Igkv6-20", "Iglc1", "Iglc2", "Iglv1", "Iglv3", "Ikzf1", "Ikzf2", "Ikzf3", "Il17re", "Il21r", "Il5ra", "Il7r", "Inmt", "Itgal", "Itgb2", "Itgb5", "Itgb7", "Jchain", "Junb", "Kcnj15", "Kif1a", "Kif21b", "Klf14", "Lag3", "Lair1", "Laptm5", "Lat", "Lat2", "Lax1", "Lcp1", "Lep", "Lilr4b", "Lilrb4a", "Lmntd1", "Lpcat2", "Lrrc3", "Ltbp2", "Ly6d", "Ly86", "Ly9", "Lyz2", "Map4k1", "Mblac2", "Mcoln2", "Mmp12", "Mpeg1", "Mpl", "Mr1", "Mrvi1", "Ms4a4b", "Ms4a7", "Myl4", "Myo1f", "Myom3", "Myot", "Mzb1", "Naip2", "Nbea", "Ncf4", "Nckap1l", "Ndnf", "Nlrc5", "Nphp3", "Npr3", "Nqo1", "Nr4a1", "Ntng2", "Obscn", "Ociad2", "Osbpl3", "Otulinl", "Paqr7", "Parp3", "Penk", "Per2", "Per3", "Phactr1", "Phlda3", "Pik3ap1", "Pirb", "Pisd-ps1", "Pkp2", "Pla2g2d", "Pld4", "Plek", "Plekhb1", "Plscr2", "Pltp", "Pou2af1", "Pou2f2", "Prdm1", "Prkag3", "Prkcz", "Prr32", "Prune2", "Psd4", "Ptpn18", "Ptpn22", "Ptprc", "Rab11fip4", "Rac2", "Rasal3", "Rasgrf2", "Rasgrp1", "Rbm3", "Rhoh", "Ric3", "Ripk4", "Ripor2", "Rnf180", "Rorc", "Rragc", "Rubcnl", "Ryr1", "Samd3", "Sash3", "Scn1b", "Sdc1", "Selplg", "Sema4d", "Serpina3g", "Serpinb6a", "Serpine2", "Serpini1", "Sh2d4a", "Sh3rf2", "Shisa3", "Sla", "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slc11a1", "Slc12a5", "Slc2a3", "Slpi", "Smpdl3b", "Sncg", "Snhg11", "Sp110", "Sp140", "Spaca1", "Srebf1", "Syngr1", "Tanc2", "Tap1", "Tcap", "Tenm4", "Tfr2", "Thsd7a", "Tigit", "Timp4", "Tmem45b", "Tnfaip2", "Tnfrsf13b", "Tnfrsf26", "Tnfsf8", "Tpm2", "Trabd2b", "Trpc1", "Trps1", "Tspan17", "Ttn", "Ube2e2", "Ufsp1", "Unc13d", "Unc79", "Unc93b1", "Vcam1", "Vgll3", "Vipr2", "Vps13a", "Vsig4", "Vwc2", "Vwf", "Wdfy4", "Wfdc17", "Zap70", "Zbtb32", "Zeb2", "Zfp773", "Zfyve28"]
DN_CORE = ["1810055G02Rik", "AI506816", "Acrbp", "Adam12", "Adamts12", "Adamts2", "Adamtsl2", "Ahsa1", "Ahsa2", "Als2cl", "Angptl4", "Antxr1", "Apba3", "Aplnr", "Armcx3", "Arntl", "Aspn", "Atp1b2", "Bcl7a", "Bmp1", "Bves", "C1qtnf6", "Calr", "Capn6", "Car2", "Car4", "Cavin2", "Ccdc28b", "Ccdc69", "Ccdc80", "Ccnjl", "Ccnl1", "Ccnl2", "Cd34", "Cdkn1b", "Cdkn1c", "Cep57l1", "Chchd10", "Chchd7", "Chd3", "Cldn1", "Cnn1", "Coch", "Col15a1", "Col16a1", "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2", "Col5a1", "Col5a2", "Col5a3", "Col6a1", "Col6a3", "Cpm", "Dbi", "Dcakd", "Dcbld1", "Dcun1d5", "Dgka", "Dio1", "Dock9", "Dpp4", "Dpysl3", "Dyrk2", "Echdc1", "Ecm2", "Edaradd", "Eif4a2", "Eln", "Elovl5", "Elovl6", "Emid1", "Esam", "Fam210b", "Fbn1", "Fibin", "Fkbp4", "Frat1", "Fstl1", "Glrx5", "Gm17709", "Gm28370", "Gm42547", "Gm47585", "Gmcl1", "Gon7", "Gpsm2", "Gpx7", "Gpx8", "Gtf2e2", "Gzma", "Hacd1", "Hadha", "Heph", "Heyl", "Hist2h2be", "Hist2h4", "Hsp90b1", "Hspa4l", "Hspd1", "Hspe1", "Hsph1", "Ifi206", "Ifi209", "Ifi213", "Ifi214", "Ifi44", "Ifrd2", "Igf1", "Igfbp3", "Igsf10", "Impa2", "Ip6k3", "Isg15", "Islr", "Itm2a", "Josd2", "Kdelr2", "Kdelr3", "Klk1", "Klrb1c", "Kmt5c", "Lamb1", "Lamc1", "Lef1", "Lipg", "Lman2l", "Lox", "Lpar6", "Lrrc1", "Lum", "Malat1", "Map10", "Mcoln3", "Meg3", "Mfap2", "Mfap4", "Mfap5", "Mmp2", "Mob1b", "Mpc2", "Mpzl1", "Mx2", "Myo1b", "Ncbp2", "Ncr1", "Ndufa4l2", "Ndufv2", "Nid2", "Nmt2", "Npnt", "Nrep", "Oas1a", "Oas2", "Oas3", "Obsl1", "Olfml2b", "Opn3", "P3h1", "P4ha1", "Pank1", "Pcdh18", "Pcsk5", "Pcyox1l", "Pdgfrl", "Pdia6", "Peg3", "Plod2", "Pnisr", "Pnkd", "Postn", "Ppm1k", "Rapgefl1", "Rcn1", "Rcn3", "Rflnb", "Rftn2", "Rgs4", "Rgs5", "Rhou", "Rmnd1", "Rnf122", "Rnf125", "Rps4l", "Rrbp1", "Rsrp1", "S100a10", "Scarb1", "Schip1", "Scube2", "Serpina3k", "Serpinh1", "Sesn1", "Sh3pxd2a", "Slc16a1", "Slc26a6", "Slc36a2", "Smc4", "Sorcs2", "Sox4", "Sparc", "Spon2", "Srpx", "Stmn1", "Syt12", "Tceal9", "Tcim", "Tead2", "Tet1", "Thbs3", "Thy1", "Timm44", "Tmem208", "Tmem229b", "Tnc", "Trp53inp2", "Tspan7", "Uqcrfs1", "Uqcrh", "Vpreb3", "Wif1", "Xrcc6", "Ybey", "Zfp57", "Zkscan3"]
UP_B = ["C1qa", "Napb", "1110008J03Rik", "Gltpd1", "Atp6v1g2", "Rpap1", "Armc6", "Snupn", "Rorb", "Zfp523", "Rpusd1", "Gng3", "Kif5c", "Gucy1a3", "Dkk3", "Meg3", "Msto1", "Cdh13", "Myl9", "C1qc", "Dhodh", "Stmn3", "Dgkb", "Bysl", "Chn1", "Fmo1", "Mn1", "Mrps27", "Coq4", "Id4", "Coq6", "Gnb5", "Lhfp", "Bex2", "Aen", "D2Wsu81e", "Mtg1", "Bcr", "Snap25", "Cplx2", "Fxyd1", "Muted", "Tmem59l", "Timp4", "Btrc", "Plekha5", "Ecsit", "Acer2", "Fxyd6", "Slc5a6", "Maob", "Rapgef4", "Syn2", "Kif5a", "Arhgap44", "Snca", "Fam123b", "Gcdh", "Fgfr3", "Gria4", "Uchl1", "Klhdc4", "Stmn2", "Slc4a4", "Zscan21", "Pnmal2", "Camk2a", "Ncan", "Sod3", "Acsbg1", "Kcnk1", "Sh3gl2", "Tubg1", "Nnat", "Itpr1", "Gria2", "Hspb8", "Pycrl", "Mylk", "Gadd45a", "Itih3", "Cgnl1", "Prelp", "Ntsr2", "Hey1", "2610019F03Rik", "Cox10", "Pusl1", "Cyfip2", "Mul1", "Tmem47", "Th1l", "Cyp2j9", "Nprl2", "Lmcd1", "Ntm", "Rilpl2", "Gpr37l1", "Acd", "Tspan6", "Dpysl3", "Ndrg4", "Ptprz1", "Stmn4", "Tmem51", "Gjb1", "Shmt2", "Ccdc141", "Ndn", "Nsg1", "Cdr1", "Fndc4", "Cyp2d22", "Ltbp1", "Itih5", "6430548M08Rik", "Cpt2", "1110059E24Rik", "Fads2", "Efna1", "Mblac2", "Tubb3", "Sox2", "Zcchc18", "Tagln3", "Snapc2", "Slc25a33", "Ehd2", "Aqp11", "Sfxn5", "Dner", "Wwtr1", "Alpl", "5730409E04Rik", "Cntn1", "Coq9", "Lass4", "Arxes2", "Acsl6", "Ednrb", "Bcan", "Abat", "Mvd", "Tmem119", "Tmed1", "Rnf125", "Ebf1", "Prom1", "Rasd1", "Lyz2", "Fam101b", "Uckl1", "Abhd14b", "Chchd10", "Prmt2", "Rasip1", "Tuba4a", "Nif3l1", "Pcsk1n", "Apcdd1", "Hmbs", "Tst", "Cend1", "Strbp", "Gadd45b", "Cspg5", "Prps1", "Nrxn1", "Gja1", "Sema3c", "Lsamp", "Rhoj", "Fam107a", "Mmd2", "Tie1", "Wdr18", "Pfkp", "Spsb3", "Olfml1", "Ntrk2", "Pfkm", "Slc2a5", "Dclk1", "Selplg", "S100b", "Vps16", "Cryab", "C1qb", "Net1", "Ptprb", "Acta2", "Smpd2", "Olfm1", "Tspan12", "Spock3", "Ctss", "Csrp2", "Cald1", "E4f1", "Slc25a10", "Tril", "Luzp2", "Cd97", "Stxbp1", "Gss", "Hbegf", "2810002D19Rik", "Ltbp4", "Atp1a2", "Hmgcs2", "Btd", "L3mbtl2", "Aspa", "Id1", "Plk2", "Atp1b1", "Nkx6-2", "Olfml3", "Gpm6a", "Ankrd54", "H2-DMa", "Aaas", "Lmna", "Gsta4", "Nsf", "Zfp707", "Mt3", "Slc1a2", "Chst2", "Tmem161a", "Cxcl12", "Tmem88b", "Nubp2", "Dscr3", "Spock2", "Hapln2", "Dkc1", "Haus7", "Enho", "Maoa", "Aldoc", "Id3", "Ddc", "Dnpep", "Anapc7", "Mlycd", "Ptprr", "Gjc3", "Hs3st1", "Mfsd2a", "Mobp", "Dusp26", "Snap47", "Trabd", "Scg5", "Atp1b2", "Nsun5", "4930455J16Rik", "4930451I11Rik", "4930451C15Rik", "4930449I24Rik", "4930449E01Rik", "4930448I18Rik", "4930448I06Rik", "4930441J16Rik", "4930440C22Rik", "4933408N05Rik", "4933406M09Rik", "4933406K04Rik", "4933404K08Rik", "4933403O08Rik", "4930524E20Rik", "4930523O13Rik", "4930521A18Rik", "4930519F09Rik", "4930509K18Rik", "4930503H13Rik", "4930502E18Rik", "4930500F04Rik", "4930483J18Rik", "4930480M12Rik", "4930480E11Rik", "Zfp647", "Zfp61", "Zfp599", "Zfp566", "Zfp551", "4930564B18Rik", "4930563M20Rik", "4930556G01Rik", "4930545E07Rik", "4930544O15Rik", "4930544M13Rik", "4930543E12Rik", "4930542H20Rik", "4930539M17Rik", "4930533P14Rik", "4930529L06Rik", "5033404E19Rik", "4933438B17Rik", "4933436I01Rik", "4933436E23Rik", "4933433F19Rik", "4933402C06Rik", "4933401D09Rik", "4933400B14Rik", "4932425I24Rik", "4932416K20Rik", "4932414J04Rik", "4931429P17Rik", "4931428L18Rik", "4931419H13Rik", "4930595M18Rik", "5830411N06Rik", "5730457N03Rik", "5430440P10Rik", "5430435G22Rik", "5430425J12Rik", "Zfp54", "Zfp429", "Zfp39", "Zfp389", "Zfp385c", "Zfp345", "5430401F13Rik", "5330439B14Rik", "5330413P13Rik", "5330411J11Rik", "6720468P15Rik", "6430704M03Rik", "6330527O06Rik", "6330410L21Rik", "6330403K07Rik", "4933430H15Rik", "4933429O19Rik", "4933429K18Rik", "4933425B07Rik", "4933416M06Rik", "4933411G11Rik", "4933411E08Rik", "6030498E09Rik", "5930438M14", "5830415F09Rik", "9130221H12Rik", "9130019O22Rik", "A530065N20", "A530064D06Rik", "A530050N04Rik", "A430110N23Rik", "5430419D17Rik", "5430416O09Rik", "9130014G24Rik", "9030224M15Rik", "9030204H09Rik", "8430436N08Rik", "8030423F21Rik", "7530416G11Rik", "7420701I03Rik", "7420461P10Rik", "9930023K05Rik", "AF067061", "AB124611", "AA960436", "AA545190", "A930038C07Rik", "9930012K11Rik", "9630028H03Rik", "9630013A20Rik", "9430014N10Rik", "9430007A20Rik", "9330182O14Rik", "9330162B11Rik", "9230105E05Rik", "9230102O04Rik", "9130230L23Rik", "Zfp324", "Zfp3", "Zfp119b", "Zfp108", "Zfp105", "A430089I19Rik", "A430084P05Rik", "A3galt2", "A330076C08Rik", "A330050F15Rik", "A2m", "A230057D06Rik", "A230056J06Rik", "A1bg", "A030009H04Rik", "AI428936", "AI427809", "Abpb", "Abpa", "Abcc9", "A930006I01Rik", "A830060N17", "A730085A09Rik", "A730082K24Rik", "A730046J19Rik", "A730043L09", "A730018C14Rik", "A630095E13Rik", "A530099J19Rik", "Zfp341", "Xcl1", "Wscd2", "Wnt6", "Wnt4", "Zc3h12d", "Zbtb48", "Abca14", "Aadacl2", "AU021034", "AI607873", "AI593442", "AI464131", "Wipf3", "Wfdc6b", "Wfdc3", "Wfdc2", "Wfdc13", "Wfdc12", "Abcc2", "Abcc12", "Abcb9", "Abcb6", "Abcb5", "Zbtb37", "Zap70", "Xkr9", "Xkr8", "Xkr7", "Actc1", "Acss3", "Agxt2l1", "Agt", "Acp5", "Acot12", "Ace3", "Ace2", "Accsl", "Abpg", "Wnt10b", "Wnt1", "Wdr4", "Wdr16", "Wap", "Vwa5b2", "Vtn", "Wfdc11", "Wdr86", "Wdr55", "Adck5", "Adamtsl2", "Adamts18", "Adam25", "Adam11", "Adad2", "Actg2", "Aldh1a2", "Aldh1a1", "Alas2", "Akr1c18", "Akr1b8", "Ak7", "Adra1d", "Adora2b", "Adora2a", "Adm", "Adh7", "Adh4", "Add2", "Adcyap1r1", "Adcy1", "Alpk2", "Alox15", "Alkbh4", "Alkbh1", "Ano9", "Vsx1", "Vsig8", "Vrtn", "Vpreb3", "Vnn3", "Vnn1", "Vmn2r95", "Aldh1l1", "Aldh1a7", "Angpt2", "Ang6", "Apoa2", "Apoa1", "Aplnr", "Aire", "Aifm3", "Ahsg", "Ahrr", "Agxt2l2", "Amigo3"]
DN_B = ["Eno3", "Nuak2", "S100a9", "Cd200r1", "Ngp", "Tnfaip3", "S100a8", "Gm962", "Glipr1", "Psd4", "C130050O18Rik", "C1rl", "Pctp", "Myo1g", "Birc3", "Fgl2", "Casp4", "Zbtb9", "9030617O03Rik", "Tstd1", "4931406H21Rik", "H2-Eb1", "Ltb", "Fcgr4", "Arl5c", "Plau", "Zfp472", "Mrm1", "Slc41a3", "Rgs1", "Cd22", "Lilra5", "Nfkbie", "Armc7", "Tubb6", "Zkscan14", "Tut1", "Siglec5", "Ptgr1", "H2-Aa", "Bank1", "Nucb2", "Rrad", "Ncaph", "Reep4", "Slc2a4rg-ps", "Ccl3", "Ppcs", "Lrmp", "Zkscan6", "1110002N22Rik", "Hps1", "Tspan33", "Slco4a1", "Pdia5", "Madd", "Ptchd1", "Dtwd1", "Tlr6", "Btbd19", "Wdr5b", "Rbm43", "Pnpo", "Clec7a", "Tspan32", "Lpl", "Slamf8", "Espl1", "Gm4902", "Slc39a11", "Nradd", "E330033B04Rik", "Arhgap9", "Kctd11", "Nt5dc2", "Itgb3", "Trmt12", "Klhl25", "Dhx58", "D730005E14Rik", "Engase", "Hmga1", "A530088E08Rik", "Rfc3", "Tmem39b", "4921531C22Rik", "Atp1a3", "Ppan", "Klhl36", "Tmem106a", "Alox5", "Lrwd1", "Ticam2", "Cd79b", "Pik3r5", "Cst7", "Srpk3", "Casp1", "5430427O19Rik", "Trp53i11", "Eepd1", "Cdca4", "Neurl1a", "9130023H24Rik", "Rnase6", "Fpgs", "1810030J14Rik", "Mcm3", "Accs", "Bcat2", "H2-Ob", "Lgals3", "Ly9", "Zdhhc16", "Arl11", "Ticam1", "Ache", "Kctd21", "Pet112l", "B4galt7", "9330133O14Rik", "Pigh", "H2-Ab1", "Umps", "Parp14", "Slamf6", "Apeh", "Slc39a12", "Rinl", "Chst14", "Txnrd2", "Irak4", "Zfp120", "Tmem177", "Gpr160", "Gm12942", "Bend6", "Slc10a3", "1110038D17Rik", "Qtrt1", "Tgif1", "Frat1", "Bco2", "Galk2", "D11Wsu47e", "Gp9", "Tmem8c", "Ms4a6c", "Igfbp4", "Rab32", "Fam176a", "Ddx28", "Slc19a1", "B3galt4", "Klhdc8b", "Rnf135", "Jph3", "Rab39", "Rnf128", "A830007P12Rik", "Mier2", "Pck2", "Pvrl2", "Ptafr", "Smyd5", "Pus3", "D030028A08Rik", "Matk", "Hmox1", "Asl", "Pkib", "Zfyve19", "Tap1", "Fam105b", "Prps1l3", "Galnt12", "Rab20", "Pvrl4", "Mob3c", "S1pr4", "Mcat", "Spon1", "Ppox", "Rpusd4", "Ggt5", "Stk10", "Tmem41a", "Arhgap30", "Ccdc6", "Arrdc1", "Pola2", "Pim2", "Usp35", "Ccdc71", "Gch1", "B3galt6", "Chid1", "Dpagt1", "Zfp866", "Zfp623", "Trim11", "Ghdc", "BC046404", "Abtb1", "Alg8", "Serpinf1", "Cysltr1", "Neurl3", "H2-Oa", "Mrps2", "Fam46c", "Cirh1a", "Liph", "Igsf6", "Pfkfb4", "Mpi", "Klc4", "Dpp7", "Mavs", "B4galnt1", "Pecam1", "Telo2", "Tmem214", "Tnfsf13b", "Naalad2", "Trpv2", "Tapbpl", "Gbp9", "Tgfbi", "Ctla2b", "Il2rg", "Dcaf13", "BC035044", "Btbd6", "Nup62", "Bid", "AW209491", "Mfsd10", "Slc9a3r1", "Fam109a", "Col6a3", "Lcmt2", "Cd74", "Klhl6", "Ormdl1", "Calhm2", "Pgcp", "Arhgap22", "Sult1a1", "Stxbp2", "Trim27", "Gimap6", "Irf7", "Myd88", "Axl", "Lrrc14", "Nudt16", "Fbxl6", "Speg", "Cyp4f13", "Uap1l1", "Prkar1b", "Gbp3", "Pddc1", "Lsr", "Retsat", "Amz1", "Cstf1", "Traf3ip3", "Ebi3", "Tk2", "Fcrl1", "Klf2", "B4galt3", "Tubb2b", "Tdp1", "Icam2", "Btbd9", "Chst8", "Nes", "AI987944", "Gnpda1", "Gmpr", "Wdr73", "1810011H11Rik", "Chst7", "Acvrl1", "Zc3hc1", "Gsn", "Frrs1", "Isg20", "Gpr107", "Meis3", "Fam49a", "Rnf25", "Slc2a8", "Ece2", "Pigc", "Glb1", "Metrnl", "Toe1", "Sox18", "Rgs7bp", "Oas1a", "Miip", "E030010A14Rik", "Farsa", "F3", "Cnnm4", "Slc52a3", "Gmppb", "Nrm", "Parp10", "Klhl22", "Gsdmd", "Camk2b", "Nostrin", "Nfkb1", "Grrp1", "Tbc1d10a", "Arhgap25", "Slc37a2", "Gimap5", "H2-M3", "Gbp2", "Gimap1", "Sgms1", "8430408G22Rik", "Tmem185b", "Plaur", "Tmem204", "D16H22S680E", "Ccrl2", "Tor3a", "Cdk5rap3", "1810011O10Rik", "Tinagl1", "Fes", "Isg15", "Degs2", "Sqrdl", "2010002N04Rik", "Atp2b2", "Kcnip3", "Nek6", "Abcg2", "Qrsl1", "Ncf4", "Trmt2a", "Atf3", "Rab34", "Sdc4", "Tor2a", "Orai3", "Psat1", "Pdlim2", "St8sia4", "Serpinb9", "Oasl2", "AW112010", "Usf1", "Setdb1", "Csf2rb", "Ly6a", "Efcab4a", "Pigz", "Ifi47", "Hpcal1", "Usp18", "Anxa2", "Gpaa1", "Adck1", "Pdp2", "Cdh5", "Ceacam1", "Mmp14", "Pcp4", "Chst1", "Sla", "Sigirr", "Cxcl16", "Pear1", "Trim47", "Fxyd5", "Omg", "Zbtb5", "Asb2", "Cnn2", "Dnase1l1", "Kank3", "Robo4", "Fam110a", "Ly6c2", "Oscp1", "Cryl1", "Eltd1", "Edn1", "Chst12", "Rsad2", "Frmd8", "AU021092", "Isyna1", "Krt18", "Tlr2", "Tmem175", "Ppap2a", "Ifit1", "Ms4a6b", "Mlph", "5430417L22Rik", "Ado", "Ctla2a", "Tmem88", "H2-Q6", "Tes", "Mag", "Ube2l6", "Ncs1", "Srd5a3", "Sash3", "Fas", "Rhbdd3", "Krt15", "Cnp", "Cdc42ep3", "Foxf2", "Ier2", "Lpxn", "Alg3", "Emcn", "Ccnd1", "Paqr5", "Ier3", "Cdkn1a", "Pdlim4", "Pisd", "Tgm2", "Ppap2c", "Cd83", "Bin3", "Krt5", "Irf9", "Sfn", "Ablim1", "Wtip", "Ocln", "Slco1c1", "Ncln", "Pglyrp1", "Leng9", "Pde2a", "Ramp1", "Rtp4", "Alb", "Irgm1", "Sh2d3c", "Naaa", "Rhoh", "Slc31a1", "Mad2l1bp", "Acot9", "Renbp", "2310035K24Rik", "Spint2", "Tm4sf1", "Clec5a", "Clec14a", "Enc1", "Hyal2", "1700017B05Rik", "Flna", "Icam1", "Tnip2", "Ssbp2", "Mus81", "Smpdl3a", "Aga", "Traf2", "Slc29a1", "Podxl", "Vwf", "Parvg", "Il21r", "D14Ertd668e", "Utrn", "Prune2", "D0H4S114", "Fuca2", "AI467606", "Tmem206", "Rtn1", "S1pr1", "A130010J15Rik", "Pltp", "Ushbp1", "BC017643", "B230120H23Rik", "Hfe", "Slfn2", "Ifitm3"]

W = "/kaggle/working"
IN = "/kaggle/input"
allin = glob.glob(f"{IN}/**/*", recursive=True)
print("INPUT tree:", allin, flush=True)
h5path = glob.glob(f"{IN}/**/gse174367_snRNA.h5", recursive=True)[0]
cntpath = glob.glob(f"{IN}/**/gse138852_counts.csv.gz", recursive=True)[0]

# ---- meta 下载（小文件）----
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/"
meta_b = urllib.request.urlopen(
    FTP + "GSE174367_snRNA-seq_cell_meta.csv.gz", timeout=300).read()
meta = pd.read_csv(io.StringIO(
    gzip.decompress(meta_b).decode("utf-8", "ignore")))
print("META shape:", meta.shape, "| cols:", meta.columns.tolist(), flush=True)
print("META donors:", meta.groupby(["SampleID", "Diagnosis", "Age"]).size().to_string(), flush=True)

# ---- h5 读取（10x）----
with h5py.File(h5path, "r") as f:
    root = list(f.keys())[0]
    g = f[root]
    shape = g["shape"][:]
    n_gene, n_cell = int(shape[0]), int(shape[1])
    barcodes = [b.decode() for b in g["barcodes"][:]]
    if "gene_names" in g:
        gene_names = [x.decode() for x in g["gene_names"][:]]
    elif "features/name" in g:
        gene_names = [x.decode() for x in g["features/name"][:]]
    else:
        gene_names = [x.decode() for x in g["features/gene_names"][:]]
    data = g["data"][:]
    indices = g["indices"][:]
    indptr = g["indptr"][:]
print("H5 10x shape genes x cells:", n_gene, n_cell, flush=True)
X = sp.csc_matrix((data, indices, indptr), shape=(n_gene, n_cell))
del data, indices, indptr
# 列和（库大小）+ CPM log1p（稀疏列缩放）
lib = np.asarray(X.sum(axis=0)).ravel()
scale = 1e4 / np.maximum(lib, 1)
X = X.multiply(scale).tocsr()
X.data = np.log1p(X.data)
X = X.T.tocsr()  # cells x genes
print("X (cells x genes):", X.shape, X.dtype, flush=True)

gn = pd.Index(gene_names)
if not gn.is_unique:
    keep = np.asarray(~gn.duplicated(keep="first"))
    print("GENE dup:", int((~keep).sum()), "duplicates dropped (first kept)", flush=True)
    X = X[:, keep]
    gn = gn[keep]
gn_up = gn.str.upper()
def zmean_score(panel, name):
    idx = gn_up.get_indexer(pd.Index([g.upper() for g in panel]))
    idx = idx[idx >= 0]
    print(f"SIG {name}: overlap {len(idx)}/{len(panel)}", flush=True)
    if len(idx) < 10:
        return None, len(idx)
    sub = X[:, idx].toarray().astype(np.float32)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1), len(idx)

a_core, n1 = zmean_score(UP_CORE, "UP_core")
d_core, n2 = zmean_score(DN_CORE, "DN_core")
a_b, n3 = zmean_score(UP_B, "UP_brain")
d_b, n4 = zmean_score(DN_B, "DN_brain")
if any(v is None for v in (a_core, d_core, a_b, d_b)):
    print("PREREG VERDICT: NOT-TESTABLE (sig overlap <10)", flush=True)
    sys.exit(0)
A_sig_core = a_core - d_core
A_sig_brain = a_b - d_b

# ---- 条码对齐（meta.Barcode vs h5 barcodes；机械性）----
mb = meta["Barcode"].astype(str).str.strip()
hb = pd.Index([b.strip() for b in barcodes])
m_ok = mb.isin(hb)
print("META barcode match:", int(m_ok.sum()), "/", len(mb), flush=True)
meta2 = meta[m_ok].copy()
pos = hb.get_indexer(mb[m_ok])
res = pd.DataFrame({"Barcode": meta2["Barcode"].values,
                    "Diagnosis": meta2["Diagnosis"].values,
                    "CellType": meta2["Cell.Type"].values,
                    "Age": meta2["Age"].values, "Sex": meta2["Sex"].values,
                    "Batch": meta2["Batch"].values,
                    "SampleID": meta2["SampleID"].values,
                    "Tangle": meta2["Tangle.Stage"].values,
                    "Plaque": meta2["Plaque.Stage"].values,
                    "A_core": A_sig_core[pos], "A_brain": A_sig_brain[pos]})
res.to_csv(f"{W}/task40_cell_level.csv", index=False)
print("CELLS per diagnosis:", res["Diagnosis"].value_counts().to_dict(), flush=True)

# ---- 主检验：逐细胞类型 AD vs Control（三向判读）----
print("MAIN per-celltype AD vs Control (A_core):", flush=True)
rows = []
for ct, sub in res.groupby("CellType"):
    if len(sub) < 300:
        print(f"MAIN {ct}: skipped n={len(sub)} <300", flush=True)
        continue
    ad = sub[sub["Diagnosis"] == "AD"]["A_core"].to_numpy()
    ct_ = sub[sub["Diagnosis"] == "Control"]["A_core"].to_numpy()
    _, p = mannwhitneyu(ad, ct_, alternative="two-sided")
    d = float(np.median(ad) - np.median(ct_))
    rows.append({"celltype": ct, "n_ad": len(ad), "n_ct": len(ct_),
                 "d_med": round(d, 4), "p": float(p)})
    print(f"MAIN {ct}: dA={d:+.4f} p={p:.3g} (n={len(ad)}v{len(ct_)})", flush=True)
tab = pd.DataFrame(rows)
tab.to_csv(f"{W}/task40_main_celltype.csv", index=False)
pos_n = int(((tab["d_med"] > 0) & (tab["p"] < 0.05)).sum())
neg_n = int(((tab["d_med"] < 0) & (tab["p"] < 0.05)).sum())
if pos_n >= 4:
    verdict = "AD-ADDS(AxisUp)"
elif neg_n >= 4:
    verdict = "MISALIGN(AxisDown-in-AD)"
else:
    verdict = "DECOUPLED(no-systematic-shift)"
print(f"PREREG VERDICT: {verdict} | pos_sig={pos_n}/7 neg_sig={neg_n}/7", flush=True)

# ---- 供体层 ----
don = res.groupby(["SampleID", "Diagnosis", "Age", "Batch"]).agg(
    A_core=("A_core", "median"), n=("A_core", "size"),
    Tangle=("Tangle", "first"), Plaque=("Plaque", "first"),
    Sex=("Sex", "first")).reset_index().dropna(subset=["A_core"])
don.to_csv(f"{W}/task40_donor_level.csv", index=False)
print("DONOR table:", don.to_string(), flush=True)
ad_d = don[don["Diagnosis"] == "AD"]["A_core"].to_numpy()
ct_d = don[don["Diagnosis"] == "Control"]["A_core"].to_numpy()
if len(ad_d) >= 3 and len(ct_d) >= 3:
    _, pd_ = ttest_ind(ad_d, ct_d, equal_var=False)
    print(f"DONOR AD vs Control: dA={np.median(ad_d)-np.median(ct_d):+.4f} "
          f"p(welch)={pd_:.3g} (n={len(ad_d)}v{len(ct_d)})", flush=True)

# ---- 病理分期 / 年龄（供体层 spearman）----
for col, lab in [("Tangle", "Tangle.Stage"), ("Plaque", "Plaque.Stage")]:
    sub = don[(don["Diagnosis"] == "AD") & don[col].notna()].copy()
    if len(sub) >= 5:
        sub[col] = pd.to_numeric(
            sub[col].astype(str).str.extract(r"(\d+)")[0], errors="coerce")
        sub = sub[sub[col].notna()]
        r = spearmanr(sub[col].astype(float), sub["A_core"].astype(float))
        print(f"PATH AD donors A_sig vs {lab}: rho={r.statistic:.3f} "
              f"p={r.pvalue:.3g} n={len(sub)}", flush=True)
sub = don[don["Diagnosis"] == "Control"]
if len(sub) >= 5:
    r = spearmanr(sub["Age"].astype(float), sub["A_core"].astype(float))
    print(f"AGE Control donors A_sig vs Age: rho={r.statistic:.3f} "
          f"p={r.pvalue:.3g} n={len(sub)}", flush=True)

# ---- 批次/构成披露 ----
print("BATCH x Diagnosis (donors):", don.groupby(["Batch", "Diagnosis"]).size().to_dict(), flush=True)
comp = res.groupby(["CellType", "Diagnosis"]).size().unstack(fill_value=0)
comp["frac_AD"] = comp.get("AD", 0) / (comp.get("AD", 0) + comp.get("Control", 0))
print("COMPOSITION frac_AD per celltype:", comp["frac_AD"].round(3).to_dict(), flush=True)

# ---- 次锚点 GSE138852 ----
print("==== GSE138852 EC 次锚点 ====", flush=True)
cnt = pd.read_csv(cntpath, index_col=0)
cov_b = urllib.request.urlopen(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl/"
    "GSE138852_covariates.csv.gz", timeout=300).read()
cov = pd.read_csv(io.StringIO(gzip.decompress(cov_b).decode("utf-8", "ignore")))
cov.columns = [str(c).replace("oupSample.", "") for c in cov.columns]
print("COV cols:", cov.columns.tolist(), "| shape:", cov.shape, flush=True)
print("COV batchCond:", cov["batchCond"].value_counts().to_dict(), flush=True)
print("COV cellType:", cov["cellType"].value_counts().to_dict(), flush=True)
# counts 基因 x 细胞 → cells x genes
cnt.columns = [c.strip() for c in cnt.columns]
lib2 = cnt.sum(0)
L = np.log1p(cnt.div(lib2, axis=1) * 1e4).T  # cells x genes
gn2 = pd.Index(L.columns); gn2u = gn2.str.upper()
idcol = cov.columns[0]
cov[idcol] = cov[idcol].astype(str).str.strip()
L.index = L.index.astype(str).str.strip()
print("COV id sample:", cov[idcol].head(3).tolist(), "| counts idx sample:", L.index[:3].tolist(), flush=True)
common = cov[cov[idcol].isin(L.index)].copy()
print("COV-counts barcode match:", len(common), "/", len(cov), flush=True)
Ls = L.loc[common[idcol].values]
def z2(panel, name):
    idx = gn2u.get_indexer(pd.Index([g.upper() for g in panel]))
    idx = idx[idx >= 0]
    print(f"SIG138 {name}: overlap {len(idx)}/{len(panel)}", flush=True)
    if len(idx) < 10:
        return None
    sub = Ls[gn2[idx]].to_numpy().astype(np.float32)
    mu, sd = sub.mean(0), sub.std(0) + 1e-12
    return ((sub - mu) / sd).mean(1)
a1, a2 = z2(UP_CORE, "UP_core"), z2(DN_CORE, "DN_core")
common["A_core"] = a1 - a2
print("MAIN138 per-celltype AD vs ct (A_core):", flush=True)
for ct, sub in common.groupby("cellType"):
    ad = sub[sub["batchCond"] == "AD"]["A_core"].to_numpy()
    ctl = sub[sub["batchCond"] == "ct"]["A_core"].to_numpy()
    if len(ad) < 30 or len(ctl) < 30:
        print(f"MAIN138 {ct}: low n={len(ad)}v{len(ctl)} (reported)", flush=True)
        continue
    _, p = mannwhitneyu(ad, ctl, alternative="two-sided")
    print(f"MAIN138 {ct}: dA={np.median(ad)-np.median(ctl):+.4f} p={p:.3g} "
          f"(n={len(ad)}v{len(ctl)})", flush=True)
common.to_csv(f"{W}/task40_138852_cell_level.csv", index=False)
print("DONE", flush=True)
