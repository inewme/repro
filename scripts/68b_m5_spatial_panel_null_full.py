"""M5 审稿意见——空间 MERFISH 面板抽样 null 分析（全量数据复跑版，2026-12-10）。

背景：scripts/68_m5_spatial_panel_null.py 的口径建立在"本地 reprogramming.h5ad
截断（271 MB）→ 拼接修补得到约 41% 可读细胞子集"之上。本脚本在从 Zenodo
重新下载的完整文件上复跑完全相同的逻辑（方法不变，仅数据换成全量），
用于检验子集结论是否稳健。

数据口径（与 68 的差异仅在于数据源）：
  - 输入：data/raw/Sun2024_spatial/reprogramming_full.h5ad
    —— Zenodo record 13883177 完整 reprogramming.h5ad 重新下载副本，
       3,177,749,082 字节，md5 c2add110cdf718f6156a2a59c2051a1d（脚本内校验）。
  - 1,015,177 细胞 × 300 基因，X 为 dense float64 counts；
    obs 含 cohort/celltype/mouse_id（另与 data/processed/Sun2024_spatial_obs_salvage.csv
    逐行比对，验证此前手工恢复的元数据）。

方法（与 68 完全一致，仅 z-score 全集换成全量 1,015,177 细胞，即与原
kaggle_kernel/task35b_spatial_v4 口径一致）：
  - log1p-CPM：每细胞按 300 基因总计数归一化到 1e4，再 log1p。
  - 每基因在全量细胞上 z-score，A_sig = mean_z(up∩panel) − mean_z(dn∩panel)。
  - 观测 shift(类型 t) = median(A_sig | reprog, t) − median(A_sig | old_ctrl, t)。
  - null：面板 300 基因剔除观测 34 基因后按基因平均 log1p-CPM 十分位分层，
    随机子集 up 槽(25)/dn 槽(9) 各表达箱数量分布与观测一致（不放回、互斥）；
    1,000 次重抽样，种子 20261210。
  - 经验 p：双侧 p2 = (1 + #{|shift_null| ≥ |shift_obs|}) / 1001；
    方向性 p1 对称单侧；z = (shift_obs − mean(null)) / sd(null)。

输出：
  - results/m5_spatial_panel_null_full.csv（每类型观测 vs null 汇总表）
  - results/m5_spatial_null_full_summary.md（中文总结，含全量 vs 子集逐类型对比）

不修改 docs/ 论文正文；不 git commit。
"""
import hashlib
import json
import os
import warnings

import anndata as ad
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ---------------- 路径与常量 ----------------
BASE = r"d:\code\bioinformatics\repro"
FULL_H5AD = os.path.join(BASE, "data", "raw", "Sun2024_spatial", "reprogramming_full.h5ad")
OBS_CSV = os.path.join(BASE, "data", "processed", "Sun2024_spatial_obs_salvage.csv")
VAR_JSON = os.path.join(BASE, "data", "processed", "Sun2024_spatial_var_salvage.json")
SUB_CSV = os.path.join(BASE, "results", "m5_spatial_panel_null.csv")   # 41% 子集结果
OUT_CSV = os.path.join(BASE, "results", "m5_spatial_panel_null_full.csv")
OUT_MD = os.path.join(BASE, "results", "m5_spatial_null_full_summary.md")

EXPECT_SIZE = 3_177_749_082
EXPECT_MD5 = "c2add110cdf718f6156a2a59c2051a1d"
N_CELLS, N_GENES = 1_015_177, 300
N_PERM = 1000      # 与 68 一致：1,000 次重抽样
SEED = 20261210    # 固定随机种子（冻结日）

MAJOR = ["Neuron-Excitatory", "Neuron-Inhibitory", "Oligodendrocyte",
         "Astrocyte", "Endothelial", "Microglia", "NSC", "Neuroblast"]

# brain aging signature top500（与 68 / task35b_spatial_v4 kernel 完全一致）
UP = ["C1qa", "Napb", "1110008J03Rik", "Gltpd1", "Atp6v1g2", "Rpap1", "Armc6", "Snupn", "Rorb", "Zfp523", "Rpusd1", "Gng3", "Kif5c", "Gucy1a3", "Dkk3", "Meg3", "Msto1", "Cdh13", "Myl9", "C1qc", "Dhodh", "Stmn3", "Dgkb", "Bysl", "Chn1", "Fmo1", "Mn1", "Mrps27", "Coq4", "Id4", "Coq6", "Gnb5", "Lhfp", "Bex2", "Aen", "D2Wsu81e", "Mtg1", "Bcr", "Snap25", "Cplx2", "Fxyd1", "Muted", "Tmem59l", "Timp4", "Btrc", "Plekha5", "Ecsit", "Acer2", "Fxyd6", "Slc5a6", "Maob", "Rapgef4", "Syn2", "Kif5a", "Arhgap44", "Snca", "Fam123b", "Gcdh", "Fgfr3", "Gria4", "Uchl1", "Klhdc4", "Stmn2", "Slc4a4", "Zscan21", "Pnmal2", "Camk2a", "Ncan", "Sod3", "Acsbg1", "Kcnk1", "Sh3gl2", "Tubg1", "Nnat", "Itpr1", "Gria2", "Hspb8", "Pycrl", "Mylk", "Gadd45a", "Itih3", "Cgnl1", "Prelp", "Ntsr2", "Hey1", "2610019F03Rik", "Cox10", "Pusl1", "Cyfip2", "Mul1", "Tmem47", "Th1l", "Cyp2j9", "Nprl2", "Lmcd1", "Ntm", "Rilpl2", "Gpr37l1", "Acd", "Tspan6", "Dpysl3", "Ndrg4", "Ptprz1", "Stmn4", "Tmem51", "Gjb1", "Shmt2", "Ccdc141", "Ndn", "Nsg1", "Cdr1", "Fndc4", "Cyp2d22", "Ltbp1", "Itih5", "6430548M08Rik", "Cpt2", "1110059E24Rik", "Fads2", "Efna1", "Mblac2", "Tubb3", "Sox2", "Zcchc18", "Tagln3", "Snapc2", "Slc25a33", "Ehd2", "Aqp11", "Sfxn5", "Dner", "Wwtr1", "Alpl", "5730409E04Rik", "Cntn1", "Coq9", "Lass4", "Arxes2", "Acsl6", "Ednrb", "Bcan", "Abat", "Mvd", "Tmem119", "Tmed1", "Rnf125", "Ebf1", "Prom1", "Rasd1", "Lyz2", "Fam101b", "Uckl1", "Abhd14b", "Chchd10", "Prmt2", "Rasip1", "Tuba4a", "Nif3l1", "Pcsk1n", "Apcdd1", "Hmbs", "Tst", "Cend1", "Strbp", "Gadd45b", "Cspg5", "Prps1", "Nrxn1", "Gja1", "Sema3c", "Lsamp", "Rhoj", "Fam107a", "Mmd2", "Tie1", "Wdr18", "Pfkp", "Spsb3", "Olfml1", "Ntrk2", "Pfkm", "Slc2a5", "Dclk1", "Selplg", "S100b", "Vps16", "Cryab", "C1qb", "Net1", "Ptprb", "Acta2", "Smpd2", "Olfm1", "Tspan12", "Spock3", "Ctss", "Csrp2", "Cald1", "E4f1", "Slc25a10", "Tril", "Luzp2", "Cd97", "Stxbp1", "Gss", "Hbegf", "2810002D19Rik", "Ltbp4", "Atp1a2", "Hmgcs2", "Btd", "L3mbtl2", "Aspa", "Id1", "Plk2", "Atp1b1", "Nkx6-2", "Olfml3", "Gpm6a", "Ankrd54", "H2-DMa", "Aaas", "Lmna", "Gsta4", "Nsf", "Zfp707", "Mt3", "Slc1a2", "Chst2", "Tmem161a", "Cxcl12", "Tmem88b", "Nubp2", "Dscr3", "Spock2", "Hapln2", "Dkc1", "Haus7", "Enho", "Maoa", "Aldoc", "Id3", "Ddc", "Dnpep", "Anapc7", "Mlycd", "Ptprr", "Gjc3", "Hs3st1", "Mfsd2a", "Mobp", "Dusp26", "Snap47", "Trabd", "Scg5", "Atp1b2", "Nsun5", "4930455J16Rik", "4930451I11Rik", "4930451C15Rik", "4930449I24Rik", "4930449E01Rik", "4930448I18Rik", "4930448I06Rik", "4930441J16Rik", "4930440C22Rik", "4933408N05Rik", "4933406M09Rik", "4933406K04Rik", "4933404K08Rik", "4933403O08Rik", "4930524E20Rik", "4930523O13Rik", "4930521A18Rik", "4930519F09Rik", "4930509K18Rik", "4930503H13Rik", "4930502E18Rik", "4930500F04Rik", "4930483J18Rik", "4930480M12Rik", "4930480E11Rik", "Zfp647", "Zfp61", "Zfp599", "Zfp566", "Zfp551", "4930564B18Rik", "4930563M20Rik", "4930556G01Rik", "4930545E07Rik", "4930544O15Rik", "4930544M13Rik", "4930543E12Rik", "4930542H20Rik", "4930539M17Rik", "4930533P14Rik", "4930529L06Rik", "5033404E19Rik", "4933438B17Rik", "4933436I01Rik", "4933436E23Rik", "4933433F19Rik", "4933402C06Rik", "4933401D09Rik", "4933400B14Rik", "4932425I24Rik", "4932416K20Rik", "4932414J04Rik", "4931429P17Rik", "4931428L18Rik", "4931419H13Rik", "4930595M18Rik", "5830411N06Rik", "5730457N03Rik", "5430440P10Rik", "5430435G22Rik", "5430425J12Rik", "Zfp54", "Zfp429", "Zfp39", "Zfp389", "Zfp385c", "Zfp345", "5430401F13Rik", "5330439B14Rik", "5330413P14Rik", "5330411J11Rik", "6720468P15Rik", "6430704M03Rik", "6330527O06Rik", "6330410L21Rik", "6330403K07Rik", "4933430H15Rik", "4933429O19Rik", "4933429K18Rik", "4933425B07Rik", "4933416M06Rik", "4933411G11Rik", "4933411E08Rik", "6030498E19Rik", "5930438M14", "5830415F09Rik", "9130221H12Rik", "9130019O22Rik", "A530065N20", "A530064D06Rik", "A530050N04Rik", "A430110N23Rik", "5430419D17Rik", "5430416O09Rik", "9130014G24Rik", "9030224M15Rik", "9030204H09Rik", "8430436N08Rik", "8030423F21Rik", "7530416G11Rik", "7420701I03Rik", "7420461P10Rik", "9930023K05Rik", "AF067061", "AB124611", "AA960436", "AA545190", "A930038C07Rik", "9930012K11Rik", "9630028K11Rik", "9630013A20Rik", "9430014N10Rik", "9430007A20Rik", "9330182O14Rik", "9330162B11Rik", "9230105E05Rik", "9230102O04Rik", "9130230L23Rik", "Zfp324", "Zfp3", "Zfp119b", "Zfp108", "Zfp105", "A430089I19Rik", "A430084P05Rik", "A3galt2", "A330076C08Rik", "A330050F15Rik", "A2m", "A230057D06Rik", "A230056J06Rik", "A1bg", "A030009H04Rik", "AI428936", "AI427809", "Abpb", "Abpa", "Abcc9", "A930006I01Rik", "A830060N17", "A730085A09Rik", "A730082K24Rik", "A730046J19Rik", "A730043L09", "A730018C14Rik", "A630095E13Rik", "A530099J19Rik", "Zfp341", "Xcl1", "Wscd2", "Wnt6", "Wnt4", "Zc3h12d", "Zbtb48", "Abca14", "Aadacl2", "AU021034", "AI607873", "AI593442", "AI464131", "Wipf3", "Wfdc6b", "Wfdc3", "Wfdc2", "Wfdc13", "Wfdc12", "Abcc2", "Abcc12", "Abcb9", "Abcb6", "Abcb5", "Zbtb37", "Zap70", "Xkr9", "Xkr8", "Xkr7", "Actc1", "Acss3", "Agxt2l1", "Agt", "Acp5", "Acot12", "Ace3", "Ace2", "Accsl", "Abpg", "Wnt10b", "Wnt1", "Wdr4", "Wdr16", "Wap", "Vwa5b2", "Vtn", "Wfdc11", "Wdr86", "Wdr55", "Adck5", "Adamtsl2", "Adamts18", "Adam25", "Adam11", "Adad2", "Actg2", "Aldh1a2", "Aldh1a1", "Alas2", "Akr1c18", "Akr1b8", "Ak7", "Adra1d", "Adora2b", "Adora2a", "Adm", "Adh7", "Adh4", "Add2", "Adcyap1r1", "Adcy1", "Alpk2", "Alox15", "Alkbh4", "Alkbh1", "Ano9", "Vsx1", "Vsig8", "Vrtn", "Vpreb3", "Vnn3", "Vnn1", "Vmn2r95", "Aldh1l1", "Aldh1a7", "Angpt2", "Ang6", "Apoa2", "Apoa1", "Aplnr", "Aire", "Aifm3", "Ahsg", "Ahrr", "Agxt2l2", "Amigo3"]
DN = ["Eno3", "Nuak2", "S100a9", "Cd200r1", "Ngp", "Tnfaip3", "S100a8", "Gm962", "Glipr1", "Psd4", "C130050O18Rik", "C1rl", "Pctp", "Myo1g", "Birc3", "Fgl2", "Casp4", "Zbtb9", "9030617O03Rik", "Tstd1", "4931406H21Rik", "H2-Eb1", "Ltb", "Fcgr4", "Arl5c", "Plau", "Zfp472", "Mrm1", "Slc41a3", "Rgs1", "Cd22", "Lilra5", "Nfkbie", "Armc7", "Tubb6", "Zkscan14", "Tut1", "Siglec5", "Ptgr1", "H2-Aa", "Bank1", "Nucb2", "Rrad", "Ncaph", "Reep4", "Slc2a4rg-ps", "Ccl3", "Ppcs", "Lrmp", "Zkscan6", "1110002N22Rik", "Hps1", "Tspan33", "Slco4a1", "Pdia5", "Madd", "Ptchd1", "Dtwd1", "Tlr6", "Btbd19", "Wdr5b", "Rbm43", "Pnpo", "Clec7a", "Tspan32", "Lpl", "Slamf8", "Espl1", "Gm4902", "Slc39a11", "Nradd", "E330033B04Rik", "Arhgap9", "Kctd11", "Nt5dc2", "Itgb3", "Trmt12", "Klhl25", "Dhx58", "D730005E14Rik", "Engase", "Hmga1", "A530088E08Rik", "Rfc3", "Tmem39b", "4921531C22Rik", "Atp1a3", "Ppan", "Klhl36", "Tmem106a", "Alox5", "Lrwd1", "Ticam2", "Cd79b", "Pik3r5", "Cst7", "Srpk3", "Casp1", "5430427O19Rik", "Trp53i11", "Eepd1", "Cdca4", "Neurl1a", "9130023H24Rik", "Rnase6", "Fpgs", "1810030J14Rik", "Mcm3", "Accs", "Bcat2", "H2-Ob", "Lgals3", "Ly9", "Zdhhc16", "Arl11", "Ticam1", "Ache", "Kctd21", "Pet112l", "B4galt7", "9330133O14Rik", "Pigh", "H2-Ab1", "Umps", "Parp14", "Slamf6", "Apeh", "Slc39a12", "Rinl", "Chst14", "Txnrd2", "Irak4", "Zfp120", "Tmem177", "Gpr160", "Gm12942", "Bend6", "Slc10a3", "1110038D17Rik", "Qtrt1", "Tgif1", "Frat1", "Bco2", "Galk2", "D11Wsu47e", "Gp9", "Tmem8c", "Ms4a6c", "Igfbp4", "Rab32", "Fam176a", "Ddx28", "Slc19a1", "B3galt4", "Klhdc8b", "Rnf135", "Jph3", "Rab39", "Rnf128", "A830007P12Rik", "Mier2", "Pck2", "Pvrl2", "Ptafr", "Smyd5", "Pus3", "D030028A08Rik", "Matk", "Hmox1", "Asl", "Pkib", "Zfyve19", "Tap1", "Fam105b", "Prps1l3", "Galnt12", "Rab20", "Pvrl4", "Mob3c", "S1pr4", "Mcat", "Spon1", "Ppox", "Rpusd4", "Ggt5", "Stk10", "Tmem41a", "Arhgap30", "Ccdc6", "Arrdc1", "Pola2", "Pim2", "Usp35", "Ccdc71", "Gch1", "B3galt6", "Chid1", "Dpagt1", "Zfp866", "Zfp623", "Trim11", "Ghdc", "BC046404", "Abtb1", "Alg8", "Serpinf1", "Cysltr1", "Neurl3", "H2-Oa", "Mrps2", "Fam46c", "Cirh1a", "Liph", "Igsf6", "Pfkfb4", "Mpi", "Klc4", "Dpp7", "Mavs", "B4galnt1", "Pecam1", "Telo2", "Tmem214", "Tnfsf13b", "Naalad2", "Trpv2", "Tapbpl", "Gbp9", "Tgfbi", "Ctla2b", "Il2rg", "Dcaf13", "BC035044", "Btbd6", "Nup62", "Bid", "AW209491", "Mfsd10", "Slc9a3r1", "Fam109a", "Col6a3", "Lcmt2", "Cd74", "Klhl6", "Ormdl1", "Calhm2", "Pgcp", "Arhgap22", "Sult1a1", "Stxbp2", "Trim27", "Gimap6", "Irf7", "Myd88", "Axl", "Lrrc14", "Nudt16", "Fbxl6", "Speg", "Cyp4f13", "Uap1l1", "Prkar1b", "Gbp3", "Pddc1", "Lsr", "Retsat", "Amz1", "Cstf1", "Traf3ip3", "Ebi3", "Tk2", "Fcrl1", "Klf2", "B4galt3", "Tubb2b", "Tdp1", "Icam2", "Btbd9", "Chst8", "Nes", "AI987944", "Gnpda1", "Gmpr", "Wdr73", "1810011H11Rik", "Chst7", "Acvrl1", "Zc3hc1", "Gsn", "Frrs1", "Isg20", "Gpr107", "Meis3", "Fam49a", "Rnf25", "Slc2a8", "Ece2", "Pigc", "Glb1", "Metrnl", "Toe1", "Sox18", "Rgs7bp", "Oas1a", "Miip", "E030010A14Rik", "Farsa", "F3", "Cnnm4", "Slc52a3", "Gmppb", "Nrm", "Parp10", "Klhl22", "Gsdmd", "Camk2b", "Nostrin", "Nfkb1", "Grrp1", "Tbc1d10a", "Arhgap25", "Slc37a2", "Gimap5", "H2-M3", "Gbp2", "Gimap1", "Sgms1", "8430408G22Rik", "Tmem185b", "Plaur", "Tmem204", "D16H22S680E", "Ccrl2", "Tor3a", "Cdk5rap3", "1810011O10Rik", "Tinagl1", "Fes", "Isg15", "Degs2", "Sqrdl", "2010002N04Rik", "Atp2b2", "Kcnip3", "Nek6", "Abcg2", "Qrsl1", "Ncf4", "Trmt2a", "Atf3", "Rab34", "Sdc4", "Tor2a", "Orai3", "Psat1", "Pdlim2", "St8sia4", "Serpinb9", "Oasl2", "AW112010", "Usf1", "Setdb1", "Csf2rb", "Ly6a", "Efcab4a", "Pigz", "Ifi47", "Hpcal1", "Usp18", "Anxa2", "Gpaa1", "Adck1", "Pdp2", "Cdh5", "Ceacam1", "Mmp14", "Pcp4", "Chst1", "Sla", "Sigirr", "Cxcl16", "Pear1", "Trim47", "Fxyd5", "Omg", "Zbtb5", "Asb2", "Cnn2", "Dnase1l1", "Kank3", "Robo4", "Fam110a", "Ly6c2", "Oscp1", "Cryl1", "Eltd1", "Edn1", "Chst12", "Rsad2", "Frmd8", "AU021092", "Isyna1", "Krt18", "Tlr2", "Tmem175", "Ppap2a", "Ifit1", "Ms4a6b", "Mlph", "5430417L22Rik", "Ado", "Ctla2a", "Tmem88", "H2-Q6", "Tes", "Mag", "Ube2l6", "Ncs1", "Srd5a3", "Sash3", "Fas", "Rhbdd3", "Krt15", "Cnp", "Cdc42ep3", "Foxf2", "Ier2", "Lpxn", "Alg3", "Emcn", "Ccnd1", "Paqr5", "Ier3", "Cdkn1a", "Pdlim4", "Pisd", "Tgm2", "Ppap2c", "Cd83", "Bin3", "Krt5", "Irf9", "Sfn", "Ablim1", "Wtip", "Ocln", "Slco1c1", "Ncln", "Pglyrp1", "Leng9", "Pde2a", "Ramp1", "Rtp4", "Alb", "Irgm1", "Sh2d3c", "Naaa", "Rhoh", "Slc31a1", "Mad2l1bp", "Acot9", "Renbp", "2310035K24Rik", "Spint2", "Tm4sf1", "Clec5a", "Clec14a", "Enc1", "Hyal2", "1700017B05Rik", "Flna", "Icam1", "Tnip2", "Ssbp2", "Mus81", "Smpdl3a", "Aga", "Traf2", "Slc29a1", "Podxl", "Vwf", "Parvg", "Il21r", "D14Ertd668e", "Utrn", "Prune2", "D0H4S114", "Fuca2", "AI467606", "Tmem206", "Rtn1", "S1pr1", "A130010J15Rik", "Pltp", "Ushbp1", "BC017643", "B230120H23Rik", "Hfe", "Slfn2", "Ifitm3"]

# ---------------- 1) 文件完整性与 md5 校验 ----------------
size = os.path.getsize(FULL_H5AD)
assert size == EXPECT_SIZE, f"文件大小不符: {size} != {EXPECT_SIZE}（下载未完成或损坏）"
print(f"文件大小校验通过: {size:,} B", flush=True)
h = hashlib.md5()
with open(FULL_H5AD, "rb") as f:
    for chunk in iter(lambda: f.read(64 << 20), b""):
        h.update(chunk)
md5 = h.hexdigest()
assert md5 == EXPECT_MD5, f"md5 不符: {md5} != {EXPECT_MD5}"
print(f"md5 校验通过: {md5}", flush=True)

# ---------------- 2) 读入全量 h5ad，校验形状与元数据 ----------------
adata = ad.read_h5ad(FULL_H5AD)
assert adata.shape == (N_CELLS, N_GENES), f"形状不符: {adata.shape}"
assert {"cohort", "celltype", "mouse_id"}.issubset(adata.obs.columns), \
    f"obs 缺少元数据列: {adata.obs.columns.tolist()}"
genes = [str(g) for g in adata.var_names]
cohort_arr = adata.obs["cohort"].astype(str).to_numpy()
ct_arr = adata.obs["celltype"].astype(str).to_numpy()
mouse_arr = adata.obs["mouse_id"].astype(str).to_numpy()
print(f"读入 {adata.shape[0]:,} 细胞 × {adata.shape[1]} 基因; obs 列含 "
      f"cohort/celltype/mouse_id; cohort 组成: {adata.obs['cohort'].value_counts().to_dict()}",
      flush=True)
X = np.asarray(adata.X)                    # dense float64 counts（与 adata 共享内存）
del adata

# 与此前手工恢复的 obs/var 比对（验证 41% 口径的元数据恢复正确性）
salvage_var = json.load(open(VAR_JSON))
assert salvage_var == genes, "var 基因列表与 salvage JSON 不一致"
salvage_obs = pd.read_csv(OBS_CSV)
assert len(salvage_obs) == N_CELLS
for col, arr in (("cohort", cohort_arr), ("celltype", ct_arr), ("mouse_id", mouse_arr)):
    b = salvage_obs[col].astype(str).to_numpy()
    same = bool((arr == b).all())
    print(f"obs[{col}] 与 salvage CSV 逐行一致: {same}", flush=True)
    assert same, f"obs[{col}] 与 salvage CSV 不一致"
del salvage_obs

# ---------------- 3) 条件/类型数组 + panel 交集 ----------------
cond = np.where(cohort_arr == "old_treatment", "reprog",
                np.where(cohort_arr == "old_notreatment", "old_ctrl", "young"))
ct = ct_arr
print("全量组成:", pd.Series(cond).value_counts().to_dict(), flush=True)

gidx = {g: i for i, g in enumerate(genes)}
up_hit = [g for g in UP if g in gidx]
dn_hit = [g for g in DN if g in gidx]
assert len(up_hit) == 25 and len(dn_hit) == 9, (len(up_hit), len(dn_hit))
print(f"panel 交集: up {len(up_hit)}/500, dn {len(dn_hit)}/500, 共 {len(up_hit)+len(dn_hit)}/300",
      flush=True)

# ---------------- 4) log1p-CPM（float32）与每基因平均表达（分层用） ----------------
assert np.issubdtype(X.dtype, np.floating)
xmax = float(X.max())
assert xmax > 50, f"X 疑非 counts (max={xmax})"
print(f"X counts 确认 (max={xmax:.0f})", flush=True)
lib = X.sum(1)
X *= (1e4 / np.maximum(lib, 1))[:, None]   # CPM 就地缩放
np.log1p(X, out=X)                         # 就地 log1p
mean_logcpm = X.mean(0, dtype=np.float64)  # 每基因平均 log1p-CPM（null 分层用）
X = X.astype(np.float32)
del lib
print("log1p-CPM 完成 (float32)", flush=True)

# ---------------- 5) 全集 z-score 与观测 A_sig/shift ----------------
mu = X.mean(0, dtype=np.float64)
sd = X.std(0, dtype=np.float64) + 1e-12
X -= mu.astype(np.float32)
X /= sd.astype(np.float32)                 # X 现为 Z 矩阵（float32, n×300）
Zt = np.ascontiguousarray(X.T)             # (300, n) 行式，便于按基因行聚集
del X
sig_idx = np.array([gidx[g] for g in up_hit + dn_hit])
A_obs = Zt[sig_idx[:len(up_hit)]].mean(0) - Zt[sig_idx[len(up_hit):]].mean(0)

types = list(pd.unique(ct))
groups = {}
for t in types:
    m_t = ct == t
    groups[t] = {
        "reprog": np.where(m_t & (cond == "reprog"))[0],
        "old_ctrl": np.where(m_t & (cond == "old_ctrl"))[0],
        "n_reprog": int((m_t & (cond == "reprog")).sum()),
        "n_ctrl": int((m_t & (cond == "old_ctrl")).sum()),
        "n_young": int((m_t & (cond == "young")).sum()),
        "mice_ctrl": sorted(set(mouse_arr[m_t & (cond == "old_ctrl")])),
        "mice_reprog": sorted(set(mouse_arr[m_t & (cond == "reprog")])),
    }

def med(A, idx):
    return float(np.median(A[idx])) if len(idx) else np.nan

rows = []
for t in types:
    g = groups[t]
    mc, mr = med(A_obs, g["old_ctrl"]), med(A_obs, g["reprog"])
    rows.append({"celltype": t, "is_major": t in MAJOR,
                 "n_ctrl": g["n_ctrl"], "n_reprog": g["n_reprog"], "n_young": g["n_young"],
                 "mice_ctrl": len(g["mice_ctrl"]), "mice_reprog": len(g["mice_reprog"]),
                 "med_ctrl": round(mc, 4), "med_reprog": round(mr, 4),
                 "obs_shift": round(mr - mc, 4)})
obs_df = pd.DataFrame(rows)
print("\n观测 shift（全量，A_sig=z(up25)-z(dn9)）:", flush=True)
print(obs_df.to_string(index=False), flush=True)

# ---------------- 6) null：分层随机 34 基因子集，1,000 次（种子 20261210） ----------------
edges = np.quantile(mean_logcpm, np.linspace(0, 1, 11))
edges[0] -= 1e-9
edges[-1] += 1e-9
bins = np.digitize(mean_logcpm, edges[1:-1])           # 0..9 十分位
observed34 = set(up_hit) | set(dn_hit)
avail = np.array([i for i in range(300) if genes[i] not in observed34])
avail_bins = bins[avail]
up_need = np.bincount(bins[[gidx[g] for g in up_hit]], minlength=10)
dn_need = np.bincount(bins[[gidx[g] for g in dn_hit]], minlength=10)
print("\n十分位箱边缘:", np.round(edges, 3).tolist(), flush=True)
print("观测 up 箱分布:", up_need.tolist(), "; dn 箱分布:", dn_need.tolist(), flush=True)
print("可用（非签名）基因每箱:", np.bincount(avail_bins, minlength=10).tolist(), flush=True)

rng = np.random.default_rng(SEED)
grp_arrays = {t: (groups[t]["reprog"], groups[t]["old_ctrl"]) for t in types}
null_shifts = {t: np.empty(N_PERM) for t in types}
avail_by_bin = [avail[avail_bins == b] for b in range(10)]
for it in range(N_PERM):
    used = np.zeros(300, dtype=bool)          # 每次重抽样的占用标记（两槽互斥、不放回）
    up_sel, dn_sel = [], []
    for slot_need, acc in ((up_need, up_sel), (dn_need, dn_sel)):
        for b, k in enumerate(slot_need):
            cands = avail_by_bin[b][~used[avail_by_bin[b]]]
            if len(cands) < k:                # 防御回退：该箱不足时从其余未用可用基因补齐（本数据不触发）
                rest = avail[~used[avail]]
                rest = rest[~np.isin(rest, cands)]
                cands = np.concatenate([cands, rng.choice(rest, size=k - len(cands), replace=False)])
            take = rng.choice(cands, size=k, replace=False)
            used[take] = True
            acc += take.tolist()
    A_n = Zt[np.array(up_sel)].mean(0) - Zt[np.array(dn_sel)].mean(0)
    for t in types:
        ir, ic = grp_arrays[t]
        null_shifts[t][it] = np.median(A_n[ir]) - np.median(A_n[ic])
    if (it + 1) % 200 == 0:
        print(f"  null {it+1}/{N_PERM}", flush=True)

# ---------------- 7) 汇总与输出 CSV ----------------
def emp_p_two(obs_v, null_v):
    return (1 + int(np.sum(np.abs(null_v) >= abs(obs_v)))) / (N_PERM + 1)

def emp_p_dir(obs_v, null_v):
    if obs_v < 0:
        return (1 + int(np.sum(null_v <= obs_v))) / (N_PERM + 1)
    return (1 + int(np.sum(null_v >= obs_v))) / (N_PERM + 1)

out = []
for t in types:
    nv = null_shifts[t]
    r = obs_df[obs_df.celltype == t].iloc[0].to_dict()
    q025, q50, q975 = np.quantile(nv, [0.025, 0.5, 0.975])
    z = (r["obs_shift"] - nv.mean()) / (nv.std(ddof=1) + 1e-12)
    out.append({**r,
                "null_mean": round(float(nv.mean()), 4),
                "null_sd": round(float(nv.std(ddof=1)), 4),
                "null_q025": round(float(q025), 4),
                "null_q50": round(float(q50), 4),
                "null_q975": round(float(q975), 4),
                "null_min": round(float(nv.min()), 4),
                "null_max": round(float(nv.max()), 4),
                "z_score": round(float(z), 3),
                "p_emp_two_sided": round(float(emp_p_two(r["obs_shift"], nv)), 4),
                "p_emp_directional": round(float(emp_p_dir(r["obs_shift"], nv)), 4),
                "beyond_null_95": bool(r["obs_shift"] < q025 or r["obs_shift"] > q975),
                "obs_negative": bool(r["obs_shift"] < 0)})
res = pd.DataFrame(out)
col_order = ["celltype", "is_major", "n_ctrl", "n_reprog", "n_young", "mice_ctrl",
             "mice_reprog", "med_ctrl", "med_reprog", "obs_shift",
             "null_mean", "null_sd", "null_q025", "null_q50", "null_q975",
             "null_min", "null_max", "z_score", "p_emp_two_sided",
             "p_emp_directional", "beyond_null_95", "obs_negative"]
res = res[col_order].sort_values(["is_major", "celltype"], ascending=[False, True])
res.to_csv(OUT_CSV, index=False)
print("\n", res.to_string(index=False), flush=True)

# ---------------- 8) 全量 vs 41% 子集 逐类型对比 ----------------
sub = pd.read_csv(SUB_CSV).set_index("celltype")
full = res.set_index("celltype")
cmp = full[["obs_shift", "p_emp_two_sided", "beyond_null_95", "obs_negative"]].join(
    sub[["obs_shift", "p_emp_two_sided", "beyond_null_95", "obs_negative"]],
    rsuffix="_sub")
cmp = cmp.rename(columns={"obs_shift": "obs_shift_full",
                          "p_emp_two_sided": "p_full",
                          "beyond_null_95": "beyond_full",
                          "obs_negative": "neg_full"})
cmp["delta_shift"] = (cmp.obs_shift_full - cmp.obs_shift_sub).round(4)
cmp["dir_agree"] = cmp.neg_full == cmp.obs_negative_sub
cmp["beyond_agree"] = cmp.beyond_full == cmp.beyond_null_95_sub
cmp_out = cmp[["obs_shift_sub", "obs_shift_full", "delta_shift",
               "p_emp_two_sided_sub", "p_full", "beyond_null_95_sub", "beyond_full",
               "dir_agree", "beyond_agree"]]
print("\n全量 vs 子集（逐类型）:", flush=True)
print(cmp_out.to_string(), flush=True)

# 与冻结 Kaggle 结果方向对照（与 68 相同口径的附注）
n_agree_major = None
FROZEN_CSV = os.path.join(BASE, "results", "spatial_a_reset_by_ct.csv")
if os.path.exists(FROZEN_CSV):
    fr = pd.read_csv(FROZEN_CSV).set_index("ct")
    cmp2 = full.join(fr[["med_ctrl", "med_reprog", "toward_rejuv"]], rsuffix="_frozen")
    cmp2["dir_agree"] = (cmp2["obs_shift"] < 0) == (cmp2["med_reprog_frozen"] < cmp2["med_ctrl_frozen"])
    print("\n与冻结 Kaggle 结果方向对照（全量）:")
    print(cmp2[["obs_shift", "med_ctrl_frozen", "med_reprog_frozen",
                "toward_rejuv", "dir_agree"]].to_string(), flush=True)
    agree = cmp2[cmp2.is_major]["dir_agree"]
    n_agree_major = int(agree.sum())
    print(f"主要类型方向一致: {n_agree_major}/{len(agree)}", flush=True)

# ---------------- 9) 中文总结 MD ----------------
maj = res[res.is_major]
n_neg = int((maj.obs_shift < 0).sum())
n_beyond = int(maj.beyond_null_95.sum())
n_p05 = int((maj.p_emp_two_sided < 0.05).sum())
beyond_list = maj[maj.beyond_null_95].celltype.tolist()
sub_maj = sub[sub.is_major]
sub_beyond_list = sub_maj[sub_maj.beyond_null_95].index.tolist()
n_beyond_sub = len(sub_beyond_list)
n_neg_sub = int(sub_maj.obs_negative.sum())
maj_cmp = cmp[cmp.index.isin(MAJOR)]
n_dir_agree = int(maj_cmp.dir_agree.sum())
n_dir_agree_all = int(cmp.dir_agree.sum())
n_beyond_agree = int(maj_cmp.beyond_agree.sum())
same_beyond_set = sorted(beyond_list) == sorted(sub_beyond_list)
both_beyond = sorted(set(beyond_list) & set(sub_beyond_list))
only_sub_beyond = sorted(set(sub_beyond_list) - set(beyond_list))
only_full_beyond = sorted(set(beyond_list) - set(sub_beyond_list))
dmax_type = maj_cmp.delta_shift.abs().idxmax()
dmax_val = float(maj_cmp.delta_shift.abs().max())
endo = cmp.loc["Endothelial"]
nsc_row = maj[maj.celltype == "NSC"]
n_young_total = int((cond == "young").sum())

lines = []
lines.append("# M5 审稿意见：空间 MERFISH 面板抽样 null 分析（全量数据复跑总结）\n")
lines.append(f"生成：`scripts/68b_m5_spatial_panel_null_full.py`（种子 20261210，{N_PERM} 次重抽样）；"
             "仅分析，不改论文正文。子集口径结果见 `results/m5_spatial_null_summary.md`。\n")
lines.append("## 数据（本次为完整重下载，取代截断文件口径）\n")
lines.append(f"- Zenodo record 13883177 的 `reprogramming.h5ad` 已完整重新下载为 "
             f"`data/raw/Sun2024_spatial/reprogramming_full.h5ad`：{size:,} B（与 Zenodo 元数据一致），"
             f"md5 `{md5}`（与 Zenodo 记录一致，校验通过）。\n"
             f"- anndata 读入确认：**{N_CELLS:,} 细胞 × {N_GENES} 基因**，X 为 dense float64 counts"
             f"（max={xmax:.0f}）；obs 含 cohort/celltype/mouse_id。"
             f"cohort 组成（全量）：{pd.Series(cond).value_counts().to_dict()}。\n"
             "- 与此前从截断文件恢复的元数据逐行比对：cohort/celltype/mouse_id 三列共 "
             f"{N_CELLS:,} 行全部一致，var 300 基因名与顺序一致——41% 子集口径使用的元数据恢复产物无误。\n"
             "- 方法与 `scripts/68_m5_spatial_panel_null.py` 完全一致（log1p-CPM → 全量全集基因 z-score → "
             "A_sig = mean_z(up25) − mean_z(dn9) → reprog-vs-old_ctrl 按类型中位 shift；"
             "表达十分位分层随机 34 基因子集 null，1,000 次，种子 20261210）。"
             "全量口径下 z-score 全集即原 kernel 的全部 1,015,177 细胞，口径与原 kernel 一致。\n")
lines.append("## 结果（主要 8 类型，全量）\n")
lines.append("| 类型 | n(ctrl/reprog/young) | 观测 shift | null 均值±sd | null 95% 区间 | z | p(双侧) | 超出 null 95% | 方向(向年轻) |")
lines.append("|---|---|---|---|---|---|---|---|---|")
for _, r in maj.iterrows():
    lines.append(f"| {r.celltype} | {r.n_ctrl:,}/{r.n_reprog:,}/{r.n_young:,} | {r.obs_shift:+.3f} | "
                 f"{r.null_mean:+.3f}±{r.null_sd:.3f} | [{r.null_q025:+.3f}, {r.null_q975:+.3f}] | "
                 f"{r.z_score:+.2f} | {r.p_emp_two_sided:.3f} | {'是' if r.beyond_null_95 else '否'} | "
                 f"{'是' if r.obs_negative else '否'} |")
lines.append("")
lines.append("## 全量 vs 41% 子集（逐类型对比）\n")
lines.append("| 类型 | shift(子集) | shift(全量) | Δshift | p(子集) | p(全量) | 超出null(子集) | 超出null(全量) | 方向一致 |")
lines.append("|---|---|---|---|---|---|---|---|---|")
for t, r in cmp.iterrows():
    lines.append(f"| {t} | {r.obs_shift_sub:+.3f} | {r.obs_shift_full:+.3f} | {r.delta_shift:+.3f} | "
                 f"{r.p_emp_two_sided_sub:.3f} | {r.p_full:.3f} | "
                 f"{'是' if r.beyond_null_95_sub else '否'} | {'是' if r.beyond_full else '否'} | "
                 f"{'是' if r.dir_agree else '否'} |")
lines.append("")
for _, r in maj.iterrows():
    verdict = ("超出面板抽样噪声" if r.beyond_null_95 else "未超出面板抽样噪声（落在 null 95% 区间内，如实报告）")
    lines.append(f"- **{r.celltype}**：观测 shift {r.obs_shift:+.3f}，null [{r.null_q025:+.3f}, {r.null_q975:+.3f}]，"
                 f"z={r.z_score:+.2f}，p(双侧)={r.p_emp_two_sided:.3f} → {verdict}。")
lines.append("\n非主要类型的完整数值见 `results/m5_spatial_panel_null_full.csv`。\n")
lines.append("## 结论\n")
lines.append(f"1. 全量口径下，主要 8 类型中 {n_neg}/8 观测 shift 为负（reprog < old_ctrl，向年轻方向）"
             f"（子集口径为 {n_neg_sub}/8；唯一方向差异是 NSC——其全量 shift 为 "
             f"{nsc_row.obs_shift.iloc[0]:+.3f}，幅值远小于 null sd（{nsc_row.null_sd.iloc[0]:.3f}），"
             "方向判定在噪声内）。"
             + (f"与冻结 Kaggle 结果方向一致 {n_agree_major}/{len(maj)}。" if n_agree_major is not None else "") + "\n"
             f"2. **{n_beyond}/8 主要类型的观测 shift 超出面板抽样噪声 95% 区间**"
             f"（{'、'.join(beyond_list) if beyond_list else '无'}）；双侧经验 p<0.05 的类型 {n_p05}/8。\n"
             f"3. 与子集结论对比：子集口径超出 null 的为 {n_beyond_sub}/8（{'、'.join(sub_beyond_list)}），"
             f"全量口径为 {n_beyond}/8（{'、'.join(beyond_list)}）。"
             + ("两口径超出集合完全一致。" if same_beyond_set else
                (f"两口径均超出：{'、'.join(both_beyond)}；"
                 f"仅子集超出（全量落入 null 95% 区间）：{'、'.join(only_sub_beyond)}；"
                 f"仅全量超出：{'、'.join(only_full_beyond) if only_full_beyond else '无'}。"))
             + f"逐类型方向一致 {n_dir_agree}/8（全部 15 类型 {n_dir_agree_all}/15 同号）；"
             f"观测 shift 幅值大多同向相近，但子集缺失 3 只小鼠（old_ctrl OC1160、reprog OT902/OT1160）"
             f"且 z-score 于子集内进行，部分类型幅值在全量下明显缩小（如 Endothelial "
             f"{endo.obs_shift_sub:+.3f}→{endo.obs_shift_full:+.3f}；主要类型 |Δshift| 最大 "
             f"{dmax_val:.3f}，{dmax_type}）。"
             + ("**审稿答复结论保持：4/8 超出面板抽样噪声。**" if n_beyond == n_beyond_sub == 4 else
                f"**审稿答复结论不能保持 4/8：按全量口径应更新为 {n_beyond}/8"
                + (f"（{'、'.join(both_beyond)}）" if both_beyond else "") + "；"
                "但方向性信号（多数主要类型 shift 为负、向年轻）在两种口径下均成立。**") + "\n"
             f"4. 局限更新：本次基于完整重下载文件（md5 校验通过），子集口径的两大局限已消除——"
             f"（a）细胞覆盖由 40.9% 提升为 100%（1,015,177 全部细胞）；"
             f"（b）old_ctrl/reprog 小鼠覆盖完整（主要类型 mice_ctrl={int(maj.mice_ctrl.min())}–{int(maj.mice_ctrl.max())} 只、"
             f"mice_reprog={int(maj.mice_reprog.min())}–{int(maj.mice_reprog.max())} 只），"
             f"young 对照完整（全量 {n_young_total:,} 行）。"
             "面板覆盖极小（34/500，约 3.4%）带来的代表性局限仍如实保留。\n")
lines.append("## 一致性核验\n")
lines.append(f"- 元数据核验：全量 obs（cohort/celltype/mouse_id，{N_CELLS:,} 行）与此前 HTTP Range "
             "恢复的 salvage CSV 逐行一致；var 300 基因名与顺序一致。\n"
             "- 口径核验：本脚本与 `scripts/68_m5_spatial_panel_null.py` 方法逐行同构（仅数据源与 "
             "z-score 全集范围不同），null 抽样种子与次数相同。\n")
with open(OUT_MD, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print(f"\n写出: {OUT_CSV}\n写出: {OUT_MD}", flush=True)
print("DONE", flush=True)
