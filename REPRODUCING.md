# REPRODUCING — 双轴框架（M 成熟轴 / A 衰老轴）完整复现指南

本文档说明如何从本仓库复现论文《A dual-axis framework separates maturation
from aging and reads reprogramming, intervention and species transfer》的
全部结果。仓库包含 80 个编号脚本（`scripts/`）、94 个结果表（`results/`）、
59 幅图（`figures/`）与 2 个训练好的 scVI 模型（`models/`）。

## 1. 环境

- Python 3.11（本机路径 `D:\program\bioinformaticsEnv\envs\mptr\python.exe`；
  任何含下列依赖的 conda/venv 均可）
- 关键依赖：scanpy / anndata / scvi-tools（scArches 投影）/ scipy / pandas /
  matplotlib / torch（CPU 即可）
- **内存注意**：全部结果在 8GB RAM 机器上顺序跑通。两个关键实现约定：
  - `54/52` 脚本内置 `score_genes_lowmem`（`sc.tl.score_genes` 的逐位等价
    低内存实现：全矩阵列均值独立性 + 0/1 权重 matvec + RNG 序列复刻；
    原函数对 gene_pool 子集两次全量拷贝 + `.raw` 命名空间陷阱，8GB 下 OOM）
  - 大 h5ad 读取用 `read_cxg`（backed 模式按 2 万细胞行块读取、逐块降
    int32 组装 CSR；`read_h5ad` 会连 `.raw` 一起载入）

## 2. 数据获取

| 数据 | 来源 | 获取方式 | 使用脚本 |
|---|---|---|---|
| GSE224438 SVZ 部分重编程 | GEO | FTP 直下 | 01 |
| GSE153562 MCA kidney/brain | GEO | FTP 直下 | 02 |
| Tabula Muris Senis（FACS brain / droplet kidney / 10x+SS2 heart） | 官方 processed / CellxGene | 直链 | 03, 51 |
| GSE252772 肾发育+ATAC | GEO | FTP 直下 | 07, 13 |
| GSE106340 MEF→iPSC | GEO | FTP 直下 | 15 |
| GSE201710 p16-OSK / IMR90 | GEO | FTP 直下 | 20 |
| GSE144600 肝 4F | GEO | FTP 直下 | 21 |
| GSE171993 肝发育 | GEO | FTP 直下 | 22 |
| GSE193093 异体共生 | GEO | FTP 直下 | 24, 25 |
| 血浆蛋白组（Oh 2023） | 论文附表 | 直链 | 26 |
| CellxGene 人 PFC 髓系 / 人全脑 GSE291605 | CellxGene curation API / GEO | API 直链 | 27, 35 |
| EZH2 肝验证 | figshare 30899018 | 直链 | 36 |
| Perturb-seq TF 筛选（Sengstack 2026） | figshare | 直链 | 37, 38 |
| LINCS L1000 Phase II | GEO GSE70138 | FTP 直下 | 40 |
| 甲基化配对 GSE295416 | GEO | FTP 直下 | 44 |
| CR/rapamycin bulk（ITP 等） | GEO | FTP 直下 | 43 |
| GSE122706 心发育 | GEO | FTP 直下（RAW.tar 含 4 个 P 段 genematrix，实为单细胞计数矩阵） | 51 |
| GSE155740 胰腺 OSKM bulk | GEO | FTP 直下 + BioMart entrez 映射（53a） | 53 |
| GSE328206 鼠肝衰老（27.9GB） | GEO | **Kaggle 中转管线**（见下） | 52 |
| 人肾×2 + 视网膜 h5ad | CellxGene curation API | API 直链 | 54 |
| BioMart ortholog / entrez 映射 | jun2026 归档 | martservice 查询（54/53a 内置） | 53a, 54 |

### GSE328206 Kaggle 中转管线（NCBI 限速规避）

NCBI 对国内链路限速至 KB/s 级时，用 Kaggle 美国机房两段式中转：

1. **fetch 内核**（`data/raw/GSE328206/kaggle_fetch/kernel.py`）：
   在 Kaggle Notebook 全速下载 27.9GB tar.gz → 按 1.5GB 分块 →
   每块上传为一个私有数据集（`williamhlq/gse328206-livermx-obj1..19-1204a`），
   输出 filelist.csv（tar 成员清单）与 manifest.txt（逐块 sha256）。
2. **extract 内核**（`data/raw/GSE328206/kaggle_extract/kernel.py`）：
   挂载 19 个分块数据集 → `cat part* | tar -xzf -` 流式解包**只提取**
   RNA 分析必需成员（4 个 h5ad + ATAC 元数据 3 件，共 4.9GB）→
   远端逐成员 sha256 → 本机 `kaggle kernels output` 拉回（CDN ~13MB/s，
   支持续传）→ 本地 sha256 复核。
   全量 27.9GB 无需落本机盘。

## 3. 流水线（脚本 → 论文映射）

| 模块 | 脚本 | 论文位置 |
|---|---|---|
| QC | 01, 02, 03, 07 | Methods §QC |
| M 轴训练（scVI，E16.5→成人肾） | 06 (v1), **08 (v2=定稿模型)** | 模块 2 |
| A 轴签名（监督提取 a_axis_signature_v3） | 09 (+09b 诊断) | 模块 2 |
| SM 稳态锚（肾） | 10 | §SM anchor |
| 跨组织泛化（脑） | 11, 12 | §cross-tissue |
| ATAC 调控元件（漂移峰 vs 身份峰） | 13, 14, 41 | 模块 3 |
| M 轴逃逸标定（MEF 全重编程） | 15, 16 | 模块 4a |
| 三维打分 + 安全窗口 | 17 | 模块 4b |
| GO / 靶点 | 18, 19 | 模块 2.4 / 5.3 |
| 外部干预验证 | 20 (p16-OSK), 21 (肝 4F 判别), 24/25 (共生), 26 (血浆), 36 (EZH2), 43 (CR/rapa) | §6 |
| SM 锚跨器官 | 22 (肝), 51 (心) | §SM anchor |
| clock 基准 | 23, 39 | §benchmark |
| Perturb-seq 因果层 | 37, 38, 42 | §causal layer |
| LINCS 逆转层 | 40 | §causal layer |
| 甲基化配对 | 44 | ED |
| 主图 | 28-33, 45（Fig1-7）, 32a/33a（命名重复勿混淆） | Figures |
| 干预象限图 / ED 拼版 | 46, 47 | ED |
| 预注册盲测 + 稳健性 | 48, 49 | §blind test |
| 性别分层 | 50 | ED |
| 增量（本轮） | 51 (心锚), 52 (肝迁移), 53 (胰腺 OSKM), 54 (人跨物种) | §6/§cross-species |

## 4. 预注册（results/preregistered_*.md，冻结于触碰结局数据前）

1. `preregistered_addendum_sex.md` — 性别分层（50）
2. `preregistered_blindtest.md` — 全身 OSKM 盲测（48）
3. `preregistered_heart_sm_anchor.md` — 心 SM 锚（51，含 4 次修订记录）
4. `preregistered_human_crosstissue.md` — 人肾/视网膜（54，含实现修订）
5. `preregistered_gse155740_pancreas_oskm.md` — 胰腺 OSKM bulk（53）
6. `preregistered_gse328206_liver_rna.md` — 鼠肝迁移（52，含物种更正修订）

修订惯例：任何修订仅在**触碰结局数据之前**进行并记录于文件内
"修订记录"节；预注册外分析一律显式标注 post-hoc。

## 5. 模型

`models/m_axis_kidney_v2/`（定稿）由 08 脚本训练：GSE252772（E16.5→P0→
3w→12w）+ TMS 肾（1m/3m）条件 scVI；M-subspace 维度冻结 [0,3,10,8,1]。
外部数据经 `prepare_query_anndata` + `SCVI.load` 投影（批次键
`obs.dataset`、协变量 `obs.ct` 须落入模型词汇表，映射表随 22/51 脚本）。

## 6. 复现顺序

```
python scripts/01_qc_gse224438.py    # ...依编号顺序 01→54
```

编号顺序即依赖顺序（03/07/13/15 等加载脚本需先跑）。生成论文终稿 docx
的拼版脚本（`make_docx.js` 类）在 docs/ 下，最后执行。

全部结果表（results/*.csv）与图（figures/*.png）随仓库提交，可直接核对
`results/paper_core_numbers.md`（论文全部数字的逐条溯源表）。
