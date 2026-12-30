# 数据集清单与核实记录

更新时间：2026-11-28（补强阶段新增 5 个数据集）

## 模块5 补强数据集（2026-11-28 确认，冲一区验证四件套）

| 补强项 | 数据集 | 数据类型 | 文件与大小 | 验证逻辑 |
|---|---|---|---|---|
| ① 安全窗口复验（第二组织+第二数据集） | GSE144600（Hishida 2022, Cell Rep 110730，肝细胞 4F 体内诱导） | scRNA（10x h5） | GSE144600_liver4F_SC_minusDox_filtered_feature_bc_matrix.h5（8.4MB）+ plusDox（6.8MB） | 同一打分框架跑肝；4F 诱导=高可塑性阳性场景，框架应判出高身份代价（判别性验证） |
| ② SM 锚点扩展（肝） | GSE171993（Liang 2022, PMID 35134346，肝发育 P1/P3/P7/P21/P56，52,834 细胞） | scRNA（10x h5+metadata） | filtered_feature_bc_matrix.h5（120MB）+ metadata.csv.gz（1.2MB）；平台期段配 TMS liver 3m-24m | 发育梯度+成熟平台期三重判据在第二组织复现 |
| ③ Clock 基准 | GSE167665（bulk 全寿命 2d→904d，皮层/肺/肝/肌肉 4 组织 16 鼠） | bulk RNA-seq | GSE167665_RAW.tar（11.4MB，46+ csv.gz） | "衰老与发育轨迹对立"跨组织 bulk 复检；+TMS 弹性网年龄回归基准（同等年龄读出+零身份泄漏） |
| ④ 外部干预验证（非 OSKM） | GSE201710（Sahu/Reddy/Belmonte 2024, STM eadg1777）p16-OSK AAV 老年 LAKI 鼠肝/皮肤/脾/骨髓 vs 对照 + 人 IMR90 复制性衰老 D20/50/85/125 ± P16OSK | bulk RNA-seq | GSE201710_Mouse_tissues_raw.txt.gz（2.3MB）+ IMR90_OSK_TPM_merge.xlsx（6.8MB，处理好的 TPM） | A 轴签名+MHC-II 靶点轴在靶向重编程干预下的方向一致性（人鼠双验证） |
| ④ 外部干预验证（异体共生） | GSE193093（异体共生 20 器官 scRNA，有官方 H5AD） | scRNA | GSM5773114_parabiosis_raw.h5ad.gz（775MB，8 路分块下载） | 年轻血液逆转老年细胞类型 A 轴/MHC-II 轴方向验证 |

## 核实结果（相对研究计划的修正）

| 用途 | 计划编号 | 核实编号 | 状态 | 说明 |
|---|---|---|---|---|
| 发育+衰老基线（M/A双轴主数据） | GSE153562（计划误标为TMS） | GSE153562 ✓ | 下载中 | 实为 MCA 衰老扩展图谱（Ma et al. 2022），dge.txt.gz 矩阵。**⚠ 实测核实（2026-11-27，SOFT 全样本 143 个）：brain/kidney 仅有 1y/18m/2y 三个年龄点，无 1m/Adult 幼年样本**（Adult 2m 仅肾上腺/膀胱/前列腺/脾/胸腺等组织有）。→ 只能承担 **A 轴**（衰老漂移）；M 轴脑组织改用 TMS（见下） |
| SM锚点校准（肾脏全生命周期） | GSE252772 | GSE252772 ✓ | 待下载 | **核实修正（2026-11-27）：补充文件为标准 10x MTX（32 个 snRNA matrix，~300MB/个），不是 RDS，无需 Seurat！** 年龄梯度：E16.5×4 / newborn(NMK0)×4 / 3w×6 / 12w×4 / 52w×4 / 92w×5，雌雄齐全。FTP 目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252772/suppl/` |
| MEF重编程 scRNA 阳性对照 | GSE90895 | ❌ 无scRNA | **需替补** | GSE90895 实为 Chronis/Plath 2017 的 ATAC-seq + ChIP-seq（bulk），无单细胞表达矩阵。其 wig/bed 文件可用于后续调控元件注释（可选下载子集） |
| 体内部分重编程核心测试集 | Xu et al. 2024 | GSE224438 ✓ | 下载中 | SVZ 神经发生微环境部分重编程，10样本 MTX/TSV，388MB。样本设计：年轻对照×3 / 老年对照×3 / 重编程×4。**方案：主用 SVZ 靶向队列（GSM7022371-76，6个lane条件纯净，无需解混）；全身队列（GSM7022367-70，lane内混编3条件）仅作辅助验证或需souporcell解混** |

## 替补确认（MEF→iPSC 单细胞重编程时程）

- **GSE115943**（Schiebinger et al. 2019, Cell）✓：18天连续诱导 MEF→iPSC 时程（0.5天分辨率），2i/serum 双条件，~250,000 细胞，10x h5 矩阵，1.1GB。含 MEF 起点与 iPSC 终点，替代 GSE90895 作为"身份丢失"阳性对照
- GSE90895 降级为可选资源：仅取 ATAC.bed 文件用于调控元件注释参考（不下载 6GB 全包，按需取子集）

## M 轴数据源补充（2026-11-27 确认）

GSE153562 brain/kidney 无幼年样本后，M 轴（成熟轴）训练数据改由 **Tabula Muris Senis 官方 processed h5ad** 补位：

- 下载源：**AWS 开放数据桶 `czb-tabula-muris-senis`**（S3 直连，不受 NCBI 限速）
  `https://czb-tabula-muris-senis.s3.amazonaws.com/Data-objects/<文件名>`
- 已选文件（data/raw/TMS/）：
  | 文件 | 大小 | 用途 |
  |---|---|---|
  | tabula-muris-senis-facs-processed-official-annotations-Brain_Non-Myeloid.h5ad | 304MB | 脑 M 轴（1m/3m/6m 成熟轨迹）|
  | tabula-muris-senis-facs-processed-official-annotations-Brain_Myeloid.h5ad | 392MB | 脑小胶质年龄梯度 |
  | tabula-muris-senis-droplet-processed-official-annotations-Kidney.h5ad | 741MB | 肾 M 轴 + 独立验证 |
- 注意：TMS droplet 无单独 Brain 文件（脑只有 FACS 版，Smart-seq2）；TMS 与 GSE153562 跨平台（Smart-seq2 vs Drop-seq），M 轴 loadings 应用到 A 轴数据时需 homologous-gene 映射 + scVI 批次处理
- 年龄分组设计（对应计划模块2）：M 轴训练 = TMS 1m/3m/6m（≈4w/13w/26w，青春期前→成熟平台）；A 轴 = GSE153562 brain/kidney 1y/18m/2y；SM 锚点 = GSE252772 肾（E16.5→3w→52w）

## 下载通道备忘

- `curl.exe` 需加 `--ssl-no-revoke`（本机证书吊销检查被网络阻断，exit 35）
- PowerShell `Invoke-WebRequest` 可用但大文件易 EOF 截断，需校验 tar
- 校验基准：GSE224438_RAW.tar = 388,515,840 字节

## 网络与下载策略（实测结论）

- NCBI 限速为**按连接**计：单连接 20-95KB/s，4 并行实测 171KB/s 聚合，12 连接过载反而拥塞；**8 并行分块**为最优
- 下载器：`scripts/dl_parallel.ps1`（Range 分块 + 断点续传 + 自动重试，chunk 文件持久化）
- 下载优先级：① GSE224438（核心测试集）→ ② GSE153562 肾+脑子集（A轴）→ ③ GSE115943（重编程对照）→ ④ GSE252772 snRNA 子集（SM锚点，最大最后）
- pip 安装同样受带宽影响，scanpy 栈已装好，scvi-tools+torch(CPU) 后台进行

## 环境备忘

- conda env：`D:\program\bioinformaticsEnv\envs\mptr`（Python 3.11，scanpy/anndata/leidenalg/mudata/h5py 已装；scvi-tools/torch-CPU 安装中）
- R 环境：`D:\program\bioinformaticsEnv\envs\r-aging`（基础包，无 Seurat；GSE252772 的 RDS 读取需要它，待解决）
- GPU：MX150 2GB，不足以跑 scVI，全部 CPU 方案
