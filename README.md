# repro：双轴框架复现包（M 成熟轴 / A 衰老轴 · SM 锚点 · 部分重编程安全窗）

复现包对应论文 *"Maturation and aging are separable axes of the single-cell
transcriptome, and their decomposition defines an operational safety window
for partial reprogramming"*（Nature Aging 投稿版：`docs/paper_nc_submission.md`；
补充材料：`docs/paper_nc_supplement.md`；全部核心数字的事实底稿：
`results/paper_core_numbers.md`）。

## 一句话主叙事

单细胞水平上，**发育-成熟（M 轴）与衰老（A 轴）是可构造分离的
两个维度**；性成熟稳态（SM，12w 附近）可作部分重编程锚点；体内
OSKM 部分重编程优先复位 A 轴（尤其炎症/MHC-II 漂移）而保留谱系
身份，安全边界 = 「A 轴重置达标 + 身份代价 < 0.5 SD」；全重编程
M 轴逃逸曲线（GSE106340）给出 20% iPSC 规则阈值 0.67 z。

## 目录结构

```
data/
  raw/            各 GEO 与 TMS 原始数据（见 docs/dataset_inventory.md）
  external/       签名 grp / GENCODE / JASPAR / cCRE 参照
  processed/      脚本产物 h5ad（GSE252772_atac.h5ad 等）
scripts/          编号流水线（见下）
results/          全部结果表 csv + 预注册文档 preregistered_*.md
figures/          主图/ED 图 png
models/           M 轴 scVI 模型（m_axis_kidney_v2）
docs/             论文草稿、数据清单、研究计划、投稿信
```

## 环境

- Python：`D:\program\bioinformaticsEnv\envs\mptr`（3.11；scanpy /
  anndata / scvi-tools / sklearn / pyarrow）
- 硬件约束：8 GB RAM / CPU-only（脚本均已按此做分块与 float32 策略）
- OS：Windows；PowerShell 5（无 `&&`；内联 python -c 引号易碎——
  一律跑 `scripts/` 下的脚本文件）

## 数据获取

| 数据 | 来源 | 获取方式 |
|---|---|---|
| GSE224438 / GSE153562 / GSE252772 / GSE115943 / GSE201710 等 | GEO | `scripts/dl_ncbi_parallel.py`（Range 分块 + 断点续传） |
| TMS 官方 processed h5ad | S3 `czb-tabula-muris-senis/Data-objects/` | 同上（逐组织文件；droplet 全集为 figshare 单文件 12.5 GB，WAF 需 `scripts/dl_figshare_pw.py` Playwright 方案） |
| GSE167665 bulk | GEO RAW tar + series matrix（脚本内自动拉取） | 23/58 脚本 |
| GSE328206 肝 ATAC | Kaggle kernel（本地仅结果表） | 见 `data/raw/GSE328206/kaggle_atac/kernel.py` |
| 参考签名 | MSigDB 卡片页 / HAGR CellAge+GenAge | `data/external/*.grp`（39a 脚本生成 HAGR 部分） |
| GENCODE vM1 注释 | 本地 `data/external/gencode_vM1.gtf.gz` | Ensembl→symbol 映射 |

网络备忘：本机限速场景下 NCBI/S3 按连接节流，8-12 并行分块为最优
（`dl_ncbi_parallel.py` 已内置限速中止 + 断点续传）。

## 流水线编号地图

| 模块 | 脚本 | 内容 |
|---|---|---|
| 数据加载 | 01-05, 07, 13, 15 | QC + 加载（GSE224438/153562/252772/115943/TMS/ATAC/GSE106340） |
| 模块 1-2：双轴构造与解耦 | 06, 08-11, 18 | M 轴 scVI + A 轴签名 + 独立性 + 跨组织 + GO |
| 模块 2b：SM 锚点 | 10, 22, 51 | 肾锚点 / 肝发育扩展（GSE171993）/ 心（TMS+GSE122706） |
| 模块 3：ATAC 解耦 | 14, 52, 55-57 | 肾 ATAC 轴 / 肝 ATAC（GSE328206）/ **组成 vs 固有分解 + 并列秩伪影修正（57b-e，预注册 `preregistered_kidney_atac_composition_decomp.md`）** |
| 模块 4：部分重编程 | 12, 16-17, 19 | SVZ A 轴重置 / M 逃逸（GSE106340）/ 安全窗口 / 候选靶点 |
| 模块 5：补强验证 | 20-49 | 干预（p16-OSK/共生/EZH2/Perturb-seq）/ 盲测 / 人验证 / 主图 ED 图 |
| 基准 | 23, 39(+39a) | 弹性网时钟基准 / 已发表签名横评（SenMayo/MA_RAT/FRIDMAN/**CellAge/GenAge/deMagalhães**） |
| task34：bulk 反卷积 | 58, 58b | GSE167665 4 组织 bulk 组成 vs 固有分解（预注册 `preregistered_bulk_deconvolution.md`） |

## 复现纪律（重要）

1. **预注册**：发现型分析在计算前冻结口径于
   `results/preregistered_*.md`；修订只允许技术正确性/数据可得性
   动机，且必须写入「修订记录」节（先例：57 系列并列秩伪影修正）。
2. **post-hoc 标注**：预注册外分析显式标注；正反结果一律如实入表。
3. **可溯源数字**：论文引用的每个数字都必须能落到 `results/` 下
   的一个 CSV（`paper_core_numbers.md` 为唯一事实底稿）。
4. **负结果保留**：盲测、跨组织阴性、单样本不可识别判定均写入
   论文（例：肾 ATAC 组成 vs 固有分解「不可识别」判定）。

## 快速开始

```powershell
# 1. 环境（conda/mamba 任一）
conda activate mptr   # 或使用 D:\program\bioinformaticsEnv\envs\mptr

# 2. 数据下载（示例：TMS 肾）
python scripts/dl_ncbi_parallel.py `
  "https://czb-tabula-muris-senis.s3.amazonaws.com/Data-objects/tabula-muris-senis-droplet-processed-official-annotations-Kidney.h5ad" `
  "data\raw\TMS\tabula-muris-senis-droplet-processed-official-annotations-Kidney.h5ad" 8

# 3. 主分析（按模块顺序；单个脚本可独立运行）
python scripts/06_m_axis_kidney.py
python scripts/09_a_axis.py
python scripts/57_kidney_atac_composition_decomp.py
python scripts/39_signature_benchmark.py
```

## 已知限制

- 8 GB RAM：MACA bulk（55k×947）与 ATAC 主表必须串行运行
- 肾成熟段 4 样本（52w/92w 单样本）→ 年龄-样本混淆，峰级归因
  不可识别（57 系列结论）
- TMS FACS 脑皮层神经元捕获失败（3m 仅 42 个神经元）→ bulk 皮层
  反卷积降为探索性（58/58b）
- droplet 全集 / droplet Brain 无独立文件，受网络限速影响时以
  FACS/SS2 逐组织对象替代（已在预注册修订记录中披露）
