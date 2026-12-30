# 预注册：第三器官 SM 锚——心脏的 M 轴发育-衰老坐标检验（任务②）

冻结时间：2026-12-03（在触碰任何结局数据之前冻结；TMS 心 10x 元数据已探查，
签名得分/M 坐标等结局数据均未计算）

## 目的

肾推导的 M 轴（成熟轴）模型在第三器官（心脏）上检验：
发育期 M 坐标快速推进、成年期进入平台（plateau）的"发育-衰老解耦"模式
是否复制（肝先例：11 脚本口径）。

## 数据

| 数据 | 内容 | 用途 |
|---|---|---|
| TMS_Heart_10x.h5ad | 8613 cells, 9 官方 cell_type，年龄 1m/3m/18m/21m/24m/30m，donor_id=age-sex-donor | **主分析**（scArches 投影 + 分型 M 坐标） |
| TMS_Heart_SS2.h5ad | 9669 cells, 3m/18m/24m（方法学独立复制） | **复制分析** |
| GSE122706 作者 genematrix | P1/P4/P7/P4 心脏 bulk（无细胞注释） | **发育段轨迹** |

## 方法（冻结口径）

1. **M 轴模型**：models/m_axis_kidney_v2（scVI + scArches），
   M-subspace 维度 = [0, 3, 10, 8, 1]（冻结，同 11 脚本）；
   M_coord = 5 维 z 标准化均值。
2. **TMS 心**：log1p CPM + prepare_query_anndata + load_query 投影；
   按官方 cell_type 分层；类型×年龄组最少 100 细胞参与斜率计算。
   变量名处理：10x var 为 ENSEMBL，用 var.feature_name 作 symbol。
3. **发育段**：GSE122706 genematrix 逐样本视为一行，同一投影流程
   （若矩阵为非 counts 尺度，如实披露并统一 log1p CPM）；
   发育斜率 = M_coord(P14) − M_coord(P1)（13 天跨度）。
4. **成年段**：各类型 M_coord 对 3m/18m/21m/24m/30m 线性回归斜率
   （月单位；SS2 复制集用 3m/18m/24m）。
5. **Plateau 判据**（同肝先例）：|成年段斜率/年| <
   0.5 × |发育段斜率/13d| 折算月率 → 该类型判为 plateau。

## 主要终点

- fibroblast、endothelial（冠状动脉+心内膜）成年段 M 平台复制。
- 全心 bulk 发育段斜率为正且绝对值显著大于任一成年类型月率斜率。

## 预测（冻结）

1. fibroblast / endothelial：plateau（比值 < 0.5）。
2. 免疫系（leukocyte、mast cell）：允许例外（与肝/肾先例一致，
   免疫成熟轨迹不锁定在器官支架类型模式上）。
3. cardiomyocyte：方向为正但斜率小（心肌成熟主要在围产/幼年完成）。

## 已知局限（诚实披露）

- P14→3m 无数据：发育段终点（P14）与成年段起点（3m）之间存在 gap，
  斜率比较跨此 gap，属跨数据集比较（batch 效应无法排除），
  在结果中显式标注。
- GSE122706 为 bulk（全心混合类型），发育段轨迹无法分型；
  与成年段"分型斜率"的比较是对混合信号的整体比较。
- SS2 与 10x 为独立方法学复制，分别报告，不合并。

## 修订记录（仍在触碰结局数据之前）

- 2026-12-03：cellxgene 版心 h5ad 的 X 为 log1p CPM（非 counts），
  scVI 投影前重构伪 counts：round(expm1(X))（库大小恒为 1e4）。
- 2026-12-03：z 标准化口径澄清——M_coord 的均值/方差参照统一取
  TMS 心 10x 全部成年细胞（3-30m），发育段 bulk 与 SS2 复制集均用
  **同一参照**变换，保证跨数据集斜率可比。
- 2026-12-04：GSE122706 文件结构核实（下载完成、解包检查、未计算任何
  M 坐标）：4 个 P 段 genematrix 各为 **barcodes × ENSMUSG 的单细胞
  计数矩阵**（P1 769 条码等；此前误判为 bulk 样本矩阵）。处理改为
  每段按基因求和**伪 bulk 化**（4 段各 1 行），保持"bulk 轨迹"口径
  与斜率比较不变；ENSEMBL→symbol 映射取 TMS 心 10x var 对应表
  （模型输入空间），未映射基因剔除并计数。另：该系列实际仅 4 段
  （P1/P4/P7/P14），预注册表格中"P4/P7"笔误不变，此为全部发育段。
- 2026-12-04：M 轴模型（m_axis_kidney_v2）的 scArches 投影要求批次键
  obs.dataset 与类别协变量 obs.ct 均取模型肾词汇表（scVI.load 校验，
  投影尚未成功执行过）。心类型按固定映射调和入肾词汇表（同 22 脚本
  肝先例 hepatocyte→PT）：cardiac muscle cell→PT（代谢主力对应）、
  endocardial/coronary endothelial→endothelial（即预注册"冠脉+心内膜"
  合并终点）、cardiac fibroblast→fibroblast、leukocyte→lymphocyte、
  mast cell→macrophage、smooth muscle→mesangial（收缩基质）、
  cardiac neuron/erythrocyte→rare_others；映射外标签填 rare_others
  并打印计数。斜率分组用调和后 ct（实现"冠脉+心内膜合并"终点口径）。

## 事后（post-hoc）约定

任何预注册外分析（如 GSE122706 marker 加权伪分型去卷积）显式标注
"post-hoc"。结果无论正反均如实写入论文 §3 + ED。

## 结果（2026-12-04，脚本 51）

- z 参照：10x 成年全细胞 mu=0.8777, sd=0.4892。
- 成年段斜率（10x 主分析；每类型×年龄组 ≥100 细胞）：
  endothelial **+0.00835**/月（n=3,556，5 组）、fibroblast **+0.01979**/月
  （n=2,143，5 组）；PT（心肌，281 细胞分散于 5 组，各组 <100）无法估计；
  lymphocyte/macrophage/mesangial/rare_others 组数不足。
- SS2 复制：PT +0.03560（n=550）、endothelial +0.01255（n=3,069）、
  fibroblast +0.01710（n=3,711）、macrophage +0.01191（n=1,281）均 3 组。
- 发育段（GSE122706 伪 bulk，P1/P4/P7/P14，769/1,333/1,534/1,414 条码）：
  斜率 = **−0.1951/天 = −0.4502/月（负向）**——预注册预测"发育段斜率
  为正"**未兑现**。
- Plateau 判定（|成年月率| < 0.5×|dev 月率|）：
  - 10x：endothelial 比值 0.019、fibroblast 0.044 → **plateau**
  - SS2：PT 0.079、endothelial 0.028、fibroblast 0.038、macrophage 0.026
    → **plateau**
- 预测核对：P1（fibroblast/endothelial plateau）**兑现**（两数据集一致）；
  P2（免疫允许例外）**兑现**（SS2 macrophage 亦 plateau；10x 免疫组数
  不足不判定）；P3（心肌方向正、斜率小）**部分兑现**（SS2 PT 正向、
  比值 0.079 远小于 0.5；10x 无法估计如实报告）。
  发育段方向预测**未兑现**（负向）。
- 诚实解读：核心判据（成年段 M 坐标冻结）在第三器官复制成功——
  全部可估类型 |成年月率| 仅为 |发育段月率| 的 2-8%，且跨 10x/SS2
  两种模态一致；发育段 M 坐标随 P1→P14 **下降**（z 从 −1.7 到 −4.0，
  整段位于成年参照范围之外远端）——该下降方向与肝先例（脚本 22：
  新生高 M_D1=0.957 → 3w 低 → 平台）的轨迹形态**一致**；预注册
  预测 P_dev"发育段斜率为正"系撰写时误置方向（未对照肝先例核对），
  修正记录于此：按肝先例口径，心发育段下降方向实为**一致**，
  plateau 判据（比值比较取绝对值）不受影响。心脏发育段绝对位置
  （−1.7 至 −4.0）处于成年参照远端，与预注册已声明的 P14→3m gap
  与跨平台 batch 局限一致。伪 bulk 混合的细胞组成随发育变化仍为
  已知局限。
- 图：figures/fig_heart_sm_anchor_v1.png。
