# -*- coding: utf-8 -*-
"""task38：预测-验证矩阵整合图（零新数据）。

把 paper_core_numbers.md 全部预注册/框架级预测汇总为一张矩阵图 +
机器可读 CSV：每行 = 一条预测，列 = 构造/干预/机制/外推分层、
关键检验、冻结判据、关键观测数字、判定。
判定色块：支持(绿) / 部分(琥珀) / 证伪-不可判定(红) / 在途(灰)。
诚实原则：负结果（task34② P1、模块3 肾 P1、task35④ 预注册预测未达）
与在途项（task37）一并入图。
"""
import csv
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

DIR = r"D:\code\bioinformatics\repro"

# ---- 矩阵数据（单源；判定与数字均溯源 results/paper_core_numbers.md）----
COLS = ["层", "编号", "预测", "关键检验", "冻结判据→关键观测", "判定"]
ROWS = [
    # 层, 编号, 预测, 关键检验, 判据→观测, 判定
    ["构造", "P1",
     "M（发育-成熟）与 A（衰老）两轴可构造分离，统计与动力学双重独立",
     "模块1-2 肾 TMS；task35① GSE106340 年轻 MEF 全重编程",
     "M-subspace×A 交叉≈1e-16；A held-out rho +0.296 → 全重编程 M 逃逸 0→3.63 z 而 A 轴 |Δ|≤0.05",
     "支持"],
    ["构造", "P2",
     "A 轴重置需要漂移底物（无漂移则不动）",
     "task35① IMR90 OSK 时程（GSE201710）× 年轻 MEF 对照",
     "passage 漂移底物确认（IFN rho .976）→ OSK 复位 IFN -2.13 SD p=2.9e-6；年轻 MEF A 轴平",
     "支持"],
    ["构造", "P3",
     "发育成熟程序单调推进、SM 稳态锚点跨器官冻结",
     "GSE167665 bulk 全寿命（2d-904d）4 组织；SM 锚 肾/肝/心",
     "M 轴 4 组织全正向 rho 0.52-0.73；SM 判据 肝 5/6、心 6/6（双模态）",
     "支持"],
    ["干预", "P4",
     "A 轴复位需 OSKM 级可塑性强度（干预强度梯度）",
     "p16-OSK 鼠 bulk / OSKM 胰腺 bulk / OSKM SVZ sc / rapamycin / EZH2",
     "OSK bulk Stouffer -0.06（无）< OSKM 胰腺 shift 2.00 p=0.032（过冲）< OSKM SVZ 8/9 复位；rapamycin rf≤0.78、EZH2 模式重现不复位",
     "支持"],
    ["干预", "P5",
     "identity_cost<0.5 SD 是首要判据：复位≠安全",
     "GSE224438 SVZ 安全窗；GSE144600 4F 持续诱导 ±Dox",
     "SVZ 8/9 类型复位、7/11 入窗 → 4F 持续 A 轴反上移 +1.29 SD 且 4/4 identity_break（分离干净）",
     "支持"],
    ["干预", "P6",
     "单 TF 因果扰动不足以整体复位 A 轴",
     "task36 Perturb-seq 389 TF 冻结主检验 + 肝 bulk EZH2",
     "hits ΔA median -0.003 vs 全屏 p=0.323（不支持）；EZH2 肝 Δ-0.017 p=0.977；屏幕有检出功效（极差 ±0.059）",
     "支持"],
    ["干预", "P7",
     "『延长寿命』与『复位 A 轴』可分离",
     "ITP 17 化合物 + 8 周短干预 + HSC 终身 CR",
     "唯一显著复位 = rapamycin 终身雌 rf 0.78 p=0.025；15/17 化合物与全部短干预 ns；CR 部分复位（年轻端也压分，如实）",
     "支持"],
    ["机制", "P8",
     "A 轴复位优先作用于 IFN/MHC-II 炎症漂移而非谱系/整体衰老态",
     "GSE224438 通路级；IMR90 人同源轴；血浆蛋白组；LINCS 药物；task36 肝 IFN",
     "IFN Δ p=4.6e-17 → IMR90 IFN rho 0.98/逆转 -2.13 → 血浆 MHC-II z=9.54 q 全显著 → LINCS p38α 4/4 top12 p=2.2e-6 → 肝 IFN -0.315 p=0.042",
     "支持"],
    ["机制", "P9",
     "A 轴与甲基化时钟在队列层面强耦合（原判独立注册系位置错位伪影，修正后反转）",
     "GSE295416 转录-甲基化同批配对（44 脚本）+ task52 正式外部钟（Lu2023 clock1/2/3）",
     "对齐修正：meth_age_score×A_axis ρ=0.831 p=2e-5；正式钟 clock1 ρ=0.827/clock2 0.860/clock3 0.839 全 p<1.4e-4，插补敏感性不变；仅两年龄点，组间分离主导，时钟复位不能默认认证 A 轴复位的推论不再由本队列支持",
     "证伪/不可判定"],
    ["外推", "P10",
     "监督时钟的年龄读出主要是身份/M 载荷",
     "task35④ 62b 敏感性口径（主口径批次警示如实保留）",
     "en_all 0.686 → 去身份 en_morth 0.242（~2/3 为身份载荷）；非监督 A_sig 0.331 且 η²_ct=0.018 反超（预注册 P1/P2 未达，如实）",
     "部分"],
    ["外推", "P11",
     "A 轴读出跨物种/跨模态可移植（组织依赖限定如实）",
     "CXG 人 PFC 髓系 423 供体；GSE291605 全脑；视网膜外测；panorgan bulk core",
     "microglia z=2.93 p=3.4e-3 与 rho 0.727 双队列；retina +0.58 p=0.019 → 肾 P1 未兑现（-0.243/+0.324）、bulk core 组成敏感（4/4 rho 0.87-0.95）",
     "部分"],
    ["外推", "P12",
     "独立组独立模态复现 OSKM A 轴重置且无身份代价",
     "task35② Sun 2024 Nature spatial MERFISH（Kaggle 云端）",
     "冻结判据通过：toward_rejuv 6/8 且 p<0.05 6/8（12/15 方向向年轻）；组成/7 组 marker |Δ|≤0.08 z；鼠层面 n=4v4 功效不足如实",
     "支持"],
    ["外推", "P13",
     "年轻底物 OSKM 短程诱导不应重置 A 轴",
     "task37 GSE188819 年轻胰腺 doxy 7d（Kaggle v5）",
     "冻结判定：Δ=+0.092（老向）p=5.75e-76 → 0.05<|Δ|≤0.15 部分支持：无任何年轻化移动，但超出支持带宽；梯度 WT<OSKM<CER = 扰动/炎症梯度，A_brain 平（−0.0015 ns）",
     "部分"],
    ["外推", "P14",
     "bulk 衰老信号可由细胞组成外推解释（组成 vs 固有分解）",
     "task34② NNLS 解卷积；模块3 肾/肝 ATAC 分解",
     "肝 P1 方向反向证伪（R²=0.79 但 corr -0.685）；肾峰级分解不可判定（同龄对照 3.8× 年龄效应）；肝 ATAC 组成主导、类型内≈0",
     "证伪/不可判定"],
    ["外推", "P15",
     "老年底物 OSKM/SOKM 的 A 轴重置跨组织泛化（脂肪/MSC 谱系独立组复现）",
     "task41 GSE176206 老年×SOKM 2×2 scRNA（Kaggle，预注册）",
     "冻结判定（双谱系一致）：adipo Aged Tg+ vs Tg- Δ=+0.0514（老向）p=7.6e-181 → NO-RESET；msc +0.1554 p≈0 同判；Young 同向（+0.0390/+0.1354）；rep 亚群更高（+0.109/+0.149）；adipo 每条件 n=1 样本 batch 混淆、msc animal 不均衡如实",
     "证伪/不可判定"],
    ["机制", "P16",
     "AD 临床层面 A 轴与病理部分解耦/错位（AD≠A 轴更极端）",
     "task40 GSE174367 snRNA 主锚点 + GSE138852 EC 次锚点（Kaggle，预注册）",
     "三向判读 DECOUPLED（逐细胞类型正负显著各 2/7）；供体层 -0.0086 p=0.111；Control 内 Age rho=0.777 p=0.04；AD 内 Tangle 负向 -0.581 p=0.061（n=11 边缘）；GSE138852 方向一致（oligo -0.0239 p=1.7e-21、astro -0.0131 p=0.03、mg ns）",
     "支持"],
    ["外推", "P17",
     "单周期 OSKM 回落表观年龄且转录 A 轴不重置（测量层分离）",
     "task43 GSE156558 自然老年底物（52-54 周）WGBS 45 样本 3 组织 + 同批胰腺 RNA（Kaggle，预注册）",
     "甲基化 age-axis 重置 SUPPORTED 2/3 组织（脾 R=43.1% p=0.011、肝 R=43.2% p=0.0003、胰 R=26.3% p=0.195 方向一致；分半 CpG spearman 0.9995）；RNA A 轴 NOT-TESTABLE（RPKM index ID 体系不可映射至签名，9/590 命中≈随机；REST 修复链 v9-v11 失败如实）→ 分离判读单侧成立",
     "部分"],
    ["外推", "P18",
     "鼠源 panorgan bulk core 签名在人体多组织随年龄正向漂移（A 轴跨物种保守，组织层级结构限定）",
     "task44 GTEx V8 980 供体 6 年龄档 46 SMTSD 单元（官方 GCS 直链，Kaggle 云端，预注册）",
     "冻结判据通过：正显著 15 / 负显著 5 / 正方向 26/46；脑 11 区全正（9 显著，Hypothalamus .361）、SMTS Brain Stouffer z=10.65；GI 高更新组织一致负（Esoph-Mucosa -.295）如实；批次-年龄关联警示如实。补丁（预注册判据）：批次残差化 ROBUST（正显著 15→16、SUPPORTED 格不变）；GI 负向组成-固有混合——控制 5 组 marker 后偏 rho 全负，Esoph-Mucosa/Colon-Sigmoid 固有为主、Colon-Transverse 以组成为主（上皮/增殖/基质 drop 52-77%），与 bulk core 组成敏感定位（task35③）一致且更细",
     "支持"],
    ["外推", "P19",
     "热量限制（DR）复位小鼠多组织 A 轴：LTDR/STDR 的 A_sig 低于同龄 AL 且长程 ≥ 短程（前瞻预测，判据运行前冻结）",
     "task45 GSE162802 8 组织 bulk Young/Old/LTDR/STDR（eLife 2022，GEO FTP 直链，Kaggle 云端，前瞻预注册）",
     "前瞻证伪：衰老复刻极强（Δ_OY 8/8 全正 +0.04~+0.93）但 DR 不复位——LTDR merged z=-0.554（mean_d=+0.017≈0）、STDR 反老向 mean_d=+0.208（8 组织全正 +0.05~+0.41）；与 P5「复位需要足够干预强度」框架自洽——温和代谢干预不复位组成敏感的 bulk core A 轴",
     "证伪/不可判定"],
    ["外推", "P20",
     "人 MPTR 复刻「复位≠全重编程」：MPTR 使 A 轴落 IMR90 OSK 复位带 [-2.2,-0.3] 而 iPSC 不复位（前瞻预测，判据运行前冻结）",
     "task46 GSE165177 MPTR 3 老年供体配对 bulk（eLife 2022 Gill/Reik，GEO 直链，Kaggle 云端，前瞻预注册）",
     "前瞻证伪（带预判未兑现）：MPTR pooled d=-0.045（供体负向 1/3，每供体 Fib n=1 逐供体 p 结构性 NOT-TESTABLE 如实）；对照平（NC +0.020 / failed -0.025）与 iPSC 不复位（+0.166 ≤0.5）两预测成立——P1「全重编程不复位 A 轴」获独立数据前瞻复刻；exp1 队列 MPTR vs NC -0.195（3/3 负向）。解读：panorgan bulk core（组成敏感轴）不复位而 IFN 专用轴复位（task35① -2.13）——两轴可复位性分离被前瞻区分",
     "证伪/不可判定"],
    ["外推", "P21",
     "恒河猴 30 组织 A 轴随龄正漂移（≥15/30 正方向）且脑区多数正并 ≥1 区显著（第三物种外推，前瞻预测判据先冻结）",
     "task47 Li/Kong 2025 恒河猴 30 组织 17 雌猴 3-27 岁 bulk（figshare 26963386，MIT，Kaggle 云端，前瞻预注册）",
     "部分：泛组织正漂移 26/32（81%）、正显著 14（Adrenal +0.908 / Uterus +0.851 / Thyroid +0.790 / Abdominal aorta +0.753…）→ pred1 成立；脑区 5 区仅 1 区正（Hippocampus +0.132 ns，Frontal_pole -0.376 / 缘上回 -0.374 / Hypothalamus -0.048 / 颞上回 -0.063 全 ns）→ pred2 证伪——跨物种保守限于泛组织漂移层，组织特异方向层不保守（人脑 11 区全正 vs 猴脑不复刻；人 GI 负 vs 猴 GI 正）",
     "部分"],
]

VERDICT_COLOR = {
    "支持": "#2e7d32",
    "部分": "#c98a00",
    "证伪/不可判定": "#b03030",
    "在途": "#616161",
}
VERDICT_BG = {
    "支持": "#e2f0e4",
    "部分": "#fbf1d2",
    "证伪/不可判定": "#f8dfdf",
    "在途": "#e8e8e8",
}
LAYER_BG = {"构造": "#eef3fb", "干预": "#f3eefb", "机制": "#fbf3ec", "外推": "#eef7f5"}

# ---- 写 CSV（机器可读单源）----
csv_path = rf"{DIR}\results\prediction_matrix.csv"
with open(csv_path, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["layer", "pid", "prediction", "evidence", "criterion_observation",
                "verdict"])
    for r in ROWS:
        w.writerow(r)
print("written:", csv_path)

# ---- 画图：发表级矩阵表 ----
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

n = len(ROWS)
row_h = 1.0
fig_h = 1.6 + n * row_h
fig, ax = plt.subplots(figsize=(16.5, fig_h))
ax.set_xlim(0, 100)
ax.set_ylim(0, n * row_h)
ax.axis("off")

# 列宽（百分比）：层 6 / 编号 5 / 预测 26 / 检验 20 / 判据→观测 34 / 判定 9
widths = [6, 5, 26, 20, 34, 9]
xs = [0]
for w_ in widths:
    xs.append(xs[-1] + w_)

wrap_w = [8, 4, 22, 16, 30, 6]

# 表头
HDR = ["层", "编号", "预测", "关键检验", "冻结判据 → 关键观测", "判定"]
ax.add_patch(plt.Rectangle((0, n * row_h), 100, 0.62,
                           facecolor="#1f2d3d", edgecolor="none"))
for j, h in enumerate(HDR):
    ax.text(xs[j] + widths[j] / 2, n * row_h + 0.31, h,
            ha="center", va="center", color="white",
            fontsize=12.5, fontweight="bold")
ax.set_ylim(0, n * row_h + 0.62)

for i, r in enumerate(ROWS):
    layer, pid, pred, ev, obs, vd = r
    y = n - 1 - i  # 自上而下
    base = "#ffffff" if i % 2 == 0 else "#f7f8fa"
    ax.add_patch(plt.Rectangle((0, y), 100, row_h, facecolor=base,
                               edgecolor="#d0d4da", linewidth=0.8))
    # 层底色条 + 判定底色块
    ax.add_patch(plt.Rectangle((xs[0], y), widths[0], row_h,
                               facecolor=LAYER_BG[layer], edgecolor="#d0d4da",
                               linewidth=0.8))
    ax.add_patch(plt.Rectangle((xs[5], y), widths[5], row_h,
                               facecolor=VERDICT_BG[vd], edgecolor="#d0d4da",
                               linewidth=0.8))
    cells = [layer, pid, pred, ev, obs, vd]
    for j, txt in enumerate(cells):
        cx = xs[j] + widths[j] / 2
        if j == 5:
            ax.text(cx, y + row_h / 2, txt, ha="center", va="center",
                    fontsize=11.5, fontweight="bold",
                    color=VERDICT_COLOR[vd])
        elif j in (0, 1):
            ax.text(cx, y + row_h / 2, txt, ha="center", va="center",
                    fontsize=11, fontweight="bold", color="#1f2d3d")
        else:
            wrapped = "\n".join(textwrap.wrap(txt, wrap_w[j]))
            ax.text(cx, y + row_h / 2, wrapped, ha="center", va="center",
                    fontsize=9.3, color="#22303f", linespacing=1.25)

ax.set_title("预测-验证矩阵（SNC 框架：全部预注册/框架级预测的正反判定）",
             fontsize=15.5, fontweight="bold", pad=14, color="#1f2d3d")

# 图例
handles = [plt.Rectangle((0, 0), 1, 1, facecolor=VERDICT_BG[v],
                         edgecolor=VERDICT_COLOR[v])
           for v in ["支持", "部分", "证伪/不可判定", "在途"]]
ax.legend(handles, ["支持（预注册判据通过）", "部分（限定/未达如实标注）",
                     "证伪/不可判定（诚实负结果）", "在途"],
          loc="upper center", bbox_to_anchor=(0.5, -0.012), ncol=4,
          fontsize=10.5, frameon=False)

plt.tight_layout()
out = rf"{DIR}\figures\fig_prediction_matrix.png"
plt.savefig(out, dpi=220, bbox_inches="tight", facecolor="white")
print("written:", out)

# 摘要
from collections import Counter
c = Counter(r[5] for r in ROWS)
print("verdict counts:", dict(c))
