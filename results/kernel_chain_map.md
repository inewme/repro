# Kernel 链映射：论文核心数字 ↔ 公开可复算资产

> 论文（预印本）每个核心数字可指到公开 Kaggle kernel（版本化、
> 可重跑、输出存档 results/）或本地冻结脚本（git 版本化）。
> 公开链接模式：https://www.kaggle.com/code/williamhlq/<slug>

## 前瞻预测卡与跨物种外推（判据运行前冻结，全部 Kaggle 云端）

| 核心数字 | Kernel slug | 输出（results/） |
|---|---|---|
| P18 GTEx 人体年龄梯度（46 单元 rho 全表 / SUPPORTED） | task44-gtex-frozen | gtex_tissue_rhos.csv 等 7 CSV + kaggle_task44_frozen_v4.log |
| P18 批次残差化敏感性 + GI 组成分解 | task44-gtex-patch | gtex_patch_batch_sensitivity.csv / gtex_patch_gi_deconv.csv / gtex_unit_scores.csv.gz |
| P19 DR 前瞻证伪（8 组织 Δ_OY） | task45-dr-frozen | task45_tissue_deltas.csv / task45_verdict.txt |
| P20 人 MPTR 前瞻证伪 + iPSC 锚 | task46-mptr-frozen | task46_deltas.csv / task46_pooled.csv / task46_verdict.txt |
| P21 恒河猴 32 组织（PARTIAL） | task47-macaque-audit（数据解包）→ task47-macaque-frozen | task47_tissue_rhos.csv / task47_verdict.txt |
| T1 独立复现审计（32 组织逐位） | 本地冻结脚本 task50_replication_audit_t1.py | replication_audit_t1.csv |
| T2 GTEx 独立重算（46 单元） | task50-gtex-audit-t2 | task50_gtex_recompute.csv |
| 签名工具化发布 | task50-signature-release | panorgan_core_shell.csv + score_a_axis.py + README.md（kernel output 版本化） |
| 组成反卷积 GTEx（冻结 gate=不可识别；descriptive 脑/GI 同向） | task51-gtex-deconv（v2） | gtex_deconv_summary.csv / gtex_deconv_composition.csv.gz / gtex_deconv_types.csv / gtex_deconv_verdict.txt |
| 组成反卷积猴端（M-D1 SUPPORTED 24/32；本地） | 本地冻结脚本 scripts/64_macaque_deconv.py | macaque_deconv_summary.csv / macaque_deconv_composition.csv + ED_fig13 |

## 外部基准与解释性分析（本地冻结脚本，git 版本化）

| 核心数字 | 脚本 | 输出 |
|---|---|---|
| 外部签名基准（68% 独有 / 非 SASP） | scripts/gen_external_signature_benchmark.py | external_signature_benchmark.csv + MSigDB GMT 留档 |
| 猴脑低功效解构（bootstrap CI / 功效表） | scripts/task49_macaque_brain_probe.py | task49_macaque_brain_probe.csv |
| 正式外部钟桥接（Lu2023 clock1/2/3 × A 轴）+ ⑬位置错位伪影修正（P9 反转 ρ=0.831） | scripts/65_clock_bridge.py + scripts/65b_coupling_corrected.py | clock_bridge_tests.csv / clock_bridge_sample_scores.csv / methylation_pairing_gse295416_corrected.csv + fig_clock_bridge |

## 早期模块（模块 1-3，本地脚本链）

双轴解耦（M -0.557 / A TMS 0.34 / 构造正交 0）、ATAC 调控元件
（模块 3）、肝 ATAC 复刻（GSE328206）由本地编号脚本（scripts/
10-60 系列）实现，预注册文档（results/preregistered_*.md）+
git commit 时间戳构成冻结链。升格方案：如需全链 Kaggle 化，
可将本地脚本逐一转为 kernel（工程量中等，非必需）。

## 预注册文件（判据冻结时间戳 = git log）

- preregistered_gtex_age_gradient.md（P18 + 补丁）
- preregistered_prediction_cards_p19_p20_p21.md（P19/P20/P21）
- 各数据集预注册（GSE328206 肝 ATAC 等）
- 预测矩阵：prediction_matrix.csv（21 行，12支持/5部分/4证伪，
  生成器 gen_prediction_matrix.py 单源）
