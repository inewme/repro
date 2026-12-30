# 预注册：GSE297234 人成纤维细胞 Sendai OSKM 时程（day 0/3/7/10）双轴探索

冻结时间：2026-12-19（仅查看 GEO 样本元数据后、未看表达矩阵前）。

## 数据
GSE297234：人皮肤成纤维细胞 GM00731、GM23815，Sendai OSKM，day 0/3/7/10，共 8 个 10x filtered_feature_bc_matrix.h5。无 young/old 分层；day 0 为同线未处理参照。仅作探索性，不能替代 P23 体内验证。

## 冻结签名与打分
- 同 GSE325735 预注册：A_pan（core up363/dn227）、A_kid（top500 up/dn）、Mmat（m_axis top500）、FIBRO_OWN / PLURI+PROG_EXTRA identity。
- 每个样本读 10x h5 → 全细胞 pseudobulk raw counts → CPM → log1p；与 GSE325735 相同 block-wise z 后计算模块分（人 upper 匹配）。
- 每个细胞系内计算 Δ = 该时点 − day0；报告逐系与跨系均值（n=2 系，描述性，不做强推断）。

## 判读（预注册）
- **安全复位阳性**：day3/7/10 中任一时点 A_pan 或 A_kid Δ<0 且 identity_cost<0.5 SD，Mmat 未向幼稚越界（ΔMmat≥0 或 |ΔMmat|<0.5 SD）。
- **动态独立性阳性（非安全复位）**：Mmat 明显下降（ΔMmat≤−0.5 SD）而 A 不同步年轻向（A Δ≥0 或 |Δ|<0.25 SD），支持“全重编程 M 越界、A 不动”。
- **阴性/不一致**：其他组合如实记录；不因结果改阈值。
