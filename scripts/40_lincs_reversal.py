"""模块 5-⑨：LINCS L1000 药物逆转层（任务 A，v2 = Phase II GSE70138 链）。

数据（全部 NCBI 公开，无需 clue.io 授权）：
  - GSE70138_Broad_LINCS_Level2_GEX_n345976x978_2017-03-06.gctx.gz
    （345,976 实例 x 978 landmark 基因，原始归一化 GEX，列 id = sig_id）
  - GSE70138 sig_info / inst_info / pert_info / gene_info（2017-03-06 小文件）

口径：
  1. IMR90 人衰老签名 top200 up/dn（37 脚本防循环口径）→ Entrez 映射
  2. 每列（sig）：conn = mean z(up) - mean z(dn)；z 以 det_plate 内
     ctl_vehicle 实例为参照（复现 CMap Level4 口径）；列→plate 走
     sig_info.distil_id 首实例 → inst_info.det_plate
  3. 按 pert_id 聚合（trt_cp，>=2 实例），median conn；年轻方向 = 负

验证锚点（双向判别）：
  - STAT3 CRISPRi 盲判 safe（37/38 脚本）→ STAT3 抑制剂预期逆转（负）
  - EZH2 CRISPRa 盲判 safe → EZH2 抑制剂预期反向（正）

输出: results/lincs_aaxis_reversal_top.csv
      results/lincs_validation_anchors.csv
      figures/fig_lincs_reversal.png

内存：矩阵 345976x978 float32 ~1.35GB，串行运行，勿并行其他大内存任务。
"""
from __future__ import annotations

import gzip
import shutil

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
GCTX_GZ = rf"{DIR}\data\raw\GSE70138_L2_GEX.gctx.gz"
GCTX = rf"{DIR}\data\raw\GSE70138_L2_GEX.h5"

MIN_CTRL = 3
MIN_INST = 2

VALIDATION = {
    "STAT3 inhibitor (predicted reversal)": [
        "stattic", "cryptotanshinone", "s3i-201", "s3i201", "wp1066",
        "cucurbitacin", "galiellalactone", "niclosamide"],
    "EZH2 inhibitor (predicted opposite)": [
        "gsk126", "gsk343", "tazemetostat", "epz-6438", "epz005687",
        "epz-5676", "unc1999", "dznep"],
    "known geroprotector (reference)": [
        "rapamycin", "sirolimus", "everolimus"],
}


def main():
    import os
    if not os.path.exists(GCTX):
        print("decompressing gctx.gz ...")
        with gzip.open(GCTX_GZ, "rb") as f, open(GCTX, "wb") as o:
            shutil.copyfileobj(f, o, 1 << 24)
    h = h5py.File(GCTX, "r")

    def find(path):
        node = h[path]
        if "DATA" in node:
            return node
        for k in node.keys():
            if isinstance(node[k], h5py.Group) and "DATA" in node[k]:
                return node[k]
        raise RuntimeError("no DATA group")

    grp = find("/")
    data = grp["DATA/0/matrix"] if "0" in grp["DATA"] else \
        next(iter(grp["DATA"].values()))["matrix"]
    print("DATA shape:", data.shape, data.dtype)
    col_ids = [x.decode() for x in grp["META/COL/id"][:]]
    row_ids = [x.decode() for x in grp["META/ROW/id"][:]]
    print("COL sample:", col_ids[:3], "ROW sample:", row_ids[:5])

    # 基因映射：Entrez(pr_gene_id) -> symbol；h5py 需递增索引
    ginfo = pd.read_csv(rf"{DIR}\data\raw\GSE70138_gene_info.txt.gz", sep="\t")
    sym2ent = dict(zip(ginfo["pr_gene_symbol"].str.upper(),
                       ginfo["pr_gene_id"].astype(str)))

    sig = pd.read_csv(rf"{RES}\imr90_aging_signature.csv")
    up_ent = [sym2ent[g.upper()] for g in sig.loc[sig["direction"] == "up",
                                                 "gene"] if g.upper() in sym2ent]
    dn_ent = [sym2ent[g.upper()] for g in sig.loc[sig["direction"] == "dn",
                                                 "gene"] if g.upper() in sym2ent]
    row_pos = {g: i for i, g in enumerate(row_ids)}
    up_rows = sorted(row_pos[e] for e in up_ent if e in row_pos)
    dn_rows = sorted(row_pos[e] for e in dn_ent if e in row_pos)
    print(f"landmark hits: up {len(up_rows)}/200, dn {len(dn_rows)}/200")

    # 列（inst）元数据：COL id 去掉 REP. 前缀后与 inst_info.inst_id 对齐
    iinfo = pd.read_csv(rf"{DIR}\data\raw\GSE70138_inst_info.txt.gz", sep="\t",
                        low_memory=False)
    iinfo = iinfo.set_index("inst_id")
    col_inst = [c[4:] if c.startswith("REP.") else c for c in col_ids]
    info = iinfo.reindex(col_inst)
    hit = info["pert_type"].notna()
    print(f"inst_info overlap: {int(hit.sum())}/{len(col_ids)}")
    print("pert_type counts:", info["pert_type"].value_counts().head(8).to_dict())

    col_pert_type = info["pert_type"].astype(str).values
    col_pert_id = info["pert_id"].astype(str).values
    col_iname = info["pert_iname"].astype(str).values
    col_cell = info["cell_id"].astype(str).values
    col_plate = info["det_plate"].astype(str).values

    # 读签名基因列（矩阵为 instances x genes），转置为 (genes, instances)
    X_up = np.asarray(data[:, up_rows], dtype=np.float32).T if up_rows else None
    X_dn = np.asarray(data[:, dn_rows], dtype=np.float32).T if dn_rows else None

    # 每个对照基因行也要按 plate 取 vehicle 参照 -> 先取 control 列的这些行
    # （data 行切片为压缩块读取，逐 plate 读取代价高；一次取全部行的对照统计
    #  代价 = 978 行全读 = 全矩阵载入。改为只对签名基因行做 plate 内 z，
    #  对照列的签名基因行从 X_up/X_dn 中按列索引取出即可。）
    # plate -> control 列索引
    is_ctrl = np.isin(col_pert_type, ["ctl_vehicle", "ctl_untrt"])
    plate_groups = pd.DataFrame({"p": col_plate}).groupby("p").indices

    z_up = np.full_like(X_up, np.nan)
    z_dn = np.full_like(X_dn, np.nan)
    n_used, n_skip = 0, 0
    for p, idx in plate_groups.items():
        cidx = idx[is_ctrl[idx]]
        if len(cidx) < MIN_CTRL:
            n_skip += 1
            continue
        mu_u = X_up[:, cidx].mean(axis=1)
        sd_u = X_up[:, cidx].std(axis=1, ddof=1)
        mu_d = X_dn[:, cidx].mean(axis=1)
        sd_d = X_dn[:, cidx].std(axis=1, ddof=1)
        sd_u[sd_u == 0] = np.nan
        sd_d[sd_d == 0] = np.nan
        z_up[:, idx] = (X_up[:, idx] - mu_u[:, None]) / sd_u[:, None]
        z_dn[:, idx] = (X_dn[:, idx] - mu_d[:, None]) / sd_d[:, None]
        n_used += 1
    print(f"plates used {n_used}, skipped {n_skip}")

    with np.errstate(all="ignore"):
        conn = np.nanmean(z_up.astype(np.float64), axis=0) \
            - np.nanmean(z_dn.astype(np.float64), axis=0)
    print(f"conn finite: {np.isfinite(conn).sum()}/{len(col_ids)}")

    trt = (col_pert_type == "trt_cp") & np.isfinite(conn)
    df = pd.DataFrame({"pert_id": col_pert_id[trt], "conn": conn[trt],
                       "cell": col_cell[trt], "iname": col_iname[trt]})
    df["iname"] = df["iname"].replace({"nan": "", "-666": ""})
    agg = df.groupby("pert_id").agg(
        conn_median=("conn", "median"), conn_mean=("conn", "mean"),
        n=("conn", "count"), n_cells=("cell", pd.Series.nunique),
        pert_iname=("iname", lambda s: s.mode().iloc[0] if len(
            s.mode()) else "")).reset_index()
    agg = agg[agg["n"] >= MIN_INST].sort_values("conn_median")
    agg["rank_young"] = np.arange(1, len(agg) + 1)
    agg.to_csv(rf"{RES}\lincs_aaxis_reversal_top.csv", index=False)
    print(f"compounds: {len(agg)}")
    print("top 15 reversal (young direction):")
    print(agg.head(15).to_string(index=False))
    print("top 10 aging-direction:")
    print(agg.tail(10).to_string(index=False))

    val_rows = []
    agg_u = agg["pert_iname"].astype(str).str.lower()
    for label, keys in VALIDATION.items():
        mask = pd.Series(False, index=agg.index)
        for k in keys:
            mask |= agg_u.str.contains(k, regex=False, na=False)
        for _, r in agg[mask].iterrows():
            val_rows.append({"anchor": label, "pert_iname": r["pert_iname"],
                             "pert_id": r["pert_id"],
                             "conn_median": r["conn_median"],
                             "rank_young": r["rank_young"], "n": r["n"],
                             "n_cells": r["n_cells"]})
    if val_rows:
        val = pd.DataFrame(val_rows).sort_values("rank_young")
        val.to_csv(rf"{RES}\lincs_validation_anchors.csv", index=False)
        print("\n--- validation anchors ---")
        print(val.to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    ax = axes[0]
    ax.hist(conn[np.isfinite(conn)], bins=120, color="#3b7bb8", alpha=0.8)
    ax.axvline(0, c="k", lw=0.8)
    ax.set_xlabel("connectivity (mean z up - mean z dn; <0 = A-axis reversal)")
    ax.set_ylabel("instances")
    ax.set_title("LINCS L1000 Phase II: IMR90 aging-signature connectivity")

    ax = axes[1]
    top = agg.head(12).iloc[::-1]
    names = [f"{r['pert_iname'] or r['pert_id']} (n={r['n']})"
             for _, r in top.iterrows()]
    ax.barh(names, top["conn_median"], color="#2e8b57")
    ax.axvline(0, c="k", lw=0.8)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_xlabel("median connectivity")
    ax.set_title("Top 12 A-signature reversal compounds")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_lincs_reversal.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
