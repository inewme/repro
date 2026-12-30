"""M9（审稿 Minor 第 9 条）：LINCS landmark 子集抽样敏感性。

审稿原文（m9）："LINCS 分析中 44/400 签名基因落于 landmark 基因（约 4.4%），
'药理空间收敛于 p38α/JAK' 基于该小子集，请做 landmark 子集抽样敏感性。"

问题实质：LINCS L1000 打分只用了 IMR90 签名 400 基因中落在 978 landmark
上的 44 个（24 up / 20 dn，占 landmark 空间 4.5%），"p38α/MAPK14 抑制剂
4/4 进 top12（超几何 p = 2.2e-6）"是否稳健于这 44 个基因的具体取法。

敏感性设计（全部在冻结口径 scripts/40 上做，plate 内 vehicle z 不变）：
  1. baseline 复算：镜像 scripts/40 → 应复现 lincs_aaxis_reversal_top.csv
     （273 化合物；p38α 4/4 top12；rapalogs 负对照 209/218）。
  2. jackknife：44 个 landmark 签名基因逐一留一（44 次复算）→ 排名漂移范围。
  3. subsample80：无放回随机保留 80%（19 up / 16 dn，B=300，seed=2）→
     "入选哪些基因"的自然抽样敏感性（不缩减有效基因数）。
  4. bootstrap：对 24 up / 20 dn 各有放回重抽（B=500，seed=0）→ 压力测试
     （有放回使有效基因数缩至 ~28/44，属于超出常规抽样噪声的下界情形）；
     记录每次的有效基因数 n_unique_up/dn。
  5. 随机 landmark 零假设：从 978 landmark 中随机抽 24 up + 20 dn
     （B=300，seed=1，方向内无放回）→ 随机 44 基因集能否复现 p38α 收敛；
     经验 p = P(零假设超几何 p ≤ 观测 2.2e-6)。
  说明：论文 Fig7 的 "8/13 MAPK/JAK family" 家族构成未冻结在脚本中，
  本分析聚焦预注册的 p38α 4 化合物集合（scripts/45 冻结）与
  ruxolitinib（JAK1/2）锚点，rapalogs 作方向负对照。

内存：矩阵 345,976×978 float32，逐 plate 标准化后驻留 ~1.35GB；
串行运行，勿并行其他大内存任务。

输出:
  results/m9_sampling_sensitivity.csv       （每次重抽一行）
  results/m9_landmark_anchor_summary.csv    （每锚点一行的汇总）
"""
from __future__ import annotations

import gzip

import h5py
import numpy as np
import pandas as pd
from scipy import stats

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
H5 = rf"{DIR}\data\raw\GSE70138_L2_GEX.h5"
GENE_INFO = rf"{DIR}\data\raw\GSE70138_gene_info.txt.gz"
INST_INFO = rf"{DIR}\data\raw\GSE70138_inst_info.txt.gz"
SIG = rf"{RES}\imr90_aging_signature.csv"
BASE_CSV = rf"{RES}\lincs_aaxis_reversal_top.csv"

MIN_CTRL = 3      # scripts/40 冻结：plate 内 vehicle ≥3 才用
MIN_INST = 2      # 化合物 ≥2 实例
N_BOOT = 500      # bootstrap（有放回）重抽次数
N_SUB = 300       # 无放回 80% 子抽样次数
N_NULL = 300      # 随机 landmark 零假设次数
SEED_BOOT = 0
SEED_SUB = 2
SEED_NULL = 1
TOP_N = 12        # 论文头条口径：p38α 4/4 进 top12

# 预注册锚点（scripts/45 冻结集合）
P38 = {"SB-203580", "doramapimod", "TAK-715", "SB-239063"}
JAK_ANCHOR = {"ruxolitinib"}          # JAK1/2
NEG_CTRL = {"everolimus", "sirolimus"}  # rapalogs，预期 aging 方向（rank 大）


def load_matrix_and_meta():
    """镜像 scripts/40：h5 矩阵 + 实例元数据（REP. 前缀对齐 inst_info）。"""
    h = h5py.File(H5, "r")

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
    n_inst = data.shape[0]
    col_ids = [x.decode() for x in grp["META/COL/id"][:]]
    row_ids = [x.decode() for x in grp["META/ROW/id"][:]]
    print(f"matrix: ({n_inst}, {len(row_ids)})", flush=True)

    ginfo = pd.read_csv(GENE_INFO, sep="\t")
    sym2ent = dict(zip(ginfo["pr_gene_symbol"].astype(str).str.upper(),
                       ginfo["pr_gene_id"].astype(str)))

    sig = pd.read_csv(SIG)
    up_ent = [sym2ent[g.upper()] for g in sig.loc[sig["direction"] == "up",
                                                  "gene"] if g.upper() in sym2ent]
    dn_ent = [sym2ent[g.upper()] for g in sig.loc[sig["direction"] == "dn",
                                                  "gene"] if g.upper() in sym2ent]
    row_pos = {g: i for i, g in enumerate(row_ids)}
    up_rows = sorted(row_pos[e] for e in up_ent if e in row_pos)
    dn_rows = sorted(row_pos[e] for e in dn_ent if e in row_pos)
    print(f"landmark 命中: up {len(up_rows)}/200, dn {len(dn_rows)}/200 "
          f"（合计 {len(up_rows) + len(dn_rows)}/400，"
          f"占 landmark {len(up_rows) + len(dn_rows)}/{len(row_ids)}）",
          flush=True)

    iinfo = pd.read_csv(INST_INFO, sep="\t", low_memory=False).set_index("inst_id")
    col_inst = [c[4:] if c.startswith("REP.") else c for c in col_ids]
    info = iinfo.reindex(col_inst)
    meta = dict(
        pert_type=info["pert_type"].astype(str).values,
        pert_id=info["pert_id"].astype(str).values,
        pert_iname=info["pert_iname"].astype(str).values,
        det_plate=info["det_plate"].astype(str).values,
    )
    return h, data, meta, np.array(up_rows), np.array(dn_rows), n_inst


def build_z(h, data, meta, n_inst) -> np.ndarray:
    """逐 plate 用 vehicle 参照标准化全部 978 基因（float32，~1.35GB）。"""
    is_ctrl = np.isin(meta["pert_type"], ["ctl_vehicle", "ctl_untrt"])
    plate_groups = pd.DataFrame({"p": meta["det_plate"]}) \
        .groupby("p").indices
    Z = np.full((978, n_inst), np.nan, dtype=np.float32)
    n_used = n_skip = 0
    for p, idx in plate_groups.items():
        cidx = idx[is_ctrl[idx]]
        if len(cidx) < MIN_CTRL:
            n_skip += 1
            continue
        idx = np.sort(idx)
        rows = np.asarray(data[idx, :], dtype=np.float32)   # (n_p, 978)
        cmask = is_ctrl[idx]
        mu = rows[cmask].mean(axis=0)
        sd = rows[cmask].std(axis=0, ddof=1)
        sd[sd == 0] = np.nan
        Z[:, idx] = ((rows - mu[None, :]) / sd[None, :]).T
        n_used += 1
    print(f"plates used {n_used}, skipped {n_skip}", flush=True)
    return Z


def gene_mean(Z, rows_idx) -> np.ndarray:
    """基因均值（nan 跳过）→ (n_inst,) float64。"""
    z = Z[rows_idx, :]
    cnt = np.count_nonzero(~np.isnan(z), axis=0)
    with np.errstate(all="ignore"):
        s = np.nansum(z, axis=0, dtype=np.float64)
        mean = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    return mean


class Evaluator:
    """冻结评估宇宙：baseline 用到的 (trt_cp & finite) 实例与化合物分组。"""

    def __init__(self, conn_base, meta, inst_n):
        trt = (meta["pert_type"] == "trt_cp") & np.isfinite(conn_base)
        self.inst_idx = np.where(trt)[0]
        codes, uniq = pd.factorize(meta["pert_id"][self.inst_idx], sort=True)
        self.codes = codes
        self.uniq = uniq                       # code → pert_id（字母序）
        counts = np.bincount(codes)
        self.keep = counts >= MIN_INST
        self.base_med = pd.Series(conn_base[self.inst_idx]) \
            .groupby(codes).median().to_numpy()[self.keep]
        order = np.argsort(self.base_med, kind="stable")
        rank = np.empty(self.keep.sum(), dtype=int)
        rank[order] = np.arange(1, self.keep.sum() + 1)
        self.base_rank = rank
        iname_by_pid = {p: i for p, i in zip(meta["pert_id"], meta["pert_iname"])}
        self.pids = [uniq[c] for c in range(len(uniq)) if self.keep[c]]
        self.inames = [iname_by_pid.get(p, "").replace("nan", "") for p in self.pids]
        self.pos = {p: i for i, p in enumerate(self.pids)}
        self.base_top12 = set(self.pids[i] for i in np.argsort(self.base_med,
                                                               kind="stable")[:TOP_N])

    def run(self, up_idx, dn_idx, Z):
        conn = gene_mean(Z, up_idx) - gene_mean(Z, dn_idx)
        med = pd.Series(conn[self.inst_idx]) \
            .groupby(self.codes).median().to_numpy()[self.keep]
        order = np.argsort(med, kind="stable")
        rank = np.empty(len(med), dtype=int)
        rank[order] = np.arange(1, len(med) + 1)
        p38_pos = [self.pos[p] for p in self.p38_pids]
        k12 = int(sum(1 for i in p38_pos if rank[i] <= TOP_N))
        p_hg = stats.hypergeom.sf(k12 - 1, len(med), len(p38_pos), TOP_N)
        top12 = set(np.array(self.pids)[order[:TOP_N]])
        rho = stats.spearmanr(med, self.base_med).statistic
        out = dict(
            n_p38_top12=k12, hypergeom_p=float(p_hg),
            min_p38_rank=int(min(rank[i] for i in p38_pos)),
            jaccard_top12=len(top12 & self.base_top12)
            / len(top12 | self.base_top12),
            spearman_rank_vs_baseline=float(rho),
            n_compounds=int(len(med)),
            n_unique_up=int(len(set(up_idx))),
            n_unique_dn=int(len(set(dn_idx))),
        )
        for name, pids in [("ruxolitinib", self.rux_pid),
                           ("everolimus", self.ever_pid),
                           ("sirolimus", self.sira_pid)]:
            out[f"rank_{name}"] = int(rank[self.pos[pids]]) if pids else None
        for g, i in zip(sorted(P38), p38_pos):
            out[f"rank_{g}"] = int(rank[i])
        return out

    def anchor_pos(self, p38_pids, rux, ever, sira):
        self.p38_pids = p38_pids
        self.rux_pid, self.ever_pid, self.sira_pid = rux, ever, sira


def find_pid(ev: Evaluator, iname_lower: str) -> str | None:
    for p, n in zip(ev.pids, ev.inames):
        if n.lower() == iname_lower:
            return p
    return None


def main():
    h, data, meta, up_rows, dn_rows, n_inst = load_matrix_and_meta()
    Z = build_z(h, data, meta, n_inst)
    h.close()

    conn_base = gene_mean(Z, up_rows) - gene_mean(Z, dn_rows)
    ev = Evaluator(conn_base, meta, n_inst)

    p38_pids = [find_pid(ev, g.lower()) for g in sorted(P38)]
    assert all(p38_pids), f"p38 锚点未全部命中: {p38_pids}"
    rux = find_pid(ev, "ruxolitinib")
    ever = find_pid(ev, "everolimus")
    sira = find_pid(ev, "sirolimus")
    ev.anchor_pos(p38_pids, rux, ever, sira)
    print(f"锚点 pert_id: p38={p38_pids}, rux={rux}", flush=True)

    # ---- baseline 复算核对（对冻结 CSV）----
    base_out = ev.run(up_rows, dn_rows, Z)
    frozen = pd.read_csv(BASE_CSV)
    m = frozen.set_index("pert_id")
    diffs = []
    for g, pid in zip(sorted(P38), p38_pids):
        f_rank = int(m.loc[pid, "rank_young"])
        f_conn = float(m.loc[pid, "conn_median"])
        my_conn = float(ev.base_med[ev.pos[pid]])
        diffs.append(abs(my_conn - f_conn))
        print(f"  {g}: 冻结 rank={f_rank}, 复算 rank={base_out[f'rank_{g}']}, "
              f"|Δconn|={abs(my_conn - f_conn):.2e}")
    print(f"baseline: p38 top12 {base_out['n_p38_top12']}/4, "
          f"超几何 p={base_out['hypergeom_p']:.2e}, "
          f"ruxolitinib rank={base_out['rank_ruxolitinib']}, "
          f"化合物数={base_out['n_compounds']}, "
          f"max|Δconn|={max(diffs):.2e}", flush=True)

    rows = [dict(analysis="baseline", rep_id=0, left_out_gene="",
                 n_universe=base_out["n_compounds"], **base_out)]

    # ---- jackknife 留一（44 次）----
    n_up, n_dn = len(up_rows), len(dn_rows)
    print(f"\n=== jackknife（{n_up + n_dn} 次）===", flush=True)
    for i, g in enumerate(up_rows):
        b = ev.run(np.delete(up_rows, i), dn_rows, Z)
        rows.append(dict(analysis="jackknife", rep_id=i + 1,
                         left_out_gene=f"up:{g}", n_universe=b["n_compounds"],
                         **b))
    for j, g in enumerate(dn_rows):
        b = ev.run(up_rows, np.delete(dn_rows, j), Z)
        rows.append(dict(analysis="jackknife", rep_id=n_up + j + 1,
                         left_out_gene=f"dn:{g}", n_universe=b["n_compounds"],
                         **b))

    # ---- bootstrap 有放回重抽（B=500, seed=0）----
    print(f"\n=== bootstrap（B={N_BOOT}, seed={SEED_BOOT}）===", flush=True)
    rng = np.random.default_rng(SEED_BOOT)
    for b in range(N_BOOT):
        up_r = rng.choice(up_rows, size=n_up, replace=True)
        dn_r = rng.choice(dn_rows, size=n_dn, replace=True)
        out = ev.run(up_r, dn_r, Z)
        rows.append(dict(analysis="bootstrap", rep_id=b + 1, left_out_gene="",
                         n_universe=out["n_compounds"], **out))
        if (b + 1) % 100 == 0:
            print(f"  bootstrap {b + 1}/{N_BOOT}", flush=True)

    # ---- 无放回 80% 子抽样（B=300, seed=2）----
    print(f"\n=== subsample80（B={N_SUB}, seed={SEED_SUB}）===", flush=True)
    rng3 = np.random.default_rng(SEED_SUB)
    k_up = max(1, int(round(0.8 * n_up)))
    k_dn = max(1, int(round(0.8 * n_dn)))
    for b in range(N_SUB):
        up_s = rng3.choice(up_rows, size=k_up, replace=False)
        dn_s = rng3.choice(dn_rows, size=k_dn, replace=False)
        out = ev.run(up_s, dn_s, Z)
        rows.append(dict(analysis="subsample80", rep_id=b + 1,
                         left_out_gene="",
                         n_universe=out["n_compounds"], **out))
        if (b + 1) % 100 == 0:
            print(f"  subsample80 {b + 1}/{N_SUB}", flush=True)

    # ---- 随机 landmark 零假设（B=300, seed=1）----
    print(f"\n=== null（B={N_NULL}, seed={SEED_NULL}）===", flush=True)
    rng2 = np.random.default_rng(SEED_NULL)
    for b in range(N_NULL):
        up_r = rng2.choice(978, size=n_up, replace=False)
        dn_r = rng2.choice(978, size=n_dn, replace=False)
        out = ev.run(up_r, dn_r, Z)
        rows.append(dict(analysis="null_random", rep_id=b + 1,
                         left_out_gene="", n_universe=out["n_compounds"],
                         **out))
        if (b + 1) % 100 == 0:
            print(f"  null {b + 1}/{N_NULL}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(rf"{RES}\m9_sampling_sensitivity.csv", index=False,
              encoding="utf-8-sig")

    # ---- 汇总表（每锚点一行）----
    boot = df[df["analysis"] == "bootstrap"]
    null = df[df["analysis"] == "null_random"]
    jack = df[df["analysis"] == "jackknife"]
    sub = df[df["analysis"] == "subsample80"]
    obs_p = float(base_out["hypergeom_p"])
    summ = []
    for name in [*sorted(P38), "ruxolitinib", "everolimus", "sirolimus"]:
        col = f"rank_{name}"
        br = boot[col].astype(float)
        jr = jack[col].astype(float)
        nr = null[col].astype(float)
        sr = sub[col].astype(float)
        summ.append(dict(
            anchor=name,
            baseline_rank=int(base_out[col]),
            bootstrap_rank_median=float(br.median()),
            bootstrap_rank_q025=float(br.quantile(0.025)),
            bootstrap_rank_q975=float(br.quantile(0.975)),
            subsample80_rank_median=float(sr.median()),
            subsample80_rank_q025=float(sr.quantile(0.025)),
            subsample80_rank_q975=float(sr.quantile(0.975)),
            jackknife_rank_min=int(jr.min()), jackknife_rank_max=int(jr.max()),
            null_rank_median=float(nr.median()),
            null_top12_freq=float((nr <= TOP_N).mean()),
        ))
    sm = pd.DataFrame(summ)
    sm.to_csv(rf"{RES}\m9_landmark_anchor_summary.csv", index=False,
              encoding="utf-8-sig")

    # ---- 控制台结论 ----
    print("\n=== 汇总 ===")
    print(sm.to_string(index=False))
    print(f"\nbootstrap（有放回，有效基因 up {boot['n_unique_up'].mean():.1f}/24, "
          f"dn {boot['n_unique_dn'].mean():.1f}/20）: "
          f"P(p38 4/4 in top12) = {(boot['n_p38_top12'] == 4).mean():.3f}; "
          f"P(≥3/4) = {(boot['n_p38_top12'] >= 3).mean():.3f}; "
          f"超几何 p 中位 {boot['hypergeom_p'].median():.2e}, "
          f"P(p≤0.05) = {(boot['hypergeom_p'] <= 0.05).mean():.3f}; "
          f"top12 Jaccard 中位 {boot['jaccard_top12'].median():.3f}; "
          f"化合物排名 Spearman 中位 "
          f"{boot['spearman_rank_vs_baseline'].median():.3f}")
    print(f"subsample80（无放回 80%，up {sub['n_unique_up'].iloc[0]}/24, "
          f"dn {sub['n_unique_dn'].iloc[0]}/20）: "
          f"P(p38 4/4 in top12) = {(sub['n_p38_top12'] == 4).mean():.3f}; "
          f"P(≥3/4) = {(sub['n_p38_top12'] >= 3).mean():.3f}; "
          f"超几何 p 中位 {sub['hypergeom_p'].median():.2e}, "
          f"P(p≤0.05) = {(sub['hypergeom_p'] <= 0.05).mean():.3f}; "
          f"top12 Jaccard 中位 {sub['jaccard_top12'].median():.3f}; "
          f"化合物排名 Spearman 中位 "
          f"{sub['spearman_rank_vs_baseline'].median():.3f}")
    print(f"null: p38 top12 均值 {null['n_p38_top12'].mean():.2f}, "
          f"最大 {int(null['n_p38_top12'].max())}; "
          f"P(null p≤观测 {obs_p:.1e}) = "
          f"{(null['hypergeom_p'] <= obs_p).mean():.4f}; "
          f"P(null p38≥2/4 in top12) = "
          f"{(null['n_p38_top12'] >= 2).mean():.4f}")
    print("\n已写出 results/m9_sampling_sensitivity.csv 与 "
          "results/m9_landmark_anchor_summary.csv")


if __name__ == "__main__":
    main()
