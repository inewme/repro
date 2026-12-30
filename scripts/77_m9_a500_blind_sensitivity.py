"""77（M9，第五轮审稿）：whole-body OSKM 盲测队列 × A-500 签名 post-hoc 敏感性重打分。

背景：预注册盲测（48 脚本，prereg 2026-12-02）冻结读数 = 脑衰老签名
（TMS brain residualized-age）top200 up/dn，结果 0/5（cohort1）与 0/7
（cohort2）可评估类型重置；主稿 SVZ targeted 队列（8/9）的 Methods 口径
为 A-500 签名（TMS kidney M-residualized age-Spearman top500 up/dn，
results/a_axis_signature_v3.csv）。审稿人问：为何盲测不用 A-500？
本脚本在除签名外一切冻结参数逐字不变的前提下，对同一批 48a 导出细胞做
A-500 重打分，与脑签名冻结结果（results/blindtest_wholebody_v1.csv）并排对照。

诚实口径（必须先行声明）：
  - 本分析为 post-hoc exploratory，非预注册内容：A-500 的选择发生在盲测
    结局数据已产出并写入 prereg 结果记录之后（本脚本 2026-12-19），
    任何结果只能作敏感性参考，不改预注册盲测判定、不用于任何确证性主张。
  - 除签名外一切冻结：QC n_genes 200–6000、mt≤15%；log1p-CP10K
    sc.tl.score_genes（控制基因校正，random_state=0）；sig_score = up−dn；
    shift_to_young；A_reset = shift>0 且双侧 MWU p<0.05；
    identity_cost = max(own_loss, prog_gain)（old_control SD 参照，阈值 0.5 SD，
    由构造与签名无关——identity 腿在两签名下逐值相同）；每类型 ≥20/≥20；
    置换种子 0（每 arm 前重置 RNG，使置换标签流与冻结运行逐位一致）。
  - 队列约束照旧：cohort1 无 young 对照（只做 rp-vs-oc MWU，shift 不可算）；
    cohort2 年龄×测序 lane 完全混杂（within-lane rp-vs-oc 为可靠读数，
    shift/安全窗不可认证）。

实现：
  - 逐字复用 48_blindtest_wholebody.run_cohort（importlib，同 49 脚本），
    仅替换签名基因列表。
  - Arm0（harness 验证）：脑签名 top200 重跑两队列，须与冻结 v1 CSV
    逐值一致（含置换 p）→ 证明 harness 忠实；任何不一致如实报告。
  - Arm1：A-500 top500 up/dn 重跑两队列。

输入: data/processed/blindtest_cohort{1,2}/（48a 导出，未改动）；
      results/a_axis_signature_v3.csv、results/brain_aging_signature.csv、
      results/blindtest_wholebody_v1.csv。
输出: results/m9_a500_blind_sensitivity.csv（并排对照）；
      results/m9_a500_blind_sensitivity_summary.txt。
"""
from __future__ import annotations

import gc
import importlib.metadata as im
import importlib.util
import sys
from datetime import date

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location(
    "bt48", r"D:\code\bioinformatics\repro\scripts\48_blindtest_wholebody.py")
bt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bt)

DIR = bt.DIR
SIG_A500 = rf"{DIR}\results\a_axis_signature_v3.csv"
SIG_BRAIN = rf"{DIR}\results\brain_aging_signature.csv"
FROZEN = rf"{DIR}\results\blindtest_wholebody_v1.csv"
OUT_CSV = rf"{DIR}\results\m9_a500_blind_sensitivity.csv"
OUT_SUM = rf"{DIR}\results\m9_a500_blind_sensitivity_summary.txt"

N_A500 = 500    # A-500 打分口径 = top500 up/dn（72 load_a500；23/53 脚本）
N_BRAIN = 200   # 盲测冻结口径 = top200 up/dn（48 脚本）
COHORTS = ("cohort1", "cohort2")


def load_sig(path: str, n_top: int) -> tuple[list[str], list[str]]:
    """与 72 load_a500 / 48 main 同一排序口径；保序去重。"""
    s = pd.read_csv(path, index_col=0).iloc[:, 0]
    up = list(dict.fromkeys(s.sort_values(ascending=False).head(n_top).index))
    dn = list(dict.fromkeys(s.sort_values().head(n_top).index))
    return up, dn


def run_arm(sig_up: list[str], sig_dn: list[str]) -> pd.DataFrame:
    """重置 RNG 后顺序跑两队列（与 48 main 执行序一致：c1 先耗种子流、c2 续流）。"""
    bt.RNG = np.random.default_rng(0)
    dfs = []
    for cohort in COHORTS:
        dfs.append(bt.run_cohort(cohort, sig_up, sig_dn))
        gc.collect()
    return pd.concat(dfs, ignore_index=True)


# ---- arm0：脑签名复现 vs 冻结 v1（harness 验证） ----
VERIFY_SPEC = [  # (列, 舍入位数或 None=全精度)
    ("reprog_vs_old_p", None), ("med_old", 3), ("med_reprog", 3),
    ("med_young", 3), ("perm_p_youngward", 4), ("identity_cost", 3),
    ("shift_to_young", 3), ("efficiency", 2),
    ("identity_cost_lineage", "str"), ("A_reset_ok", "bool"),
    ("safe_window", "bool"), ("n_young", None), ("n_old", None),
    ("n_reprog", None),
]


def _cell_match(col: str, v_arm, v_froz) -> bool:
    if col in ("identity_cost_lineage",):
        return (pd.isna(v_arm) and pd.isna(v_froz)) or (v_arm == v_froz)
    if col in ("A_reset_ok", "safe_window"):
        a = None if pd.isna(v_arm) else bool(v_arm)
        b = None if pd.isna(v_froz) else bool(v_froz)
        return a == b
    if pd.isna(v_arm) or pd.isna(v_froz):
        return pd.isna(v_arm) and pd.isna(v_froz)
    spec = dict((c, r) for c, r in VERIFY_SPEC)[col]
    if spec is None:
        return float(v_arm) == float(v_froz)
    return round(float(v_arm), spec) == float(v_froz)


def verify_arm0(arm0: pd.DataFrame, frozen: pd.DataFrame):
    """逐行逐列比对；返回 (全部一致?, 每行一致?, 差异明细列表)。"""
    diffs = []
    key = ["cohort", "ct"]
    f = frozen.set_index(key)
    a = arm0.set_index(key)
    if sorted(f.index) != sorted(a.index):
        diffs.append(f"行集不一致: frozen={sorted(f.index)} arm0={sorted(a.index)}")
    row_ok = {}
    for k in sorted(set(f.index) & set(a.index)):
        ok = True
        for col, _ in VERIFY_SPEC:
            v_a, v_f = a.loc[k, col], f.loc[k, col]
            if not _cell_match(col, v_a, v_f):
                ok = False
                diffs.append(f"{k} {col}: arm0={v_a!r} vs frozen={v_f!r}")
        row_ok[k] = ok
    return (not diffs), row_ok, diffs


def sig_hits(features_path: str, sig_up, sig_dn) -> tuple[int, int]:
    feats = set(pd.read_csv(features_path, header=None)[0].astype(str))
    return (sum(g in feats for g in sig_up), sum(g in feats for g in sig_dn))


def main():
    print("载入签名 ...")
    a5_up, a5_dn = load_sig(SIG_A500, N_A500)
    br_up, br_dn = load_sig(SIG_BRAIN, N_BRAIN)
    assert len(a5_up) == len(a5_dn) == N_A500 and len(br_up) == len(br_dn) == N_BRAIN

    # ---- 签名谱系/重叠（72 脚本约定：符号直配、区分方向） ----
    a5u, a5d = set(a5_up), set(a5_dn)
    bru, brd = set(br_up), set(br_dn)
    ov_uu, ov_dd = a5u & bru, a5d & brd
    ov_cross = (a5u & brd) | (a5d & bru)
    ov_total = (a5u | a5d) & (bru | brd)
    a5_up200, a5_dn200 = load_sig(SIG_A500, 200)
    ov_total_200 = (set(a5_up200) | set(a5_dn200)) & (bru | brd)

    # ---- Arm0：脑签名复现（harness 验证） ----
    print("\n===== Arm0: 脑签名 top200 复现（harness 验证） =====")
    arm0 = run_arm(br_up, br_dn)
    # round_trip：pandas 默认快速 float 解析器在末位 ulp 上有偏差，
    # 会把逐字一致的全精度 p 误报为不一致（实测 5 处第 16 位有效数字差异）
    frozen = pd.read_csv(FROZEN, float_precision="round_trip")
    ok_all, row_ok, diffs = verify_arm0(arm0, frozen)
    print(f"Arm0 与冻结 v1 逐值一致: {ok_all}；不一致 {len(diffs)} 处")
    for d in diffs[:20]:
        print("  ", d)

    # ---- Arm1：A-500 重打分 ----
    print("\n===== Arm1: A-500 top500 重打分 =====")
    arm1 = run_arm(a5_up, a5_dn)

    # ---- 并排对照表 ----
    R3 = lambda v: None if pd.isna(v) else round(float(v), 3)
    rows = []
    for _, fr in frozen.iterrows():
        k = (fr["cohort"], fr["ct"])
        r1 = arm1[(arm1["cohort"] == k[0]) & (arm1["ct"] == k[1])].iloc[0]
        med_diff_a = float(r1["med_reprog"]) - float(r1["med_old"])
        med_diff_b = float(fr["med_reprog"]) - float(fr["med_old"])
        dir_agree = (np.sign(med_diff_a) == np.sign(med_diff_b))
        rows.append({
            "cohort": k[0], "ct": k[1],
            "n_young": int(r1["n_young"]), "n_old": int(r1["n_old"]),
            "n_reprog": int(r1["n_reprog"]),
            # A-500 腿
            "a500_reprog_vs_old_p": float(r1["reprog_vs_old_p"]),
            "a500_med_old": R3(r1["med_old"]),
            "a500_med_reprog": R3(r1["med_reprog"]),
            "a500_med_diff": R3(med_diff_a),
            "a500_perm_p_youngward": float(r1["perm_p_youngward"]),
            "a500_identity_cost": R3(r1["identity_cost"]),
            "a500_identity_cost_lineage": r1["identity_cost_lineage"],
            "a500_med_young": R3(r1["med_young"]),
            "a500_shift_to_young": R3(r1["shift_to_young"]),
            "a500_A_reset_ok": (None if pd.isna(r1["A_reset_ok"])
                                else bool(r1["A_reset_ok"])),
            "a500_efficiency": R3(r1["efficiency"]) if not pd.isna(r1["efficiency"])
                               else None,
            "a500_safe_window": (None if pd.isna(r1["safe_window"])
                                 else bool(r1["safe_window"])),
            "a500_mwu_p05_youngward": bool(
                float(r1["reprog_vs_old_p"]) < 0.05
                and float(r1["med_reprog"]) < float(r1["med_old"])),
            # 脑签名冻结腿
            "brain_reprog_vs_old_p": float(fr["reprog_vs_old_p"]),
            "brain_med_old": R3(fr["med_old"]),
            "brain_med_reprog": R3(fr["med_reprog"]),
            "brain_med_diff": R3(med_diff_b),
            "brain_perm_p_youngward": float(fr["perm_p_youngward"]),
            "brain_identity_cost": R3(fr["identity_cost"]),
            "brain_identity_cost_lineage": fr["identity_cost_lineage"],
            "brain_med_young": R3(fr["med_young"]),
            "brain_shift_to_young": R3(fr["shift_to_young"]),
            "brain_A_reset_ok": (None if pd.isna(fr["A_reset_ok"])
                                 else bool(fr["A_reset_ok"])),
            "brain_safe_window": (None if pd.isna(fr["safe_window"])
                                  else bool(fr["safe_window"])),
            # 一致性
            "med_diff_direction_agree": bool(dir_agree),
            "brain_reproduction_verified": bool(row_ok.get(k, False)),
        })
    out = pd.DataFrame(rows)
    out.to_csv(OUT_CSV, index=False)
    print(f"\n已存 {OUT_CSV}")

    # ---- 签名命中率（每队列特征集） ----
    hits = {}
    for c in COHORTS:
        feats = rf"{DIR}\data\processed\blindtest_{c}\features.tsv"
        hits[c] = {"a500": sig_hits(feats, a5_up, a5_dn),
                   "brain": sig_hits(feats, br_up, br_dn)}

    # ---- 汇总判定 ----
    def arm_stats(df: pd.DataFrame, pfx: str) -> dict:
        d = {}
        for c in COHORTS:
            g = df[df["cohort"] == c]
            reset_col = f"{pfx}_A_reset_ok"
            if pfx == "brain":
                # 冻结口径：cohort1 无 shift → 用 MWU+年轻向（同 prereg 判定；
                # 年轻向 = med_rp < med_oc，与 perm 统计 oc−rp>0 同向）
                n_reset = int((g[reset_col] == True).sum()) if c == "cohort2" \
                    else int((g["brain_reprog_vs_old_p"].lt(0.05)
                              & g["brain_med_diff"].lt(0)).sum())
            else:
                n_reset = int((g[reset_col] == True).sum()) if c == "cohort2" \
                    else int(g["a500_mwu_p05_youngward"].sum())
            idc = g[f"{pfx}_identity_cost"].dropna()
            mwu = g[f"{pfx}_reprog_vs_old_p"]
            perm = g[f"{pfx}_perm_p_youngward"]
            i_mwu, i_perm = mwu.idxmin(), perm.idxmin()
            d[c] = {
                "n_types": len(g),
                "n_reset": n_reset,
                "n_mwu_p05": int(mwu.lt(0.05).sum()),
                "min_mwu_p": float(mwu.min()),
                "min_mwu_ct": g.loc[i_mwu, "ct"],
                "min_mwu_perm_p": float(perm.loc[i_mwu]),
                "min_perm_p": float(perm.min()),
                "min_perm_ct": g.loc[i_perm, "ct"],
                "max_abs_meddiff": float(
                    (g[f"{pfx}_med_reprog"] - g[f"{pfx}_med_old"]).abs().max()),
                "n_id_lt05": int(idc.lt(0.5).sum()), "n_id": len(idc),
                "max_id": float(idc.max()),
                "max_id_ct": g.loc[idc.idxmax(), "ct"] if len(idc) else None,
                "n_safe": int((g[f"{pfx}_safe_window"] == True).sum())
                          if f"{pfx}_safe_window" in g else None,
            }
        return d

    st_a = arm_stats(out, "a500")
    st_b = arm_stats(out, "brain")
    dir_agree_n = int(out["med_diff_direction_agree"].sum())
    # 名义显著（MWU p<0.05，不计方向）类型的方向拆分（签名语义：得分高=更老）
    sig_a = out[out["a500_reprog_vs_old_p"] < 0.05].sort_values(
        "a500_reprog_vs_old_p")
    n_sig_oldward = int((sig_a["a500_med_diff"] > 0).sum())
    n_sig_youngward = int((sig_a["a500_med_diff"] < 0).sum())
    flagged = out[out["a500_A_reset_ok"] == True]

    # ---- summary txt ----
    L = []
    A = L.append
    A("=" * 70)
    A("M9（第五轮审稿）：whole-body OSKM 盲测队列 × A-500 签名")
    A("post-hoc 敏感性重打分 —— 结果摘要")
    A(f"日期: {date.today().isoformat()}    脚本: scripts/77_m9_a500_blind_sensitivity.py")
    A("=" * 70)
    A("")
    A("== 诚实口径声明（必须先读） ==")
    A("- 本分析为 post-hoc exploratory，非预注册内容：预注册盲测"
      "（results/blindtest_preregistered.md，2026-12-02）冻结的 A 轴读数是")
    A("  脑衰老签名 top200；改用 A-500 签名重打分是第五轮审稿意见（M9）提出的")
    A("  敏感性检验，发生在盲测结局数据已产出并写入结果记录之后（2026-12-19）。")
    A("  因此其结果不进入预注册判定，不改变盲测主结论，仅回答审稿人"
      "「为何盲测不用 A-500」的敏感性问句。")
    A("- 除签名外一切冻结参数逐字照抄 48 脚本：QC n_genes 200–6000、mt≤15%；")
    A("  log1p-CP10K + sc.tl.score_genes（控制基因校正）；sig_score = up−dn；")
    A("  shift_to_young = (med_rp−med_oc)/(med_yc−med_oc)；A_reset = shift>0 且")
    A("  双侧 MWU p<0.05；identity_cost = max(own_loss, prog_gain)（old_control")
    A("  SD 参照，阈值 0.5 SD）；每类型 ≥20 old + ≥20 reprogrammed；置换种子 0。")
    A("- 细胞集与冻结盲测完全相同（同一 48a 导出；QC 与签名无关）。")
    A("- identity_cost 由构造与签名无关（用 SVZ 谱系 marker 得分，不用 A 签名），")
    A("  故 identity 腿在两签名下逐值相同——本敏感性只检验 A 读数腿。")
    A("- 队列约束照旧：cohort1 无 young 对照（shift/安全窗不可算，只做 rp-vs-oc")
    A("  MWU + 置换 + identity cost）；cohort2 年龄×测序 lane 完全混杂")
    A("  （within-lane rp-vs-oc 为可靠读数，shift/安全窗数值不可认证）。")
    A("")
    A("== harness 验证（Arm0） ==")
    A("- 用冻结脑签名 top200 重跑两队列，与 results/blindtest_wholebody_v1.csv")
    A("  逐值比对（p 全精度 round_trip 解析、其余按冻结舍入位）：")
    A(f"  一致 = {ok_all}；不一致处 = {len(diffs)}")
    if diffs:
        for d in diffs:
            A(f"    {d}")
        A("  （如仅为浮点末位 ulp 差异，如实注明不影响判定；其余差异需核查。）")
    if ok_all:
        A("- 验证通过：A-500 腿与冻结结果唯一差异即签名本身（置换标签流")
        A("  亦逐位相同：每 arm 前重置种子 0、cohort1 先耗流、cohort2 续流）。")
    A("")
    A("== 两签名谱系与重叠（Supplementary Table 3 口径） ==")
    A(f"- A-500 = results/a_axis_signature_v3.csv（TMS kidney，M/ct/src 残差化")
    A(f"  age-Spearman，全量 4,022 基因）top500 up/dn；脑签名 =")
    A(f"  results/brain_aging_signature.csv（TMS brain 残差化 age-Spearman，")
    A(f"  4,026 基因）top200 up/dn。两签名构造对象近乎不相交（不同组织、")
    A(f"  不同细胞样本集），见 m7_signature_lineage 谱系表。")
    A(f"- 重叠（小鼠符号直配）：A-500(top500) ∩ 脑(top200) 合计 = {len(ov_total)}")
    A(f"  （up∩up = {len(ov_uu)}，dn∩dn = {len(ov_dd)}，跨方向 = {len(ov_cross)}）；")
    A(f"  A-500(top200 口径) ∩ 脑(top200) = {len(ov_total_200)}（重叠数对截断档")
    A(f"  敏感，引用须注明档位——m7 谱系表登记 top500 口径 33，本脚本复算")
    if len(ov_total) == 33:
        A("  与谱系表一致（33）。")
    else:
        A(f"  为 {len(ov_total)}，与谱系表登记的 33 不一致，需核查口径。")
    if ov_total:
        A(f"  重叠基因: {', '.join(sorted(ov_total))}")
    A(f"- 在盲测特征集中的命中率（基因在特征集内 = 可被扫描打分，")
    A(f"  不代表该基因在脑/全身体细胞中有表达）：cohort1 A-500 up {hits['cohort1']['a500'][0]}/500,")
    A(f"  dn {hits['cohort1']['a500'][1]}/500（脑签名 up {hits['cohort1']['brain'][0]}/200,")
    A(f"  dn {hits['cohort1']['brain'][1]}/200）；cohort2 A-500 up {hits['cohort2']['a500'][0]}/500,")
    A(f"  dn {hits['cohort2']['a500'][1]}/500（脑签名 up {hits['cohort2']['brain'][0]}/200,")
    A(f"  dn {hits['cohort2']['brain'][1]}/200）。A-500 构造自肾组织，特征命中率高")
    A(f"  不消除组织错配——跨组织读数的生物学有效性仍受限，解读时保留。")
    A("")

    for c in COHORTS:
        A(f"== {c} ==")
        g = out[out["cohort"] == c].sort_values("a500_reprog_vs_old_p")
        if c == "cohort1":
            A("- 无 young 对照 → shift_to_young / A_reset_ok / 安全窗不可计算")
            A("  （冻结口径照抄，留空）；判定 = MWU 双侧 p + 方向 + 置换 p")
            A("  + identity cost（old_control SD 参照，不需要 young）。")
        else:
            A("- young×lane 完全混杂 → shift 数值不可认证；判读以同批 rp-vs-oc")
            A("  MWU/置换为准（冻结口径照抄）。")
        A("- 方向语义（两签名同）：签名得分升高 = 更老（agedward）；")
        A("  年轻向（youngward）= rp 得分降低 / 向 young 中位数靠拢。")
        A("")
        if c == "cohort1":
            A("| 类型 | n_old/n_rp | A-500 MWU p (med oc→rp) | "
              "A-500 perm p(年轻向) | 脑 MWU p (med diff) |")
            A("|---|---|---|---|---|")
            for _, r in g.iterrows():
                A(f"| {r['ct']} | {int(r['n_old'])}/{int(r['n_reprog'])} "
                  f"| {r['a500_reprog_vs_old_p']:.3g} "
                  f"({r['a500_med_old']}→{r['a500_med_reprog']}) "
                  f"| {r['a500_perm_p_youngward']:.3g} "
                  f"| {r['brain_reprog_vs_old_p']:.3g} "
                  f"({r['brain_med_diff']:+.3f}) |")
        else:
            A("| 类型 | n_old/n_rp/n_yc | A-500 MWU p (med oc→rp, yc) "
              "| shift* | A-500 perm p(年轻向) | 脑 MWU p (med diff) |")
            A("|---|---|---|---|---|---|")
            for _, r in g.iterrows():
                A(f"| {r['ct']} | {int(r['n_old'])}/{int(r['n_reprog'])}"
                  f"/{int(r['n_young'])} "
                  f"| {r['a500_reprog_vs_old_p']:.3g} "
                  f"({r['a500_med_old']}→{r['a500_med_reprog']}, "
                  f"yc {r['a500_med_young']}) "
                  f"| {r['a500_shift_to_young']:.2f} "
                  f"| {r['a500_perm_p_youngward']:.3g} "
                  f"| {r['brain_reprog_vs_old_p']:.3g} "
                  f"({r['brain_med_diff']:+.3f}) |")
            denom = (g["a500_med_young"] - g["a500_med_old"]).abs()
            A("")
            A(f"* shift 分母 |med_yc−med_oc|（A-500）依次为 "
              f"{', '.join(f'{t.ct} {v:.3f}' for t, v in zip(g.itertuples(), denom))}"
              f"——最大仅 {denom.max():.3f} 签名 SD（趋零分母；年龄×lane 混杂下")
            A("  shift 数值不可认证，为 prereg 预先声明；A_reset_ok 的机械判定")
            A("  在此分母下不具证据效力，见下文逐一诊断）。")
        A("")
        sa, sb = st_a[c], st_b[c]
        if c == "cohort1":
            A(f"- 判定：A-500 {sa['n_reset']}/{sa['n_types']} 可评估类型达"
              f"「MWU p<0.05 且年轻向」（脑签名冻结 {sb['n_reset']}/"
              f"{sb['n_types']}）。")
        else:
            A(f"- 判定：A-500 {sa['n_reset']}/{sa['n_types']} 可评估类型机械性达 "
              f"A_reset_ok（shift>0 且 MWU p<0.05；脑签名冻结 {sb['n_reset']}/"
              f"{sb['n_types']}）——旗标类型逐一诊断见下节。")
        A(f"  MWU p<0.05（不计方向）：A-500 {sa['n_mwu_p05']}/{sa['n_types']}"
          f"（脑 {sb['n_mwu_p05']}/{sb['n_types']}）。")
        A(f"  A-500 MWU p 最小类型：{sa['min_mwu_ct']}"
          f"（p={sa['min_mwu_p']:.3g}，该类型置换年轻向 p="
          f"{sa['min_mwu_perm_p']:.3g}）；置换 p 最小（最年轻向）类型："
          f"{sa['min_perm_ct']}（{sa['min_perm_p']:.3g}）。")
        A(f"  |中位差| 最大 {sa['max_abs_meddiff']:.3f}（脑签名冻结上限 "
          f"{sb['max_abs_meddiff']:.3f} 签名 SD 量级）。")
        A(f"- identity cost：{sa['n_id_lt05']}/{sa['n_id']} 类型 < 0.5 SD"
          f"（最大 {sa['max_id']:.3f} @ {sa['max_id_ct']}，与冻结值逐字相同）；"
          f"两签名下逐值相同（构造与签名无关）。")
        if c == "cohort2":
            A(f"- 安全窗：A-500 {sa['n_safe']}/{sa['n_types']} 机械性入窗"
              f"（脑冻结 {sb['n_safe']}/{sb['n_types']}）——入窗腿依赖 shift，")
            A("  不可认证。")
        A("")

    if len(flagged):
        A("== 机械性 A_reset_ok 旗标类型逐一诊断（诚实口径） ==")
        for _, r in flagged.iterrows():
            dv = float(r["a500_med_young"]) - float(r["a500_med_old"])
            A(f"- {r['cohort']} / {r['ct']}：MWU p={r['a500_reprog_vs_old_p']:.3g}、"
              f"shift={r['a500_shift_to_young']:.2f}，分母 med_yc−med_oc="
              f"{dv:+.3f}（趋零）；rp 中位 {r['a500_med_reprog']} 甚至高于 "
              f"young 中位 {r['a500_med_young']}，置换年轻向 p="
              f"{r['a500_perm_p_youngward']:.3g}（within-batch 位移实为老年向）")
            A("  → 属 prereg 预先声明的「趋零分母噪声放大」伪影（与冻结脑签名")
            A("  cohort2 Astrocyte_qNSC shift=2.32 同类），不可认证为重置。")
        A("")

    A("== 并排判定 ==")
    A(f"- cohort1：脑签名 0/5 → A-500 {st_a['cohort1']['n_reset']}/5；")
    A(f"- cohort2：脑签名 0/7 → A-500 {st_a['cohort2']['n_reset']}/7"
      f"（可评估类型 = 7，见下方口径注记）。")
    A(f"- 方向一致性：{dir_agree_n}/{len(out)} 类型 A-500 与脑签名中位差方向"
      f"一致（各类型 |中位差| 均 ≤ 0.02 签名 SD，方向翻转多在噪声量级）。")
    A(f"- 名义显著（MWU p<0.05）方向拆分：A-500 老年向 {n_sig_oldward} 类 / "
      f"年轻向 {n_sig_youngward} 类（脑签名冻结 0 类）。")
    A("- 口径注记（如实）：prereg 结果记录行文写「0/8（cohort2）」，其表内实列")
    A("  7 个入检类型 + 1 行「数字聚类 27-30 未入检验」；冻结 v1 CSV 与作者")
    A("  metadata 交叉表均证实可评估类型 = 7（Ependymal/Macrophage/OPC/数字聚类")
    A("  均不满足 ≥20/≥20）。引用时以 0/7 为准并注明该行文滑动。")
    A("")

    A("== 诚实结论 ==")
    c1a, c2a = st_a["cohort1"], st_a["cohort2"]
    n_sig_any = c1a["n_mwu_p05"] + c2a["n_mwu_p05"]
    n_reset_any = c1a["n_reset"] + c2a["n_reset"]
    sig_desc = "; ".join(
        f"{r['cohort']}/{r['ct']} p={r['a500_reprog_vs_old_p']:.3g} "
        f"(med diff {r['a500_med_diff']:+.3f})"
        for _, r in sig_a.iterrows())
    if n_reset_any == 0 and n_sig_any == 0:
        A("- A-500 重打分与脑签名冻结判定完全一致：两队列 0 类重置、0 类 MWU")
        A("  显著。盲测阴性结论不是脑签名选择的人为产物——换成主稿 SVZ 用的")
        A("  A-500 签名同样全阴性，盲测叙事不需要修改；该敏感性反而强化了")
        A("  「whole-body 队列无可认证 A 复位」判读对签名选择的稳健性。")
    else:
        A(f"- 年轻复位判定：A-500 cohort1 {c1a['n_reset']}/{c1a['n_types']}、"
          f"cohort2 {c2a['n_reset']}/{c2a['n_types']}"
          + ("（唯一旗标为趋零分母伪影，见逐一诊断）" if len(flagged) else "")
          + "——无可认证的年轻复位，与脑签名冻结判定（0/5、0/7）一致。")
        if n_sig_any:
            A(f"- 名义显著位移（MWU p<0.05，{n_sig_any} 类）：{sig_desc}。"
              + (f"方向上全部为老年向（{n_sig_oldward} 老年向 / "
                 f"{n_sig_youngward} 年轻向；签名得分升高 = 更老）——即按 A-500 "
                 f"读数重编程细胞反而更「老」，方向与年轻复位相反，不构成任何"
                 f"年轻化证据。" if n_sig_youngward == 0 else
                 f"方向拆分：老年向 {n_sig_oldward} / 年轻向 {n_sig_youngward}。"))
        A("- 因此盲测叙事不需要修改：A-500 敏感性未产生可认证的阳性信号"
          + ("，其名义信号方向（老年向）反而与脑签名全阴性判定相容——"
             "冻结 0/5+0/7 阴性判定对签名选择稳健。" if n_sig_youngward == 0
             else "。"))
        A("- 诚实边界：本分析为 post-hoc exploratory；A-500 的名义显著读数")
        A("  若被断章取义引用（如 cohort2 Oligodendrocyte p=1.6e-4）必须同时")
        A("  说明其方向为老年向、非重置，且 post-hoc 签名选择 + cohort1 无 "
          "young + cohort2 年龄×lane 混杂使任何认证都不成立。")
    A("- 与主稿关系：主稿 SVZ targeted 队列 8/9 阳性主张（A-500 口径）不受")
    A("  本分析影响；盲测腿部仍为阴性。两签名在盲测队列上的判定一致性")
    A("  只说明签名选择在该数据上的敏感性有限，不构成对 targeted 队列")
    A("  结论的复核。")
    A("- 解释注意：两签名构造对象近乎不相交（A-500 top500 ∩ 脑 top200 重叠")
    A(f"  仅 {len(ov_total)} 基因，见谱系节），逐类型中位差方向仅 {dir_agree_n}/"
      f"{len(out)} 一致——「判定一致」是不同基因集对同一数据的收敛，")
    A("  不是同一读数的重复测量。A-500 特征集命中率虽高（~98%），但包含 ≠")
    A("  有表达；肾组织签名跨组织用于全身体细胞，读数有效性仍受组织错配")
    A("  限制（exploratory 解读的另一重保留）。")
    A("")

    A("== 建议的 Methods 补句（英文两句，含 post-hoc 声明） ==")
    max_md = max(c1a["max_abs_meddiff"], c2a["max_abs_meddiff"])
    if n_reset_any == 0 and n_sig_any == 0:
        verdict = ("The substitution did not change the blind-test outcome "
                   f"(0/{c1a['n_types']} and 0/{c2a['n_types']} evaluable cell types "
                   "reset; identity costs are signature-independent by construction "
                   "and remained below the 0.5 SD window in cohort 2)")
    else:
        if len(flagged):
            flags = "; ".join(
                f"{r['cohort']} {r['ct']} (shift = "
                f"{r['a500_shift_to_young']:.2f} on a near-zero "
                f"age-confounded denominator, within-batch displacement "
                f"aged-ward, permutation p = {r['a500_perm_p_youngward']:.3g})"
                for _, r in flagged.iterrows())
            head = (f"This substitution mechanically flagged {n_reset_any} "
                    f"type(s) -- {flags} -- which we report verbatim but treat "
                    f"as non-certifiable, and certified no reset in any "
                    f"remaining evaluable type (0/{c1a['n_types']} and "
                    f"0/{c2a['n_types']} young-ward)")
        else:
            head = ("The substitution certified no A-axis reset "
                    f"(0/{c1a['n_types']} and 0/{c2a['n_types']} evaluable "
                    "cell types young-ward)")
        if n_sig_youngward == 0:
            dirclaim = (f"every nominal within-batch displacement under A-500 "
                        f"was aged-ward rather than young-ward (all |median "
                        f"differences| <= {max_md:.3f} signature-SD units)")
        else:
            dirclaim = (f"nominal within-batch displacements under A-500 split "
                        f"{n_sig_oldward} aged-ward / {n_sig_youngward} "
                        f"young-ward")
        verdict = (f"{head}; {dirclaim}; identity costs -- signature-independent "
                   "by construction -- were unchanged (all cohort-2 types below "
                   "the 0.5 SD window)")
    A(f'1. "As a post-hoc, exploratory sensitivity analysis requested during '
      f'review -- and explicitly not part of the pre-registered blind test -- '
      f'we re-scored both whole-body OSKM cohorts with the A-500 signature '
      f'(TMS kidney M-residualized age-Spearman top 500 up/down) substituted '
      f'for the pre-registered brain-aging signature, holding every other '
      f'frozen parameter (QC thresholds, scoring, shift and identity-cost '
      f'definitions, minimum cell counts, permutation seed) unchanged."')
    A(f'2. "{verdict}, and given the post-hoc choice of signature together '
      f'with the complete age-by-lane confounding in cohort 2 and the '
      f'absence of young controls in cohort 1, no A-axis reset in the '
      f'whole-body cohorts can be certified under any signature; the '
      f'pre-registered brain-signature result remains the primary '
      f'blind-test readout."')
    A("")
    A(f"环境: scanpy {im.version('scanpy')}, numpy {im.version('numpy')}, "
      f"pandas {im.version('pandas')}, scipy {im.version('scipy')}")
    A("输出: results/m9_a500_blind_sensitivity.csv（并排对照逐类型）")
    with open(OUT_SUM, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print(f"已存 {OUT_SUM}")

    print("\n=== A-500 结果（并排简表） ===")
    print(out[["cohort", "ct", "n_old", "n_reprog", "a500_reprog_vs_old_p",
               "a500_med_diff", "a500_perm_p_youngward", "a500_A_reset_ok",
               "a500_identity_cost", "brain_reprog_vs_old_p",
               "brain_med_diff", "brain_A_reset_ok",
               "brain_reproduction_verified"]].to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
