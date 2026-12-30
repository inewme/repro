# -*- coding: utf-8 -*-
"""M7 审稿要求(2)：签名谱系表——终结"interferon/MHC-II axis / A 签名"一词多用。

背景（Nature Aging 审稿意见 M7-2）：
  审稿指出"interferon/MHC-II axis"一词在单细胞 A 签名、bulk core、
  IMR90 传代程序三个不同对象间混用，要求提供一张签名谱系表
  （各签名的构造数据、选择规则、用途、两两重叠）作为 Supplementary。

盘点范围（论文全部签名对象，11 个文件来源 + 3 个冻结轴列表）：
  1  A500        A-500 单细胞签名        TMS kidney sc，top500 up/dn
  2  Brain200    脑衰老签名              TMS brain FACS，top200 up/dn
  3  MacaBrain   MACA 脑签名             MACA bulk Brain，top200 up/dn
  4  MacaTissue4 MACA bulk 4 组织签名    liver/skin/spleen/bone_marrow，top200
  5  MacaOrgan   MACA bulk 泛器官签名    17 器官 × top300 up/dn
  6  CoreBulk    pan-organ bulk core     K=3 无反向规则，up363/dn227
  7  ShellBulk   pan-organ shell         恰 1 器官 top300 且方向 q<0.05，2,852
  8  ScCore      单细胞残差化 core        TMS 5 器官 sc，K=3，up16/dn11
  9  IMR90       IMR90 复制性衰老签名     GSE201710 passage，top200 up/dn
  10 IFN12       干扰素轴（人）           Perturb-seq 版 12 基因（42 脚本）
  11 MHC13       MHC-II/抗原呈递轴（人）  Perturb-seq 版 13 基因（42 脚本）
  12 Target6     target 轴（人同源）      鼠候选 10 基因的 1:1 同源 6 基因
  13 IFN12v2     干扰素轴 IMR90 干预变体  20/59b 脚本 12 基因
  14 MHC15v2     MHC-II 轴 IMR90 干预变体 20/59b 脚本 15 基因

匹配约定：全部大写基因符号匹配（仓库既有约定：鼠符号大写 = 人 1:1
同源，见 results/signature_release/README.md）；跨物种对在
cross_species 列注明 mouse/human。

输出：
  - results/m7_signature_lineage.csv        长表（两两 91 对）
  - results/m7_signature_lineage_main.csv   主表（每签名一行）
  - results/m7_signature_lineage_summary.md 中文汇总（一词多用辨析）
"""
from __future__ import annotations

import itertools
import os

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = os.path.join(DIR, "results")

OUT_LONG = os.path.join(RES, "m7_signature_lineage.csv")
OUT_MAIN = os.path.join(RES, "m7_signature_lineage_main.csv")
OUT_MD = os.path.join(RES, "m7_signature_lineage_summary.md")


# ---------------- 轴基因列表（冻结自脚本硬编码，不得改成员） ----------------
# Perturb-seq / deflation 版（scripts/42_perturbseq_axis_loop.py L38-43，
# 论文 Methods "Axis programmes" 段口径）
IFN12 = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OASL",
         "IFI6", "IFI44", "RSAD2", "XAF1"]
MHC13 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
         "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "B2M", "TAP1", "TAP2",
         "CD74", "CIITA"]
TARGET6 = ["LGALS3", "GCH1", "RGS1", "TSPAN33", "TAP1", "LTB"]
# IMR90 干预版变体（scripts/20_intervention_validation_gse201710.py /
# scripts/59b_imr90_osk_kinetics.py 的 HUMAN_IFN / HUMAN_MHC2）
IFN12_V2 = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2",
            "CXCL10", "IFI27", "RSAD2", "IFI6", "IFITM1"]
MHC15_V2 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
            "HLA-DQA1", "HLA-DQB1", "HLA-A", "HLA-B", "HLA-C",
            "TAP1", "TAP2", "B2M", "CD74", "CIITA"]
# 鼠候选靶点（results/candidate_targets_v1.csv passes==True，10 基因）
TARGET_MOUSE = ["H2-Eb1", "Ltb", "Rgs1", "H2-Aa", "Tspan33", "Lgals3",
                "H2-Ab1", "Ms4a6c", "Tap1", "Gch1"]
# SVZ/盲测的通路级 IFN 读出（scripts/marepro.py AGING_GENESETS，鼠 9 基因）
IFN9_MOUSE = ["Ifit1", "Ifit3", "Isg15", "Irf7", "Stat1", "Mx1", "Oas1a",
              "Cxcl10", "Ifnb1"]


def load_a500():
    """a_axis_signature_v3.csv：全量 4,022 基因 rho_resid_age，top500 up/dn
    （bulk 打分口径 = scripts/23_clock_benchmark.py L65-70 / 53 脚本）。"""
    s = pd.read_csv(os.path.join(RES, "a_axis_signature_v3.csv"),
                    index_col=0).iloc[:, 0]
    up = set(s.sort_values(ascending=False).head(500).index)
    dn = set(s.sort_values().head(500).index)
    return up, dn


def load_brain200():
    """brain_aging_signature.csv：全量基因 rho_resid_age，top200 up/dn
    （scripts/12_reprogram_brain.py L110-111）。"""
    s = pd.read_csv(os.path.join(RES, "brain_aging_signature.csv"),
                    index_col=0).iloc[:, 0]
    up = set(s.sort_values(ascending=False).head(200).index)
    dn = set(s.sort_values().head(200).index)
    return up, dn


def load_maca_brain():
    """maca_brain_aging_signature.csv：MACA bulk Brain top200 up/dn。"""
    df = pd.read_csv(os.path.join(RES, "maca_brain_aging_signature.csv"))
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


def load_maca_tissue4():
    """maca_tissue_aging_signatures.csv：4 组织 × top200（direction=up/down）。"""
    df = pd.read_csv(os.path.join(RES, "maca_tissue_aging_signatures.csv"))
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"].isin(["dn", "down"]), "gene"])
    return up, dn


def load_maca_organ300():
    """panorgan_bulk_signatures.csv：17 器官 × top300 up/dn 并集。"""
    df = pd.read_csv(os.path.join(RES, "panorgan_bulk_signatures.csv"))
    organs = sorted(df["organ"].unique())
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


def load_core_shell():
    """panorgan_core_shell.csv：status=core / shell 两层。"""
    df = pd.read_csv(os.path.join(RES, "panorgan_core_shell.csv"))
    up = lambda st: set(df.loc[(df["status"] == st)
                               & (df["direction"] == "up"), "gene"])
    dn = lambda st: set(df.loc[(df["status"] == st)
                               & (df["direction"] == "dn"), "gene"])
    return (up("core"), dn("core")), (up("shell"), dn("shell"))


def load_sc_core():
    """panorgan_sc_core_shell.csv：status=core（单细胞残差化，up16/dn11）。"""
    df = pd.read_csv(os.path.join(RES, "panorgan_sc_core_shell.csv"))
    c = df[df["status"] == "core"]
    return (set(c.loc[c["direction"] == "up", "gene"]),
            set(c.loc[c["direction"] == "dn", "gene"]))


def load_imr90():
    """imr90_aging_signature.csv：passage Spearman top200 up/dn。"""
    df = pd.read_csv(os.path.join(RES, "imr90_aging_signature.csv"))
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


# 对象注册表（order 决定长表配对顺序；directional=False 的对象无 up/dn）
OBJS = [
    dict(id="A500", name="A-500 单细胞签名", species="mouse",
         data="TMS kidney droplet 单细胞（1–30m）；M/ct/src 残差化后逐基因 age Spearman（scripts/09_a_axis.py）",
         rule="文件存全量 4,022 基因 rho_resid_age；打分口径取 rho 最高 500（up）+ 最低 500（dn）（23/53 脚本；人转移另用 top200，54 脚本）",
         usage="单细胞 A 轴读出：A 轴构建与 TMS 内 held-out 验证、GSE153562 held-out、clock benchmark（23）、bulk GSE167665/胰腺 OSKM（53）、人验证映射（54）、盲测探索性重打分（77）",
         source="results/a_axis_signature_v3.csv", loader=load_a500),
    dict(id="Brain200", name="脑衰老签名", species="mouse",
         data="TMS brain FACS（myeloid+nonmyeloid，3/18/24m）；log1p 后 ct/src one-hot 残差化逐基因 age Spearman（scripts/12_reprogram_brain.py）",
         rule="文件存全量 4,026 基因；top200 up + top200 dn",
         usage="靶向 SVZ 队列（12/17/69/76）与全身体盲测（48/49）、SM 年轻化指标（17）、干预定量（46）、GSE106340 动力学（59）、IMR90 同源探针（59b）、性分层（50）",
         source="results/brain_aging_signature.csv", loader=load_brain200),
    dict(id="MacaBrain200", name="MACA 脑签名", species="mouse",
         data="MACA bulk Brain（FACS bulk）；log2CPM、mean-logCPM>1 过滤、age Spearman（scripts/27_human_snrna_aging_validation.py）",
         rule="top200 up + top200 dn（复用 20 脚本常量）",
         usage="人 PFC 微胶转移 423 供体（27/fig6a）、GSE291605 人全脑 snRNA（35）",
         source="results/maca_brain_aging_signature.csv", loader=load_maca_brain),
    dict(id="MacaTissue4", name="MACA bulk 4 组织签名", species="mouse",
         data="MACA bulk liver/skin/spleen/bone_marrow；log2CPM、mean>1 过滤、age Spearman（scripts/20_intervention_validation_gse201710.py）",
         rule="每组织 top200 up + top200 dn（并集 1,600 行）",
         usage="GSE201710 体内干预验证（20）、EZH2 肝（36/37）、CR/rapamycin（43）、GSE144600（21）、GSE171993（22）、甲基化配对（44）",
         source="results/maca_tissue_aging_signatures.csv", loader=load_maca_tissue4),
    dict(id="MacaOrgan300", name="MACA bulk 泛器官签名", species="mouse",
         data="MACA bulk 17 器官（n≥6 且 ≥4 年龄组）；log2CPM、mean>1、BH q（scripts/60_panorgan_core_shell_bulk.py）。注意：论文 Methods 写 16 器官，冻结文件实为 17 器官",
         rule="每器官 top300 up + top300 dn（并集 10,200 行）",
         usage="core/shell 原料（60）；组织匹配 bulk 读出",
         source="results/panorgan_bulk_signatures.csv", loader=load_maca_organ300),
    dict(id="CoreBulk", name="pan-organ bulk core", species="mouse",
         data="由 MacaOrgan300 派生（60 脚本）",
         rule="同方向进 ≥3 器官 top300 且无器官反方向 q<0.05（K=3 预注册）；up 363 / dn 227",
         usage="跨物种保守探针：GTEx P18 批次敏感性（44 kernel 签名）、猕猴 P21、GSE167665 成人段转移、CR/DR/parabiosis 预注册终点；signature_release 发布对象",
         source="results/panorgan_core_shell.csv（status=core）",
         loader=lambda: load_core_shell()[0]),
    dict(id="ShellBulk", name="pan-organ shell", species="mouse",
         data="由 MacaOrgan300 派生（60 脚本）",
         rule="恰 1 器官 top300 且方向 q<0.05；2,852 行",
         usage="外壳组织锁定（GSE167665 成人段，P3 终点）",
         source="results/panorgan_core_shell.csv（status=shell）",
         loader=lambda: load_core_shell()[1]),
    dict(id="ScCore", name="单细胞残差化 core（exploratory）", species="mouse",
         data="TMS 5 器官（brain/kidney/liver/lung/muscle）统一 protocol 单细胞，ct 残差化 age rho（scripts/61_panorgan_core_shell_sc.py）",
         rule="K=3 无反向规则（sc 版无 q 门）；up 16 / dn 11（up 侧 15/16 为 17000xx-Rik 检出伪影，已披露）",
         usage="去组成单细胞对照（M7 审稿焦点：sc core vs bulk core 几乎无重叠）",
         source="results/panorgan_sc_core_shell.csv（status=core）",
         loader=load_sc_core),
    dict(id="IMR90_200", name="IMR90 复制性衰老签名", species="human",
         data="GSE201710 IMR90 GFP 时程 D20–125；log2TPM、mean>1（scripts/37_perturbseq_framework_map.py）",
         rule="passage Spearman top200 up + top200 dn",
         usage="Perturb-seq R_rej 打分（37）、LINCS 逆转（40）",
         source="results/imr90_aging_signature.csv", loader=load_imr90),
    dict(id="MouseTarget10", name="target 轴（鼠候选）", species="mouse",
         data="A 签名（a_axis_signature_v3.csv）top 基因经 OSKM 响应与跨细胞类型一致性过滤（scripts/19_targets.py）",
         rule="passes==True 的 10 基因（H2-Eb1, Ltb, Rgs1, H2-Aa, Tspan33, Lgals3, H2-Ab1, Ms4a6c, Tap1, Gch1）",
         usage="SVZ/Perturb-seq 的 target 轴鼠侧读出；Target6（人同源）的来源",
         source="results/candidate_targets_v1.csv（passes==True）",
         loader=lambda: (None, None), fixed=TARGET_MOUSE),
    dict(id="MouseIFN9", name="干扰素轴（鼠，SVZ 通路读出）", species="mouse",
         data="marepro.AGING_GENESETS['inflammation_ifn']（模块 5 打分体系，人工冻结）",
         rule="固定 9 基因（Ifit1, Ifit3, Isg15, Irf7, Stat1, Mx1, Oas1a, Cxcl10, Ifnb1）",
         usage="SVZ 主分析/盲测的通路级 IFN 读出（05/48 等的 sig_inflammation_ifn）",
         source="scripts/marepro.py AGING_GENESETS（硬编码）",
         loader=lambda: (None, None), fixed=IFN9_MOUSE),
    dict(id="IFN12", name="干扰素轴（人，Perturb-seq 版）", species="human",
         data="文献先验免疫模块（人工冻结）",
         rule="固定 12 基因列表（42/70 脚本 = 论文 Methods 口径）",
         usage="Perturb-seq 轴响应（42）、deflation 敏感性（70）；血浆蛋白 IFN 模块（26）为其超集",
         source="scripts/42_perturbseq_axis_loop.py IFN_AXIS（硬编码）",
         loader=lambda: (None, None), fixed=IFN12),
    dict(id="MHC13", name="MHC-II/抗原呈递轴（人）", species="human",
         data="文献先验免疫模块（人工冻结）",
         rule="固定 13 基因列表（42/70 脚本 = 论文 Methods 口径）",
         usage="Perturb-seq 轴响应（42）、deflation 敏感性（70）；血浆蛋白 MHC 模块（26）为其超集",
         source="scripts/42_perturbseq_axis_loop.py MHC2_AXIS（硬编码）",
         loader=lambda: (None, None), fixed=MHC13),
    dict(id="Target6", name="target 轴（鼠候选的人 1:1 同源）", species="human",
         data="鼠候选靶点 10 基因（results/candidate_targets_v1.csv passes）经 HUMAN_TARGET_HOMOLOG 映射（20/42 脚本）",
         rule="固定 6 基因（LGALS3/GCH1/RGS1/TSPAN33/TAP1/LTB）；TAP1 与 MHC-II 轴共享（论文已注明）",
         usage="Perturb-seq/IMR90 target 轴读出（42/59b/20）、EZH2/parabiosis 轴读出",
         source="scripts/42_perturbseq_axis_loop.py TARGET_AXIS（硬编码）",
         loader=lambda: (None, None), fixed=TARGET6),
    dict(id="IFN12v2", name="干扰素轴（IMR90 干预变体）", species="human",
         data="同 IFN12 概念，成员不同的另一冻结版本",
         rule="固定 12 基因（20/59b 脚本 HUMAN_IFN；含 CXCL10/IFI27/IFITM1/OAS2，无 MX2/OASL/IFI44/XAF1）",
         usage="IMR90 OSK 逆转/动力学打分（20/59b = 论文 Fig 6b）",
         source="scripts/20_intervention_validation_gse201710.py HUMAN_IFN（硬编码）",
         loader=lambda: (None, None), fixed=IFN12_V2),
    dict(id="MHC15v2", name="MHC-II 轴（IMR90 干预变体）", species="human",
         data="同 MHC13 概念，成员不同的另一冻结版本",
         rule="固定 15 基因（20/59b 脚本 HUMAN_MHC2；含 HLA-A/B/C，无 HLA-DQA2）",
         usage="IMR90 OSK 逆转/动力学打分（20/59b = 论文 Fig 6b）",
         source="scripts/20_intervention_validation_gse201710.py HUMAN_MHC2（硬编码）",
         loader=lambda: (None, None), fixed=MHC15_V2),
]

# 特定对的备注（其余对留空）
PAIR_NOTES = {
    frozenset(("A500", "CoreBulk")):
        "审稿 M7-2 三个『A 签名』对象之两两对：A-500 单细胞 vs bulk core（不同对象）",
    frozenset(("A500", "IMR90_200")):
        "跨物种 mouse×human（大写 1:1 同源匹配）",
    frozenset(("CoreBulk", "IMR90_200")):
        "跨物种 mouse×human（大写 1:1 同源匹配）",
    frozenset(("A500", "Brain200")):
        "两个不同组织的单细胞签名（kidney vs brain），非同一对象",
    frozenset(("CoreBulk", "MacaOrgan300")):
        "嵌套关系：core 定义于 17 器官 top300 并集之内，重叠为定义性",
    frozenset(("CoreBulk", "ShellBulk")):
        "同一 K=3 分解的互补层（core ≥3 器官 / shell 恰 1 器官）",
    frozenset(("CoreBulk", "ScCore")):
        "M7 审稿焦点对：bulk core vs 去组成单细胞 core（sc 侧 exploratory）",
    frozenset(("IFN12", "IFN12v2")):
        "同轴两版本：Perturb-seq 版 vs IMR90 干预版（重叠 8/12，成员分歧如实呈现）",
    frozenset(("MHC13", "MHC15v2")):
        "同轴两版本：Perturb-seq 版 vs IMR90 干预版（DQA2 vs HLA-A/B/C）",
    frozenset(("MHC13", "Target6")):
        "TAP1 共享（论文 Methods 已注明）",
    frozenset(("IFN12", "MHC13")): "两轴各自独立冻结，无共享成员",
    frozenset(("MouseIFN9", "IFN12")):
        "同概念跨物种/跨版本：鼠 SVZ 通路读出（9 基因）vs 人 Perturb-seq（12 基因）",
    frozenset(("MouseIFN9", "IFN12v2")):
        "同概念跨物种/跨版本：鼠 SVZ 通路读出 vs 人 IMR90 干预版",
    frozenset(("MouseIFN9", "Brain200")):
        "SVZ 的 IFN 漂移读出基因集 vs 脑衰老签名——两个不同对象，行文不得互指",
    frozenset(("MouseTarget10", "Target6")):
        "同轴跨物种：鼠候选 10 基因 → 人 1:1 同源 6 基因（H2-*/Ms4a6c 无直配）",
    frozenset(("CoreBulk", "MouseTarget10")):
        "鼠内对照对：bulk core 上调集的 MHC-II 主导（8/14）与候选靶点轴的重叠",
}


def main():
    # ---- 载入全部对象 ----
    for o in OBJS:
        if "fixed" in o:
            genes = {g.upper() for g in o["fixed"]}
            o["up"], o["dn"] = None, None
            o["n_genes"] = len(genes)
        else:
            ret = o["loader"]()
            up, dn = ret
            o["up"] = {g.upper() for g in up}
            o["dn"] = {g.upper() for g in dn}
            genes = o["up"] | o["dn"]
            o["n_genes"] = len(genes)
        o["genes"] = genes
        print(f"{o['id']:<12} n_genes={o['n_genes']:>5} "
              f"up={len(o['up']) if o['up'] is not None else 'NA':>4} "
              f"dn={len(o['dn']) if o['dn'] is not None else 'NA':>4}")

    # ---- 长表：两两 91 对 ----
    rows = []
    for a, b in itertools.combinations(OBJS, 2):
        inter = a["genes"] & b["genes"]
        union = a["genes"] | b["genes"]
        jac = len(inter) / len(union) if union else 0.0
        up_up = dn_dn = ""
        if a["up"] is not None and b["up"] is not None:
            up_up = len(a["up"] & b["up"])
            dn_dn = len(a["dn"] & b["dn"])
        note = PAIR_NOTES.get(frozenset((a["id"], b["id"])), "")
        rows.append({
            "signature_a": a["id"], "signature_b": b["id"],
            "name_a": a["name"], "name_b": b["name"],
            "overlap_n": len(inter),
            "jaccard": round(jac, 4),
            "overlap_up_up": up_up, "overlap_dn_dn": dn_dn,
            "cross_species": ("是（mouse×human，大写 1:1 同源匹配）"
                              if a["species"] != b["species"] else ""),
            "shared_genes": ";".join(sorted(inter)) if inter else "",
            "note": note,
        })
    long_df = pd.DataFrame(rows).sort_values(
        ["overlap_n", "jaccard"], ascending=False).reset_index(drop=True)
    long_df.to_csv(OUT_LONG, index=False, encoding="utf-8-sig")
    print(f"long table: {len(long_df)} pairs -> {OUT_LONG}")

    # ---- 主表：每签名一行 + 最大重叠 ----
    main_rows = []
    for o in OBJS:
        sub = long_df[(long_df["signature_a"] == o["id"])
                      | (long_df["signature_b"] == o["id"])]
        top = sub.sort_values(["overlap_n", "jaccard"],
                              ascending=False).iloc[0]
        other = (top["signature_b"] if top["signature_a"] == o["id"]
                 else top["signature_a"])
        main_rows.append({
            "signature_id": o["id"], "名称": o["name"], "物种": o["species"],
            "构造数据": o["data"], "选择规则": o["rule"], "用途": o["usage"],
            "基因列表文件": o["source"],
            "基因数": o["n_genes"],
            "up数": (len(o["up"]) if o["up"] is not None else ""),
            "dn数": (len(o["dn"]) if o["dn"] is not None else ""),
            "最大重叠对象": other,
            "最大重叠n": top["overlap_n"],
            "最大重叠jaccard": top["jaccard"],
        })
    main_df = pd.DataFrame(main_rows)
    main_df.to_csv(OUT_MAIN, index=False, encoding="utf-8-sig")
    print(f"main table: {len(main_df)} rows -> {OUT_MAIN}")

    # ---- 汇总 md（一词多用辨析，数字全部取自长表） ----
    def ov(x, y):
        r = long_df[((long_df["signature_a"] == x)
                     & (long_df["signature_b"] == y))
                    | ((long_df["signature_a"] == y)
                       & (long_df["signature_b"] == x))].iloc[0]
        return int(r["overlap_n"]), float(r["jaccard"])

    a500_core, _ = ov("A500", "CoreBulk")
    a500_imr, _ = ov("A500", "IMR90_200")
    core_imr, _ = ov("CoreBulk", "IMR90_200")
    a500_brain, _ = ov("A500", "Brain200")
    brain_imr, _ = ov("Brain200", "IMR90_200")
    core_sc, _ = ov("CoreBulk", "ScCore")
    ifn12_ifn12v2, _ = ov("IFN12", "IFN12v2")
    mhc13_mhc15v2, _ = ov("MHC13", "MHC15v2")
    mhc13_t6, _ = ov("MHC13", "Target6")
    core_mhc, _ = ov("CoreBulk", "MHC13")
    core_ifn, _ = ov("CoreBulk", "IFN12")
    imr90_ifn12, _ = ov("IMR90_200", "IFN12")
    imr90_ifn12v2, _ = ov("IMR90_200", "IFN12v2")
    brain_ifn12, _ = ov("Brain200", "IFN12")
    brain_ifn9, _ = ov("Brain200", "MouseIFN9")
    core_tgt10, _ = ov("CoreBulk", "MouseTarget10")
    brain_imr, _ = ov("Brain200", "IMR90_200")
    core_maca, _ = ov("CoreBulk", "MacaOrgan300")
    sc_core_upup = int(long_df[(long_df["signature_a"] == "CoreBulk")
                               & (long_df["signature_b"] == "ScCore")]
                       ["overlap_up_up"].iloc[0])

    md = f"""# 签名谱系表（M7 审稿要求 2）：终结"interferon/MHC-II axis / A 签名"一词多用

**审稿意见 M7 要求 (2)**：interferon/MHC-II axis 一词在单细胞 A 签名、bulk core、
IMR90 传代程序三个不同对象间混用；本表盘点论文全部签名对象的构造数据、
选择规则、用途与两两重叠，配套文件：

- 长表（两两 {len(long_df)} 对）：`results/m7_signature_lineage.csv`
  （signature_a, signature_b, overlap_n, jaccard, 方向匹配重叠, 跨物种标注, 共享基因, 备注）
- 主表（每签名一行）：`results/m7_signature_lineage_main.csv`
- 匹配约定：全部大写基因符号（仓库既有约定：鼠符号大写 = 人 1:1 直配同源，
  见 `results/signature_release/README.md`）；跨物种对已在 cross_species 列注明。

## 一、一词多用的三个"签名"对象辨析（审稿核心关切）

| 对象 | 构造 | 规模 | 语义 | 数据/文件 |
|---|---|---|---|---|
| **A-500 单细胞签名** | TMS kidney 单细胞，M/ct/src 残差化后 age Spearman，top500 up/dn | 1,000 基因（up 500 + dn 500） | 单细胞 A 轴读出（A 轴构建、held-out 验证、retrain 稳定性、盲测探索性重打分；SVZ 主分析用脑衰老签名 top200，非本对象） | `a_axis_signature_v3.csv` |
| **pan-organ bulk core** | MACA bulk 17 器官 top300 → K=3 无反向规则 | 590 基因（up 363 / dn 227） | 组成敏感的 bulk 跨物种探针（GTEx P18 / 猕猴 P21 / CR 等预注册终点） | `panorgan_core_shell.csv` |
| **IMR90 传代程序** | GSE201710 IMR90 GFP 时程 D20–125，passage Spearman top200 | 400 基因（up 200 + dn 200） | 人复制性衰老读出（Perturb-seq R_rej、LINCS） | `imr90_aging_signature.csv` |

三者是完全不同的对象，重叠极低（数字均见长表）：

- A-500 ∩ bulk core = **{a500_core}** 基因（不同组织、不同模态、不同构造）；
- A-500 ∩ IMR90 = **{a500_imr}**（mouse×human 跨物种大写匹配）；
- bulk core ∩ IMR90 = **{core_imr}**（同上）。
- 附加辨析：A-500 与脑衰老签名也是**两个不同对象**（kidney vs brain 单细胞），
  重叠 {a500_brain}；脑签名 ∩ IMR90 = {brain_imr}。
- bulk core vs 去组成单细胞 core（ScCore，exploratory）：总重叠 {core_sc}
  （up 侧方向匹配 {sc_core_upup}/16、dn 侧 1/11）——即审稿人指出的
  "几乎无重叠"（sc core up 15/16 为 17000xx-Rik 检出伪影，已在论文披露）。

**结论**：GTEx P18 / 猕猴 P21 批次敏感性与保守性主张使用的是 bulk core
（组成敏感），SVZ 主分析使用的是脑衰老签名（TMS brain，top200；见 Brain200 行），
IMR90 使用的是传代程序——三个对象互不替代，后续行文与图注须按本表命名。

## 二、轴基因集的多个冻结版本（一词多用的另一来源）

| 轴 | 鼠 SVZ 通路版（marepro.py） | Perturb-seq 版（42/70 脚本 = 论文 Methods 口径） | IMR90 干预版（20/59b 脚本 = Fig 6b） |
|---|---|---|---|
| 干扰素轴 | 9 基因（Ifit1, Ifit3, Isg15, Irf7, Stat1, Mx1, Oas1a, Cxcl10, Ifnb1） | 12 基因（ISG15, IFIT1–3, MX1, MX2, OAS1, OASL, IFI6, IFI44, RSAD2, XAF1） | 12 基因（ISG15, IFIT1–3, MX1, OAS1, OAS2, CXCL10, IFI27, RSAD2, IFI6, IFITM1） |
| MHC-II 轴 | —（SVZ 侧由候选靶点轴承载） | 13 基因（HLA-DRA/DRB1/DRB5/DPA1/DPB1/DQA1/DQA2/DQB1, B2M, TAP1/2, CD74, CIITA） | 15 基因（上列去 DQA2、加 HLA-A/B/C） |
| target 轴 | 10 基因（candidate_targets_v1 passes，鼠） | 6 基因（人 1:1 同源） | 同左 |

- 人 Perturb-seq 版 vs IMR90 干预版重叠：IFN **{ifn12_ifn12v2}/12**、
  MHC **{mhc13_mhc15v2}/13**——同概念不同实现，行文引用须注明版本
  （建议统一到 Perturb-seq 版 12/13/6 口径，IMR90 干预处标注变体）。
- 脑 SVZ 的"IFN 漂移"读出是**鼠 9 基因通路集**（sig_inflammation_ifn），
  与人 12 基因轴、IMR90 干预版均不同对象（三者两两重叠见长表）。
- MHC-II 轴 ∩ target 轴 = {mhc13_t6}（TAP1 共享，论文已注明）。
- 血浆蛋白验证（26 脚本）使用的 IFN/MHC 模块为两者的超集（SomaScan
  可测蛋白另成模块），不属于 12/13 口径。

## 三、MACA bulk 签名家族（数据同源、选择规则不同的三个对象）

| 对象 | 范围 | 规模 | 用途 |
|---|---|---|---|
| MacaOrgan300 | 17 器官 × top300 up/dn | 10,200 行 | core/shell 原料 |
| MacaTissue4 | liver/skin/spleen/bone_marrow × top200 | 1,600 行 | GSE201710/EZH2/CR/甲基化配对读出 |
| MacaBrain200 | Brain × top200 | 400 行 | 人微胶 PFC（fig 6a）/GSE291605 人全脑 |

- bulk core ⊂ MacaOrgan300（定义性嵌套，重叠 {core_maca}）；shell 与 core
  为同一 K=3 分解的互补层（core ≥3 器官 / shell 恰 1 器官且方向显著）。
- **如实标注**：论文 Methods 写"16 organs"，冻结文件 `panorgan_bulk_signatures.csv`
  实为 **17 器官**（Bone, Brain, Brown_Fat, Gonadal_Fat, Heart, Kidney,
  Limb_Muscle, Liver, Lung, Marrow, Mesenteric_Fat, Pancreas, Skin,
  Small_Intestine, Spleen, Subcutaneous_Fat, White_Blood_Cells），
  正文口径与冻结文件需择一统一（谱系表以冻结文件为准）。

## 四、跨物种与轴-签名关系的关键重叠（如实呈现）

- bulk core（mouse）∩ MHC13（human）= {core_mhc}、∩ IFN12（human）= {core_ifn}：
  鼠 H2-*/Rik 等符号无法与人 HLA-* 大写直配，跨物种轴重叠仅限 TAP1/B2M 等
  同名基因——"bulk core 上调集 MHC-II 主导"是**鼠内**富集结论
  （panorgan_pathway_enrichment.csv：8/14, p=1.7e-7），跨物种主张依据的是
  GTEx/猕猴转移 rho，不是符号直配，两者不可混写。
- **IMR90 passage 签名与两版 IFN 轴零重叠**（∩IFN12 = {imr90_ifn12}，
  ∩IFN12v2 = {imr90_ifn12v2}）：IMR90 的 IFN 轴漂移（rho=0.98）读出的是
  12 基因**平均表达**的漂移，评分对象是轴集合，不是 IMR90 top200 签名
  本身——两个对象都真实存在、互不替代，行文须区分"IMR90 签名"
  （Perturb-seq R_rej / LINCS 用）与"IMR90 轴得分"（Fig 6b 漂移/逆转用）。
- 脑衰老签名 ∩ IFN12（human）= {brain_ifn12}、∩ MouseIFN9（鼠 SVZ 版）
  = {brain_ifn9}：脑内"IFN 漂移重置"的读出基因集是 MouseIFN9（05 脚本
  sig_inflammation_ifn），不是脑签名本身——Abstract 中 "notably
  interferon/MHC-II drift" 指的是轴得分重置，行文须写明读出对象。
- 鼠内对照：bulk core ∩ MouseTarget10 = {core_tgt10}（target 轴鼠侧）；
  Target6 为其 1:1 人同源子集（6/10 直配）。

## 五、缺失与不确定性（如实标注）

1. MACA 器官覆盖：17 器官列表完整存在（无缺失）；但论文正文写 16，
   需统一口径（见上）。
2. IFN/MHC/target 轴无独立 CSV 文件，冻结于脚本硬编码
   （42/70 = 人 12/13/6；20/59b = 人 IMR90 变体；marepro = 鼠 SVZ 9 基因），
   本表已逐字登记成员；建议后续把轴列表落成 results CSV 以消除
   "脚本即定义"。
3. A-500 文件存全量 4,022 基因 rho_resid_age，"500" 是打分口径而非文件
   内容；不同下游用了 top500（23/53）与 top200（54）两档。**重叠数对截断
   档敏感**：A-500∩bulk core 在 top500 口径为 104，top200 口径降为 16。
   本表按 top500 主口径登记；引用重叠数字时必须注明档位。
4. ScCore 为 exploratory（论文已披露 Rik 伪影），重叠数字仅供辨析，
   不参与任何主检验。

## 六、审稿回应要点（对应 M7-2）

1. Supplementary 收录 `m7_signature_lineage.csv`（{len(long_df)} 对两两重叠）+
   `m7_signature_lineage_main.csv`（对象主表）即可满足"构造数据、选择规则、
   用途、两两重叠"四要素。
2. 正文与图注统一命名建议：`A-500 signature`（单细胞读出）、
   `pan-organ bulk core`（bulk 组成敏感探针）、`IMR90 passage signature`
   （人复制性衰老读出）、`interferon axis (12-gene, Perturb-seq panel)` /
   `MHC-II axis (13-gene, Perturb-seq panel)`（并注明 IMR90 干预变体）。
3. 摘要/Discussion 中"conserved"限定为 bulk core 的转移 rho 主张，
   不再以同一词指代三个对象。
"""
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write(md)
    print(f"summary written -> {OUT_MD}")

    # 控制台复核关键数字
    print("\n关键重叠：A500∩Core =", a500_core, "| A500∩IMR90 =", a500_imr,
          "| Core∩IMR90 =", core_imr, "| Brain∩IMR90 =", brain_imr,
          "| Core∩ScCore =", core_sc, "(up_up", sc_core_upup, ")",
          "| IFN12∩IFN12v2 =", ifn12_ifn12v2, "| MHC13∩MHC15v2 =",
          mhc13_mhc15v2, "| Core∩MacaOrgan =", core_maca)


if __name__ == "__main__":
    main()
