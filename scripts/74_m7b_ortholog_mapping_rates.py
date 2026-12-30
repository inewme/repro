"""M7-③（审稿 Minor 第 7 条）：Entrez→symbol / one2one 映射对签名基因的映射率清单。

审稿原文（m7）："另请核实 Methods 中引用的 Entrez→symbol 映射（BioMart
jun2026 archive）对签名基因的映射率并给出未匹配清单。"

口径（只做签名基因 × 冻结映射表的集合运算，不重跑任何下游检验）：
  表 A：data/raw/GSE155740/biomart_mouse_entrez_to_symbol.tsv
        BioMart jun2026 归档，mouse Entrez→external_gene_name；
        冻结用法 = scripts/53 GSE155740 胰腺 OSKM bulk（A-500 top500，
        矩阵行 Entrez→symbol 后按原大小写匹配，同 Entrez 多行去重、
        同 symbol 多 Entrez 取均值）。
        映射率 = 签名 symbol 出现在表 symbol 列（大小写敏感，镜像 53）。
  表 B：data/raw/human/biomart_human_mouse_orthologs.tsv
        BioMart jun2026 归档，human/mouse/otype 三列；
        冻结用法 = scripts/54 kidney/retina 人验证（A-500 top200）与
        预注册 GSE328206 肝 sc，筛 otype=="ortholog_one2one"。
        映射率 = 鼠 symbol 在 one2one 子集中有 ≥1 人 ortholog（镜像 54）。
  表 C：data/raw/GSE70138_gene_info.txt.gz
        LINCS L1000 978 landmark 基因注释，pr_gene_id = Entrez。
        映射率 = IMR90 签名 symbol（upper）→ landmark Entrez（镜像 40）；
        该行即 m9 的 44/400（24 up / 20 dn）。
  运行时直配（无本地映射表文件，如实转录 kernel 冻结日志）：
        GTEx P18（task44 frozen_v4：up 291/363、dn 208/227）、
        猕猴 P21（task47：up 272/363 (75%)、dn 198/227 (87%)）、
        MPTR（task46 v2：up 282/363、dn 201/227）、
        AD sCNA 锚点（预注册 md：up 293/363、dn 208/227）。

输出:
  results/m7b_ortholog_mapping_rates.csv  （每签名 × 方向 × 映射表一行）
  results/m7b_unmatched_genes.csv         （未匹配基因全名单）
"""
from __future__ import annotations

import gzip

import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
ENTREZ_MAP = rf"{DIR}\data\raw\GSE155740\biomart_mouse_entrez_to_symbol.tsv"
ONE2ONE = rf"{DIR}\data\raw\human\biomart_human_mouse_orthologs.tsv"
GENE_INFO = rf"{DIR}\data\raw\GSE70138_gene_info.txt.gz"

TABLE_A = "BioMart jun2026 Entrez→symbol（GSE155740 用）"
TABLE_B = "BioMart jun2026 one2one 鼠→人 ortholog"
TABLE_C = "LINCS L1000 gene_info 978 landmark（Entrez）"


def load_entrez_symbols() -> set:
    """表 A 的 symbol 集合（大小写敏感，镜像 scripts/53 的匹配约定）。"""
    m = pd.read_csv(ENTREZ_MAP, sep="\t", header=None,
                    names=["entrez", "symbol"], dtype=str)
    m["entrez"] = m["entrez"].str.strip()
    m["symbol"] = m["symbol"].str.strip()
    return set(m["symbol"].dropna())


def load_one2one() -> dict[str, set[str]]:
    """表 B 筛 ortholog_one2one → 鼠 symbol → 人 symbol 集合（镜像 scripts/54）。"""
    df = pd.read_csv(ONE2ONE, sep="\t", header=None,
                     names=["human", "mouse", "otype"])
    df = df[df["otype"] == "ortholog_one2one"]
    df = df[df["human"].notna() & df["mouse"].notna()]
    d: dict[str, set[str]] = {}
    for ms, hs in zip(df["mouse"].astype(str), df["human"].astype(str)):
        d.setdefault(ms, set()).add(hs)
    print(f"表 B one2one 鼠基因数: {len(d)}")
    return d


def load_landmark_symbols() -> set:
    """表 C：LINCS 978 landmark 的可映射 symbol。

    镜像 scripts/40 的映射链：gene_info 全表 symbol upper → pr_gene_id，
    再要求 Entrez ∈ L2 矩阵行 id（978 landmark），二者交后才算命中。
    （gene_info 单独含全部注释行，直接用会高估映射率。）"""
    import h5py

    with gzip.open(GENE_INFO, "rt") as f:
        gi = pd.read_csv(f, sep="\t")
    sym2ent = dict(zip(gi["pr_gene_symbol"].astype(str).str.upper(),
                       gi["pr_gene_id"].astype(str)))
    h = h5py.File(rf"{DIR}\data\raw\GSE70138_L2_GEX.h5", "r")

    def find(path):
        node = h[path]
        if "DATA" in node:
            return node
        for k in node.keys():
            if isinstance(node[k], h5py.Group) and "DATA" in node[k]:
                return node[k]
        raise RuntimeError("no DATA group")

    grp = find("/")
    row_ids = set(x.decode() for x in grp["META/ROW/id"][:])
    h.close()
    return {s for s, e in sym2ent.items() if e in row_ids}


# ---------------- 签名基因集（与谱系表 m7_signature_lineage_main.csv 同源） ----------------

def genes_a_axis(n_top: int) -> tuple[set, set]:
    """A-500：a_axis_signature_v3.csv（全量 4,022 基因 rho_resid_age）top n。"""
    s = pd.read_csv(rf"{RES}\a_axis_signature_v3.csv", index_col=0)
    s = s["rho_resid_age"].dropna()
    up = set(s.sort_values(ascending=False).head(n_top).index)
    dn = set(s.sort_values().head(n_top).index)
    return up, dn


def genes_brain200() -> tuple[set, set]:
    """脑衰老签名：brain_aging_signature.csv top200 up/dn。"""
    s = pd.read_csv(rf"{RES}\brain_aging_signature.csv", index_col="index")
    s = s["rho_resid_age"].dropna()
    up = set(s.sort_values(ascending=False).head(200).index)
    dn = set(s.sort_values().head(200).index)
    return up, dn


def genes_direction_file(path: str) -> tuple[set, set]:
    """organ,gene,rho,direction 长表（maca_brain / maca_tissue）。"""
    df = pd.read_csv(path)
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


def genes_core_shell(status: str) -> tuple[set, set]:
    """panorgan_core_shell.csv 按 status+direction 拆分。"""
    df = pd.read_csv(rf"{RES}\panorgan_core_shell.csv")
    df = df[df["status"] == status]
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


def genes_organ300() -> tuple[set, set]:
    """MacaOrgan300：panorgan_bulk_signatures.csv（17 器官 × top300，
    同一基因可在不同器官方向相反，按方向行并集统计并注明）。"""
    df = pd.read_csv(rf"{RES}\panorgan_bulk_signatures.csv")
    up = set(df.loc[df["direction"] == "up", "gene"])
    dn = set(df.loc[df["direction"] == "dn", "gene"])
    return up, dn


# 冻结硬编码轴（scripts/marepro.py AGING_GENESETS['inflammation_ifn']，逐字转录）
MOUSE_IFN9 = {"Ifit1", "Ifit3", "Isg15", "Irf7", "Stat1",
              "Mx1", "Oas1a", "Cxcl10", "Ifnb1"}
# 人轴（scripts/42_perturbseq_axis_loop.py，人源签名在人类数据集内直接使用，
# 不做跨物种映射——列行仅为登记，映射率留空）
IFN12 = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1",
         "OASL", "IFI6", "IFI44", "RSAD2", "XAF1"]
MHC13 = ["HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1", "HLA-DPB1",
         "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "B2M", "TAP1", "TAP2",
         "CD74", "CIITA"]
TARGET6 = ["LGALS3", "GCH1", "RGS1", "TSPAN33", "TAP1", "LTB"]


def build_signature_sets() -> list[dict]:
    """返回 [(sig_id, label, file, {dir: set}, 冻结用法注记)]。"""
    a500_up, a500_dn = genes_a_axis(500)
    a200_up, a200_dn = genes_a_axis(200)
    b_up, b_dn = genes_brain200()
    mb_up, mb_dn = genes_direction_file(rf"{RES}\maca_brain_aging_signature.csv")
    mt_up, mt_dn = genes_direction_file(rf"{RES}\maca_tissue_aging_signatures.csv")
    o_up, o_dn = genes_organ300()
    c_up, c_dn = genes_core_shell("core")
    sh_up, sh_dn = genes_core_shell("shell")
    tgt = pd.read_csv(rf"{RES}\candidate_targets_v1.csv")
    mouse_tgt10 = set(tgt.loc[tgt["passes"] == True, "gene"])  # noqa: E712
    imr = pd.read_csv(rf"{RES}\imr90_aging_signature.csv")
    i_up = set(imr.loc[imr["direction"] == "up", "gene"])
    i_dn = set(imr.loc[imr["direction"] == "dn", "gene"])

    return [
        dict(sig_id="A500top500", label="A-500 单细胞签名 top500（53 脚本 bulk 口径）",
             file="results/a_axis_signature_v3.csv",
             dirs={"up": a500_up, "dn": a500_dn,
                   "all": a500_up | a500_dn},
             use="scripts/53 GSE155740 胰腺 OSKM（冻结，用表 A）"),
        dict(sig_id="A500top200", label="A-500 单细胞签名 top200（54 脚本人验证口径）",
             file="results/a_axis_signature_v3.csv",
             dirs={"up": a200_up, "dn": a200_dn, "all": a200_up | a200_dn},
             use="scripts/54 kidney/retina 人验证（冻结，用表 B）"),
        dict(sig_id="Brain200", label="脑衰老签名（TMS brain FACS top200）",
             file="results/brain_aging_signature.csv",
             dirs={"up": b_up, "dn": b_dn, "all": b_up | b_dn},
             use="跨物种转移为直配/参照（48/27 等），BioMart 表覆盖率作参考"),
        dict(sig_id="MacaBrain200", label="MACA 脑签名 top200",
             file="results/maca_brain_aging_signature.csv",
             dirs={"up": mb_up, "dn": mb_dn, "all": mb_up | mb_dn},
             use="人 PFC 微胶 / GSE291605（直配），表 B 覆盖率作参考"),
        dict(sig_id="MacaTissue4", label="MACA bulk 4 组织签名 top200",
             file="results/maca_tissue_aging_signatures.csv",
             dirs={"up": mt_up, "dn": mt_dn, "all": mt_up | mt_dn},
             use="GSE201710/EZH2/CR/甲基化（同物种），表 B 覆盖率作参考"),
        dict(sig_id="MacaOrgan300", label="MACA bulk 泛器官签名（17 器官 top300 并集）",
             file="results/panorgan_bulk_signatures.csv",
             dirs={"up": o_up, "dn": o_dn, "all": o_up | o_dn},
             use="core/shell 原料；方向按行并集（同一基因可跨器官反向，见注）"),
        dict(sig_id="CoreBulk", label="pan-organ bulk core（up 363 / dn 227）",
             file="results/panorgan_core_shell.csv（status=core）",
             dirs={"up": c_up, "dn": c_dn, "all": c_up | c_dn},
             use="GTEx P18 / 猕猴 P21 跨物种探针（冻结 kernel 实为大写直配）"),
        dict(sig_id="ShellBulk", label="pan-organ shell（恰 1 器官）",
             file="results/panorgan_core_shell.csv（status=shell）",
             dirs={"up": sh_up, "dn": sh_dn, "all": sh_up | sh_dn},
             use="GSE167665 成人段外壳锁定（同物种）；表 B 覆盖率作参考"),
        dict(sig_id="MouseIFN9", label="干扰素轴（鼠 SVZ 通路读出，9 基因）",
             file="scripts/marepro.py AGING_GENESETS（硬编码）",
             dirs={"all": MOUSE_IFN9}, use="SVZ/盲测鼠内读出；表 B 覆盖率作参考"),
        dict(sig_id="MouseTarget10", label="target 轴鼠候选（passes==True，10 基因）",
             file="results/candidate_targets_v1.csv（passes）",
             dirs={"all": mouse_tgt10},
             use="Target6 的人 1:1 同源来自硬编码 dict；此处用表 B 复核"),
        dict(sig_id="IMR90_200", label="IMR90 复制性衰老签名 top200（人源）",
             file="results/imr90_aging_signature.csv",
             dirs={"up": i_up, "dn": i_dn, "all": i_up | i_dn},
             use="LINCS L1000（scripts/40 冻结，用表 C）→ 衔接 m9"),
    ]


def rate_row(sig: dict, direction: str, genes: set,
             table: str, table_file: str, convention: str,
             mapped: set, unmatched: list[str],
             use: str, note: str = "") -> dict:
    n = len(genes)
    return dict(signature_id=sig["sig_id"], label=sig["label"],
                species="mouse" if table != TABLE_C else "human→landmark",
                direction=direction, n_total=n,
                n_mapped=len(mapped),
                mapping_rate=round(len(mapped) / n, 4) if n else None,
                n_unmatched=len(unmatched),
                mapping_table=table, mapping_table_file=table_file,
                mapping_convention=convention,
                frozen_pipeline_use=use, note=note)


def main():
    ent_syms = load_entrez_symbols()
    o2o = load_one2one()
    lm_syms = load_landmark_symbols()

    rows, unmatched_rows = [], []
    for sig in build_signature_sets():
        for direction in ["up", "dn", "all"]:
            if direction not in sig["dirs"]:
                continue
            genes = sig["dirs"][direction]
            is_mouse_sig = sig["sig_id"] != "IMR90_200"  # 人源签名不做鼠表映射

            # 表 A：Entrez→symbol 表的 symbol 覆盖（镜像 53 大小写敏感匹配）
            if is_mouse_sig:
                unm_a = sorted(g for g in genes if g not in ent_syms)
                rows.append(rate_row(
                    sig, direction, genes, TABLE_A,
                    "data/raw/GSE155740/biomart_mouse_entrez_to_symbol.tsv",
                    "签名 symbol ∈ 表 symbol 列（大小写敏感，镜像 scripts/53）",
                    genes - set(unm_a), unm_a, sig["use"]))
                unmatched_rows += [dict(signature_id=sig["sig_id"],
                                        direction=direction,
                                        mapping_table=TABLE_A, gene=g)
                                   for g in unm_a]

                # 表 B：one2one 鼠→人（镜像 54）
                hit_b = {g for g in genes if g in o2o}
                unm_b = sorted(g for g in genes if g not in o2o)
                note_b = ""
                if direction == "all" and sig["sig_id"] == "MouseTarget10":
                    hu = set()
                    for g in hit_b:
                        hu |= o2o[g]
                    hard = set(TARGET6)
                    note_b = (f"one2one 人集 ∩ 42 脚本 TARGET_AXIS = "
                              f"{len(hu & hard)}/{len(hard)}；one2one 未覆盖: "
                              f"{sorted(set(genes) - hit_b)}")
                rows.append(rate_row(
                    sig, direction, genes, TABLE_B,
                    "data/raw/human/biomart_human_mouse_orthologs.tsv",
                    "鼠 symbol ∈ ortholog_one2one（镜像 scripts/54）",
                    hit_b, unm_b, sig["use"], note_b))
                unmatched_rows += [dict(signature_id=sig["sig_id"],
                                        direction=direction,
                                        mapping_table=TABLE_B, gene=g)
                                   for g in unm_b]

            # 表 C：LINCS landmark（仅 IMR90，衔接 m9）
            if sig["sig_id"] == "IMR90_200":
                hit_c = {g for g in genes if str(g).upper() in lm_syms}
                unm_c = sorted(g for g in genes
                               if str(g).upper() not in lm_syms)
                n_ensg = sum(1 for g in genes if str(g).startswith("ENSG"))
                rows.append(rate_row(
                    sig, direction, genes, TABLE_C,
                    "data/raw/GSE70138_gene_info.txt.gz",
                    "签名 symbol upper ∈ 978 landmark pr_gene_symbol"
                    "（镜像 scripts/40）",
                    hit_c, unm_c, sig["use"],
                    f"签名含 Ensembl ID 行 {n_ensg} 个（设计上无法按 symbol "
                    f"映射，计入未匹配；与 m9 的 44/400 同口径）"))
                unmatched_rows += [dict(signature_id=sig["sig_id"],
                                        direction=direction,
                                        mapping_table=TABLE_C, gene=g)
                                   for g in unm_c]

    # 人源轴：无需跨物种映射，登记行（映射率留空）
    for ax_id, ax_label, members, ax_use in [
            ("IFN12", "干扰素轴（人，Perturb-seq 版，12 基因）", IFN12,
             "人数据集内直接使用（42/70 冻结）"),
            ("MHC13", "MHC-II 轴（人，13 基因）", MHC13,
             "人数据集内直接使用（42/70 冻结）"),
            ("Target6", "target 轴人 1:1 同源（硬编码，6 基因）", TARGET6,
             "人数据集内直接使用（42 冻结）；来源=鼠候选硬编码映射")]:
        rows.append(dict(signature_id=ax_id, label=ax_label,
                         species="human", direction="all",
                         n_total=len(members), n_mapped=len(members),
                         mapping_rate=None, n_unmatched=0,
                         mapping_table="（人源签名，无需跨物种映射）",
                         mapping_table_file="", mapping_convention="human-native",
                         frozen_pipeline_use=ax_use,
                         note="登记行：人轴在人数据上直接打分，不涉及映射率"))

    # 运行时直配（kernel 冻结日志，非本地映射表文件；如实转录）
    runtime_rows = [
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→human", direction="up", n_total=363, n_mapped=291,
             mapping_rate=round(291 / 363, 4), n_unmatched=363 - 291,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="GTEx gct 行 symbol（kernel 运行时在线拉取）",
             mapping_convention="鼠 symbol 大写 ∈ 人 gct symbol（task44 冻结）",
             frozen_pipeline_use="GTEx V8 P18 年龄梯度（冻结 kernel）",
             note="来源：results/kaggle_task44_frozen_v4.log "
                  "（47 组织逐行 up_hit=291 dn_hit=208，全组织一致）"),
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→human", direction="dn", n_total=227, n_mapped=208,
             mapping_rate=round(208 / 227, 4), n_unmatched=227 - 208,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="GTEx gct 行 symbol（kernel 运行时在线拉取）",
             mapping_convention="鼠 symbol 大写 ∈ 人 gct symbol（task44 冻结）",
             frozen_pipeline_use="GTEx V8 P18 年龄梯度（冻结 kernel）",
             note="来源：results/kaggle_task44_frozen_v4.log"),
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→macaque", direction="up", n_total=363, n_mapped=272,
             mapping_rate=round(272 / 363, 4), n_unmatched=363 - 272,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="rnaData.Rdata headers$gene_name（数据自带注释）",
             mapping_convention="鼠 symbol 大写 ∈ 猴 gene_name（task47 冻结）",
             frozen_pipeline_use="猕猴 P21 30 组织 A 轴梯度（冻结 kernel）",
             note="来源：results/kaggle_task47_macaque_frozen.log "
                  "（mapping hit: up=272/363 (75%) dn=198/227 (87%)）"),
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→macaque", direction="dn", n_total=227, n_mapped=198,
             mapping_rate=round(198 / 227, 4), n_unmatched=227 - 198,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="rnaData.Rdata headers$gene_name（数据自带注释）",
             mapping_convention="鼠 symbol 大写 ∈ 猴 gene_name（task47 冻结）",
             frozen_pipeline_use="猕猴 P21 30 组织 A 轴梯度（冻结 kernel）",
             note="来源：results/kaggle_task47_macaque_frozen.log"),
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→human", direction="up", n_total=363, n_mapped=282,
             mapping_rate=round(282 / 363, 4), n_unmatched=363 - 282,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="GSE165177 HGNC symbol 矩阵行（kernel 内）",
             mapping_convention="鼠 symbol 大写直配（task46 冻结）",
             frozen_pipeline_use="P20 人 MPTR 复刻 GSE165177（冻结 kernel，附加记录）",
             note="来源：results/kaggle_task46_mptr_frozen_v2.log "
                  "（hit up=282/363 dn=201/227）"),
        dict(signature_id="CoreBulk", label="pan-organ bulk core",
             species="mouse→human", direction="dn", n_total=227, n_mapped=201,
             mapping_rate=round(201 / 227, 4), n_unmatched=227 - 201,
             mapping_table="运行时大写直配（无本地映射表文件）",
             mapping_table_file="GSE165177 HGNC symbol 矩阵行（kernel 内）",
             mapping_convention="鼠 symbol 大写直配（task46 冻结）",
             frozen_pipeline_use="P20 人 MPTR 复刻 GSE165177（冻结 kernel，附加记录）",
             note="来源：results/kaggle_task46_mptr_frozen_v2.log"),
    ]
    rows += runtime_rows

    out = pd.DataFrame(rows)
    out.to_csv(rf"{RES}\m7b_ortholog_mapping_rates.csv", index=False,
               encoding="utf-8-sig")
    pd.DataFrame(unmatched_rows).to_csv(
        rf"{RES}\m7b_unmatched_genes.csv", index=False, encoding="utf-8-sig")

    # 控制台摘要：低映射率行 + 特殊核对
    tab_rows = out[out["mapping_rate"].notna()]
    low = tab_rows.sort_values("mapping_rate").head(15)
    print("\n=== 映射率最低 15 行 ===")
    print(low[["signature_id", "direction", "mapping_table",
               "n_total", "n_mapped", "mapping_rate"]].to_string(index=False))

    print("\n=== 冻结用法行核对 ===")
    for sid, table, d in [("A500top500", TABLE_A, "all"),
                          ("A500top200", TABLE_B, "all"),
                          ("CoreBulk", TABLE_B, "up"),
                          ("CoreBulk", TABLE_B, "dn"),
                          ("IMR90_200", TABLE_C, "up"),
                          ("IMR90_200", TABLE_C, "dn")]:
        r = out[(out["signature_id"] == sid) & (out["mapping_table"] == table)
                & (out["direction"] == d)]
        print(r[["signature_id", "direction", "n_total", "n_mapped",
                 "mapping_rate", "note"]].to_string(index=False))

    # MouseTarget10 复核（表 B vs 42 脚本硬编码）
    chk = out[(out["signature_id"] == "MouseTarget10")
              & (out["mapping_table"] == TABLE_B)
              & (out["direction"] == "all")]
    print("\nMouseTarget10 one2one vs 42 脚本硬编码 Target6：")
    print(chk[["n_total", "n_mapped", "mapping_rate", "note"]]
          .to_string(index=False))
    print("\n已写出 results/m7b_ortholog_mapping_rates.csv 与 "
          "results/m7b_unmatched_genes.csv")


if __name__ == "__main__":
    main()
