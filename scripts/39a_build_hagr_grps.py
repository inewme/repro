"""task34-③ 前置：HAGR 下载物 → .grp 签名文件。

新增对照签名（全部可溯源，替换不可溯源的占位名）：
  - cellage_sig_up/dn：CellAge 细胞衰老表达签名（CellAge signatures1.csv，
    overexp/underexp 计数差 + p<0.05；Adivar-Gok & de Magalhães 2020
    Genome Biology 口径）
  - cellage_drivers_up：CellAge 驱动基因库（Induces + cancer=no 优先，
    全 Induces 基因；Human 大写匹配，同 FRIDMAN 口径）
  - genage_mouse_up：GenAge model organisms 小鼠衰老相关基因
  - demag_mouse_meta_up/dn：de Magalhães 2009 小鼠衰老 meta 分析签名
    （signatures_supplement supplementary_tables.xls）
输出 data/external/*.grp（首行=签名名，# 注释源 URL）。
"""
import csv
import io
import zipfile

E = r"D:\code\bioinformatics\repro\data\external"


def read_zip_csv(zname: str, csvname: str) -> list[dict]:
    with zipfile.ZipFile(rf"{E}\{zname}") as f:
        text = f.read(csvname).decode("utf-8", errors="replace")
    return list(csv.DictReader(io.StringIO(text), delimiter=";"))


def write_grp(name: str, genes: list[str], src: str):
    genes = sorted({g.strip() for g in genes if g and g.strip()})
    with open(rf"{E}\{name}.grp", "w", encoding="utf-8") as fh:
        fh.write(f"{name}\n# {src}\n")
        for g in genes:
            fh.write(g + "\n")
    print(f"{name}: {len(genes)} genes ({src[:60]})")


# 1) CellAge 细胞衰老签名
rows = read_zip_csv("cellSignatures.zip", "signatures1.csv")
up = [r["gene_symbol"] for r in rows
      if int(r["ovevrexp"] or 0) > int(r["underexp"] or 0)
      and float(r["p_value"] or 1) < 0.05]
dn = [r["gene_symbol"] for r in rows
      if int(r["underexp"] or 0) > int(r["ovevrexp"] or 0)
      and float(r["p_value"] or 1) < 0.05]
write_grp("cellage_sig_up", up,
          "https://hagr.ageing-map.org/cells/signatures.php (CellAge "
          "senescence signature, overexp>underexp & p<0.05)")
write_grp("cellage_sig_dn", dn,
          "https://hagr.ageing-map.org/cells/signatures.php (CellAge "
          "senescence signature, underexp>overexp & p<0.05)")

# 2) CellAge 驱动基因（Induces）
rows = read_zip_csv("cellAge.zip", "cellAge1.csv")
ind = [r["gene_name"] for r in rows
       if r["senescence_effect"].strip().lower() == "induces"]
write_grp("cellage_drivers_up", ind,
          "https://hagr.ageing-map.org/cells/ (CellAge driver genes, "
          "senescence_effect=Induces; human symbols, uppercase match)")

# 3) GenAge model organisms（小鼠）
with zipfile.ZipFile(rf"{E}\models_genes.zip") as f:
    print("genage models entries:", f.namelist())
