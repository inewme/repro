"""任务①辅助：BioMart（jun2026 归档）获取小鼠 Entrez ID → gene symbol 映射。

GSE155740 RPKM 矩阵行 = Entrez ID（casper 聚合），A 轴签名为 gene symbol，
需要映射。仅注释数据，非结局数据。
输出: data/raw/GSE155740/biomart_mouse_entrez_to_symbol.tsv
"""
import urllib.request

ARCHIVE = "https://jun2026.archive.ensembl.org/biomart/martservice"
QUERY = (
    '<?xml version="1.0" encoding="UTF-8"?>'
    '<!DOCTYPE Query>'
    '<Query virtualSchemaName="default" formatter="TSV" header="0" '
    'uniqueRows="1" count="">'
    '<Dataset name="mmusculus_gene_ensembl" interface="default">'
    '<Attribute name="entrezgene_id"/>'
    '<Attribute name="external_gene_name"/>'
    '</Dataset></Query>'
)
OUT = r"D:\code\bioinformatics\repro\data\raw\GSE155740\biomart_mouse_entrez_to_symbol.tsv"

url = f"{ARCHIVE}?query={urllib.parse.quote(QUERY)}"
req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
with urllib.request.urlopen(req, timeout=300) as r:
    data = r.read().decode("utf-8")

lines = [ln for ln in data.splitlines() if ln.strip()]
n_written = 0
with open(OUT, "w", encoding="utf-8") as f:
    for ln in lines:
        parts = ln.split("\t")
        if len(parts) != 2:
            continue
        entrez, sym = parts[0].strip(), parts[1].strip()
        if not entrez or not sym or entrez == "entrezgene_id":
            continue
        f.write(f"{entrez}\t{sym}\n")
        n_written += 1
print(f"已存 {OUT}: {n_written} 行")
