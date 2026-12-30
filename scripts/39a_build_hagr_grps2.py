"""genage_models.csv 提取 + demag xls 签名提取 → .grp。"""
import csv
import io
import zipfile

import pandas as pd

E = r"D:\code\bioinformatics\repro\data\external"


def write_grp(name: str, genes: list[str], src: str):
    genes = sorted({g.strip() for g in genes if g and g.strip()})
    with open(rf"{E}\{name}.grp", "w", encoding="utf-8") as fh:
        fh.write(f"{name}\n# {src}\n")
        for g in genes:
            fh.write(g + "\n")
    print(f"{name}: {len(genes)} genes")


# 3) GenAge model organisms（小鼠基因）
with zipfile.ZipFile(rf"{E}\models_genes.zip") as f:
    names = f.namelist()
    print("entries:", names)
    text = f.read(names[0]).decode("utf-8", errors="replace")
rows = list(csv.DictReader(io.StringIO(text)))
print("columns:", list(rows[0].keys())[:10], "n:", len(rows))
sp = pd.Series([r.get("organism", "") for r in rows]).value_counts()
print(sp.head(10))
mouse = [r["symbol"] for r in rows
         if str(r.get("organism", "")).lower().startswith("mus musculus")
         or str(r.get("organism", "")).lower() == "mouse"]
write_grp("genage_mouse_up", mouse,
          "https://hagr.ageing-map.org/genes/models_genes.zip (GenAge "
          "model organisms, Mus musculus entries)")

# 4) de Magalhães 2009 小鼠衰老 meta 签名（xls）
with zipfile.ZipFile(rf"{E}\signatures_supplement.zip") as f:
    print("suppl entries:", f.namelist())
    with f.open("supplementary_tables.xls") as fh:
        xls = pd.read_excel(fh, sheet_name=None, header=None)
for sn, df in xls.items():
    print("sheet:", sn, df.shape)
    print(df.head(6).to_string(max_colwidth=40))
