"""de Magalhães 2009 meta 签名提取（col2 Symbol，row>=15）→ .grp。"""
import re
import zipfile

import pandas as pd

E = r"D:\code\bioinformatics\repro\data\external"
SYM = re.compile(r"^[A-Z][A-Za-z0-9\-]{1,15}$")


def write_grp(name: str, genes: list[str], src: str):
    genes = sorted({g.strip() for g in genes if g and g.strip()})
    with open(rf"{E}\{name}.grp", "w", encoding="utf-8") as fh:
        fh.write(f"{name}\n# {src}\n")
        for g in genes:
            fh.write(g + "\n")
    print(f"{name}: {len(genes)} genes")


with zipfile.ZipFile(rf"{E}\signatures_supplement.zip") as f:
    with f.open("supplementary_tables.xls") as fh:
        xls = pd.read_excel(fh, sheet_name=None, header=None)

for sheet, out in [("Genes_overexpressed", "demag_mouse_meta_up"),
                   ("Genes_underexpressed", "demag_mouse_meta_dn")]:
    df = xls[sheet]
    genes = [str(v).strip() for v in df[2].astype(str).tolist()[15:]
             if SYM.match(str(v).strip())]
    write_grp(out, genes,
              "https://hagr.ageing-map.org/uarrays/signatures_supplement.zip "
              f"({sheet}, de Magalhaes 2009 cross-species aging "
              "meta-analysis; human symbols uppercase-matched)")
