"""紧凑参考文件：GTF → 蛋白编码 transcript TSS 表（chrom\ttss.gz）。"""
import gzip

OUT = r"D:\code\bioinformatics\repro\data\raw\GSE328206\kaggle_atac_refs\tss_pc_vM1.tsv.gz"
SRC = r"D:\code\bioinformatics\repro\data\external\gencode_vM1.gtf.gz"
out = gzip.open(OUT, "wt")
n = 0
for ln in gzip.open(SRC, "rt"):
    if ln.startswith("#"):
        continue
    p = ln.split("\t")
    if p[2] == "transcript" and 'gene_type "protein_coding"' in ln:
        t = int(p[3]) - 1 if p[6] == "+" else int(p[4])
        out.write(f"{p[0]}\t{t}\n")
        n += 1
out.close()
print("TSS rows:", n)
