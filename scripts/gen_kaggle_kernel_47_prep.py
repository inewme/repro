# -*- coding: utf-8 -*-
"""生成 task47 数据准备 kernel（R）：从审计 v3 落盘的 rnaData.Rdata
读出 counts 矩阵 + 样本元数据（tissue/个体/年龄），导出 csv.gz 供
冻结 kernel（python）挂载。

背景如实：pyreadr 只能读出 headers（35,395 ENSMMUG ID + gene_name），
counts 为 S4 对象 Python 不可读 -> 改用 R 原生读。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
KDIR = os.path.join(DIR, "kaggle_kernel", "task47_macaque_prep")
os.makedirs(KDIR, exist_ok=True)

R_SCRIPT = r'''# task47 数据准备（R）：解出恒河猴 30 组织 counts + 元数据
# 数据源 = 审计 kernel task47-macaque-audit 的输出（已解包）

files <- list.files("/kaggle/input", recursive = TRUE, full.names = TRUE)
rna <- files[grepl("rnaData\\.Rdata$", files)]
cat("mounted files matching rnaData:", rna, "\n")
stopifnot(length(rna) >= 1)

env <- new.env()
load(rna[1], envir = env)
objs <- ls(env)
cat("objects:", paste(objs, collapse = ", "), "\n")
for (nm in objs) {
  cat("\n== object:", nm, "| class:", paste(class(env[[nm]]),
      collapse = "/"), "\n")
  if (!is.null(dim(env[[nm]]))) {
    cat("   dim:", dim(env[[nm]]), "\n")
  }
  if (isS4(env[[nm]])) {
    cat("   slots:", paste(slotNames(env[[nm]]), collapse = ", "), "\n")
  }
}

# ---- 自适应提取：找样本 x 基因 counts 矩阵 + 样本元数据 ----
extract_se <- function(o) {
  # S4 SummarizedExperiment 式对象 -> list(counts, coldata)
  out <- NULL
  if ("assays" %in% slotNames(o)) {
    ad <- o@assays@data
    if (length(ad) >= 1) {
      m <- as.matrix(ad[[1]])
      cat("assay:", names(ad)[1], "dim:", dim(m), "\n")
      out$counts <- m
    }
  }
  if ("colData" %in% slotNames(o)) {
    cd <- o@colData
    ld <- cd@listData
    nr <- length(rownames(cd))
    meta <- as.data.frame(
      lapply(ld, function(x) {
        if (NROW(x) == nr) as.character(x)
        else rep(as.character(x[1]), nr)
      }),
      stringsAsFactors = FALSE)
    meta$sample <- as.character(rownames(cd))
    out$coldata <- meta
  }
  out
}

counts <- NULL
coldata <- NULL
for (nm in objs) {
  o <- env[[nm]]
  if (is.matrix(o) && ncol(o) >= 40) {
    cat("\nplain matrix counts in:", nm, dim(o), "\n")
    counts <- o
    coldata <- data.frame(sample = colnames(o))
  }
  if (isS4(o)) {
    res <- try(extract_se(o), silent = TRUE)
    if (!inherits(res, "try-error") && !is.null(res$counts)) {
      cat("\nS4 counts in:", nm, "\n")
      counts <- res$counts
      coldata <- res$coldata
    }
  }
}
stopifnot(!is.null(counts))
cat("\ncounts dim:", dim(counts), "\n")
cat("coldata head:\n")
print(head(coldata, 10))
cat("coldata columns:", paste(colnames(coldata), collapse = ", "), "\n")

# ---- headers（ENSMMUG -> gene_name）----
hdr <- as.data.frame(env$headers)
cat("headers dim:", dim(hdr), "\n")
write.csv(hdr, "/kaggle/working/task47_gene_headers.csv",
          row.names = TRUE)

# ---- 导出 ----
gz <- gzfile("/kaggle/working/task47_counts.csv.gz", "w")
write.csv(counts, gz)
close(gz)
write.csv(coldata, "/kaggle/working/task47_sample_meta.csv",
          row.names = FALSE)
cat("\nPREP-DONE\n")
'''

with open(os.path.join(KDIR, "task47_macaque_prep.R"), "w",
          encoding="utf-8") as f:
    f.write(R_SCRIPT)

meta = {
    "id": "williamhlq/task47-macaque-prep",
    "title": "task47 macaque prep",
    "code_file": "task47_macaque_prep.R",
    "language": "r",
    "kernel_type": "script",
    "enable_gpu": False,
    "enable_internet": False,
    "competition_sources": [],
    "kernel_sources": ["williamhlq/task47-macaque-audit"],
    "dataset_sources": [],
}
with open(os.path.join(KDIR, "kernel-metadata.json"), "w") as f:
    json.dump(meta, f, indent=1)
print("kernel package ready:", KDIR)
