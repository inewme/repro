# 导出 GSE224438 SVZ-targeted 队列（作者 Zenodo processed Seurat object）
# 目的：提取 per-cell 的 MULTI_classification_rescued（mouse ID, biological
# replicate）与 Age_Treatment，用于 M2b 动物级重测的 barcode→mouse 映射。
# 只导出 meta.data，不导出 counts（分析仍在冻结管线 qc.h5ad 上做）。
# 用法: Rscript 76a_export_cioskkm_meta.R
# 运行前需 Rscript 在 PATH（本机: D:\program\bioinformaticsEnv\tools\R-4.4.3\bin）

ROOT <- "D:/code/bioinformatics/repro"
RDS  <- file.path(ROOT, "data/raw/GSE224438_zenodo/svz_ciOSKM_toshare.rds")
OUT  <- file.path(ROOT, "data/processed/cioskkm_meta.csv")

stopifnot(file.exists(RDS))
obj <- readRDS(RDS)
cat("class:", class(obj), "\n")
stopifnot(inherits(obj, "Seurat"))
meta <- obj@meta.data
cat("cells:", nrow(meta), " genes:", nrow(obj), "\n")
cat("meta columns:\n")
print(colnames(meta))

# 打印字符/因子列取值分布（≤30 个水平），核对 mouse ID 与条件标签
for (cn in colnames(meta)) {
  v <- meta[[cn]]
  if (is.character(v) || is.factor(v)) {
    tb <- table(v, useNA = "ifany")
    if (length(tb) <= 30) {
      cat("---", cn, "---\n")
      print(tb)
    }
  }
}

# list 列转 character，避免 write.csv 失败
for (cn in names(meta)) {
  if (is.list(meta[[cn]])) meta[[cn]] <- vapply(meta[[cn]],
    function(x) paste(unlist(x), collapse = ";"), character(1))
}

meta$cell_barcode <- rownames(meta)
write.csv(as.data.frame(meta), OUT, row.names = FALSE)
cat("exported ->", OUT, "\n")
cat("DONE\n")
