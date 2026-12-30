# 导出 GSE224438 whole-body 队列（作者 Zenodo processed Seurat objects）
# 为盲测准备：per-cell metadata CSV + counts 稀疏矩阵 (MatrixMarket.gz)
# 用法: Rscript 48a_export_blindtest_rds.R <cohort1|cohort2|all>
# 运行前需 PATH 含 R 的 bin 目录（见 MakeDocx / summary 说明）

args <- commandArgs(trailingOnly = TRUE)
which <- if (length(args)) args[1] else "all"

ROOT <- "D:/code/bioinformatics/repro"
RAW  <- file.path(ROOT, "data/raw/GSE224438_zenodo")
OUTB <- file.path(ROOT, "data/processed")

files <- c(
  cohort1 = file.path(RAW, "svz_iOSKM_cohort1_toshare.rds"),
  cohort2 = file.path(RAW, "svz_iOSKM_cohort2_toshare.rds")
)
todo <- names(files)
if (which != "all") todo <- which

for (nm in todo) {
  f <- files[[nm]]
  if (!file.exists(f)) { cat("SKIP (missing):", f, "\n"); next }
  sz <- file.info(f)$size
  cat("==== ", nm, " file size:", sz, "bytes ====\n", sep = "")
  obj <- readRDS(f)
  cat("class:", class(obj), "\n")
  if (!inherits(obj, "Seurat")) {
    cat("NOT a Seurat object - dumping structure summary instead\n")
    cat("names:", paste(head(names(obj), 40), collapse = ", "), "\n")
    next
  }
  meta <- obj@meta.data
  cat("cells:", nrow(meta), " genes:", nrow(obj), "\n")
  cat("meta columns:\n")
  print(colnames(meta))
  # 打印所有字符型列的取值分布（找条件标签）
  for (cn in colnames(meta)) {
    v <- meta[[cn]]
    if (is.character(v) || is.factor(v)) {
      tb <- table(v, useNA = "ifany")
      if (length(tb) <= 25) {
        cat("---", cn, "---\n")
        print(tb)
      }
    }
  }

  # counts 矩阵（兼容 Seurat v4/v5）
  cnts <- tryCatch(obj@assays$RNA@counts, error = function(e) NULL)
  if (is.null(cnts)) {
    cnts <- tryCatch(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"),
                     error = function(e) NULL)
  }
  if (is.null(cnts)) stop("cannot access counts slot for ", nm)

  # list 列转 character，避免 write.csv 失败
  for (cn in names(meta)) {
    if (is.list(meta[[cn]])) meta[[cn]] <- vapply(meta[[cn]],
      function(x) paste(unlist(x), collapse = ";"), character(1))
  }

  outdir <- file.path(OUTB, paste0("blindtest_", nm))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  write.csv(as.data.frame(meta), file.path(outdir, "meta.csv"), row.names = TRUE)
  Matrix::writeMM(cnts, file.path(outdir, "counts.mtx"))
  write.table(rownames(cnts), file.path(outdir, "features.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(colnames(cnts), file.path(outdir, "barcodes.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat("exported ->", outdir, "\n")
  rm(obj, meta, cnts); gc()
}
cat("DONE\n")
