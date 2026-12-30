# task47 数据准备（R）：解出恒河猴 30 组织 counts + 元数据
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
