#!/usr/bin/env Rscript

## 检查各数据集 fData 的基因注释列，用于探针 → 基因符号映射

for (acc in c("GSE16879", "GSE206285", "GSE92415", "GSE73661")) {
  d <- readRDS(file.path("results", paste0(acc, ".rds")))
  fd <- d$fdata
  cat("\n===== ", acc, " | fData columns =====\n", sep = "")
  print(colnames(fd))
}

## 常见基因符号候选列名
aliases <- c("Gene Symbol", "Gene symbol", "Symbol", "GENE_SYMBOL", "gene_symbol",
             "GB_ACC", "Gene ID", "ENTREZ_GENE_ID", "NCBI Gene ID")
for (acc in c("GSE16879", "GSE206285", "GSE92415", "GSE73661")) {
  d <- readRDS(file.path("results", paste0(acc, ".rds")))
  fd <- d$fdata
  hit <- intersect(aliases, colnames(fd))
  cat(acc, "匹配到注释列：", paste(hit, collapse = " | "), "\n")
  if (length(hit) > 0) {
    for (h in hit) {
      v <- fd[[h]]
      nonempty <- sum(!is.na(v) & v != "" & v != "---")
      cat("   [", h, "] 非空:", nonempty, "/", length(v), "\n", sep = "")
    }
  }
}

cat("\nANNOTATION INSPECT DONE\n")
