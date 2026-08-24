#!/usr/bin/env Rscript

## IBD 药物差异化研究：GEO 数据下载脚本
## 用途：下载核心数据集并保存表达矩阵 + 样本表，供后续分析

suppressPackageStartupMessages({
  library(GEOquery)
})

dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## 核心数据集（已核实）
datasets <- c(
  "GSE73661", # IFX + VDZ 同研究头对头 (UC)
  "GSE206285", # UST / UNIFI (UC)
  "GSE92415",  # GLM / PURSUIT-SC (UC)
  "GSE16879",  # IFX (儿童 CD)
  "GSE52746",  # IFX (成人 UC)
  "GSE73680"   # 抗 TNF (CD，备用验证)
)

download_one <- function(acc) {
  cat("===== ", acc, " =====\n")
  gse_dir <- file.path("data", acc)
  dir.create(gse_dir, showWarnings = FALSE)

  ## getGEO 会自动缓存到 destdir；带 AnnotGPL 获取注释
  gse <- tryCatch(
    getGEO(acc, destdir = gse_dir, AnnotGPL = TRUE, getGPL = TRUE),
    error = function(e) {
      cat("首次失败，重试一次:", conditionMessage(e), "\n")
      getGEO(acc, destdir = gse_dir, AnnotGPL = TRUE, getGPL = TRUE)
    }
  )
  if (is.list(gse)) gse <- gse[[1]]

  expr <- exprs(gse)
  fdata <- fData(gse)
  pdata <- pData(phenoData(gse))

  saveRDS(list(expr = expr, fdata = fdata, pdata = pdata),
          file = file.path("results", paste0(acc, ".rds")))

  write.csv(pdata, file.path("results", paste0(acc, "_pdata.csv")))
  write.csv(expr[1:min(100, nrow(expr)), , drop = FALSE],
            file.path("results", paste0(acc, "_expr_head.csv")))

  cat(acc, ": ", ncol(expr), " 样本, ", nrow(expr), " 探针/基因\n")
  cat("样本表关键列（需人工核对应答标签）:\n")
  print(colnames(pdata))
  invisible(NULL)
}

for (acc in datasets) {
  download_one(acc)
}

cat("\n全部下载完成。输出位置:\n")
cat("  data/    原始缓存\n")
cat("  results/ 表达矩阵 RDS + 样本表 CSV\n")
cat("\n下一步：人工核对每个数据集的应答/治疗分组列，再进入预处理与差异分析。\n")
