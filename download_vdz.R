#!/usr/bin/env Rscript

## 下载 VDZ 验证集（GSE184593 / GSE234981 / GSE234736）

suppressPackageStartupMessages(library(GEOquery))

dir.create("data", showWarnings = FALSE)

datasets <- c("GSE184593", "GSE234981", "GSE234736")

for (acc in datasets) {
  cat("===== ", acc, " =====\n", sep = "")
  gse_dir <- file.path("data", acc)
  dir.create(gse_dir, showWarnings = FALSE)
  gse <- getGEO(acc, destdir = gse_dir, AnnotGPL = TRUE, getGPL = TRUE)
  if (is.list(gse)) gse <- gse[[1]]
  e <- exprs(gse)
  fd <- fData(gse)
  pd <- pData(phenoData(gse))
  saveRDS(list(expr = e, fdata = fd, pdata = pd),
          file.path("results", paste0(acc, ".rds")))
  write.csv(pd, file.path("results", paste0(acc, "_pdata.csv")))
  cat(acc, ": samples =", ncol(e), ", rows =", nrow(e), "\n")
}

cat("\nVDZ DOWNLOAD DONE\n")
