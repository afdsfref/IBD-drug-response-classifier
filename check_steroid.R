#!/usr/bin/env Rscript

## 检查各数据集是否有激素（steroid/corticosteroid）相关列
for (acc in c("GSE16879","GSE206285","GSE92415","GSE73661","GSE212849")) {
  f <- paste0("results/", acc, ".rds")
  if (!file.exists(f)) {
    if (acc == "GSE212849") {
      suppressPackageStartupMessages(library(GEOquery))
      g <- getGEO(acc, destdir="data", AnnotGPL=TRUE)[[1]]
      saveRDS(list(expr=exprs(g), fdata=fData(g), pdata=pData(phenoData(g))), f)
      cat(acc, ": 已从缓存保存 rds\n")
    } else {
      cat(acc, ": rds 不存在\n"); next
    }
  }
  d <- readRDS(f)
  pd <- d$pdata
  cn <- colnames(pd)
  hit <- cn[grepl("steroid|corticosteroid|hormone|immunosuppres|azathioprine|mercaptopurin|thiopurine|IST|concomitant|con med|5-ASA|mesalamine|aminosalicyl", cn, ignore.case=TRUE)]
  cat("===", acc, "=== 激素相关列:", if(length(hit)) hit else "无", "\n")
  ## 顺带看样例值（如果列里有激素字样）
  for (h in hit) {
    cat("   [", h, "]\n")
    print(table(pd[[h]], useNA="ifany"))
  }
  ## GEO 的 characteristics 列里也可能有，打印含 steroid 的 characteristics 值
  for (h in cn[grepl("characteristics", cn)]) {
    v <- as.character(pd[[h]])
    if (any(grepl("steroid|corticosteroid|hormone|immunosuppres|azathioprine|mesalamine|5-ASA|concomitant", v, ignore.case=TRUE))) {
      cat("   [", h, "] 含激素关键词:\n")
      print(table(v[grepl("steroid|corticosteroid|hormone|immunosuppres|azathioprine|mesalamine|5-ASA|concomitant", v, ignore.case=TRUE)]))
    }
  }
}
