#!/usr/bin/env Rscript

## 生成各数据集样本表中的治疗/应答相关列清单，供人工核对应答定义

sink("results/label_inventory.txt", split = TRUE)

files <- list.files("results", pattern = "\\.rds$", full.names = TRUE)
keywords <- c(
  "response", "respond", "remis", "improve", "treat", "drug",
  "therapy", "group", "mayo", "cdai", "pga", "week", "visit",
  "time", "stero", "biologic", "infliximab", "vedolizumab",
  "ustekinumab", "golimumab", "disease", "crohn", "colitis", "diagnos"
)
pat <- paste(keywords, collapse = "|")

for (fl in files) {
  acc <- gsub("\\.rds$", "", basename(fl))
  d <- readRDS(fl)
  pdata <- d$pdata
  cn <- colnames(pdata)
  hits <- cn[grepl(pat, cn, ignore.case = TRUE)]
  cat("\n##### ", acc, " | samples=", nrow(pdata), " total_cols=", length(cn), " #####\n", sep = "")
  if (length(hits) == 0) {
    cat("(未找到明显治疗/应答关键词列，需人工全面检查)\n")
  } else {
    for (h in hits) {
      vals <- table(pdata[[h]])
      nv <- length(vals)
      cat("  [", h, "] n_unique=", nv, "\n", sep = "")
      if (nv <= 25) {
        print(vals)
      } else {
        print(head(vals, 15))
        cat("    ...(共", nv, "个取值)\n")
      }
    }
  }
}

cat("\nINVENTORY DONE\n")
sink()
