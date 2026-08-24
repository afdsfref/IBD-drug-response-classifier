#!/usr/bin/env Rscript
pd <- read.csv("results/GSE234736_pdata.csv", stringsAsFactors = FALSE, row.names = 1)
cat("=== title 前15 ===\n"); print(head(pd$title, 15))
cat("\n=== source_name_ch1 前15 ===\n"); print(head(pd$source_name_ch1, 15))
cat("\n=== description/title 关键词 ===\n")
cat("title 含 'biopsy':", sum(grepl("biopsy", pd$title, ignore.case = TRUE)), "\n")
cat("source 含 'biopsy':", sum(grepl("biopsy", pd$source_name_ch1, ignore.case = TRUE)), "\n")
cat("title 前几个字符尾部样本:\n"); print(head(pd$title[46:60]))
