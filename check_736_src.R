#!/usr/bin/env Rscript
pd <- read.csv("results/GSE234736_pdata.csv", stringsAsFactors = FALSE, row.names = 1)
cat("=== source_name 分布 ===\n"); print(table(pd$source_name_ch1))
cat("\n=== source x response ===\n")
print(table(pd$source_name_ch1, pd$vedolizuman.response.ch1))
cat("\n=== source x response x treatment ===\n")
print(table(pd$source_name_ch1, pd$vedolizuman.response.ch1, pd$vedolizumab.treatment.ch1))
cat("\n=== source x disease ===\n")
print(table(pd$source_name_ch1, pd$study.group.ch1))
