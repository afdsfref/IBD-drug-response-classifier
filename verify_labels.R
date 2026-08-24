#!/usr/bin/env Rscript

## 数据集标签交叉核对：输出每数据集全列名 + 关键分组交叉表

cross2 <- function(pd, a, b) {
  cat("\n== ", a, " x ", b, " ==\n", sep = "")
  print(table(pd[[a]], pd[[b]], useNA = "ifany"))
}

cross3 <- function(pd, a, b, cvar) {
  cat("\n== ", a, " x ", b, " x ", cvar, " ==\n", sep = "")
  print(table(pd[[a]], pd[[b]], pd[[cvar]], useNA = "ifany"))
}

## GSE16879
d <- readRDS("results/GSE16879.rds")
pd <- d$pdata
cat("\n===== GSE16879 columns =====\n"); print(colnames(pd))
cross2(pd, "before or after first infliximab treatment:ch1", "response to infliximab:ch1")
cross3(pd, "disease:ch1", "before or after first infliximab treatment:ch1", "response to infliximab:ch1")

## GSE206285
d <- readRDS("results/GSE206285.rds")
pd <- d$pdata
cat("\n===== GSE206285 columns =====\n"); print(colnames(pd))
cross2(pd, "treatment:ch1", "clinical remission at week 8:ch1")
cross2(pd, "treatment:ch1", "mucosal healing at week 8:ch1")

## GSE52746
d <- readRDS("results/GSE52746.rds")
pd <- d$pdata
cat("\n===== GSE52746 columns =====\n"); print(colnames(pd))
cat("\n----- GSE52746 sample rows (4) -----\n")
print(head(pd, 4))

## GSE73661
d <- readRDS("results/GSE73661.rds")
pd <- d$pdata
cat("\n===== GSE73661 columns =====\n"); print(colnames(pd))
cross2(pd, "induction therapy_maintenance therapy:ch1", "week (w):ch1")
cat("\n----- GSE73661 sample rows (4) -----\n")
print(head(pd, 4))

## GSE92415
d <- readRDS("results/GSE92415.rds")
pd <- d$pdata
cat("\n===== GSE92415 columns =====\n"); print(colnames(pd))
cross3(pd, "visit:ch1", "treatment:ch1", "wk6response:ch1")

cat("\nVERIFY DONE\n")
