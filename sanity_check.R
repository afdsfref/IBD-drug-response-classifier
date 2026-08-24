#!/usr/bin/env Rscript

## 数据健全性检查：每数据集表达量分布 + 单数据集 logFC 分布

suppressPackageStartupMessages(library(limma))

cat("===== 原始表达矩阵分布 =====\n")
for (acc in c("GSE16879", "GSE206285", "GSE92415", "GSE73661")) {
  d <- readRDS(file.path("results", paste0(acc, ".rds")))
  e <- d$expr
  cat(acc, ": n=", ncol(e), " range=", round(range(e, na.rm = TRUE), 2),
      " median=", round(median(e, na.rm = TRUE), 2),
      " mean=", round(mean(e, na.rm = TRUE), 2), "\n", sep = "")
}

cat("\n===== ComBat 后合并矩阵分布 =====\n")
m <- readRDS("results/merged_combat.rds")
cat("merged: n=", ncol(m$expr), " range=", round(range(m$expr), 2),
    " median=", round(median(m$expr), 2), "\n", sep = "")
print(by(seq_len(ncol(m$expr)), m$meta$dataset, function(i) {
  round(quantile(m$expr[, i], c(0.05, 0.5, 0.95)), 2)
}))

cat("\n===== GSE16879 基线单数据集 limma（R vs NR）=====\n")
d <- readRDS("results/GSE16879.rds")
pd <- d$pdata
idx <- pd[["before or after first infliximab treatment:ch1"]] == "Before first infliximab treatment"
pd_sub <- pd[idx, , drop = FALSE]
resp <- pd_sub[["response to infliximab:ch1"]]
e <- d$expr[, rownames(pd_sub), drop = FALSE]
keep <- !is.na(resp) & resp %in% c("Yes", "No")
e <- e[, keep, drop = FALSE]
resp <- resp[keep]
design <- model.matrix(~ resp)
fit <- lmFit(e, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = 2, n = Inf, adjust = "fdr")
cat("样本:", ncol(e), "R:", sum(resp == "Yes"), "NR:", sum(resp == "No"), "\n")
cat("logFC 分位数:", round(quantile(tt$logFC, c(0.01, 0.05, 0.5, 0.95, 0.99)), 3), "\n")
cat("|logFC|>1:", sum(abs(tt$logFC) > 1), "/", nrow(tt), "\n")
cat("FDR<0.05:", sum(tt$adj.P.Val < 0.05), "\n")

cat("\n===== GSE206285 单数据集 limma（R vs NR，UST 臂）=====\n")
d <- readRDS("results/GSE206285.rds")
pd <- d$pdata
idx <- grepl("Ustekinumab", pd[["treatment:ch1"]]) & pd[["diagnosis:ch1"]] == "ulcerative colitis"
pd_sub <- pd[idx, , drop = FALSE]
resp <- pd_sub[["clinical remission at week 8:ch1"]]
e <- d$expr[, rownames(pd_sub), drop = FALSE]
keep <- !is.na(resp) & resp %in% c("Y", "N")
e <- e[, keep, drop = FALSE]
resp <- resp[keep]
design <- model.matrix(~ resp)
fit <- lmFit(e, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = 2, n = Inf, adjust = "fdr")
cat("样本:", ncol(e), "R:", sum(resp == "Y"), "NR:", sum(resp == "N"), "\n")
cat("logFC 分位数:", round(quantile(tt$logFC, c(0.01, 0.05, 0.5, 0.95, 0.99)), 3), "\n")
cat("|logFC|>1:", sum(abs(tt$logFC) > 1), "/", nrow(tt), "\n")
cat("FDR<0.05:", sum(tt$adj.P.Val < 0.05), "\n")

cat("\nSANITY CHECK DONE\n")
