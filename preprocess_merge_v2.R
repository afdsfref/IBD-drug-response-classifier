#!/usr/bin/env Rscript

## 预处理合并 v2：探针→基因、共有基因、合并矩阵、ComBat 批次校正
## 注意：d$expr 是 matrix（非 ExpressionSet），直接从 exprs 存入

suppressPackageStartupMessages({
  library(limma)
  library(sva)
  library(matrixStats)
})

cohort <- read.csv("results/master_baseline_cohort.csv", stringsAsFactors = FALSE)
cat("基线队列样本数:", nrow(cohort), "\n")

datasets <- c("GSE16879", "GSE206285", "GSE92415", "GSE73661")

collapse_to_gene <- function(expr_mat, fd, gene_col = "Gene symbol") {
  sym <- fd[[gene_col]]
  keep <- !is.na(sym) & sym != "" & sym != "---"
  expr_mat <- expr_mat[keep, , drop = FALSE]
  sym <- sym[keep]
  ## 按基因符号求和，再调整均值
  expr_mat <- as.matrix(expr_mat)
  expr_mat <- rowsum(expr_mat, sym, reorder = TRUE)
  ## rowsum 后的行名为基因符号，无需再除以 counts（保持 summed 表达量也行）
  ## 但为了保持表达量量级一致，按重复数缩放
  cnt <- table(sym)
  cnt <- cnt[order(names(cnt))]
  expr_mat <- expr_mat / as.numeric(cnt)
  return(expr_mat)
}

gene_sets <- list()
expr_list <- list()

## 自动检测并 log2 变换（如果数据明显不是 log 尺度）
to_log2 <- function(e) {
  med <- median(e, na.rm = TRUE)
  if (med > 20) {
    cat("  中位数", round(med, 1), "> 20，应用 log2(x+1) 变换\n")
    e <- log2(e + 1)
  }
  e
}

for (acc in datasets) {
  cat("\n== ", acc, " ==\n")
  d <- readRDS(file.path("results", paste0(acc, ".rds")))
  expr <- d$expr
  fd <- d$fdata
  cat("  原始探针:", nrow(expr), "x样本:", ncol(expr), "\n")
  expr <- to_log2(expr)
  e <- collapse_to_gene(expr, fd, "Gene symbol")
  cat("  基因级:", nrow(e), "x", ncol(e), "\n")
  expr_list[[acc]] <- e
  gene_sets[[acc]] <- rownames(e)
}

## 共有基因
common <- Reduce(intersect, gene_sets)
cat("\n共有基因:", length(common), "\n")

## 只保留基线队列样本，取共有基因子集
merged <- NULL
meta_list <- list()
for (acc in datasets) {
  e <- expr_list[[acc]][common, , drop = FALSE]
  samps <- intersect(colnames(e), cohort$sample[cohort$dataset == acc])
  e <- e[, samps, drop = FALSE]
  cat(acc, "：基线队列", length(samps), "样本\n")
  merged <- cbind(merged, e)
  m <- cohort[cohort$sample %in% samps, , drop = FALSE]
  rownames(m) <- m$sample
  meta_list[[acc]] <- m[colnames(e), , drop = FALSE]
}
meta <- do.call(rbind, meta_list)
cat("合并矩阵:", nrow(merged), "基因 x", ncol(merged), "样本\n")

## ComBat 批次校正
batch <- factor(meta$dataset)
mod <- model.matrix(~ response, data = meta)
combat <- ComBat(dat = as.matrix(merged), batch = batch, mod = mod, par.prior = TRUE)

## 保存
saveRDS(list(expr = combat, meta = meta), "results/merged_combat.rds")
write.csv(meta, "results/merged_meta.csv", row.names = FALSE)
write.csv(combat[1:min(100, nrow(combat)), ], "results/merged_combat_head.csv")

cat("\nMERGED + COMBAT DONE.\n")
cat("基因数:", nrow(combat), "样本数:", ncol(combat), "\n")
cat("应答分布:\n")
print(table(meta$drug_class, meta$response))
