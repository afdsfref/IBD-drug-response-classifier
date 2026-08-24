#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(GSVA);library(msigdbr);library(pheatmap)})
set.seed(42)
dir.create("results/infiltration", showWarnings = FALSE)

cat("== 加载数据 ==\n")
d <- readRDS("results/merged_combat.rds")
meta <- d$meta; expr <- d$expr

cat("== 构建 C7 免疫基因集 ==\n")
c7 <- msigdbr(species = "Homo sapiens", category = "C7")
gsets <- split(c7$gene_symbol, c7$gs_name)
gsets <- gsets[sapply(gsets, length) >= 10]
cat("免疫基因集数:", length(gsets), "\n")

cat("== ssGSEA 评分 ==\n")
es <- tryCatch(
  {
    p <- GSVA::ssgseaParam(exprData = as.matrix(expr), geneSets = gsets)
    GSVA::gsva(p, verbose = FALSE)
  },
  error = function(e) {
    cat("新 API 失败，用旧 API:", conditionMessage(e), "\n")
    GSVA::gsva(as.matrix(expr), gsets, method = "ssgsea", verbose = FALSE, parallel.sz = 8)
  }
)
es <- as.matrix(es)
saveRDS(es, "results/infiltration/ssgsea_scores.rds")
cat("评分矩阵:", nrow(es), "基因集 x", ncol(es), "样本\n")

cat("== 各药物 R vs NR 差异 ==\n")
dc <- c("antiTNF", "antiIntegrin", "antiIL23")
all_res <- list()
for (cl in dc) {
  idx <- meta$drug_class == cl
  sub_es <- es[, idx, drop = FALSE]
  resp <- meta$response[idx]
  if (sum(resp == "R") < 3 || sum(resp == "NR") < 3) { cat(cl, ": 样本不足\n"); next }
  pvals <- apply(sub_es, 1, function(x) wilcox.test(x ~ resp)$p.value)
  fc <- rowMeans(sub_es[, resp == "R", drop = FALSE]) - rowMeans(sub_es[, resp == "NR", drop = FALSE])
  tbl <- data.frame(gs = rownames(sub_es), fc = fc, pval = pvals, padj = p.adjust(pvals, "BH"))
  tbl <- tbl[order(tbl$pval), ]
  write.csv(tbl, paste0("results/infiltration/", cl, "_imm.csv"), row.names = FALSE)
  cat(cl, ": 显著 FDR<0.05:", sum(tbl$padj < 0.05), "/", nrow(tbl), "\n")
  cat("  前5:", paste(head(tbl$gs, 5), collapse = ", "), "\n")
  all_res[[cl]] <- tbl
}
saveRDS(all_res, "results/infiltration/imm_summary.rds")
cat("\nINFILTRATION DONE\n")
