#!/usr/bin/env Rscript
## 快速 scRNA-seq 细胞类型定位：GSE116222 (Smillie UC)
## 使用 grep 提取目标基因行，避免加载全矩阵

suppressPackageStartupMessages({library(ggplot2);library(pheatmap)})
set.seed(42)
dir.create("figures", showWarnings = FALSE)

fn <- "data/GSE116222_expr.txt.gz"

## 定义细胞类型标记基因
markers <- list(
  Treg = c("FOXP3", "IL2RA", "CTLA4"),
  Th17 = c("RORC", "IL17A", "CCR6"),
  Macrophage = c("CD14", "CD68", "C1QA"),
  Neutrophil = c("ELANE", "FCGR3B", "CXCR2"),
  CD4_T = c("CD3E", "CD4", "IL7R"),
  CD8_T = c("CD3E", "CD8A", "GZMB"),
  NK = c("NKG7", "GNLY", "KLRD1"),
  B_cell = c("CD19", "MS4A1", "CD79A"),
  Plasma = c("JCHAIN", "MZB1", "SDC1"),
  Stromal = c("COL1A1", "VIM", "PDGFRA"),
  Epithelial = c("EPCAM", "KRT8", "KRT18")
)
## hub 基因（抗TNF 前10 + 抗IL23 前10 + 交互前5）
hub <- c("SRGN", "IL13RA2", "EPHX4", "PTX3", "CXCL17",
         "THBD", "ADGRE2", "HGF", "LILRB2", "VNN2",
         "SLC13A1", "SLC17A8", "GKN1", "PGC", "SYNE4",
         "KCNJ13", "IGSF9", "HADH", "PKIB", "PTGDS",
         "DXO", "SNX2", "BCR", "FOXK1", "SH3BGRL")

all_genes <- unique(c(unlist(markers), hub))
pattern <- paste0("^", paste(all_genes, collapse = "|^"))

cat("目标基因数:", length(all_genes), "\n")
cat("提取表达矩阵选用基因...\n")
cells <- system(paste("zcat", fn, "| head -1"), intern = TRUE)
cell_names <- strsplit(cells, "\t")[[1]]
cat("细胞数:", length(cell_names), "\n")

## 提取目标基因行
cmd <- paste0("zcat ", fn, " | grep -wE '", pattern, "'")
raw <- system(cmd, intern = TRUE)
cat("匹配到基因:", length(raw), "\n")

## 解析矩阵
mat <- do.call(rbind, strsplit(raw, "\t"))
rownames(mat) <- mat[, 1]
mat <- mat[, -1]
mode(mat) <- "numeric"
mat <- t(mat)  # 转成 cells x genes
cat("矩阵:", nrow(mat), "cells x", ncol(mat), "genes\n")

## 计算细胞类型分数（标记基因平均表达）
celltype_scores <- sapply(names(markers), function(ct) {
  g <- intersect(markers[[ct]], colnames(mat))
  if (length(g) == 0) return(rep(0, nrow(mat)))
  rowMeans(mat[, g, drop = FALSE])
})
rownames(celltype_scores) <- colnames(celltype_scores) <- NULL  # 不需要
pred_ct <- apply(celltype_scores, 1, which.max)
ct_names <- names(markers)[pred_ct]
cat("细胞类型分布:\n"); print(table(ct_names))

## 计算 hub 基因在每种细胞类型中的平均表达
hub_genes <- intersect(hub, colnames(mat))
cat("可用 hub 基因:", length(hub_genes), "\n")
avg_expr <- aggregate(mat[, hub_genes, drop = FALSE], by = list(ct_names), FUN = mean, na.rm = TRUE)
rownames(avg_expr) <- avg_expr$Group.1; avg_expr$Group.1 <- NULL
avg_expr <- as.matrix(avg_expr)

## 保留主要细胞类型（弃掉 Stromal/Epithelial 已不重要）
keep_ct <- names(table(ct_names)[table(ct_names) >= 10])
keep_ct <- intersect(keep_ct, c("Treg","Th17","Macrophage","Neutrophil","CD4_T","CD8_T","NK","B_cell","Plasma"))
avg_expr <- avg_expr[keep_ct, , drop = FALSE]

## 去掉零方差基因（pheatmap scale 会报错）
genes_keep <- apply(avg_expr, 2, sd, na.rm = TRUE) > 0
avg_expr <- avg_expr[, genes_keep, drop = FALSE]
if (ncol(avg_expr) < 2) avg_expr <- avg_expr + 1

## 绘制热图
pdf("figures/scrna_hub_celltypes.pdf", width = 10, height = 6)
pheatmap::pheatmap(t(avg_expr), scale = "row", main = "Hub Gene Expression by Cell Type (Smillie UC Atlas)",
                   fontsize_row = 8, fontsize_col = 10)
dev.off()
cat("图已保存: figures/scrna_hub_celltypes.pdf\n")

cat("\nSCRNA CELLTYPE ANALYSIS DONE\n")
cat("关键发现:\n")
for (ct in keep_ct) {
  top <- names(sort(avg_expr[ct, ], decreasing = TRUE))[1:3]
  cat("  ", ct, "高表达:", paste(top, collapse = ", "), "\n")
}
