#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(Matrix)
  library(ggplot2)
})
set.seed(42)
dir.create("results/scrna", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

cat("== 读取 GSE116222 表达矩阵 ==\n")
fn <- "data/GSE116222_expr.txt.gz"
mat <- fread(paste("zcat", fn), sep = "\t", header = TRUE, data.table = FALSE)
rownames(mat) <- mat[, 1]
mat <- mat[, -1]
mat <- as.matrix(mat)
cat("矩阵:", nrow(mat), "基因 x", ncol(mat), "细胞\n")
cat("值范围:", paste(range(mat), collapse=" ~ "), " 中位:", median(mat), "\n")
## 判断 counts 还是归一化
is_count <- max(mat) > 25 && all(mat == round(mat), na.rm = TRUE)
cat("判断为 counts:", is_count, "\n")

sm <- Matrix(mat, sparse = TRUE)
obj <- CreateSeuratObject(counts = sm, min.cells = 3, min.features = 200)
cat("QC 后细胞:", ncol(obj), "\n")

if (is_count) {
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  cat("已做 LogNormalize\n")
} else {
  obj <- SetAssayData(obj, layer = "data", new.data = as(sm, "dgCMatrix"))
  cat("使用提供矩阵作为归一化数据\n")
}

obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
cat("高变基因:", length(VariableFeatures(obj)), "\n")
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = 30, features = VariableFeatures(obj))
obj <- FindNeighbors(obj, dims = 1:20)
obj <- FindClusters(obj, resolution = 0.6)
obj <- RunUMAP(obj, dims = 1:20)
cat("聚类数:", length(levels(Idents(obj))), "\n")

## 注释：按标记基因模块评分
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
obj <- AddModuleScore(obj, features = markers, name = "CellType")

cl_avg <- AverageExpression(obj, features = unique(unlist(markers)), assays = "RNA")$RNA
score_by_cl <- matrix(0, nrow = length(markers), ncol = ncol(cl_avg))
rownames(score_by_cl) <- names(markers); colnames(score_by_cl) <- colnames(cl_avg)
for (ct in names(markers)) {
  g <- intersect(markers[[ct]], rownames(cl_avg))
  if (length(g) > 0) score_by_cl[ct, ] <- colMeans(cl_avg[g, , drop = FALSE])
}
ct_label <- rownames(score_by_cl)[apply(score_by_cl, 2, which.max)]
names(ct_label) <- colnames(cl_avg)
obj$celltype <- ct_label[as.character(Idents(obj))]
cat("\n细胞类型分布:\n"); print(table(obj$celltype))

saveRDS(obj, "results/scrna/seurat_obj.rds")

## hub 基因 dot plot
hub <- c("SRGN", "IL13RA2", "EPHX4", "PTX3", "CXCL17", "THBD", "ADGRE2",
         "HGF", "LILRB2", "VNN2", "SLC13A1", "SLC17A8", "GKN1", "PGC",
         "SYNE4", "KCNJ13", "IGSF9", "HADH", "PKIB", "PTGDS",
         "DXO", "SNX2", "BCR", "FOXK1", "SH3BGRL")
hub <- intersect(hub, rownames(obj))
cat("可用 hub 基因:", length(hub), "\n")

pdf("figures/scrna_dotplot.pdf", width = 12, height = 6)
print(DotPlot(obj, features = hub, group.by = "celltype") +
        RotatedAxis() + labs(title = "Hub Gene Expression Across Cell Types (GSE116222)"))
dev.off()

pdf("figures/scrna_umap.pdf", width = 10, height = 8)
print(DimPlot(obj, group.by = "celltype", label = TRUE))
dev.off()

cat("\nSEURAT PIPELINE DONE\n")
cat("对象与图已保存: results/scrna/seurat_obj.rds, figures/scrna_dotplot.pdf, figures/scrna_umap.pdf\n")
