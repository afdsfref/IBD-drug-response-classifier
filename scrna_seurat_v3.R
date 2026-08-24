#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix); library(ggplot2)
})
set.seed(42)
dir.create("results/scrna", showW=F); dir.create("figures", showW=F)

cat("== 读取矩阵 ==\n")
mat <- fread(paste("zcat data/GSE116222_expr.txt.gz"), sep="\t", header=TRUE, data.table=FALSE)
rownames(mat) <- mat[,1]; mat <- mat[,-1]; mat <- as.matrix(mat)
cat("矩阵:", nrow(mat), "x", ncol(mat), "\n范围:", round(range(mat),2), "\n")

## 统一转成 counts（若已归一化，反向变换）
if (max(mat) > 25 && all(mat == round(mat), na.rm=TRUE)) {
  cat("原始数据为 counts\n")
  sm <- Matrix(mat, sparse=TRUE)
} else {
  cat("原始数据为归一化值，反转换为伪 counts\n")
  sm <- round(expm1(mat) * 10000)
  sm <- Matrix(sm, sparse=TRUE)
}

obj <- CreateSeuratObject(counts=sm, min.cells=3, min.features=200)
cat("QC 后细胞:", ncol(obj), "\n")
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method="vst", nfeatures=3000)
cat("高变基因:", length(VariableFeatures(obj)), "\n")
obj <- ScaleData(obj, features=VariableFeatures(obj))
obj <- RunPCA(obj, npcs=30, features=VariableFeatures(obj))
obj <- FindNeighbors(obj, dims=1:15)
obj <- FindClusters(obj, resolution=0.5)
obj <- RunUMAP(obj, dims=1:15)
cat("聚类数:", length(levels(Idents(obj))), "\n")

markers <- list(Treg=c("FOXP3","IL2RA","CTLA4"), Th17=c("RORC","IL17A","CCR6"),
  Macro=c("CD14","CD68","C1QA"), Neutro=c("ELANE","FCGR3B","CXCR2"),
  CD4T=c("CD3E","CD4","IL7R"), CD8T=c("CD3E","CD8A","GZMB"),
  NK=c("NKG7","GNLY","KLRD1"), B=c("CD19","MS4A1","CD79A"),
  Plasma=c("JCHAIN","MZB1","SDC1"), Stromal=c("COL1A1","VIM","PDGFRA"),
  Epithelial=c("EPCAM","KRT8","KRT18"))

cl_avg <- AverageExpression(obj, features=unique(unlist(markers)))$RNA
sc <- matrix(0, nrow=length(markers), ncol=ncol(cl_avg)); rownames(sc)<-names(markers); colnames(sc)<-colnames(cl_avg)
for (ct in names(markers)) { g <- intersect(markers[[ct]], rownames(cl_avg)); if (length(g)>0) sc[ct,] <- colMeans(cl_avg[g,,drop=FALSE]) }
obj$celltype <- rownames(sc)[apply(sc,2,which.max)][as.character(Idents(obj))]
cat("\n细胞类型:\n"); print(table(obj$celltype))

saveRDS(obj, "results/scrna/seurat_obj.rds")

hub <- intersect(c("SRGN","IL13RA2","EPHX4","PTX3","CXCL17","THBD","ADGRE2","HGF","LILRB2","VNN2",
  "SLC13A1","SLC17A8","GKN1","PGC","SYNE4","KCNJ13","IGSF9","HADH","PKIB","PTGDS",
  "DXO","SNX2","BCR","FOXK1","SH3BGRL"), rownames(obj))
cat("hub 基因:", length(hub), "\n")

pdf("figures/scrna_dotplot.pdf", width=12, height=6)
print(DotPlot(obj, features=hub, group.by="celltype") + RotatedAxis() + labs(title="Hub Gene Expression (GSE116222)"))
dev.off()
pdf("figures/scrna_umap.pdf", width=10, height=8)
print(DimPlot(obj, group.by="celltype", label=TRUE))
dev.off()
cat("\nSEURAT DONE\n")
