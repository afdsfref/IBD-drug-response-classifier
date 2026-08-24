#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
cat("== 加载 Seurat 对象 ==\n")
obj <- readRDS("results/scrna/seurat_obj.rds")
cat("细胞:", ncol(obj), "基因:", nrow(obj), "聚类:", length(levels(Idents(obj))), "\n")

markers <- list(Treg=c("FOXP3","IL2RA","CTLA4"), Th17=c("RORC","IL17A","CCR6"),
  Macro=c("CD14","CD68","C1QA"), Neutro=c("ELANE","FCGR3B","CXCR2"),
  CD4T=c("CD3E","CD4","IL7R"), CD8T=c("CD3E","CD8A","GZMB"),
  NK=c("NKG7","GNLY","KLRD1"), B=c("CD19","MS4A1","CD79A"),
  Plasma=c("JCHAIN","MZB1","SDC1"), Stromal=c("COL1A1","VIM","PDGFRA"),
  Epithelial=c("EPCAM","KRT8","KRT18"))

cl_avg <- AverageExpression(obj, features=unique(unlist(markers)))$RNA
sc <- sapply(names(markers), function(ct) {
  g <- intersect(markers[[ct]], rownames(cl_avg))
  if (length(g) == 0) return(rep(0, ncol(cl_avg)))
  colMeans(cl_avg[g, , drop=FALSE])
})
rownames(sc) <- colnames(cl_avg)
ct_per_cluster <- colnames(sc)[apply(sc, 1, which.max)]
names(ct_per_cluster) <- rownames(sc)
cat("\n聚类-细胞类型映射:\n"); print(ct_per_cluster)

obj$celltype <- unname(ct_per_cluster[paste0("g", Idents(obj))])
cat("\n细胞类型分布:\n"); print(table(obj$celltype))

saveRDS(obj, "results/scrna/seurat_obj_annotated.rds")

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
cat("\nANNOTATION FIX DONE\n")
cat("图: figures/scrna_dotplot.pdf, figures/scrna_umap.pdf\n")
