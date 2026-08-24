#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2);library(data.table)})
set.seed(42)
dir.create("results/scrna", showW=F); dir.create("figures", showW=F)

cat("== 读取 GSE162335 免疫细胞矩阵 ==\n")
genes <- fread("data/GSE162335_SingleCellGenes.tsv.gz", header=F)$V1
barcodes <- fread("data/GSE162335_SingleCellBarcodes.tsv.gz", header=F)$V1
mtx <- readMM(gzfile("data/GSE162335_SingleCellCounts.mtx.gz"))
rownames(mtx) <- genes; colnames(mtx) <- barcodes
cat("矩阵:", nrow(mtx), "基因 x", ncol(mtx), "细胞\n")

md <- fread("data/GSE162335_SingleCellMetadata.txt.gz")
cat("元数据:", nrow(md), "行, 类型:", ncol(md), "列\n")
cat("MinorPopulations 分布:\n"); print(table(md$MinorPopulations))

md <- md[match(colnames(mtx), md$Barcodes), ]
cat("匹配细胞:", sum(!is.na(md$Barcodes)), "\n")

obj <- CreateSeuratObject(counts=mtx, meta.data=as.data.frame(md))
obj <- NormalizeData(obj)
obj$celltype <- obj$MinorPopulations
cat("Seurat 对象:", ncol(obj), "细胞,", nrow(obj), "基因\n")

hub <- intersect(c("SRGN","IL13RA2","EPHX4","PTX3","CXCL17","THBD","ADGRE2","HGF","LILRB2","VNN2",
  "SLC13A1","SLC17A8","GKN1","PGC","SYNE4","KCNJ13","IGSF9","HADH","PKIB","PTGDS",
  "DXO","SNX2","BCR","FOXK1","SH3BGRL"), rownames(obj))
cat("可用 hub 基因:", length(hub), "\n")

## 聚焦免疫细胞类型（Treg, Th17, Macrophage, CD4, CD8, NK, B, Plasma）
keep_ct <- c("Foxp3_cells","Th17_cells","mono_mac1","mono_mac2","mono_mac3",
  "act_CD8_NR4A2_hi","act_CD8_NR4A2_lo","memory_CD8","naive_CD8",
  "CD4_fos_hi","CD4_fos_lo","activated_CD4","memory_CD4","Tfh_cells",
  "NK_cells","follicular_cells","cycling_b_cells","gc_cells",
  "plasma_NFKBIA_hi","plasma_NFKBIA_lo","mast_cells","pdcs")
keep_ct <- intersect(keep_ct, unique(obj$celltype))
cat("保留细胞类型:", length(keep_ct), "\n")

obj_sub <- subset(obj, subset = celltype %in% keep_ct)
cat("子集细胞:", ncol(obj_sub), "\n")

obj_sub$celltype <- factor(obj_sub$celltype, levels=keep_ct)

pdf("figures/scrna_immune_dotplot.pdf", width=14, height=6)
print(DotPlot(obj_sub, features=hub, group.by="celltype", assay="RNA") +
  RotatedAxis() + labs(title="Hub Gene Expression in Immune Cell Types (GSE162335)"))
dev.off()
cat("dot plot 已保存: figures/scrna_immune_dotplot.pdf\n")

## UMAP 快速可视化
obj_sub <- FindVariableFeatures(obj_sub, nfeatures=2000)
obj_sub <- ScaleData(obj_sub, verbose=F)
obj_sub <- RunPCA(obj_sub, npcs=15, verbose=F)
obj_sub <- RunUMAP(obj_sub, dims=1:10, verbose=F)
pdf("figures/scrna_immune_umap.pdf", width=10, height=8)
print(DimPlot(obj_sub, group.by="celltype", label=T, repel=T))
dev.off()
cat("UMAP 已保存: figures/scrna_immune_umap.pdf\n")

saveRDS(obj_sub, "results/scrna/pouch_immune_obj.rds")
cat("\nIMMUNE SCRNA DONE\n")
cat("关键发现: hub 基因在 Treg/Th17/Macrophage/CD4/CD8/NK/B 等22种免疫细胞类型的表达 dot plot\n")
