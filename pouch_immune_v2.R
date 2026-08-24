#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2);library(data.table)})
set.seed(42)
dir.create("results/scrna", showW=F); dir.create("figures", showW=F)

cat("== 读取 GSE162335 ==\n")
genes <- fread("data/GSE162335_SingleCellGenes.tsv.gz", header=F)$V1
barcodes <- fread("data/GSE162335_SingleCellBarcodes.tsv.gz", header=F)$V1
# full barcode kept
mtx <- readMM(gzfile("data/GSE162335_SingleCellCounts.mtx.gz"))
## 处理重复基因名
if (any(duplicated(genes))) {
  cat("去重前基因:", length(genes), "重复:", sum(duplicated(genes)), "\n")
  genes <- make.unique(genes)
}
rownames(mtx) <- genes; colnames(mtx) <- barcodes
cat("矩阵:", nrow(mtx), "x", ncol(mtx), "\n")

md <- fread("data/GSE162335_SingleCellMetadata.txt.gz")
cat("MinorPopulations:\n"); print(table(md$MinorPopulations))

md$cell_id <- paste0(md$orig.ident, ":", md$Barcodes); md <- md[match(colnames(mtx), md$cell_id), ]
rownames(md) <- md$cell_id
cat("匹配:", sum(!is.na(md$Barcodes)), "/", ncol(mtx), "\n")

obj <- CreateSeuratObject(counts=mtx, meta.data=as.data.frame(md))
obj <- NormalizeData(obj)
obj$celltype <- obj$MinorPopulations
cat("Seurat 对象:", ncol(obj), "细胞,", nrow(obj), "基因\n")

hub <- intersect(c("SRGN","IL13RA2","EPHX4","PTX3","CXCL17","THBD","ADGRE2","HGF","LILRB2","VNN2",
  "SLC13A1","SLC17A8","GKN1","PGC","SYNE4","KCNJ13","IGSF9","HADH","PKIB","PTGDS",
  "DXO","SNX2","BCR","FOXK1","SH3BGRL"), rownames(obj))
cat("hub 基因:", length(hub), "\n")

keep_ct <- c("Foxp3_cells","Th17_cells","mono_mac1","mono_mac2","mono_mac3",
  "act_CD8_NR4A2_hi","act_CD8_NR4A2_lo","memory_CD8","naive_CD8",
  "CD4_fos_hi","CD4_fos_lo","activated_CD4","memory_CD4","Tfh_cells",
  "NK_cells","follicular_cells","cycling_b_cells","gc_cells",
  "plasma_NFKBIA_hi","plasma_NFKBIA_lo","mast_cells","pdcs")
keep_ct <- intersect(keep_ct, unique(obj$celltype))
cat("细胞类型:", length(keep_ct), "\n")

obj_sub <- subset(obj, subset = celltype %in% keep_ct)
cat("子集:", ncol(obj_sub), "细胞\n")
obj_sub$celltype <- factor(obj_sub$celltype, levels=keep_ct)

pdf("figures/scrna_immune_dotplot.pdf", width=14, height=6)
print(DotPlot(obj_sub, features=hub, group.by="celltype") + RotatedAxis() + labs(title="Hub Genes in Immune Cells (GSE162335)"))
dev.off()
cat("dot plot 已保存\n")

obj_sub <- FindVariableFeatures(obj_sub, nfeatures=2000, verbose=F)
obj_sub <- ScaleData(obj_sub, verbose=F)
obj_sub <- RunPCA(obj_sub, npcs=15, verbose=F)
obj_sub <- RunUMAP(obj_sub, dims=1:10, verbose=F)
pdf("figures/scrna_immune_umap.pdf", width=10, height=8)
print(DimPlot(obj_sub, group.by="celltype", label=T, repel=T))
dev.off()
cat("UMAP 已保存\n")
saveRDS(obj_sub, "results/scrna/pouch_immune_obj.rds")
cat("\nIMMUNE SCRNA DONE\n")
