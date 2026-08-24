#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(pheatmap)})
set.seed(42)
dir.create("figures", showWarnings = FALSE)

cat("== Suppl: antiIL23 火山图 ==\n")
tt <- read.csv("results/degs/antiIL23_DEG.csv", row.names=1)
tt$sig <- ifelse(tt$adj.P.Val<0.05 & abs(tt$logFC)>0.5, "Sig", "NS")
p <- ggplot(tt, aes(logFC, -log10(adj.P.Val))) + geom_point(aes(color=sig), size=0.3) +
  scale_color_manual(values=c(Sig="red", NS="gray")) + labs(title="antiIL23 Response DEGs") + theme_minimal()
ggsave("figures/volcano_antiIL23.pdf", p, width=6, height=5)

cat("== Suppl: CMap 条形图 ==\n")
for (nm in c("antiTNF","antiIL23")) {
  cm <- read.csv(paste0("results/cmap/", nm, "_cmap.csv"))
  top <- head(cm[order(abs(cm$WTCS), decreasing=TRUE),], 10)
  top$pert <- reorder(top$pert, abs(top$WTCS))
  p <- ggplot(top, aes(abs(WTCS), pert)) + geom_col(aes(fill=WTCS>0)) +
    labs(title=paste("CMap Top Perturbations -", nm), x="|WTCS|") + theme_minimal()
  ggsave(paste0("figures/cmap_", nm, ".pdf"), p, width=7, height=4)
}

cat("== Suppl: 免疫浸润热图（前 30 显著细胞类型）==\n")
il <- readRDS("results/infiltration/imm_summary.rds")
es <- readRDS("results/infiltration/ssgsea_scores.rds")
d <- readRDS("results/merged_combat.rds")
for (cl in c("antiTNF","antiIL23")) {
  tbl <- il[[cl]]
  if (is.null(tbl) || nrow(tbl)==0) next
  top <- head(tbl[tbl$padj<0.05,], 30)
  if (nrow(top) < 3) next
  idx <- d$meta$drug_class==cl
  sub_es <- es[top$gs, idx, drop=FALSE]
  anno <- data.frame(Response=d$meta$response[idx], row.names=colnames(sub_es))
  pdf(paste0("figures/imm_", cl, ".pdf"), width=10, height=8)
  pheatmap(sub_es, annotation_col=anno, show_colnames=FALSE, fontsize_row=6,
           main=paste("Immune Signatures -", cl))
  dev.off()
  cat(cl, "免疫热图:", nrow(top), "特征\n")
}

cat("== Suppl: 亚组比较 ==\n")
sg <- readRDS("results/ml/subgroup_prior_tnf.rds")
cat("初治 AUC:", round(sg$auc_naive,3), "经治 AUC:", round(sg$auc_prior,3), "\n")
f <- data.frame(Group=c("Naive","Prior antiTNF"), AUC=c(sg$auc_naive, sg$auc_prior))
p <- ggplot(f, aes(Group, AUC, fill=Group)) + geom_col() + ylim(0,1) + 
  labs(title="UST Model AUC by Prior antiTNF") + theme_minimal()
ggsave("figures/subgroup_prior.pdf", p, width=4, height=5)

cat("SUPP FIGURES DONE\n")
