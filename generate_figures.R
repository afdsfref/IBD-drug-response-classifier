#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(pROC);library(UpSetR);library(pheatmap)})
set.seed(42)
dir.create("figures", showWarnings = FALSE)

cat("== Figure 1: 火山图 抗TNF ==\n")
tt <- read.csv("results/degs/antiTNF_DEG.csv", row.names = 1)
tt$gene <- rownames(tt); tt$sig <- ifelse(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5, "Sig", "NS")
p <- ggplot(tt, aes(logFC, -log10(adj.P.Val))) + geom_point(aes(color=sig), size=0.3) +
  scale_color_manual(values=c(Sig="red", NS="gray")) + labs(title="antiTNF Response DEGs") + theme_minimal()
ggsave("figures/volcano_antiTNF.pdf", p, width=6, height=5)

cat("== Figure 2: 共享/特异 Upset ==\n")
sig <- readRDS("results/degs/final_sig.rds")
d <- readRDS("results/merged_combat.rds")
tt_t <- read.csv("results/degs/antiTNF_DEG.csv", row.names=1)
tt_i <- read.csv("results/degs/antiIL23_DEG.csv", row.names=1)
shared <- intersect(rownames(tt_t)[tt_t$adj.P.Val<0.05&abs(tt_t$logFC)>0.5], rownames(tt_i)[tt_i$adj.P.Val<0.05&abs(tt_i$logFC)>0.5])
pdf("figures/upset_sig.pdf", width=7, height=5)
upset(fromList(list(antiTNF=sig$sig[["antiTNF"]], antiIL23=sig$sig[["antiIL23"]], shared=shared)), order.by="freq")
dev.off()

cat("== Figure 3: DDI 分布 ==\n")
probs <- read.csv("results/ml/patient_prob_matrix.csv")
p <- ggplot(probs, aes(DDI)) + geom_histogram(bins=30, fill="steelblue", alpha=0.8) +
  geom_vline(xintercept=0.2, linetype="dashed", color="red") + annotate("text", x=0.22, y=Inf, label="DDI=0.2", vjust=2, hjust=0, color="red", size=3) +
  labs(title="Drug Differentiation Index Distribution", x="DDI", y="Count") + theme_minimal()
ggsave("figures/DDI_distribution.pdf", p, width=6, height=4)

cat("== Figure 4: 患者概率热图（抽样 100 例）==\n")
idx <- sample(nrow(probs), min(100, nrow(probs)))
hm <- as.matrix(probs[idx, c("P_antiTNF","P_VDZ","P_UST")])
rownames(hm) <- probs$sample[idx]
anno <- data.frame(Actual=probs$drug_class[idx], Response=probs$response[idx], row.names=probs$sample[idx])
pdf("figures/prob_heatmap.pdf", width=8, height=6)
pheatmap(hm, annotation_row=anno, cluster_cols=FALSE, main="Patient-Level Response Probabilities (100 samples)", fontsize_row=4)
dev.off()

cat("== Figure 5: ROC 曲线 ==\n")
il <- readRDS("results/ml/il23_calibrated.rds")
roc_il <- roc(il$y, il$pred, quiet=TRUE)
vd <- readRDS("results/ml/v212849.rds")
d21 <- readRDS("results/GSE212849.rds")
y_mh <- as.numeric(d21$pdata[["mucosal healing at week 6:ch1"]]=="Y")
roc_ext <- roc(y_mh, vd$pred, quiet=TRUE)
pdf("figures/roc_models.pdf", width=7, height=6)
plot(roc_il, col="blue", main="Model ROC Curves")
plot(roc_ext, col="red", add=TRUE)
legend("bottomright", legend=c(paste("antiIL23 calibrated AUC=", round(roc_il$auc,3)),
                                paste("antiTNF external (GSE212849) AUC=", round(roc_ext$auc,3))),
       col=c("blue","red"), lty=1)
dev.off()

cat("== Figure 6: GSEA 条形图 ==\n")
gsea <- read.csv("results/enrich/GSEA_antiTNF.csv")
top10 <- head(gsea[order(gsea$p.adjust),], 10)
top10$Description <- factor(top10$Description, levels=rev(top10$Description))
p <- ggplot(top10, aes(NES, Description)) + geom_col(aes(fill=p.adjust<0.05)) + labs(title="GSEA: antiTNF Response") + theme_minimal()
ggsave("figures/gsea_antiTNF.pdf", p, width=7, height=5)

cat("\nFIGURES GENERATED\n")
