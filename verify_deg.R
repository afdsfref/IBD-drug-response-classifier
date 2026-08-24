#!/usr/bin/env Rscript
## 核对 DEG 计数（从 CSV 直接计算）
cat("=== DEG 计数核对 ===\n")
tt_t <- read.csv("results/degs/antiTNF_DEG.csv", row.names=1)
tt_i <- read.csv("results/degs/antiIL23_DEG.csv", row.names=1)

tnf_sig <- rownames(tt_t)[tt_t$adj.P.Val<0.05 & abs(tt_t$logFC)>0.5]
il23_sig <- rownames(tt_i)[tt_i$adj.P.Val<0.05 & abs(tt_i$logFC)>0.5]
shared <- intersect(tnf_sig, il23_sig)

cat("抗TNF 显著基因总数:", length(tnf_sig), "(期望 326)\n")
cat("抗IL23 显著基因总数:", length(il23_sig), "(期望 206)\n")
cat("共享:", length(shared), "(期望 120)\n")
cat("抗TNF 特异:", length(setdiff(tnf_sig, il23_sig)), "(期望 206)\n")
cat("抗IL23 特异:", length(setdiff(il23_sig, tnf_sig)), "(期望 86)\n")

## final_sig.rds 交叉核对
fs <- readRDS("results/degs/final_sig.rds")
cat("\nfinal_sig.rds 核对:\n")
cat("抗TNF:", length(fs$sig[["antiTNF"]]), "抗IL23:", length(fs$sig[["antiIL23"]]), "\n")
