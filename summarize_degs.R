#!/usr/bin/env Rscript

cat("=== 重新汇总 DEG (|logFC|>0.5, FDR<0.05) ===\n")
dc <- c("antiTNF","antiIntegrin","antiIL23")
tts <- list()
sig <- list()
for (cl in dc) {
  tt <- read.csv(file.path("results/degs", paste0(cl, "_DEG.csv")), row.names = 1)
  tts[[cl]] <- tt
  sig[[cl]] <- rownames(tt)[which(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5)]
  cat("  ", cl, ":", length(sig[[cl]]), " (", sum(tt$adj.P.Val < 0.05), " FDR<0.05, ",
      sum(abs(tt$logFC) > 0.5), " |logFC|>0.5)\n", sep = "")
}

cat("\n--- 共享与特异 ---\n")
shared_all <- Reduce(intersect, sig)
cat("三药共享:", length(shared_all), "\n")
for (cl in dc) {
  others <- setdiff(dc, cl)
  sp <- setdiff(sig[[cl]], unique(unlist(sig[others])))
  cat("  ", cl, "特异:", length(sp), "\n")
}

cat("\n--- 交互基因 (P<0.01) ---\n")
inter <- read.csv("results/degs/interaction_GSE73661.csv", row.names = 1)
inter_sig <- rownames(inter)[inter$P.Value < 0.01]
cat("交互 P<0.01:", length(inter_sig), "\n")
cat("前5交互基因:", paste(head(inter_sig, 5), collapse = ", "), "\n")

saveRDS(list(sig = sig, inter = inter_sig, shared = shared_all), "results/degs/final_sig.rds")
cat("\nDONE - saved to results/degs/final_sig.rds\n")
cat("推荐下一步: 三药分诊模型 (scripts/run_ml_model.R)\n")
