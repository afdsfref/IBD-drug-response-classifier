#!/usr/bin/env Rscript

## 核心分析 Step 1-2：药物特异性 DEG + 共享 vs 特异基因

suppressPackageStartupMessages({
  library(limma)
  library(UpSetR)
})

cat("== 加载合并矩阵 ==\n")
d <- readRDS("results/merged_combat.rds")
expr <- d$expr
meta <- d$meta

dir.create("results/degs", showWarnings = FALSE)

## 三类药物各跑 limma
run_limma <- function(expr, meta, drug_class) {
  idx <- meta$drug_class == drug_class
  sub_expr <- expr[, idx, drop = FALSE]
  sub_meta <- meta[idx, , drop = FALSE]
  design <- model.matrix(~ response, data = sub_meta)
  fit <- lmFit(sub_expr, design)
  fit <- eBayes(fit)
  ## 设计矩阵第二列对应响应差异（R vs NR）
  tt <- topTable(fit, coef = 2, n = Inf, adjust = "fdr")
  tt <- tt[order(tt$P.Value), ]
  return(list(tt = tt, n = ncol(sub_expr), nR = sum(sub_meta$response == "R"), nNR = sum(sub_meta$response == "NR")))
}

res <- list()
dc <- c("antiTNF", "antiIntegrin", "antiIL23")
names(dc) <- dc
res <- lapply(dc, function(cl) {
  cat("== ", cl, " ==\n")
  r <- run_limma(expr, meta, cl)
  cat("  样本:", r$n, "R:", r$nR, "NR:", r$nNR, "\n")
  cat("  FDR<0.05:", sum(r$tt$adj.P.Val < 0.05), "\n")
  cat("  |logFC|>0.5:", sum(abs(r$tt$logFC) > 0.5), "\n")
  write.csv(r$tt, file.path("results/degs", paste0(cl, "_DEG.csv")), row.names = TRUE)
  r
})

## 定义显著基因（用于后续分析，放宽阈值保留更多信号）
## 严格阈值：|logFC|>1, FDR<0.05
deg_sig <- lapply(res, function(r) {
  rownames(r$tt)[r$tt$adj.P.Val < 0.05 & abs(r$tt$logFC) > 1]
})

cat("\n===== 共享 vs 药物特异基因 =====")
all_genes <- unique(unlist(deg_sig))
cat("\n总显著基因（任意药物）:", length(all_genes), "\n")

## 两两共享
shared_antitnf_vdz <- intersect(deg_sig[["antiTNF"]], deg_sig[["antiIntegrin"]])
shared_antitnf_ust <- intersect(deg_sig[["antiTNF"]], deg_sig[["antiIL23"]])
shared_vdz_ust <- intersect(deg_sig[["antiIntegrin"]], deg_sig[["antiIL23"]])
shared_all <- Reduce(intersect, deg_sig)

cat("抗TNF+VDZ共享:", length(shared_antitnf_vdz), "\n")
cat("抗TNF+UST共享:", length(shared_antitnf_ust), "\n")
cat("VDZ+UST共享:", length(shared_vdz_ust), "\n")
cat("三药共享:", length(shared_all), "\n")

## 药物特异基因（仅在该药显著，不在其他药显著）
spec <- lapply(dc, function(cl) {
  others <- setdiff(dc, cl)
  not_other <- unique(unlist(deg_sig[others]))
  setdiff(deg_sig[[cl]], not_other)
})
names(spec) <- dc
cat("\n药物特异基因:\n")
for (cl in dc) {
  cat("  ", cl, ":", length(spec[[cl]]), "\n")
}

## 保存结果
saveRDS(list(deg_res = res, deg_sig = deg_sig, spec = spec), "results/degs/degs_summary.rds")
cat("\nDEG ANALYSIS DONE. 结果保存至 results/degs/\n")
cat("\n关键基因数（|logFC|>0.2, FDR<0.05）:\n")
for (cl in dc) {
  cat("  ", cl, ":", length(deg_sig[[cl]]), "\n")
}
cat("  三药共享:", length(shared_all), "\n")
for (cl in dc) {
  cat("  ", cl, "特异:", length(spec[[cl]]), "\n")
}
## ===== GSE73661 基因×药物交互分析（头对头差异化证据）=====
cat("\n===== GSE73661 基因×药物交互分析 =====")
d73661 <- readRDS("results/GSE73661.rds")
pd <- d73661$pdata
desc <- pd$description
therapy <- pd[["induction therapy_maintenance therapy:ch1"]]
week <- pd[["week (w):ch1"]]

## 解析应答（同 build_master_table 策略）
post_re <- regexec("UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab)", desc, perl = TRUE)
post_m <- regmatches(desc, post_re)
keep <- sapply(post_m, length) > 0
post_df <- as.data.frame(t(sapply(post_m[keep], function(x) x[2:4])), stringsAsFactors = FALSE)
colnames(post_df) <- c("status", "patient", "drug")
post_df$response <- ifelse(post_df$status == "responder (R)", "R", "NR")
post_df$key <- paste(post_df$patient, post_df$drug, sep = "_")

base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab)", desc, perl = TRUE)
base_m <- regmatches(desc, base_re)
keep_b <- sapply(base_m, length) > 0
base_df <- as.data.frame(t(sapply(base_m[keep_b], function(x) x[2:3])), stringsAsFactors = FALSE)
colnames(base_df) <- c("patient", "drug")
base_df$sample <- rownames(pd)[keep_b]
base_df$key <- paste(base_df$patient, base_df$drug, sep = "_")

rmap <- post_df$response; names(rmap) <- post_df$key
base_df$response <- unname(rmap[base_df$key])
base_df <- base_df[!is.na(base_df$response), ]
cat("\nGSE73661 基线样本带应答:", nrow(base_df), "\n")
print(table(base_df$drug, base_df$response))

## 合并表达矩阵 + 构建交互模型
expr73661 <- d73661$expr
common_genes <- intersect(rownames(expr73661), rownames(expr))
sub_expr <- expr73661[common_genes, base_df$sample, drop = FALSE]
## 探针→基因也按 median 合并
fd73661 <- d73661$fdata
keep <- !is.na(fd73661[["Gene symbol"]]) & fd73661[["Gene symbol"]] != "" & fd73661[["Gene symbol"]] != "---"
gs <- fd73661[["Gene symbol"]][keep]
sub_expr <- sub_expr[keep, , drop = FALSE]
rowsum_expr <- rowsum(sub_expr, gs, reorder = TRUE)
cnt <- table(gs)
cnt <- cnt[order(names(cnt))]
sub_expr <- rowsum_expr / as.numeric(cnt)
common2 <- intersect(rownames(sub_expr), rownames(expr))
sub_expr <- sub_expr[common2, , drop = FALSE]

## 交互模型：expression ~ drug * response
base_df$drug <- factor(base_df$drug, levels = c("infliximab", "vedolizumab"))
base_df$response <- factor(base_df$response, levels = c("R", "NR"))
design_int <- model.matrix(~ drug * response, data = base_df)
fit_int <- lmFit(sub_expr, design_int)
fit_int <- eBayes(fit_int)
tt_int <- topTable(fit_int, coef = "drugvedolizumab:responseNR", n = Inf, adjust = "fdr")
tt_int <- tt_int[order(tt_int$P.Value), ]
cat("\n基因×药物交互显著数 (FDR<0.05):", sum(tt_int$adj.P.Val < 0.05), "\n")
write.csv(tt_int, "results/degs/interaction_GSE73661.csv", row.names = TRUE)
saveRDS(tt_int, "results/degs/interaction_GSE73661.rds")
cat("\n交互前5基因:\n")
print(head(tt_int, 5))
