#!/usr/bin/env Rscript

## 核心分析：药物特异性 DEG + 共享/特异 + GSE73661 交互

suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(UpSetR))
cat("== 加载合并矩阵 ==\n")
d <- readRDS("results/merged_combat.rds")
expr <- d$expr
meta <- d$meta
dir.create("results/degs", showWarnings = FALSE)

run_limma <- function(expr, meta, drug_class) {
  idx <- meta$drug_class == drug_class
  sub_expr <- expr[, idx, drop = FALSE]
  sub_meta <- meta[idx, , drop = FALSE]
  design <- model.matrix(~ response, data = sub_meta)
  fit <- lmFit(sub_expr, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = 2, n = Inf, adjust = "fdr")
  tt <- tt[order(tt$P.Value), ]
  list(tt = tt, n = ncol(sub_expr), nR = sum(sub_meta$response == "R"), nNR = sum(sub_meta$response == "NR"))
}

dc <- c("antiTNF", "antiIntegrin", "antiIL23")
res <- lapply(dc, function(cl) {
  cat("== ", cl, " ==\n")
  r <- run_limma(expr, meta, cl)
  cat("  样本:", r$n, "R:", r$nR, "NR:", r$nNR, "\n")
  cat("  FDR<0.05:", sum(r$tt$adj.P.Val < 0.05), "\n")
  cat("  |logFC|>1:", sum(abs(r$tt$logFC) > 1), "\n")
  write.csv(r$tt, file.path("results/degs", paste0(cl, "_DEG.csv")), row.names = TRUE)
  r
})

## 严格阈值
deg_sig <- lapply(res, function(r) {
  rownames(r$tt)[r$tt$adj.P.Val < 0.05 & abs(r$tt$logFC) > 1]
})

cat("\n===== 共享 vs 药物特异基因 (|logFC|>1, FDR<0.05) =====")
for (cl in dc) cat("\n  ", cl, ":", length(deg_sig[[cl]]))
shared_all <- Reduce(intersect, deg_sig)
cat("\n三药共享:", length(shared_all), "\n")

spec <- lapply(dc, function(cl) {
  others <- setdiff(dc, cl)
  setdiff(deg_sig[[cl]], unique(unlist(deg_sig[others])))
})
names(spec) <- dc
for (cl in dc) cat("  ", cl, "特异:", length(spec[[cl]]), "\n")

saveRDS(list(deg_res = res, deg_sig = deg_sig, spec = spec), "results/degs/degs_summary.rds")

## ===== GSE73661 交互分析 =====
cat("\n===== GSE73661 基因×药物交互分析 =====")
d73661 <- readRDS("results/GSE73661.rds")
pd <- d73661$pdata
desc <- pd$description
therapy <- pd[["induction therapy_maintenance therapy:ch1"]]

post_re <- regexec("UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab)", desc, perl = TRUE)
post_m <- regmatches(desc, post_re)
keep <- sapply(post_m, length) > 0
post_df <- data.frame(t(sapply(post_m[keep], function(x) x[2:4])), stringsAsFactors = FALSE)
colnames(post_df) <- c("status", "patient", "drug")
post_df$response <- ifelse(post_df$status == "responder (R)", "R", "NR")
post_df$key <- paste(post_df$patient, post_df$drug, sep = "_")

base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab)", desc, perl = TRUE)
base_m <- regmatches(desc, base_re)
keep_b <- sapply(base_m, length) > 0
base_df <- data.frame(t(sapply(base_m[keep_b], function(x) x[2:3])), stringsAsFactors = FALSE)
colnames(base_df) <- c("patient", "drug")
base_df$sample <- rownames(pd)[keep_b]
base_df$key <- paste(base_df$patient, base_df$drug, sep = "_")
rmap <- post_df$response; names(rmap) <- post_df$key
base_df$response <- unname(rmap[base_df$key])
base_df <- base_df[!is.na(base_df$response), ]
cat("\n交互样本:", nrow(base_df), "IFX:", sum(base_df$drug == "infliximab"), "VDZ:", sum(base_df$drug == "vedolizumab"), "\n")
print(table(base_df$drug, base_df$response))

## 基因折叠（全部 GSE73661 原始探针）
raw <- d73661$expr
fd <- d73661$fdata
keep <- !is.na(fd[["Gene symbol"]]) & fd[["Gene symbol"]] != "" & fd[["Gene symbol"]] != "---"
gs <- fd[["Gene symbol"]][keep]
raw <- raw[keep, , drop = FALSE]
rs <- rowsum(raw, gs, reorder = TRUE)
cnt <- table(gs); cnt <- cnt[order(names(cnt))]
raw_genes <- rs / as.numeric(cnt)
sub_expr <- raw_genes[, base_df$sample, drop = FALSE]

cat("基因矩阵:", nrow(sub_expr), "x", ncol(sub_expr), "\n")

base_df$drug <- factor(base_df$drug, levels = c("infliximab", "vedolizumab"))
base_df$response <- factor(base_df$response, levels = c("R", "NR"))
design_int <- model.matrix(~ drug * response, data = base_df)
fit_int <- lmFit(sub_expr, design_int)
fit_int <- eBayes(fit_int)
tt_int <- topTable(fit_int, coef = "drugvedolizumab:responseNR", n = Inf, adjust = "fdr")
tt_int <- tt_int[order(tt_int$P.Value), ]
cat("交互 FDR<0.05:", sum(tt_int$adj.P.Val < 0.05), "\n")
cat("交互 P<0.01:", sum(tt_int$P.Value < 0.01), "\n")
print(head(tt_int[tt_int$P.Value < 0.01, ], 5))
write.csv(tt_int, "results/degs/interaction_GSE73661.csv", row.names = TRUE)
cat("\nDEG + INTERACTION ANALYSIS DONE\n")
