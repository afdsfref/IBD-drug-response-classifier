#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
  library(foreach)
  library(parallel)
})

set.seed(42)
dir.create("results/ml", showWarnings = FALSE)

cat("== 加载数据 ==\n")
d <- readRDS("results/merged_combat.rds")
expr <- d$expr
meta <- d$meta
sig <- readRDS("results/degs/final_sig.rds")
inter <- read.csv("results/degs/interaction_GSE73661.csv", row.names = 1)
feat_inter <- rownames(inter[inter$P.Value < 0.01, , drop = FALSE])
feat_inter <- intersect(feat_inter, rownames(expr))

feat_tnf <- intersect(sig$sig[["antiTNF"]], rownames(expr))
feat_il23 <- intersect(sig$sig[["antiIL23"]], rownames(expr))

nested_cv <- function(X, y, outer_k = 5, repeats = 5) {
  n <- nrow(X)
  aucs <- numeric(repeats)
  roc_list <- list()
  set.seed(42)
  for (r in seq_len(repeats)) {
    folds <- sample(rep(1:outer_k, length.out = n))
    pred <- numeric(n)
    for (fold in 1:outer_k) {
      test_idx <- which(folds == fold)
      train_idx <- setdiff(1:n, test_idx)
      X_tr <- X[train_idx, , drop = FALSE]
      y_tr <- y[train_idx]
      X_te <- X[test_idx, , drop = FALSE]
      ## scale within training fold
      mu <- colMeans(X_tr)
      s <- apply(X_tr, 2, sd)
      s[s == 0] <- 1
      X_tr <- scale(X_tr, center = mu, scale = s)
      X_te <- scale(X_te, center = mu, scale = s)
      cv <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = 1, nfolds = min(5, sum(y_tr), sum(1 - y_tr)), type.measure = "auc")
      pred[test_idx] <- predict(cv, X_te, s = "lambda.1se", type = "response")[, 1]
    }
    roc_obj <- roc(y, pred, quiet = TRUE)
    aucs[r] <- roc_obj$auc
    roc_list[[r]] <- roc_obj
    cat("  repeat", r, "AUC:", round(aucs[r], 3), "\n")
  }
  list(aucs = aucs, mean_auc = mean(aucs), sd_auc = sd(aucs), roc_list = roc_list, pred = pred)
}

cat("\n=== antiTNF 嵌套 5x5-CV ===\n")
idx <- meta$drug_class == "antiTNF"
X <- t(expr[feat_tnf, idx, drop = FALSE])
y <- ifelse(meta$response[idx] == "R", 1, 0)
res_tnf <- nested_cv(X, y, 5, 5)
cat("antiTNF AUC:", round(res_tnf$mean_auc, 3), "+/-", round(res_tnf$sd_auc, 3), "\n")

cat("\n=== antiIL23 嵌套 5x5-CV ===\n")
idx <- meta$drug_class == "antiIL23"
X <- t(expr[feat_il23, idx, drop = FALSE])
y <- ifelse(meta$response[idx] == "R", 1, 0)
res_il23 <- nested_cv(X, y, 5, 5)
cat("antiIL23 AUC:", round(res_il23$mean_auc, 3), "+/-", round(res_il23$sd_auc, 3), "\n")

cat("\n=== VDZ LOOCV（交互特征）===\n")
idx <- meta$drug_class == "antiIntegrin"
X <- t(expr[feat_inter, idx, drop = FALSE])
y <- ifelse(meta$response[idx] == "R", 1, 0)
set.seed(42)
pred_vdz <- numeric(nrow(X))
for (i in seq_len(nrow(X))) {
  X_tr <- X[-i, , drop = FALSE]; y_tr <- y[-i]
  X_te <- X[i, , drop = FALSE]
  mu <- colMeans(X_tr); s <- apply(X_tr, 2, sd); s[s == 0] <- 1
  X_tr <- scale(X_tr, center = mu, scale = s)
  X_te <- scale(X_te, center = mu, scale = s)
  cv <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = 1, nfolds = min(4, sum(y_tr), sum(1 - y_tr)), type.measure = "auc")
  pred_vdz[i] <- predict(cv, X_te, s = "lambda.1se", type = "response")[, 1]
}
auc_vdz <- roc(y, pred_vdz, quiet = TRUE)$auc
cat("VDZ LOOCV AUC:", round(auc_vdz, 3), "\n")

cat("\n=== 患者级三药概率矩阵 ===\n")
## 全数据模型用于跨药预测
full_tnf <- cv.glmnet(scale(t(expr[feat_tnf, meta$drug_class=="antiTNF"])), ifelse(meta$response[meta$drug_class=="antiTNF"]=="R",1,0), family="binomial", alpha=1, nfolds=5, type.measure="auc")
full_il23 <- cv.glmnet(scale(t(expr[feat_il23, meta$drug_class=="antiIL23"])), ifelse(meta$response[meta$drug_class=="antiIL23"]=="R",1,0), family="binomial", alpha=1, nfolds=5, type.measure="auc")
full_vdz <- cv.glmnet(scale(t(expr[feat_inter, meta$drug_class=="antiIntegrin"])), ifelse(meta$response[meta$drug_class=="antiIntegrin"]=="R",1,0), family="binomial", alpha=1, nfolds=4, type.measure="auc")

## 对每个患者计算三药概率
all_samples <- rownames(meta)
probs <- data.frame(
  sample = all_samples, drug = meta$drug, drug_class = meta$drug_class,
  response = meta$response,
  P_antiTNF = predict(full_tnf, scale(t(expr[feat_tnf, ])), s="lambda.1se", type="response")[,1],
  P_VDZ = predict(full_vdz, scale(t(expr[feat_inter, ])), s="lambda.1se", type="response")[,1],
  P_UST = predict(full_il23, scale(t(expr[feat_il23, ])), s="lambda.1se", type="response")[,1],
  stringsAsFactors = FALSE
)
## DDI = max - second max
probs$DDI <- apply(probs[, c("P_antiTNF","P_VDZ","P_UST")], 1, function(x) {
  s <- sort(x, decreasing = TRUE)
  s[1] - s[2]
})
probs$recommend <- apply(probs[, c("P_antiTNF","P_VDZ","P_UST")], 1, function(x) {
  c("antiTNF","VDZ","UST")[which.max(x)]
})
write.csv(probs, "results/ml/patient_prob_matrix.csv", row.names = FALSE)

cat("患者概率矩阵已保存（", nrow(probs), " 例）\n", sep = "")
cat("DDI 分布:\n")
print(summary(probs$DDI))
cat("推荐一致率（推荐药 = 实际用药）:\n")
agree <- mean(probs$recommend == probs$drug_class, na.rm = TRUE)
cat("  ", round(agree * 100, 1), "%\n", sep = "")

cat("\nNESTED CV + PROB MATRIX DONE\n")
cat("结果:\n", "antiTNF AUC:", round(res_tnf$mean_auc, 3), "+/-", round(res_tnf$sd_auc, 3), "\n", "antiIL23 AUC:", round(res_il23$mean_auc, 3), "+/-", round(res_il23$sd_auc, 3), "\n", "VDZ AUC:", round(auc_vdz, 3), "\n", sep = "")
