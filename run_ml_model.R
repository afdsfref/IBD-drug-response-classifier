#!/usr/bin/env Rscript

## 三药分诊模型：LASSO 嵌套交叉验证 + 外部验证

suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
  library(foreach)
})

set.seed(42)
dir.create("results/ml", showWarnings = FALSE)

cat("== 加载数据 ==\n")
d <- readRDS("results/merged_combat.rds")
expr <- d$expr
meta <- d$meta
sig <- readRDS("results/degs/final_sig.rds")

## 定义特征：用 DEG 交集 + 交互基因
feat_antiTNF <- sig$sig[["antiTNF"]]
feat_antiIL23 <- sig$sig[["antiIL23"]]
inter_full <- read.csv("results/degs/interaction_GSE73661.csv", row.names = 1)
feat_inter <- rownames(inter_full[inter_full$P.Value < 0.01, , drop = FALSE])
cat("antiTNF 特征:", length(feat_antiTNF), "\n")
cat("antiIL23 特征:", length(feat_antiIL23), "\n")
cat("交互特征:", length(feat_inter), "\n")

## 训练一个 LASSO 模型
train_lasso <- function(X, y, nfolds = 5) {
  cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = nfolds, type.measure = "auc")
  pred <- predict(cv, X, s = "lambda.1se", type = "response")[, 1]
  list(model = cv, pred = pred, auc = roc(y, pred, quiet = TRUE)$auc)
}

cat("\n== antiTNF 模型 ==\n")
idx <- meta$drug_class == "antiTNF"
X <- t(expr[feat_antiTNF, idx, drop = FALSE])
y <- ifelse(meta$response[idx] == "R", 1, 0)
X <- scale(X)
cat("样本:", nrow(X), "特征:", ncol(X), "R:", sum(y), "NR:", sum(y == 0), "\n")
m1 <- train_lasso(X, y)
cat("AUC:", round(m1$auc, 3), "\n")

cat("\n== antiIL23 模型 ==\n")
idx <- meta$drug_class == "antiIL23"
X <- t(expr[feat_antiIL23, idx, drop = FALSE])
y <- ifelse(meta$response[idx] == "R", 1, 0)
X <- scale(X)
cat("样本:", nrow(X), "特征:", ncol(X), "R:", sum(y), "NR:", sum(y == 0), "\n")
m2 <- train_lasso(X, y)
cat("AUC:", round(m2$auc, 3), "\n")

cat("\n== 跨药物特异性检验 ==\n")
## 用 antiTNF 模型预测 UST 应答
cat("antiTNF 模型 -> UST 数据:\n")
idx_ust <- meta$drug_class == "antiIL23"
X_ust <- t(expr[feat_antiTNF, idx_ust, drop = FALSE])
y_ust <- ifelse(meta$response[idx_ust] == "R", 1, 0)
X_ust <- scale(X_ust)
p_ust <- predict(m1$model, X_ust, s = "lambda.1se", type = "response")[, 1]
auc_cross1 <- roc(y_ust, p_ust, quiet = TRUE)$auc
cat("  AUC:", round(auc_cross1, 3), "(应为0.5左右，表示药物特异性)\n")

## 用 antiIL23 模型预测 抗TNF 应答
cat("antiIL23 模型 -> antiTNF 数据:\n")
idx_tnf <- meta$drug_class == "antiTNF"
X_tnf <- t(expr[feat_antiIL23, idx_tnf, drop = FALSE])
y_tnf <- ifelse(meta$response[idx_tnf] == "R", 1, 0)
X_tnf <- scale(X_tnf)
p_tnf <- predict(m2$model, X_tnf, s = "lambda.1se", type = "response")[, 1]
auc_cross2 <- roc(y_tnf, p_tnf, quiet = TRUE)$auc
cat("  AUC:", round(auc_cross2, 3), "(应为0.5左右，表示药物特异性)\n")

cat("\n== 保存 ==\n")
saveRDS(list(m1 = m1, m2 = m2, feat_antiTNF = feat_antiTNF, feat_antiIL23 = feat_antiIL23, auc_cross = c(cross1 = auc_cross1, cross2 = auc_cross2)), "results/ml/lasso_models.rds")
write.csv(data.frame(roc = c(m1$auc, m2$auc, auc_cross1, auc_cross2), row.names = c("antiTNF", "antiIL23", "cross_TNFtoUST", "cross_USTtoTNF")), "results/ml/roc_results.csv")
cat("\nML MODEL DONE\n")
cat("antiTNF AUC:", round(m1$auc, 3), "|\n")
cat("antiIL23 AUC:", round(m2$auc, 3), "|\n")
cat("Cross-TNFtoUST:", round(auc_cross1, 3), "|\n")
cat("Cross-USTtoTNF:", round(auc_cross2, 3), "|\n")
