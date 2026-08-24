#!/usr/bin/env Rscript
if (!requireNamespace("PRROC", quietly = TRUE)) install.packages("PRROC", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({library(glmnet);library(pROC);library(PRROC)})
set.seed(42)

cat("=== 抗IL23 模型校准 ===\n")
d <- readRDS("results/merged_combat.rds")
sig <- readRDS("results/degs/final_sig.rds")
feat <- intersect(sig$sig[["antiIL23"]], rownames(d$expr))
idx <- d$meta$drug_class == "antiIL23"
X <- t(d$expr[feat, idx]); y <- ifelse(d$meta$response[idx]=="R",1,0)
cat("样本:", nrow(X), "R:", sum(y), "NR:", sum(y==0), "\n")

## 下采样平衡训练
set.seed(42)
pos <- which(y==1); neg <- which(y==0)
neg_down <- sample(neg, length(pos)*2)  # 1:2 R:NR
train_idx <- c(pos, neg_down)
test_idx <- setdiff(seq_len(nrow(X)), train_idx)

X_tr <- X[train_idx,]; y_tr <- y[train_idx]
X_te <- X[test_idx,]; y_te <- y[test_idx]
mu <- colMeans(X_tr); s <- apply(X_tr,2,sd); s[s==0]<-1
X_tr <- scale(X_tr,center=mu,scale=s); X_te <- scale(X_te,center=mu,scale=s)

mdl <- cv.glmnet(X_tr, y_tr, family="binomial", alpha=1, nfolds=5, type.measure="auc")
pred <- predict(mdl, X_te, s="lambda.1se", type="response")[,1]
auc_bal <- roc(y_te, pred, quiet=T)$auc
cat("平衡训练 AUC (测试集):", round(auc_bal,3), "\n")

## 全数据嵌套 CV 校准
cat("\n== 全数据嵌套 CV 校准 ==\n")
set.seed(42)
pred_oof <- numeric(nrow(X))
folds <- sample(rep(1:5, length.out=nrow(X)))
for (fold in 1:5) {
  te <- which(folds==fold); tr <- setdiff(1:nrow(X), te)
  pos_tr <- which(y[tr]==1); neg_tr <- which(y[tr]==0)
  neg_d <- sample(neg_tr, length(pos_tr)*2)
  tr_idx <- c(pos_tr, neg_d)
  X_tr2 <- X[tr,][tr_idx,]; y_tr2 <- y[tr][tr_idx]
  X_te2 <- X[te,]
  mu2 <- colMeans(X_tr2); s2 <- apply(X_tr2,2,sd); s2[s2==0]<-1
  X_tr2 <- scale(X_tr2,center=mu2,scale=s2); X_te2 <- scale(X_te2,center=mu2,scale=s2)
  m <- cv.glmnet(X_tr2, y_tr2, family="binomial", alpha=1, nfolds=3, type.measure="auc")
  pred_oof[te] <- predict(m, X_te2, s="lambda.1se", type="response")[,1]
}
auc_oof <- roc(y, pred_oof, quiet=T)$auc
pr <- pr.curve(scores.class0=pred_oof[y==1], scores.class1=pred_oof[y==0], curve=T)
cat("校准 AUC:", round(auc_oof,3), "\n")
cat("AUPRC:", round(pr$auc.integral,3), "\n")

## 校准曲线
cat("\n== 校准曲线（分箱）==\n")
breaks <- seq(0,1,0.1)
bin <- cut(pred_oof, breaks, include.lowest=T)
cal <- aggregate(y ~ bin, data.frame(y=y,bin=bin), function(x) c(mean=mean(x),n=length(x)))
print(cal)

saveRDS(list(auc=auc_oof, auprc=pr$auc.integral, pred=pred_oof, y=y), "results/ml/il23_calibrated.rds")
cat("\nCALIBRATION DONE\n")
cat("AUC校准前:", round(roc(y, pred_oof, quiet=T)$auc,3), "-> 校准后:", round(auc_oof,3), "\n")
cat("AUPRC:", round(pr$auc.integral,3), "(R占比", round(sum(y)/length(y)*100,1), "%)\n")
