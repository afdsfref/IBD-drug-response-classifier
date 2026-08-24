#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC)})
set.seed(42)
cat("=== 乌司奴亚组：初治 vs 既往抗TNF ===\n")

## 加载补充临床数据
clin <- read.delim(gzfile("data/GSE206285_additional_sample_metadata.tsv.gz"), stringsAsFactors=FALSE, check.names=FALSE)
cat("临床表样本:", nrow(clin), "\n")
cat("列名:", colnames(clin), "\n")
cat("Anti_TNF_history 分布:\n"); print(table(clin[["Field[Anti_TNF_history]"]], useNA="ifany"))

## 合并到 antiIL23 队列
d <- readRDS("results/merged_combat.rds")
sig <- readRDS("results/degs/final_sig.rds")
idx <- d$meta$drug_class=="antiIL23"
meta_u <- d$meta[idx,,drop=FALSE]
expr_u <- d$expr[,idx]
y <- meta_u$response=="R"
cat("队列样本:", nrow(meta_u), "R:", sum(y), "\n")

## 通过 GSM 匹配
clin_map <- clin[["Field[Anti_TNF_history]"]]
names(clin_map) <- clin$Accession
hist_u <- unname(clin_map[rownames(meta_u)])
## 合并矩阵的样本名带数据集前缀，去掉
hist_u <- unname(clin_map[gsub("^GSE[0-9]+\\.", "", rownames(meta_u))])
cat("匹配率:", sum(!is.na(hist_u))/nrow(meta_u), "\n")
print(table(hist_u, useNA="ifany"))

## 应答率比较
cat("\n--- 应答率 ---\n")
print(table(hist_u, y))
cat("初治应答率:", round(mean(y[!is.na(hist_u) & hist_u=="N"])*100,1), "%\n")
cat("经治应答率:", round(mean(y[!is.na(hist_u) & hist_u=="Y"])*100,1), "%\n")
if (sum(!is.na(hist_u) & hist_u=="N")>5 & sum(!is.na(hist_u) & hist_u=="Y")>5) {
  tb <- table(hist_u, y); ft <- fisher.test(tb); cat("Fisher P:", round(ft$p.value,4), "\n")
}

## 按亚组评估模型（组内 5 折 CV）
feat <- intersect(sig$sig[["antiIL23"]], rownames(expr_u))
eval_sub <- function(mask) {
  X <- t(expr_u[feat,mask,drop=FALSE]); yy <- as.numeric(y[mask])
  if (sum(yy)==0 | sum(1-yy)==0 | length(yy)<8) return(NA)
  pred <- numeric(length(yy)); folds <- sample(rep(1:5,length.out=length(yy)))
  for (fold in 1:5) {
    te <- which(folds==fold); tr <- setdiff(1:length(yy),te)
    Xt <- X[tr,]; yt <- yy[tr]; mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
    Xt <- scale(Xt,center=mu,scale=s); Xe <- scale(X[te,,drop=F],center=mu,scale=s)
    m <- cv.glmnet(Xt,yt,family="binomial",alpha=1,nfolds=min(3,sum(yt),sum(1-yt)))
    pred[te] <- predict(m,Xe,s="lambda.1se",type="response")[,1]
  }
  pred[is.na(pred)] <- 0.5
  roc(yy,pred,quiet=TRUE)$auc
}

cat("\n--- 亚组 AUC ---\n")
auc_naive <- eval_sub(!is.na(hist_u) & hist_u=="N")
auc_prior <- eval_sub(!is.na(hist_u) & hist_u=="Y")
cat("初治(N) 5折CV AUC:", if(is.na(auc_naive)) "样本不足" else round(auc_naive,3), "\n")
cat("经治(Y) 5折CV AUC:", if(is.na(auc_prior)) "样本不足" else round(auc_prior,3), "\n")

saveRDS(list(hist=hist_u,y=y,auc_naive=auc_naive,auc_prior=auc_prior),"results/ml/subgroup_prior_tnf.rds")
cat("\nSUBGROUP ANALYSIS DONE\n")
