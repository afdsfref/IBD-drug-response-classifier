#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC)})
set.seed(42)
cat("=== GSE212849 (PROgECT) 独立外部验证 ===\n")

collapse2 <- function(acc) {
  d <- readRDS(paste0("results/",acc,".rds"))
  fd <- d$fdata
  k <- !is.na(fd[["Gene symbol"]]) & fd[["Gene symbol"]] != "" & fd[["Gene symbol"]] != "---"
  gs <- fd[["Gene symbol"]][k]
  e <- d$expr[k,,drop=FALSE]
  rs <- rowsum(e, gs, reorder=TRUE)
  cnt <- table(gs); cnt <- cnt[order(names(cnt))]
  list(expr = rs / as.numeric(cnt), pd = d$pdata)
}

sig <- readRDS("results/degs/final_sig.rds")
feat <- intersect(sig$sig[["antiTNF"]], rownames(collapse2("GSE16879")$expr))
cat("特征:", length(feat), "\n")

## 训练集 GSE16879 + GSE92415
d79 <- collapse2("GSE16879"); d24 <- collapse2("GSE92415")
i79 <- d79$pd[["before or after first infliximab treatment:ch1"]] == "Before first infliximab treatment"
i24 <- d24$pd[["visit:ch1"]]=="Week 0" & d24$pd[["treatment:ch1"]]=="golimumab"
y79 <- ifelse(d79$pd[["response to infliximab:ch1"]][i79]=="Yes",1,0)
y24 <- ifelse(d24$pd[["wk6response:ch1"]][i24]=="Yes",1,0)
k79 <- !is.na(y79); k24 <- !is.na(y24)
Xtr <- cbind(d79$expr[feat,i79,drop=F][,k79], d24$expr[feat,i24,drop=F][,k24])
ytr <- c(y79[k79], y24[k24])
cat("训练:", ncol(Xtr), "R:", sum(ytr), "NR:", sum(ytr==0), "\n")

mu <- rowMeans(Xtr); s <- apply(Xtr,1,sd); s[s==0] <- 1  # 注意这里是基因行
Xtr_t <- t(Xtr); mu_c <- colMeans(Xtr_t); s_c <- apply(Xtr_t,2,sd); s_c[s_c==0] <- 1
Xtr_s <- scale(Xtr_t, center=mu_c, scale=s_c)
mdl <- cv.glmnet(Xtr_s, ytr, family="binomial", alpha=1, nfolds=5)
cat("训练内 AUC:", round(roc(ytr, predict(mdl,Xtr_s,s="lambda.1se",type="response")[,1], quiet=TRUE)$auc,3), "\n")

## 测试集 GSE212849
d21 <- collapse2("GSE212849")
pd21 <- d21$pd
e_t <- d21$expr[feat,,drop=FALSE]
com <- intersect(feat, rownames(e_t))
cat("测试共有基因:", length(com), "/", length(feat), "\n")
Xtest <- matrix(0, nrow=ncol(e_t), ncol=length(feat), dimnames=list(NULL, feat))
Xtest[,com] <- scale(t(e_t[com,,drop=FALSE]), center=mu_c[com], scale=s_c[com])
Xtest[is.na(Xtest)] <- 0
pred_mh <- predict(mdl, Xtest, s="lambda.1se", type="response")[,1]

mh <- ifelse(pd21[["mucosal healing at week 6:ch1"]]=="Y",1,0)
cr <- ifelse(pd21[["clinical remission at week 6:ch1"]]=="Y",1,0)
k <- !is.na(mh) & !is.na(cr)
auc_mh <- roc(mh[k], pred_mh[k], quiet=TRUE)$auc
auc_cr <- roc(cr[k], pred_mh[k], quiet=TRUE)$auc
cat("测试样本:", sum(k), "\n")
cat("黏膜愈合 AUC:", round(auc_mh,3), "(", sum(mh[k]), "R /", sum(mh[k]==0), "NR)\n")
cat("临床缓解 AUC:", round(auc_cr,3), "(", sum(cr[k]), "R /", sum(cr[k]==0), "NR)\n")

saveRDS(list(auc_mh=auc_mh, auc_cr=auc_cr, pred=pred_mh), "results/ml/v212849.rds")
cat("\nGSE212849 VALIDATION DONE\n")
