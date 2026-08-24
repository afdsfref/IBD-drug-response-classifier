#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC);library(org.Hs.eg.db)})
set.seed(42)
cat("=== GSE12251 外部验证（第二独立队列）===\n")

collapse <- function(expr, fd) {
  k <- !is.na(fd[["Gene symbol"]]) & fd[["Gene symbol"]]!="" & fd[["Gene symbol"]]!="---"
  gs <- fd[["Gene symbol"]][k]; e <- expr[k,,drop=FALSE]
  rs <- rowsum(e,gs,reorder=TRUE); cnt <- table(gs); cnt <- cnt[order(names(cnt))]
  rs / as.numeric(cnt)
}

## 训练集：GSE16879+GSE92415
sig <- readRDS("results/degs/final_sig.rds")
d79 <- readRDS("results/GSE16879.rds"); d24 <- readRDS("results/GSE92415.rds")
i79 <- d79$pdata[["before or after first infliximab treatment:ch1"]]=="Before first infliximab treatment"
i24 <- d24$pdata[["visit:ch1"]]=="Week 0" & d24$pdata[["treatment:ch1"]]=="golimumab"
y79 <- ifelse(d79$pdata[["response to infliximab:ch1"]][i79]=="Yes",1,0)
y24 <- ifelse(d24$pdata[["wk6response:ch1"]][i24]=="Yes",1,0)
k79 <- !is.na(y79); k24 <- !is.na(y24)
e79 <- collapse(d79$expr, d79$fdata); e24 <- collapse(d24$expr, d24$fdata)
feat <- intersect(sig$sig[["antiTNF"]], rownames(e79))
Xtr <- cbind(e79[feat,i79,drop=F][,k79], e24[feat,i24,drop=F][,k24])
ytr <- c(y79[k79], y24[k24])
cat("训练:", ncol(Xtr), "R:", sum(ytr), "NR:", sum(ytr==0), "feat:", length(feat), "\n")

mu <- rowMeans(Xtr); s <- apply(Xtr,1,sd); s[s==0]<-1
Xtr_t <- t(Xtr); mu_c <- colMeans(Xtr_t); s_c <- apply(Xtr_t,2,sd); s_c[s_c==0]<-1
Xtr_s <- scale(Xtr_t, center=mu_c, scale=s_c)
mdl <- cv.glmnet(Xtr_s, ytr, family="binomial", alpha=1, nfolds=5)
cat("训练内 AUC:", round(roc(ytr, predict(mdl,Xtr_s,s="lambda.1se",type="response")[,1], quiet=TRUE)$auc,3), "\n")

## 测试：GSE12251
d12 <- tryCatch(readRDS("results/GSE12251.rds"), error=function(e) NULL)
if (is.null(d12)) {
  library(GEOquery); g <- getGEO("GSE12251",destdir="data",AnnotGPL=TRUE)[[1]]
  d12 <- list(expr=exprs(g), fdata=fData(g), pdata=pData(phenoData(g)))
  saveRDS(d12, "results/GSE12251.rds")
}
pd12 <- d12$pdata
rsp <- sub(".*WK8RSPHM: ","",pd12$source_name_ch1)
y12 <- ifelse(rsp=="Yes",1,0)
keep12 <- !is.na(y12)
e12 <- collapse(d12$expr, d12$fdata)
feat12 <- intersect(feat, rownames(e12))
cat("测试:", sum(keep12), "R:", sum(y12[keep12]), "NR:", sum(y12[keep12]==0), "\n")

Xtest <- matrix(0, nrow=sum(keep12), ncol=length(feat), dimnames=list(NULL, feat))
com <- intersect(feat, rownames(e12))
cat("共有基因:", length(com), "/", length(feat), "\n")
Xtest[,com] <- scale(t(e12[com, keep12, drop=FALSE]), center=mu_c[com], scale=s_c[com])
Xtest[is.na(Xtest)] <- 0
pred12 <- predict(mdl, Xtest, s="lambda.1se", type="response")[,1]
auc12 <- roc(y12[keep12], pred12, quiet=TRUE)$auc
cat("GSE12251 AUC:", round(auc12,3), "(", sum(keep12), "样本)\n")

saveRDS(list(auc=auc12, pred=pred12, y=y12[keep12]), "results/ml/v12251.rds")
cat("VALIDATION 12251 DONE\n")
