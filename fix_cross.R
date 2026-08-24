#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC)})
set.seed(42)
cat("=== 修正：抗TNF 模型 → UST 患者 ===\n")
collapse <- function(acc) {
  d <- readRDS(paste0("results/",acc,".rds"))
  fd <- d$fdata; k <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
  gs <- fd[["Gene symbol"]][k]; e <- d$expr[k,,drop=F]; rs <- rowsum(e,gs,reorder=T)
  cnt <- table(gs); cnt <- cnt[order(names(cnt))]; list(expr=rs/as.numeric(cnt), pd=d$pdata)
}
sig <- readRDS("results/degs/final_sig.rds"); feat <- intersect(sig$sig[["antiTNF"]],rownames(collapse("GSE16879")$expr))

## 训练集：GSE16879+GSE92415 抗TNF 基线
d79 <- collapse("GSE16879"); d24 <- collapse("GSE92415")
idx79 <- d79$pd[["before or after first infliximab treatment:ch1"]]=="Before first infliximab treatment"
idx24 <- d24$pd[["visit:ch1"]]=="Week 0" & d24$pd[["treatment:ch1"]]=="golimumab"
y79 <- ifelse(d79$pd[["response to infliximab:ch1"]][idx79]=="Yes",1,0)
y24 <- ifelse(d24$pd[["wk6response:ch1"]][idx24]=="Yes",1,0)
keep79 <- !is.na(y79); keep24 <- !is.na(y24)
X_train <- cbind(d79$expr[feat,idx79,drop=F][,keep79], d24$expr[feat,idx24,drop=F][,keep24])
y_train <- c(y79[keep79], y24[keep24])
cat("训练:", ncol(X_train), "R:", sum(y_train), "NR:", sum(y_train==0), "\n")

## 训练模型
Xt <- t(X_train); mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
Xt <- scale(Xt,center=mu,scale=s)
mdl <- cv.glmnet(Xt,y_train,family="binomial",alpha=1,nfolds=5)
cat("训练内 AUC:", round(roc(y_train,predict(mdl,Xt,s="lambda.1se",type="response")[,1],quiet=T)$auc,3), "\n")

## 测试集：GSE206285 UST
d06 <- collapse("GSE206285")
idx_u <- grepl("Ustekinumab",d06$pd[["treatment:ch1"]]) & d06$pd[["diagnosis:ch1"]]=="ulcerative colitis"
y_u <- ifelse(d06$pd[["clinical remission at week 8:ch1"]][idx_u]=="Y",1,0)
keep_u <- !is.na(y_u); e_u <- d06$expr[feat,idx_u,drop=F][,keep_u]; y_u <- y_u[keep_u]
cat("测试:", ncol(e_u), "R:", sum(y_u), "NR:", sum(y_u==0), "\n")

com <- intersect(feat,rownames(e_u)); cat("共有基因:", length(com), "/", length(feat), "\n")
Xfull <- matrix(0,nrow=ncol(e_u),ncol=length(feat),dimnames=list(NULL,feat))
Xfull[,com] <- scale(t(e_u[com,,drop=F]),center=mu[com],scale=s[com]); Xfull[is.na(Xfull)]<-0
pred <- predict(mdl,Xfull,s="lambda.1se",type="response")[,1]
auc_cross <- roc(y_u,pred,quiet=T)$auc
cat("抗TNF 模型 → UST:", round(auc_cross,3), "(", length(y_u), "样本)\n")
cat("（应≈0.5，表示药物特异）\n")
saveRDS(auc_cross,"results/ml/cross_fix.rds")
cat("\nFIX DONE\n")
