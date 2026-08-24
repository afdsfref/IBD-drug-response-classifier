#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC)})
set.seed(42)

collapse <- function(acc) {
  d <- readRDS(paste0("results/",acc,".rds"))
  fd <- d$fdata; keep <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
  gs <- fd[["Gene symbol"]][keep]; e <- d$expr[keep,,drop=F]
  rs <- rowsum(e,gs,reorder=T); cnt <- table(gs); cnt <- cnt[order(names(cnt))]
  list(expr=rs/as.numeric(cnt), pd=d$pdata)
}

cat("=== 敏感性分析与跨药阴性验证 ===\n\n")

## 1. GSE16879 CD vs UC 亚组
cat("-- 1. 抗TNF 模型 CD vs UC 亚组 --\n")
d16879 <- collapse("GSE16879")
pd <- d16879$pd; idx <- pd[["before or after first infliximab treatment:ch1"]]=="Before first infliximab treatment"
sub_pd <- pd[idx,]; sub_expr <- d16879$expr[,idx]
y <- ifelse(sub_pd[["response to infliximab:ch1"]]=="Yes",1,0)
dis <- sub_pd[["disease:ch1"]]
keep_y <- !is.na(y); y <- y[keep_y]; sub_expr <- sub_expr[,keep_y]; dis <- dis[keep_y]

sig <- readRDS("results/degs/final_sig.rds"); feat <- intersect(sig$sig[["antiTNF"]],rownames(sub_expr))
cat("CD 样本:", sum(dis=="CD"), "R:", sum(y[dis=="CD"]), "UC:", sum(dis=="UC"), "R:", sum(y[dis=="UC"]), "\n")

for (dis_val in c("CD","UC")) {
  sub <- which(dis==dis_val); if (length(sub)<10) {cat(dis_val,"样本不足\n");next}
  X <- t(sub_expr[feat,sub]); yy <- y[sub]
  pred <- numeric(length(yy)); folds <- sample(rep(1:5,length.out=length(yy)))
  for (fold in 1:5) {
    te <- which(folds==fold); tr <- setdiff(1:length(yy),te)
    Xt <- X[tr,]; yt <- yy[tr]; mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
    Xt <- scale(Xt,center=mu,scale=s); Xe <- scale(X[te,,drop=F],center=mu,scale=s)
    m <- cv.glmnet(Xt,yt,family="binomial",alpha=1,nfolds=min(4,sum(yt),sum(1-yt)))
    pred[te] <- predict(m,Xe,s="lambda.1se",type="response")[,1]
  }
  cat(dis_val,"AUC:",round(roc(yy,pred,quiet=T)$auc,3),"\n")
}

## 2. 跨药阴性验证：UST 模型（GSE206285 训练）→ GSE16879 抗TNF CD
cat("\n-- 2. UST 模型 → GSE16879 抗TNF CD --\n")
cat("（应接近0.5，证明药物特异性）\n")
d206 <- collapse("GSE206285")
pd_u <- d206$pd; idx_u <- grepl("Ustekinumab",pd_u[["treatment:ch1"]])&pd_u[["diagnosis:ch1"]]=="ulcerative colitis"
sub_u <- pd_u[idx_u,]; e_u <- d206$expr[,idx_u]
y_u <- ifelse(sub_u[["clinical remission at week 8:ch1"]]=="Y",1,0)
keep_u <- !is.na(y_u); y_u <- y_u[keep_u]; e_u <- e_u[,keep_u]
feat_u <- intersect(sig$sig[["antiIL23"]],rownames(e_u))
cat("UST 训练:", ncol(e_u), "R:", sum(y_u), "NR:", sum(y_u==0), "feat:", length(feat_u), "\n")

Xtr <- t(e_u[feat_u,]); mu <- colMeans(Xtr); s <- apply(Xtr,2,sd); s[s==0]<-1
Xtr <- scale(Xtr,center=mu,scale=s)
mdl <- cv.glmnet(Xtr,y_u,family="binomial",alpha=1,nfolds=5)
cat("UST 模型 AUC:", round(roc(y_u,predict(mdl,Xtr,s="lambda.1se",type="response")[,1],quiet=T)$auc,3), "\n")

## 预测 GSE16879 CD 抗TNF 患者
cd_idx <- which(dis=="CD" & y %in% c(0,1))
Xcd <- t(sub_expr[feat_u,cd_idx,drop=F]); ycd <- y[cd_idx]
com <- intersect(feat_u,colnames(Xcd))
Xcd <- Xcd[,com,drop=F]; Xfull <- matrix(0,nrow=nrow(Xcd),ncol=length(feat_u),dimnames=list(NULL,feat_u))
Xfull[,com] <- scale(Xcd,center=mu[com],scale=s[com])
Xfull[is.na(Xfull)]<-0
pred_u <- predict(mdl,Xfull,s="lambda.1se",type="response")[,1]
auc_cross <- roc(ycd,pred_u,quiet=T)$auc
cat("UST 模型 → 抗TNF CD:", round(auc_cross,3), "(", length(ycd), "样本)\n")

## 3. 抗TNF 模型 → GSE206285 UST 患者
cat("\n-- 3. 抗TNF 模型 → GSE206285 UST --\n")
feat_t <- intersect(sig$sig[["antiTNF"]],rownames(e_u))
Xtr_t <- t(e_u[feat_t,]); mu_t <- colMeans(Xtr_t); s_t <- apply(Xtr_t,2,sd); s_t[s_t==0]<-1
Xtr_t <- scale(Xtr_t,center=mu_t,scale=s_t)
mdl_t <- cv.glmnet(Xtr_t,y_u,family="binomial",alpha=1,nfolds=5)
pred_t <- predict(mdl_t,Xtr_t,s="lambda.1se",type="response")[,1]
auc_cross2 <- roc(y_u,pred_t,quiet=T)$auc
cat("抗TNF 模型 → UST:", round(auc_cross2,3), "(", length(y_u), "样本)\n")

saveRDS(list(auc_cd=auc_cross,auc_cross2=auc_cross2),"results/ml/sensitivity.rds")
cat("\nSENSITIVITY DONE\n")
cat("UST→抗TNF CD:",round(auc_cross,3),"(应≈0.5)\n")
cat("抗TNF→UST:",round(auc_cross2,3),"(应≈0.5)\n")
