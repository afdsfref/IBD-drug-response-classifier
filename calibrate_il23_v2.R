#!/usr/bin/env Rscript
if (!requireNamespace("PRROC",quietly=T)) install.packages("PRROC",repos="https://cloud.r-project.org")
suppressPackageStartupMessages({library(glmnet);library(pROC);library(PRROC)})
set.seed(42)
cat("=== 抗IL23 校准 ===\n")
d<-readRDS("results/merged_combat.rds");sig<-readRDS("results/degs/final_sig.rds")
feat<-intersect(sig$sig[["antiIL23"]],rownames(d$expr))
idx<-d$meta$drug_class=="antiIL23";X<-t(d$expr[feat,idx]);y<-ifelse(d$meta$response[idx]=="R",1,0)
cat("样本:",nrow(X),"R:",sum(y),"NR:",sum(y==0),"\n\n")
cat("== 嵌套CV + 下采样 ==\n")
set.seed(42);pred_oof<-numeric(nrow(X));folds<-sample(rep(1:5,length.out=nrow(X)))
for(fold in 1:5){
  te<-which(folds==fold);tr<-setdiff(1:nrow(X),te)
  pos_tr<-which(y[tr]==1);neg_tr<-which(y[tr]==0)
  if(length(pos_tr)<3){pred_oof[te]<-mean(y[tr]);next}
  neg_d<-sample(neg_tr,min(length(neg_tr),length(pos_tr)*3))
  tr_idx<-c(pos_tr,neg_d);X_tr<-X[tr,][tr_idx,];y_tr<-y[tr][tr_idx]
  X_te<-X[te,];mu<-colMeans(X_tr);s<-apply(X_tr,2,sd);s[s==0]<-1
  X_tr<-scale(X_tr,center=mu,scale=s);X_te<-scale(X_te,center=mu,scale=s)
  m<-cv.glmnet(X_tr,y_tr,family="binomial",alpha=1,nfolds=3,type.measure="auc")
  pred_oof[te]<-predict(m,X_te,s="lambda.1se",type="response")[,1]
}
pred_oof[is.na(pred_oof)]<-0.5
auc_oof<-roc(y,pred_oof,quiet=T)$auc
pr<-pr.curve(scores.class0=pred_oof[y==1],scores.class1=pred_oof[y==0],curve=T)
cat("校准后 AUC:",round(auc_oof,3),"\nAUPRC:",round(pr$auc.integral,3),"\n")
cat("\n校准曲线（分箱）:\n")
breaks<-seq(0,1,0.1);bin<-cut(pred_oof,breaks,include.lowest=T)
cal<-aggregate(y~bin,data.frame(y=y,bin=bin),function(x)c(mean=mean(x),n=length(x)))
print(cal)
saveRDS(list(auc=auc_oof,auprc=pr$auc.integral,pred=pred_oof,y=y,cal=cal),"results/ml/il23_calibrated.rds")
cat("\nCALIBRATION DONE\n")
