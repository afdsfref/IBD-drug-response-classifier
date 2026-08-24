#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC);library(rms)})
set.seed(42)

cat("=== 临床模型对比 + 列线图 ===\n")
d <- readRDS("results/GSE92415.rds")
pd <- d$pdata; expr <- d$expr
idx <- pd[["visit:ch1"]]=="Week 0" & pd[["treatment:ch1"]]=="golimumab"
sub_pd <- pd[idx,]; sub_expr <- expr[,idx]
y <- ifelse(sub_pd[["wk6response:ch1"]]=="Yes",1,0)
cat("样本:", sum(idx), "R:", sum(y), "NR:", sum(y==0), "\n")

## 临床变量
mayo <- as.numeric(sub_pd[["mayo score:ch1"]])
age <- as.numeric(sub_pd[["age:ch1"]])
cat("mayo:", round(mean(mayo,na.rm=T),1), "age:", round(mean(age,na.rm=T),1), "\n")

## 基因折叠+特征
fd <- d$fdata; keep_ <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
gs <- fd[["Gene symbol"]][keep_]; e <- sub_expr[keep_,,drop=F]; rs <- rowsum(e,gs,reorder=T)
cnt <- table(gs); cnt <- cnt[order(names(cnt))]; ge <- rs/as.numeric(cnt)

sig <- readRDS("results/degs/final_sig.rds"); feat <- intersect(sig$sig[["antiTNF"]], rownames(ge))
cat("特征:", length(feat), "\n")

## 5-fold CV 转录组风险评分
pred_tx <- numeric(nrow(sub_pd))
folds <- sample(rep(1:5,length.out=nrow(sub_pd)))
for (fold in 1:5) {
  te <- which(folds==fold); tr <- setdiff(1:nrow(sub_pd),te)
  Xt <- t(ge[feat,tr,drop=F]); yt <- y[tr]; mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
  Xt <- scale(Xt,center=mu,scale=s); Xe <- scale(t(ge[feat,te,drop=F]),center=mu,scale=s)
  m <- cv.glmnet(Xt,yt,family="binomial",alpha=1,nfolds=min(4,sum(yt),sum(1-yt)))
  pred_tx[te] <- predict(m,Xe,s="lambda.1se",type="response")[,1]
}
auc_tx <- roc(y,pred_tx,quiet=T)$auc
cat("转录组模型 AUC:", round(auc_tx,3), "\n")

## 临床模型
clin <- data.frame(y=y,mayo=mayo,age=age,risk=pred_tx)
m_clin <- glm(y~mayo,data=clin,family="binomial")
pred_cl <- predict(m_clin,type="response")
auc_cl <- roc(y,pred_cl,quiet=T)$auc
cat("临床模型（mayo）AUC:", round(auc_cl,3), "\n")

## 联合模型
m_joint <- glm(y~mayo+risk,data=clin,family="binomial")
pred_jt <- predict(m_joint,type="response")
auc_jt <- roc(y,pred_jt,quiet=T)$auc
cat("联合模型 AUC:", round(auc_jt,3), "\n")

## NRI（类别，阈值0.2/0.6）
risk_cl <- factor(cut(pred_cl,c(0,0.2,0.6,1),labels=c("low","medium","high")))
risk_jt <- factor(cut(pred_jt,c(0,0.2,0.6,1),labels=c("low","medium","high")))
up <- as.numeric(risk_jt) > as.numeric(risk_cl)
down <- as.numeric(risk_jt) < as.numeric(risk_cl)
nri_event <- mean(up[y==1]) - mean(down[y==1])
nri_nonevent <- mean(down[y==0]) - mean(up[y==0])
nri <- nri_event + nri_nonevent
cat("NRI:", round(nri,3), "(事件:", round(nri_event,3), "非事件:", round(nri_nonevent,3), ")\n")

## IDI
idi <- (mean(pred_jt[y==1])-mean(pred_cl[y==1])) - (mean(pred_jt[y==0])-mean(pred_cl[y==0]))
cat("IDI:", round(idi,4), "\n")

## 列线图
ddist <- datadist(clin); options(datadist="ddist")
m_nom <- lrm(y~mayo+risk,data=clin,x=T,y=T)
nom <- nomogram(m_nom,fun=plogis,funlabel="P(Response)",lp=F)
pdf("results/ml/nomogram.pdf",width=8,height=5)
plot(nom); dev.off()
cat("列线图已保存: results/ml/nomogram.pdf\n")

saveRDS(list(m_clin=m_clin,m_joint=m_joint,m_nom=m_nom,nri=nri,idi=idi,
             auc=c(clin=auc_cl,tx=auc_tx,joint=auc_jt)),"results/ml/clinical_model.rds")
cat("\nCLINICAL MODEL DONE\n")
for (nm in names(auc)) cat(nm,":",round(auc[nm],3),"\n")
cat("额外临床获益: NRI=",round(nri,3),"IDI=",round(idi,4),"\n")
