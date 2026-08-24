#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC)})
set.seed(42)
cat("=== DCA 手动净获益 + 临床评估 ===\n")

d <- readRDS("results/GSE92415.rds")
pd <- d$pdata; expr <- d$expr
idx <- pd[["visit:ch1"]]=="Week 0" & pd[["treatment:ch1"]]=="golimumab"
sub_pd <- pd[idx,]; sub_expr <- expr[,idx]; y <- ifelse(sub_pd[["wk6response:ch1"]]=="Yes",1,0)
mayo <- as.numeric(sub_pd[["mayo score:ch1"]])
fd <- d$fdata; k <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
gs <- fd[["Gene symbol"]][k]; e <- sub_expr[k,,drop=F]; rs <- rowsum(e,gs,reorder=T)
cnt <- table(gs); cnt <- cnt[order(names(cnt))]; ge <- rs/as.numeric(cnt)
sig <- readRDS("results/degs/final_sig.rds"); feat <- intersect(sig$sig[["antiTNF"]],rownames(ge))

## 转录组风险评分（5 折 CV，避免过拟合）
pred_tx <- numeric(length(y)); folds <- sample(rep(1:5,length.out=length(y)))
for (fold in 1:5) {
  te <- which(folds==fold); tr <- setdiff(1:length(y),te)
  Xt <- t(ge[feat,tr,drop=F]); yt <- y[tr]; mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
  Xt <- scale(Xt,center=mu,scale=s); Xe <- scale(t(ge[feat,te,drop=F]),center=mu,scale=s)
  m <- cv.glmnet(Xt,yt,family="binomial",alpha=1,nfolds=min(4,sum(yt),sum(1-yt)))
  pred_tx[te] <- predict(m,Xe,s="lambda.1se",type="response")[,1]
}
pred_cl <- as.numeric(predict(glm(y~mayo,family="binomial"),type="response"))
pred_jt <- as.numeric(predict(glm(y~mayo+pred_tx,family="binomial"),type="response"))

cat("样本:",length(y),"R:",sum(y),"NR:",sum(y==0),"\n")
cat("AUC 临床=",round(roc(y,pred_cl,quiet=T)$auc,3),
    "转录组=",round(roc(y,pred_tx,quiet=T)$auc,3),
    "联合=",round(roc(y,pred_jt,quiet=T)$auc,3),"\n")

## 决策曲线（手动净获益）
ths <- seq(0.02,0.6,by=0.02)
dca1 <- function(pred,ths) sapply(ths,function(t) mean(pred[y==1]>=t)-mean(pred[y==0]>=t)*t/(1-t))
nb_cl <- dca1(pred_cl,ths); nb_tx <- dca1(pred_tx,ths); nb_jt <- dca1(pred_jt,ths)
nb_all <- rep(mean(y),length(ths))

pdf("results/ml/dca_plot.pdf",width=8,height=6)
ymax <- max(c(nb_cl,nb_tx,nb_jt,nb_all),na.rm=T)+0.05
plot(ths,rep(0,length(ths)),type="l",col="gray",ylim=c(-0.05,ymax),xlab="阈值概率",ylab="净获益",main="DCA: 抗TNF应答预测 (GSE92415)")
lines(ths,nb_all,col="black",lty=2)
lines(ths,nb_cl,col="red"); lines(ths,nb_tx,col="blue"); lines(ths,nb_jt,col="darkgreen",lwd=2)
legend("topright",c("None","All","Clinical","Transcriptomic","Combined"),
       col=c("gray","black","red","blue","darkgreen"),lty=c(1,2,1,1,1),lwd=c(1,1,1,1,2))
dev.off()
cat("DCA 图: results/ml/dca_plot.pdf\n")

cat("\n阈值净获益:\n")
for (t in c(0.2,0.3,0.4)) {
  f <- function(p) mean(p[y==1]>=t)-mean(p[y==0]>=t)*t/(1-t)
  cat(sprintf("  %.1f: 临床=%.4f 转录组=%.4f 联合=%.4f\n",t,f(pred_cl),f(pred_tx),f(pred_jt)))
}

saveRDS(list(y=y,pred_cl=pred_cl,pred_tx=pred_tx,pred_jt=pred_jt,ths=ths,nb_cl=nb_cl,nb_tx=nb_tx,nb_jt=nb_jt),"results/ml/dca_results.rds")
cat("\nDCA + CLINICAL EVAL DONE\n")
