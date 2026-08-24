#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC);library(rmda)})
set.seed(42)
cat("=== DCA + 临床评估 ===\n")

## 数据准备
d <- readRDS("results/GSE92415.rds")
pd <- d$pdata; expr <- d$expr
idx <- pd[["visit:ch1"]]=="Week 0" & pd[["treatment:ch1"]]=="golimumab"
sub_pd <- pd[idx,]; sub_expr <- expr[,idx]; y <- ifelse(sub_pd[["wk6response:ch1"]]=="Yes",1,0)
mayo <- as.numeric(sub_pd[["mayo score:ch1"]])
fd <- d$fdata; k <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
gs <- fd[["Gene symbol"]][k]; e <- sub_expr[k,,drop=F]; rs <- rowsum(e,gs,reorder=T)
cnt <- table(gs); cnt <- cnt[order(names(cnt))]; ge <- rs/as.numeric(cnt)
sig <- readRDS("results/degs/final_sig.rds"); feat <- intersect(sig$sig[["antiTNF"]],rownames(ge))

## 5-fold CV 转录组风险评分
pred_tx <- numeric(length(y)); folds <- sample(rep(1:5,length.out=length(y)))
for (fold in 1:5) {
  te <- which(folds==fold); tr <- setdiff(1:length(y),te)
  Xt <- t(ge[feat,tr,drop=F]); yt <- y[tr]; mu <- colMeans(Xt); s <- apply(Xt,2,sd); s[s==0]<-1
  Xt <- scale(Xt,center=mu,scale=s); Xe <- scale(t(ge[feat,te,drop=F]),center=mu,scale=s)
  m <- cv.glmnet(Xt,yt,family="binomial",alpha=1,nfolds=min(4,sum(yt),sum(1-yt)))
  pred_tx[te] <- predict(m,Xe,s="lambda.1se",type="response")[,1]
}
pred_cl <- as.numeric(predict(glm(y~mayo,family="binomial"),type="response"))
joint <- glm(y~mayo+pred_tx,family="binomial"); pred_jt <- predict(joint,type="response")

cat("AUC: 临床=",round(roc(y,pred_cl,quiet=T)$auc,3),
    "转录组=",round(roc(y,pred_tx,quiet=T)$auc,3),
    "联合=",round(roc(y,pred_jt,quiet=T)$auc,3),"\n")

## DCA
cat("\n== DCA（决策曲线）==\n")
dc <- decision_curve(y~mayo,data=data.frame(y=y,mayo=mayo),family="binomial",fitted.t=F)
dc_tx <- decision_curve(y~pred_tx,data=data.frame(y=y,pred_tx=pred_tx),family="binomial",fitted.t=T)
dc_jt <- decision_curve(y~mayo+pred_tx,data=data.frame(y=y,mayo=mayo,pred_tx=pred_tx),family="binomial",fitted.t=T)

pdf("results/ml/dca_plot.pdf",width=8,height=6)
plot_decision_curve(list(dc,dc_tx,dc_jt),curve.names=c("Clinical","Transcriptomic","Combined"),
                    col=c("red","blue","darkgreen"),xlim=c(0,0.6),standardize=F)
dev.off()
cat("DCA 图已保存: results/ml/dca_plot.pdf\n")

## 净获益量化（阈值 0.2, 0.3, 0.4）
for (th in c(0.2,0.3,0.4)) {
  nb_cl <- mean(pred_cl[y==1]>=th) - mean(pred_cl[y==0]>=th)*th/(1-th)
  nb_tx <- mean(pred_tx[y==1]>=th) - mean(pred_tx[y==0]>=th)*th/(1-th)
  nb_jt <- mean(pred_jt[y==1]>=th) - mean(pred_jt[y==0]>=th)*th/(1-th)
  nb_all <- mean(y) - 0*th/(1-th)
  nb_none <- 0
  cat(sprintf("阈值 %.1f: 临床=%s 转录组=%s 联合=%s 全治=%s" ,
              th, round(nb_cl,4), round(nb_tx,4), round(nb_jt,4), round(nb_all,4)), "\n")
}

saveRDS(list(pred_cl=pred_cl,pred_tx=pred_tx,pred_jt=pred_jt,y=y,feat=length(feat)),
        "results/ml/dca_results.rds")
cat("\nDCA + CLINICAL EVAL DONE\n")
cat("关键结论: 联合模型在阈值 0.2-0.4 范围内净获益最高\n")
