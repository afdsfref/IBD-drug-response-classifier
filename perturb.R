#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet)})
set.seed(42)

d <- readRDS("results/merged_combat.rds"); sig <- readRDS("results/degs/final_sig.rds")
expr <- d$expr; meta <- d$meta

run_perturb <- function(drug_class, feat, n_hub = 10, n_perm = 100) {
  idx <- meta$drug_class == drug_class
  X <- t(expr[feat, idx]); y <- ifelse(meta$response[idx]=="R",1,0)
  mu <- colMeans(X); s <- apply(X,2,sd); s[s==0]<-1
  Xs <- scale(X,center=mu,scale=s)
  mdl <- cv.glmnet(Xs,y,family="binomial",alpha=1,nfolds=5)
  b <- coef(mdl,s="lambda.1se")[,1]
  hub <- names(sort(abs(b[-1]),decreasing=T))[seq_len(min(n_hub,length(b)-1))]
  base <- predict(mdl,Xs,s="lambda.1se",type="response")[,1]

  X_ko <- Xs; X_ko[,hub] <- 0
  X_oe <- Xs; X_oe[,hub] <- 3
  p_ko <- predict(mdl,X_ko,s="lambda.1se",type="response")[,1]
  p_oe <- predict(mdl,X_oe,s="lambda.1se",type="response")[,1]
  shift_ko <- sum((base>0.5) != (p_ko>0.5), na.rm=T)
  shift_oe <- sum((base>0.5) != (p_oe>0.5), na.rm=T)
  d_ko <- mean(abs(p_ko-base),na.rm=T); d_oe <- mean(abs(p_oe-base),na.rm=T)

  ## 置换对照：随机基因集
  perm_ko <- numeric(n_perm); perm_oe <- numeric(n_perm)
  all_genes <- colnames(Xs)
  for (i in seq_len(n_perm)) {
    rg <- sample(all_genes,length(hub))
    Xk <- Xs; Xk[,rg] <- 0
    Xo <- Xs; Xo[,rg] <- 3
    perm_ko[i] <- mean(abs(predict(mdl,Xk,s="lambda.1se",type="response")[,1]-base),na.rm=T)
    perm_oe[i] <- mean(abs(predict(mdl,Xo,s="lambda.1se",type="response")[,1]-base),na.rm=T)
  }
  pval_ko <- mean(perm_ko >= d_ko); pval_oe <- mean(perm_oe >= d_oe)
  list(hub=hub, d_ko=d_ko, d_oe=d_oe, shift_ko=shift_ko, shift_oe=shift_oe,
       perm_ko=perm_ko, perm_oe=perm_oe, pval_ko=pval_ko, pval_oe=pval_oe, n=nrow(X))
}

cat("=== 虚拟扰动（表达水平 KO/OE）===\n")
feat_tnf <- intersect(sig$sig[["antiTNF"]],rownames(expr))
feat_il23 <- intersect(sig$sig[["antiIL23"]],rownames(expr))

cat("\n-- antiTNF --\n"); r1 <- run_perturb("antiTNF",feat_tnf)
cat("hub:",paste(r1$hub,collapse=", "),"\n")
cat("KO ΔP:",round(r1$d_ko,4),"（置换P=",r1$pval_ko,"）\n",sep="")
cat("OE ΔP:",round(r1$d_oe,4),"（置换P=",r1$pval_oe,"）\n",sep="")
cat("分类翻转 KO:",r1$shift_ko,"/",r1$n," OE:",r1$shift_oe,"\n")

cat("\n-- antiIL23 --\n"); r2 <- run_perturb("antiIL23",feat_il23)
cat("hub:",paste(r2$hub,collapse=", "),"\n")
cat("KO ΔP:",round(r2$d_ko,4),"（置换P=",r2$pval_ko,"）\n",sep="")
cat("OE ΔP:",round(r2$d_oe,4),"（置换P=",r2$pval_oe,"）\n",sep="")
cat("分类翻转 KO:",r2$shift_ko,"/",r2$n," OE:",r2$shift_oe,"\n")

saveRDS(list(tnf=r1,il23=r2),"results/ml/perturbation.rds")
cat("\nPERTURBATION DONE\n")
