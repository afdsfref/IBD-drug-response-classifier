#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC);library(org.Hs.eg.db)})
set.seed(42)

cat("=== 头对头验证：GSE73661 IFX vs VDZ ===\n\n")

## 1. 加载 GSE73661 数据
d73661 <- readRDS("results/GSE73661.rds")
pd <- d73661$pdata; desc <- pd$description
therapy <- pd[["induction therapy_maintenance therapy:ch1"]]

## 解析应答
post_re <- regexec("UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab)",desc,perl=T)
post_m <- regmatches(desc,post_re); keep <- sapply(post_m,length)>0
post_df <- data.frame(t(sapply(post_m[keep],function(x)x[2:4])),stringsAsFactors=F)
colnames(post_df)<-c("status","patient","drug");post_df$response<-ifelse(post_df$status=="responder (R)","R","NR")
post_df$key<-paste(post_df$patient,post_df$drug,sep="_")

base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab)",desc,perl=T)
base_m <- regmatches(desc,base_re); keep_b <- sapply(base_m,length)>0
base_df <- data.frame(t(sapply(base_m[keep_b],function(x)x[2:3])),stringsAsFactors=F)
colnames(base_df)<-c("patient","drug");base_df$sample<-rownames(pd)[keep_b];base_df$key<-paste(base_df$patient,base_df$drug,sep="_")
rmap<-post_df$response;names(rmap)<-post_df$key;base_df$response<-unname(rmap[base_df$key])
base_df<-base_df[!is.na(base_df$response),]

## 基因折叠
raw<-d73661$expr;fd<-d73661$fdata;keep_<-!is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
gs<-fd[["Gene symbol"]][keep_];raw<-raw[keep_,,drop=F];rs<-rowsum(raw,gs,reorder=T);cnt<-table(gs);cnt<-cnt[order(names(cnt))]
gene_expr<-rs/as.numeric(cnt)

cat("GSE73661 基线样本:\n");print(table(base_df$drug,base_df$response))

## 2. 训练外部抗 TNF 模型（GSE16879 + GSE92415）
cat("\n== 训练抗 TNF 模型（GSE16879 + GSE92415）==\n")
merged <- readRDS("results/merged_combat.rds")
meta <- merged$meta; expr <- merged$expr
train_idx <- meta$dataset %in% c("GSE16879","GSE92415") & meta$drug_class=="antiTNF"
train_meta <- meta[train_idx,]; train_expr <- expr[,train_idx]
train_y <- ifelse(train_meta$response=="R",1,0)
cat("训练样本:",nrow(train_meta),"R:",sum(train_y),"NR:",sum(train_y==0),"\n")

## 用抗 TNF 特异 DEG 特征
sig <- readRDS("results/degs/final_sig.rds")
feat_tnf <- intersect(sig$sig[["antiTNF"]], rownames(train_expr))
cat("特征:",length(feat_tnf),"\n")
Xt <- t(train_expr[feat_tnf,]); mu_t<-colMeans(Xt); s_t<-apply(Xt,2,sd); s_t[s_t==0]<-1
Xt_s<-scale(Xt,center=mu_t,scale=s_t)
mdl_tnf<-cv.glmnet(Xt_s,train_y,family="binomial",alpha=1,nfolds=5,type.measure="auc")
cat("训练内 AUC:",round(roc(train_y,predict(mdl_tnf,Xt_s,s="lambda.1se",type="response")[,1],quiet=T)$auc,3),"\n")

## 3. 在 GSE73661 IFX 臂上验证
cat("\n== 验证 IFX 臂 ==\n")
ifx_df <- base_df[base_df$drug=="infliximab",]
sub <- gene_expr[,ifx_df$sample,drop=F]
present <- intersect(feat_tnf,rownames(sub))
cat("共有基因:",length(present),"/",length(feat_tnf),"\n")
Xt_full <- matrix(0,nrow=nrow(ifx_df),ncol=length(feat_tnf),dimnames=list(ifx_df$sample,feat_tnf))
if (length(present)>=10) {
  Xt_full[,present] <- scale(t(sub[present,]),center=mu_t[present],scale=s_t[present])
}
Xt_full[is.na(Xt_full)]<-0
pred_ifx <- predict(mdl_tnf,Xt_full,s="lambda.1se",type="response")[,1]
y_ifx <- ifelse(ifx_df$response=="R",1,0)
auc_ifx <- roc(y_ifx,pred_ifx,quiet=T)$auc
cat("IFX 臂 AUC:",round(auc_ifx,3),"(",length(y_ifx),"样本)\n")

## 4. 在 GSE73661 VDZ 臂上验证（反）
cat("\n== 验证 VDZ 臂（同一模型预测）==\n")
vdz_df <- base_df[base_df$drug=="vedolizumab",]
sub_v <- gene_expr[,vdz_df$sample,drop=F]
present_v <- intersect(feat_tnf,rownames(sub_v))
Xt_full_v <- matrix(0,nrow=nrow(vdz_df),ncol=length(feat_tnf),dimnames=list(vdz_df$sample,feat_tnf))
Xt_full_v[,present_v] <- scale(t(sub_v[present_v,]),center=mu_t[present_v],scale=s_t[present_v])
Xt_full_v[is.na(Xt_full_v)]<-0
pred_vdz <- predict(mdl_tnf,Xt_full_v,s="lambda.1se",type="response")[,1]
y_vdz <- ifelse(vdz_df$response=="R",1,0)
auc_vdz <- roc(y_vdz,pred_vdz,quiet=T)$auc
cat("VDZ 臂 AUC（抗TNF模型预测）:",round(auc_vdz,3),"(",length(y_vdz),"样本)\n")

cat("\n=== 头对头结果 ===\n")
cat("抗 TNF 模型在 IFX 臂:",round(auc_ifx,3),"\n")
cat("抗 TNF 模型在 VDZ 臂:",round(auc_vdz,3),"(应为0.5左右，表示药物特异)\n")
cat("差异:",round(auc_ifx - auc_vdz,3),"\n")

saveRDS(list(auc_ifx=auc_ifx,auc_vdz_cross=auc_vdz,mdl=mdl_tnf),"results/ml/head2head.rds")
cat("\nHEAD-TO-HEAD DONE\n")
