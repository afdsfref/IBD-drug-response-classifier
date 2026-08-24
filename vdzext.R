#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(glmnet);library(pROC);library(org.Hs.eg.db)})
set.seed(42)

## 1. 训练 VDZ 模型（GSE73661）
d73661 <- readRDS("results/GSE73661.rds"); pd <- d73661$pdata; desc <- pd$description
post_re <- regexec("UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab)",desc,perl=T)
post_m <- regmatches(desc,post_re); keep <- sapply(post_m,length)>0
post_df <- data.frame(t(sapply(post_m[keep],function(x)x[2:4])),stringsAsFactors=F)
colnames(post_df) <- c("status","patient","drug"); post_df$response <- ifelse(post_df$status=="responder (R)","R","NR")
post_df$key <- paste(post_df$patient,post_df$drug,sep="_")
base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab)",desc,perl=T)
base_m <- regmatches(desc,base_re); keep_b <- sapply(base_m,length)>0
base_df <- data.frame(t(sapply(base_m[keep_b],function(x)x[2:3])),stringsAsFactors=F)
colnames(base_df) <- c("patient","drug"); base_df$sample <- rownames(pd)[keep_b]; base_df$key <- paste(base_df$patient,base_df$drug,sep="_")
rmap <- post_df$response; names(rmap) <- post_df$key; base_df$response <- unname(rmap[base_df$key])
base_df <- base_df[!is.na(base_df$response)&base_df$drug=="vedolizumab",]
raw <- d73661$expr; fd <- d73661$fdata; keep_ <- !is.na(fd[["Gene symbol"]])&fd[["Gene symbol"]]!=""&fd[["Gene symbol"]]!="---"
gs <- fd[["Gene symbol"]][keep_]; raw <- raw[keep_,,drop=F]; rs <- rowsum(raw,gs,reorder=T); cnt <- table(gs); cnt <- cnt[order(names(cnt))]
train_expr <- rs/as.numeric(cnt); train_expr <- train_expr[,base_df$sample,drop=F]; train_y <- ifelse(base_df$response=="R",1,0)
inter <- read.csv("results/degs/interaction_GSE73661.csv",row.names=1)
feat <- intersect(rownames(inter[inter$P.Value<0.01,,drop=F]),rownames(train_expr))
X <- t(train_expr[feat,,drop=F]); mu <- colMeans(X); s <- apply(X,2,sd); s[s==0]<-1; Xs <- scale(X,center=mu,scale=s)
mdl <- cv.glmnet(Xs,train_y,family="binomial",alpha=1,nfolds=4,type.measure="auc")
cat("train:",length(train_y),"R:",sum(train_y),"feat:",length(feat),"\n")

## 2. 外部验证 GSE234736
counts <- readRDS("results/vdz_GSE234736_counts.rds")
rn <- rownames(counts)
if (any(grepl("^ENSG",rn))) {
  mp <- mapIds(org.Hs.eg.db,keys=rn,column="SYMBOL",keytype="ENSEMBL",multiVals="first")
  keep_g <- !is.na(mp); counts <- counts[keep_g,,drop=F]; rownames(counts) <- as.character(mp[keep_g])
  rs2 <- rowsum(counts,rownames(counts),reorder=T); cnt2 <- table(rownames(counts)); cnt2 <- cnt2[order(names(cnt2))]
  counts <- rs2/as.numeric(cnt2)
}
pd_v <- read.csv("results/GSE234736_pdata.csv",stringsAsFactors=F,row.names=1)
resp_v <- pd_v[["vedolizuman.response.ch1"]]; treat_v <- pd_v[["vedolizumab.treatment.ch1"]]
base_idx <- treat_v=="pre"&resp_v%in%c("Responder","Non-Responder")
test_names <- pd_v$title[base_idx]; base_resp <- resp_v[base_idx]; names(base_resp) <- test_names
count_base <- gsub("_.*","",colnames(counts)); sel <- colnames(counts)[count_base%in%test_names]
cat("test:",length(sel),"R:",sum(base_resp[count_base[match(sel,colnames(counts))]]=="Responder"),"\n")
Xt_full <- matrix(0,nrow=length(sel),ncol=length(feat),dimnames=list(sel,feat))
present <- intersect(feat,rownames(counts))
cat("common genes:",length(present),"/",length(feat),"\n")
if (length(present)>=10) {
  e <- counts[present,sel,drop=F]; lib <- colSums(e); cp <- log2(sweep(e,2,lib,"/")*1e6+1)
  Xt_full[,present] <- scale(t(cp),center=mu[present],scale=s[present])
}
Xt_full[is.na(Xt_full)]<-0; pred <- predict(mdl,Xt_full,s="lambda.1se",type="response")[,1]
y_test <- ifelse(base_resp[count_base[match(sel,colnames(counts))]]=="Responder",1,0)
auc_ext <- roc(y_test,pred,quiet=T)$auc; cat("VDZ external AUC:",round(auc_ext,3),"\n")
saveRDS(list(auc=auc_ext,feat=present),"results/ml/vdz_ext.rds")
cat("VDZ EXT DONE\n")
