#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(glmnet); library(pROC)})
set.seed(42)

## 1. VDZ 训练：GSE73661 VDZ arm
d73661 <- readRDS("results/GSE73661.rds")
pd <- d73661$pdata
desc <- pd$description
therapy <- pd[["induction therapy_maintenance therapy:ch1"]]

post_re <- regexec("UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab)", desc, perl = TRUE)
post_m <- regmatches(desc, post_re); keep <- sapply(post_m, length) > 0
post_df <- data.frame(t(sapply(post_m[keep], function(x) x[2:4])), stringsAsFactors = FALSE)
colnames(post_df) <- c("status","patient","drug"); post_df$response <- ifelse(post_df$status=="responder (R)","R","NR")
post_df$key <- paste(post_df$patient, post_df$drug, sep="_")

base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab)", desc, perl = TRUE)
base_m <- regmatches(desc, base_re); keep_b <- sapply(base_m, length) > 0
base_df <- data.frame(t(sapply(base_m[keep_b], function(x) x[2:3])), stringsAsFactors = FALSE)
colnames(base_df) <- c("patient","drug"); base_df$sample <- rownames(pd)[keep_b]; base_df$key <- paste(base_df$patient,base_df$drug,sep="_")
rmap <- post_df$response; names(rmap) <- post_df$key
base_df$response <- unname(rmap[base_df$key]); base_df <- base_df[!is.na(base_df$response) & base_df$drug=="vedolizumab", ]
cat("VDZ 训练基线:", nrow(base_df), "R:", sum(base_df$response=="R"), "NR:", sum(base_df$response=="NR"), "\n")

raw <- d73661$expr; fd <- d73661$fdata; keep_ <- !is.na(fd[["Gene symbol"]]) & fd[["Gene symbol"]]!="" & fd[["Gene symbol"]]!="---"
gs <- fd[["Gene symbol"]][keep_]; raw <- raw[keep_, , drop=FALSE]; rs <- rowsum(raw, gs, reorder=TRUE); cnt <- table(gs); cnt <- cnt[order(names(cnt))]
train_expr <- rs / as.numeric(cnt); train_expr <- train_expr[, base_df$sample, drop=FALSE]; train_y <- ifelse(base_df$response=="R",1,0)

inter <- read.csv("results/degs/interaction_GSE73661.csv", row.names=1)
feat <- intersect(rownames(inter[inter$P.Value<0.01,,drop=FALSE]), rownames(train_expr))
cat("交互特征:", length(feat), "\n")

X <- t(train_expr[feat,,drop=FALSE]); mu <- colMeans(X); s <- apply(X,2,sd); s[s==0]<-1; Xs <- scale(X,center=mu,scale=s)
mdl <- cv.glmnet(Xs, train_y, family="binomial", alpha=1, nfolds=4, type.measure="auc")
cat("训练内 AUC:", round(roc(train_y, predict(mdl,Xs,s="lambda.1se",type="response")[,1], quiet=TRUE)$auc,3), "\n")

## 2. 外部验证 GSE234736
cat("\n== GSE234736 外部验证 ==\n")
counts <- readRDS("results/vdz_GSE234736_counts.rds")
pd_v <- read.csv("results/GSE234736_pdata.csv", stringsAsFactors=FALSE, row.names=1)
resp_v <- pd_v[["vedolizuman.response.ch1"]]; treat_v <- pd_v[["vedolizumab.treatment.ch1"]]
base_idx <- treat_v=="pre" & resp_v%in%c("Responder","Non-Responder")
sample_ids <- pd_v$title; test_names <- sample_ids[base_idx]
base_resp <- resp_v[base_idx]; names(base_resp) <- test_names
## counts 列名带 flowcell 后缀，按前缀匹配
count_base <- gsub("_.*", "", colnames(counts))
sel <- colnames(counts)[count_base %in% test_names]
cold <- sel
cat("基线样本:", length(cold), "R:", sum(base_resp[count_base[match(cold, colnames(counts))]]=="Responder"), "NR:", sum(base_resp[count_base[match(cold, colnames(counts))]]=="Non-Responder"), "\n")

com <- intersect(feat, rownames(counts))
cat("共有基因:", length(com), "/", length(feat), "\n")
e <- counts[com, cold, drop=FALSE]; lib <- colSums(e); cp <- log2(sweep(e,2,lib,"/")*1e6+1)
Xt <- t(cp); Xts <- scale(Xt, center=mu[com], scale=s[com]); Xts[is.na(Xts)] <- 0

pred <- predict(mdl, Xts, s="lambda.1se", type="response")[,1]
y_test <- ifelse(base_resp[count_base[match(cold, colnames(counts))]]=="Responder",1,0)
auc_ext <- roc(y_test, pred, quiet=TRUE)$auc
cat("外部验证 AUC:", round(auc_ext,3), "(", length(y_test), "样本)\n")

saveRDS(list(auc_ext=auc_ext, pred=pred, y=y_test, feat_used=com), "results/ml/vdz_external_val.rds")
cat("VDZ EXTERNAL VALIDATION DONE\n")
