#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})
set.seed(42)
dir.create("results/enrich", showWarnings=FALSE)

## 所有基因 universe（entrez）
load_all_entrez <- function() {
  sig <- readRDS("results/degs/final_sig.rds")
  d <- readRDS("results/merged_combat.rds")
  g <- rownames(d$expr)
  mp <- bitr(g, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  mp
}
uni <- load_all_entrez()
cat("universe symbols mapped:", nrow(uni), "\n")

## 三组基因集
sig <- readRDS("results/degs/final_sig.rds")
sets <- list(
  antiTNF_specific = sig$sig[["antiTNF"]],
  antiIL23_specific = sig$sig[["antiIL23"]]
)
## 共享 = 两药交集（不一定在 final_sig 里，重算）
d <- readRDS("results/merged_combat.rds")
tt_tnf <- read.csv("results/degs/antiTNF_DEG.csv", row.names=1)
tt_il23 <- read.csv("results/degs/antiIL23_DEG.csv", row.names=1)
shared <- intersect(rownames(tt_tnf)[tt_tnf$adj.P.Val<0.05 & abs(tt_tnf$logFC)>0.5],
                    rownames(tt_il23)[tt_il23$adj.P.Val<0.05 & abs(tt_il23$logFC)>0.5])
sets$shared <- shared
cat("antiTNF:", length(sets$antiTNF_specific), "antiIL23:", length(sets$antiIL23_specific), "shared:", length(shared), "\n")

run_enrich <- function(genes, name) {
  mp <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  if (nrow(mp) < 10) { cat(name, ": too few mapped\n"); return(NULL) }
  go <- enrichGO(mp$ENTREZID, OrgDb=org.Hs.eg.db, ont="BP", pAdjustMethod="BH",
                 pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE, universe=uni$ENTREZID)
  kegg <- tryCatch(
    enrichKEGG(mp$ENTREZID, organism="hsa", pvalueCutoff=0.05, universe=uni$ENTREZID),
    error = function(e) { cat("KEGG offline:", conditionMessage(e), "\n"); NULL }
  )
  write.csv(cbind(Description=go@result$Description, go@result[,-match("Description",colnames(go@result))]),
            paste0("results/enrich/GO_",name,".csv"), row.names=FALSE)
  if (!is.null(kegg)) write.csv(kegg@result, paste0("results/enrich/KEGG_",name,".csv"), row.names=FALSE)
  cat(name, ": GO sig", sum(go@result$p.adjust<0.05), "; KEGG sig", if(is.null(kegg)) 0 else sum(kegg@result$p.adjust<0.05), "\n")
  head(data.frame(go@result[c("Description","p.adjust","Count")]), 5)
}

for (nm in names(sets)) {
  cat("\n=== ", nm, " ===\n")
  print(run_enrich(sets[[nm]], nm))
}

## GSEA（两药秩次）
gsea_one <- function(csv, name) {
  tt <- read.csv(csv, row.names=1)
  genes <- rownames(tt)
  mp <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  g <- mp$ENTREZID
  r <- tt$t[match(mp$SYMBOL, genes)]
  gl <- setNames(r, g); gl <- gl[!is.na(gl) & !duplicated(g)]
  gl <- sort(gl, decreasing=TRUE)
  out <- gseGO(gl, OrgDb=org.Hs.eg.db, ont="BP", minGSSize=10, maxGSSize=500,
               pvalueCutoff=0.2, seed=TRUE, verbose=FALSE)
  if (is.null(out) || nrow(out@result)==0) { cat(name, "GSEA: none\n"); return(NULL) }
  rs <- out@result[order(out@result$p.adjust),]
  write.csv(rs, paste0("results/enrich/GSEA_",name,".csv"), row.names=FALSE)
  cat(name, "GSEA sig:", sum(rs$p.adjust<0.05), "\n")
  head(data.frame(rs[c("Description","NES","p.adjust")]), 5)
}

cat("\n=== GSEA ===\n")
print(gsea_one("results/degs/antiTNF_DEG.csv", "antiTNF"))
print(gsea_one("results/degs/antiIL23_DEG.csv", "antiIL23"))

cat("\nENRICHMENT DONE\n")
