suppressPackageStartupMessages(library(GEOquery))

cat("== GSE12251 ==")
g <- tryCatch(getGEO("GSE12251", destdir="data", AnnotGPL=FALSE)[[1]], error=function(e) NULL)
if (!is.null(g)) {
  pd <- pData(phenoData(g))
  cat(" samples:", ncol(exprs(g)), " rows:", nrow(exprs(g)), "\n")
  cat(" key cols:", grep("response|treat|drug|time|group|infliximab|week", colnames(pd), value=TRUE, ignore.case=TRUE), "\n")
  print(head(pd[, 1:min(8, ncol(pd))]))
} else cat("获取失败\n")

cat("\n== GSE134881 ==")
g2 <- tryCatch(getGEO("GSE134881", destdir="data", AnnotGPL=FALSE)[[1]], error=function(e) NULL)
if (!is.null(g2)) {
  pd2 <- pData(phenoData(g2))
  cat(" samples:", ncol(exprs(g2)), " rows:", nrow(exprs(g2)), "\n")
  cat(" key cols:", grep("response|treat|drug|therapy|remission|outcome|group|week", colnames(pd2), value=TRUE, ignore.case=TRUE), "\n")
  if (ncol(pd2) > 0) print(head(pd2[, 1:min(8, ncol(pd2))]))
} else cat("获取失败\n")
