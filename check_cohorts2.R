suppressPackageStartupMessages(library(GEOquery))

cat("== GSE134881 全部列 ==")
g <- getGEO("GSE134881", destdir="data", AnnotGPL=FALSE)[[1]]
pd <- pData(phenoData(g))
cat("\n列名:\n"); print(colnames(pd))
cat("\n全部 characteristics 列值（前3行）:\n")
cc <- grepl("characteristics|response|status|outcome|remission|treatment|therapy|drug", colnames(pd), ignore.case=TRUE)
if (any(cc)) print(pd[1:3, cc, drop=FALSE])

cat("\n== GSE12251 应答解析 ==")
g2 <- getGEO("GSE12251", destdir="data", AnnotGPL=FALSE)[[1]]
pd2 <- pData(phenoData(g2))
rsp <- sub(".*WK8RSPHM: ", "", pd2$source_name_ch1)
cat("周8应答:", paste(names(table(rsp)), table(rsp), sep="=", collapse=", "), "\n")
cat("布列头:", pd2$title[1:3], "\n")
