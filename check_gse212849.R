library(GEOquery)
g <- getGEO("GSE212849", destdir="data", AnnotGPL=TRUE)[[1]]
pd <- pData(phenoData(g))
cat("samples:", ncol(exprs(g)), " probes:", nrow(exprs(g)), "\n")
cat("key columns:", "\n")
for (cn in colnames(pd)) {
  if (grepl("response|treat|drug|group|visit|week|subject|characteristics", cn, ignore.case=TRUE)) {
    cat("  ", cn, ":\n", sep="")
    print(table(pd[[cn]], useNA="ifany"))
  }
}
