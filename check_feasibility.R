suppressPackageStartupMessages(library(org.Hs.eg.db))
library(clusterProfiler)
cat("clusterProfiler:", as.character(packageVersion("clusterProfiler")), "\n")
cat("signatureSearchData:", requireNamespace("signatureSearchData", quietly=TRUE), "\n")
cat("GSVA:", requireNamespace("GSVA", quietly=TRUE), "\n")
cat("GSEABase:", requireNamespace("GSEABase", quietly=TRUE), "\n")
if (requireNamespace("signatureSearchData", quietly=TRUE)) {
  cat("signatureSearchData version:", as.character(packageVersion("signatureSearchData")), "\n")
  cat("cached files:", length(list.files(rappdirs::user_cache_dir("ExperimentHub"), recursive=TRUE)), "\n")
}
