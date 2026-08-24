#!/usr/bin/env Rscript

for (g in c("GSE184593", "GSE234981", "GSE234736")) {
  cat("\n=====", g, "=====\n")
  d <- readRDS(paste0("results/", g, ".rds"))
  pd <- d$pdata
  cat("samples:", nrow(pd), " probes:", nrow(d$expr), "\n")
  cn <- colnames(pd)
  key <- cn[grepl("cell|tissue|sample|disease|location|vedol|response|study|treatment|time|group", cn, ignore.case = TRUE)]
  cat("关键列:", paste(key, collapse = " | "), "\n")
  for (k in key[1:min(8, length(key))]) {
    cat("  [", k, "]\n", sep = "")
    print(table(pd[[k]], useNA = "ifany"))
  }
}
