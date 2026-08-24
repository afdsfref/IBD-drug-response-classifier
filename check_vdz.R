#!/usr/bin/env Rscript
for (g in c("GSE184593","GSE234981","GSE234736")) {
  d <- readRDS(paste0("results/", g, ".rds"))
  cat(g, "samples:", ncol(d$expr), " probes:", nrow(d$expr), "\n")
  sf <- d$pdata$supplementary_file[1]
  cat("  supp_file:", if (is.null(sf)) "NULL" else substr(sf[1], 1, 120), "\n")
}
