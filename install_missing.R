#!/usr/bin/env Rscript

options(Ncpus = 16)
options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(
  c("sva", "signatureSearch"),
  ask = FALSE, update = FALSE
)

install.packages(c("BoolNet", "rmda"))

cat("\nINSTALL MISSING PACKAGES DONE\n")
