#!/usr/bin/env Rscript

x <- readRDS("results/degs/final_sig.rds")
sig <- x$sig

cat("每个药物显著基因数:\n")
for (a in names(sig)) cat("  ", a, ":", length(sig[[a]]), "\n")

cat("\n两两交集:\n")
for (a in names(sig)) {
  for (b in names(sig)) {
    if (a < b) {
      n <- length(intersect(sig[[a]], sig[[b]]))
      cat("  ", a, " ∩ ", b, " = ", n, "\n", sep = "")
    }
  }
}

at <- sig$antiTNF
al <- sig$antiIL23
cat("\n抗TNF∩抗IL23:", length(intersect(at, al)), "\n")
cat("抗TNF独有(相对IL23):", length(setdiff(at, al)), "\n")
cat("抗IL23独有(相对TNF):", length(setdiff(al, at)), "\n")
