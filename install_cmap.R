BiocManager::install("signatureSearchData", ask = FALSE, update = FALSE)
cat("CMap data installed:", requireNamespace("signatureSearchData", quietly = TRUE), "\n")
