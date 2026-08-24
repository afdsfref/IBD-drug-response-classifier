suppressPackageStartupMessages({
  library(signatureSearch)
  library(signatureSearchData)
  library(ExperimentHub)
})
suppressPackageStartupMessages(library(org.Hs.eg.db))
dir.create("results/cmap", showWarnings = FALSE)

eh <- ExperimentHub()
cat("Downloading LINCS db (EH3226)...\n")
lincs <- eh[["EH3226"]]
cat("LINCS loaded:", class(lincs), "\n")

build_query <- function(csv, fc = 0.5) {
  tt <- read.csv(csv, row.names = 1)
  up_sym <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > fc]
  dn_sym <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC < -fc]
  up_ez <- unname(mapIds(org.Hs.eg.db, keys=up_sym, column="ENTREZID", keytype="SYMBOL", multiVals="first"))
  dn_ez <- unname(mapIds(org.Hs.eg.db, keys=dn_sym, column="ENTREZID", keytype="SYMBOL", multiVals="first"))
  up_ez <- up_ez[!is.na(up_ez)]
  dn_ez <- dn_ez[!is.na(dn_ez)]
  list(upset = up_ez, downset = dn_ez)
}

for (nm in c("antiTNF", "antiIL23")) {
  q <- build_query(paste0("results/degs/", nm, "_DEG.csv"))
  cat("\n", nm, " upset:", length(q$upset), " downset:", length(q$downset), "\n", sep = "")
  qsig <- qSig(query = q, gess_method = "LINCS", refdb = lincs)
  res <- tryCatch(
    gess_lincs(qsig, sortby = "NCS", workers = 16),
    error = function(e) { cat("gess_lincs err:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(res)) {
    out <- result(res)
    write.csv(out, paste0("results/cmap/", nm, "_cmap.csv"), row.names = FALSE)
    cat(nm, " top:", paste(head(out$pert, 8), collapse = ", "), "\n")
  }
}
cat("\nCMAP RUN DONE\n")
