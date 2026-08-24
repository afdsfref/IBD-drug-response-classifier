suppressPackageStartupMessages(library(signatureSearch))
## 测试 qSig 可用的 type
for (t in c("cmap","gcmap","lincs","LINCS")) {
  cat("type=", t, " -> ", sep="")
  res <- tryCatch({
    x <- qSig(query=list(up="TP53", down="PTEN"), type=t)
    "OK"
  }, error = function(e) "err")
  cat(res, "\n")
}
