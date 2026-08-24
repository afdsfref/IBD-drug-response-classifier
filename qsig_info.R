library(signatureSearch)
showClass("qSig")
cat("\n=== qSig 初始化参数 ===\n")
args(qSig)
cat("\n=== 尝试有效的 type 参数 ===\n")
for (t in c("cmap","gcmap","lincs","LINCS","lincs2")) {
  cat(t, ":", tryCatch(is(qSig(query=list(up="A",down="B"), type=t), "qSig"), error=function(e) as.character(e)), "\n")
}
