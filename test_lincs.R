suppressPackageStartupMessages(library(signatureSearch))
suppressPackageStartupMessages(library(signatureSearchData))
cat("尝试加载 lincs 数据...\n")
tryCatch({
  data("lincs", package="signatureSearchData")
  cat("LINCS 对象:", class(lincs), "\n")
}, error=function(e) cat("data(lincs) 失败:", conditionMessage(e), "\n"))
tryCatch({
  l <- getLINCS()
  cat("getLINCS 成功:", class(l), "\n")
}, error=function(e) cat("getLINCS 失败:", conditionMessage(e), "\n"))
## 检查 ExperimentHub
library(ExperimentHub)
eh <- ExperimentHub()
q <- query(eh, "lincs")
cat("ExperimentHub 查询 lincs:", length(q), "记录\n")
if (length(q) > 0) print(q)
