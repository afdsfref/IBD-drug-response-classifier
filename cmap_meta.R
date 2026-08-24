suppressPackageStartupMessages(library(ExperimentHub))
eh <- ExperimentHub()
for (id in c("EH3226","EH3227","EH7271","EH7297")) {
  cat("=====", id, "=====\n")
  m <- eh[eh$ah_id == id]
  cat("title:", m$title, "\n")
  cat("description:", substr(m$description, 1, 300), "\n")
  cat("dataprovider:", m$dataprovider, "\n")
  cat("rdatapath:", m$rdatapath, "\n")
}
