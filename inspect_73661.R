#!/usr/bin/env Rscript

## GSE73661：查看样本描述，提炼 应答/治疗/时间 解析规则

d <- readRDS("results/GSE73661.rds")
pd <- d$pdata

desc <- pd$description
therapy <- pd$`induction therapy_maintenance therapy:ch1`
week <- pd$`week (w):ch1`

## 按描述模式汇总
cat("===== 独特描述模式计数（按治疗分组）=====\n")
tbl <- as.data.frame(table(desc = desc, therapy = therapy, week = week))
tbl <- tbl[tbl$Freq > 0, , drop = FALSE]
print(tbl, max = 200)

cat("\n===== responder 关键词检测 =====\n")
cat("含 'responder (R)':", sum(grepl("responder \\(R\\)", desc)), "\n")
cat("含 'responder (NR)':", sum(grepl("responder \\(NR\\)", desc)), "\n")
cat("含 'non-responder':", sum(grepl("non-responder", desc)), "\n")
cat("含 'response' 任意形式:", sum(grepl("response|respond", desc, ignore.case = TRUE)), "\n")

cat("\n===== 所有含 response/respond 的描述前缀 =====\n")
hits <- unique(substr(desc[grepl("response|respond", desc, ignore.case = TRUE)], 1, 120))
print(head(hits, 40))
