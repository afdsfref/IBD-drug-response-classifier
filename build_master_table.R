#!/usr/bin/env Rscript

## 构建统一基线应答队列（master cohort table）
## 输出 results/master_baseline_cohort.csv + results/master_check_summary.txt

out <- data.frame()

add_block <- function(dataset, sample, drug_class, drug, disease, timepoint, response, mh_w8 = NA) {
  df <- data.frame(
    sample = as.character(sample),
    dataset = dataset,
    drug_class = drug_class,
    drug = drug,
    disease = disease,
    timepoint = timepoint,
    response = as.character(response),
    mucosal_healing_w8 = as.character(mh_w8),
    stringsAsFactors = FALSE
  )
  out <<- rbind(out, df)
}

cat("== GSE16879 ==\n")
d <- readRDS("results/GSE16879.rds")
pd <- d$pdata
idx <- pd[["before or after first infliximab treatment:ch1"]] == "Before first infliximab treatment"
sub <- pd[idx, , drop = FALSE]
resp <- sub[["response to infliximab:ch1"]]
resp[resp == "Yes"] <- "R"
resp[resp == "No"] <- "NR"
add_block(
  dataset = "GSE16879", sample = rownames(sub),
  drug_class = "antiTNF", drug = "IFX",
  disease = sub[["disease:ch1"]], timepoint = "baseline",
  response = resp
)

cat("== GSE206285 ==\n")
d <- readRDS("results/GSE206285.rds")
pd <- d$pdata
active <- grepl("Ustekinumab", pd[["treatment:ch1"]]) &
  pd[["diagnosis:ch1"]] == "ulcerative colitis"
sub <- pd[active, , drop = FALSE]
resp <- sub[["clinical remission at week 8:ch1"]]
resp[resp == "Y"] <- "R"
resp[resp == "N"] <- "NR"
add_block(
  dataset = "GSE206285", sample = rownames(sub),
  drug_class = "antiIL23", drug = "UST",
  disease = "UC", timepoint = "baseline",
  response = resp,
  mh_w8 = sub[["mucosal healing at week 8:ch1"]]
)

cat("== GSE92415 ==\n")
d <- readRDS("results/GSE92415.rds")
pd <- d$pdata
idx <- pd[["visit:ch1"]] == "Week 0" & pd[["treatment:ch1"]] == "golimumab"
sub <- pd[idx, , drop = FALSE]
resp <- sub[["wk6response:ch1"]]
resp[resp == "Yes"] <- "R"
resp[resp == "No"] <- "NR"
add_block(
  dataset = "GSE92415", sample = rownames(sub),
  drug_class = "antiTNF", drug = "GLM",
  disease = "UC", timepoint = "baseline",
  response = resp
)

cat("== GSE73661 ==\n")
d <- readRDS("results/GSE73661.rds")
pd <- d$pdata
desc <- pd$description
therapy <- pd[["induction therapy_maintenance therapy:ch1"]]

## 治疗后样本解析 response / patient / drug
post_re <- regexec(
  "UC (responder \\(R\\)|non-responder \\(NR\\)) ([0-9]+) week .* after (infliximab|vedolizumab|placebo)",
  desc, perl = TRUE
)
post_m <- regmatches(desc, post_re)
keep <- sapply(post_m, length) > 0
post_info <- t(sapply(post_m[keep], function(x) x[2:4]))
colnames(post_info) <- c("status", "patient", "drug")
post_tbl <- as.data.frame(post_info, stringsAsFactors = FALSE)
post_tbl$response <- ifelse(post_tbl$status == "responder (R)", "R", "NR")
post_tbl$key <- paste(post_tbl$patient, post_tbl$drug, sep = "_")

## 基线样本解析 patient / drug
base_re <- regexec("active UC patient ([0-9]+) before (infliximab|vedolizumab|placebo)", desc, perl = TRUE)
base_m <- regmatches(desc, base_re)
keep_b <- sapply(base_m, length) > 0
base_info <- t(sapply(base_m[keep_b], function(x) x[2:3]))
colnames(base_info) <- c("patient", "drug")
base_tbl <- as.data.frame(base_info, stringsAsFactors = FALSE)
base_tbl$sample <- rownames(pd)[keep_b]
base_tbl$therapy_arm <- therapy[keep_b]
base_tbl$key <- paste(base_tbl$patient, base_tbl$drug, sep = "_")

## 回填应答（按 患者+药物）
rmap <- post_tbl$response
names(rmap) <- post_tbl$key
base_tbl$response <- unname(rmap[base_tbl$key])
base_tbl$response[is.na(base_tbl$response)] <- "NA_map"

cat("基线样本按药物回填结果：\n")
print(table(base_tbl$drug, base_tbl$response, useNA = "ifany"))

## 只保留 IFX / VDZ 基线样本
use <- base_tbl$drug %in% c("infliximab", "vedolizumab")
sub <- base_tbl[use, , drop = FALSE]
sub$drug_class <- ifelse(sub$drug == "infliximab", "antiTNF", "antiIntegrin")
sub$drug <- ifelse(sub$drug == "infliximab", "IFX", "VDZ")
add_block(
  dataset = "GSE73661", sample = sub$sample,
  drug_class = sub$drug_class, drug = sub$drug,
  disease = "UC", timepoint = "baseline",
  response = sub$response
)

## 排除无效/未映射样本，写主表
out <- out[out$response %in% c("R", "NR"), , drop = FALSE]
write.csv(out, "results/master_baseline_cohort.csv", row.names = FALSE)

sink("results/master_check_summary.txt", split = TRUE)
cat("===== 基线应答队列汇总 =====\n")
print(table(out$dataset, out$drug, out$response, useNA = "ifany"))
cat("\n按药物类别：\n")
print(table(out$drug_class, out$response))
cat("\n总样本：", nrow(out), "\n")
sink()

cat("\nMASTER TABLE DONE, n =", nrow(out), "\n")
