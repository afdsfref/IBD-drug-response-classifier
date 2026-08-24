#!/usr/bin/env Rscript

## 下载并解析 VDZ 验证集（RNA-seq counts）

dir.create("data/vdz_supp", showWarnings = FALSE)

files <- c(
  gse184593 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184593/suppl/GSE184593_RawGeneCounts.xlsx",
  gse234981a = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234981/suppl/GSE234981_P444-2_AAAJCNMHV_220215_combined_counts.csv.gz",
  gse234981b = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234981/suppl/GSE234981_P444-2_AAAJN3HHV_220216_combined_counts.csv.gz",
  gse234736 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234736/suppl/GSE234736_P430-1_AAAHGF3HV_211016_combined_counts.csv.gz"
)

for (nm in names(files)) {
  dest <- file.path("data/vdz_supp", basename(files[nm]))
  if (!file.exists(dest)) {
    download.file(files[nm], dest, mode = "wb", quiet = TRUE)
  }
  cat(nm, ":", basename(dest), "size =", file.info(dest)$size, "\n")
}

## 解析 GSE234981（两个批次合并）
read_cts <- function(path) {
  x <- read.csv(gzfile(path), row.names = 1, check.names = FALSE)
  as.matrix(x)
}

cat("\n== 解析 GSE234981 ==\n")
a <- read_cts(file.path("data/vdz_supp", "GSE234981_P444-2_AAAJCNMHV_220215_combined_counts.csv.gz"))
b <- read_cts(file.path("data/vdz_supp", "GSE234981_P444-2_AAAJN3HHV_220216_combined_counts.csv.gz"))
common <- intersect(rownames(a), rownames(b))
m981 <- cbind(a[common, ], b[common, ])
cat("GSE234981 合并: 基因", nrow(m981), "x 样本", ncol(m981), "\n")
saveRDS(m981, "results/vdz_GSE234981_counts.rds")

cat("\n== 解析 GSE234736 ==\n")
c736 <- read_cts(file.path("data/vdz_supp", "GSE234736_P430-1_AAAHGF3HV_211016_combined_counts.csv.gz"))
cat("GSE234736: 基因", nrow(c736), "x 样本", ncol(c736), "\n")
saveRDS(c736, "results/vdz_GSE234736_counts.rds")

cat("\n== 解析 GSE184593 (xlsx) ==\n")
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl", repos = "https://cloud.r-project.org")
library(readxl)
xlsx <- file.path("data/vdz_supp", "GSE184593_RawGeneCounts.xlsx")
sheets <- excel_sheets(xlsx)
cat("sheets:", paste(sheets, collapse = "; "), "\n")
## 取第一个含表达矩阵的 sheet
x <- as.data.frame(read_excel(xlsx, sheet = sheets[1]))
g <- x[[1]]
nums <- as.matrix(x[, -1, drop = FALSE])
rownames(nums) <- as.character(g)
m184 <- nums
cat("GSE184593: 基因", nrow(m184), "x 样本", ncol(m184), "\n")
saveRDS(m184, "results/vdz_GSE184593_counts.rds")

cat("\nVDZ COUNT PARSE DONE\n")
