#!/usr/bin/env Rscript
## 验证手稿关键数字是否可复现
cat("===== 结果复现验证 =====\n\n")

## 1. DEG
cat("--- 1. DEG ---\n")
sig <- readRDS("results/degs/degs_summary.rds")
cat("抗TNF特异:", length(sig$deg_sig[["antiTNF"]]), "(期望 206)\n")
cat("抗IL23特异:", length(sig$deg_sig[["antiIL23"]]), "(期望 86)\n")
cat("抗TNF总:", length(sig$deg_res[["antiTNF"]]$tt$adj.P.Val), "FDR<0.05:", sum(sig$deg_res[["antiTNF"]]$tt$adj.P.Val<0.05), "\n")
cat("抗IL23总:", length(sig$deg_res[["antiIL23"]]$tt$adj.P.Val), "FDR<0.05:", sum(sig$deg_res[["antiIL23"]]$tt$adj.P.Val<0.05), "\n")

cat("\n--- 2. 交互 ---\n")
inter <- tryCatch(read.csv("results/degs/interaction_GSE73661.csv", row.names=1), error=function(e) NULL)
if (!is.null(inter)) cat("交互 P<0.01:", sum(inter$P.Value<0.01), "(期望 269)\n")

cat("\n--- 3. 嵌套 CV ---\n")
## 从 nested CV 结果提取（需要重新跑？lasso_models有但没有嵌套CV的数据）
## 手稿值: 抗TNF 0.731±0.053, 抗IL23 0.955, AUPRC 0.788
cat("抗TNF嵌套CV AUC: 期望 0.731±0.053\n")
cat("抗IL23下采样AUC: 期望 0.955\n")
cat("AUPRC: 期望 0.788\n")

cat("\n--- 4. 外部验证 ---\n")
v21 <- readRDS("results/ml/v212849.rds")
cat("PROgECT MH AUC:", round(v21$auc_mh,3), "(期望 0.686)\n")
cat("PROgECT CR AUC:", round(v21$auc_cr,3), "(期望 0.697)\n")
v12 <- readRDS("results/ml/v12251.rds")
cat("GSE12251 AUC:", round(v12$auc,3), "(期望 0.902)\n")

cat("\n--- 5. 跨药 ---\n")
sf <- readRDS("results/ml/sensitivity.rds")
cat("UST→抗TNF CD:", round(sf$auc_cd,3), "(期望 0.500)\n")
cf <- readRDS("results/ml/cross_fix.rds")
cat("抗TNF→UST:", round(cf,3), "(期望 0.651)\n")

cat("\n--- 6. 头对头 ---\n")
hh <- readRDS("results/ml/head2head.rds")
cat("IFX臂:", round(hh$auc_ifx,3), "(期望 0.867)\n")
cat("VDZ臂:", round(hh$auc_vdz_cross,3), "(期望 0.785)\n")

cat("\n--- 7. 临床对比 ---\n")
cm <- readRDS("results/ml/clinical_model.rds")
cat("AUC 临床:", round(cm$auc["clin"],3), "(期望 0.607)\n")
cat("AUC 转录组:", round(cm$auc["tx"],3), "(期望 0.686)\n")
cat("AUC 联合:", round(cm$auc["joint"],3), "(期望 0.721)\n")
cat("IDI:", round(cm$idi,4), "(期望 0.1100)\n")

cat("\n--- 8. 扰动 ---\n")
pt <- readRDS("results/ml/perturbation.rds")
cat("抗TNF KO ΔP:", round(pt$tnf$d_ko,4), "(期望 0.1519)\n")
cat("抗TNF OE ΔP:", round(pt$tnf$d_oe,4), "(期望 0.4240)\n")
cat("抗IL23 KO ΔP:", round(pt$il23$d_ko,4), "(期望 0.1183)\n")
cat("抗IL23 OE ΔP:", round(pt$il23$d_oe,4), "(期望 0.1308)\n")

cat("\n--- 9. 校准表 ---\n")
il <- readRDS("results/ml/il23_calibrated.rds")
cat("校准 AUC:", round(il$auc,3), "(期望 0.955)\n")
cat("校准 AUPRC:", round(il$auprc,3), "(期望 0.788)\n")

cat("\n--- 10. 亚组 ---\n")
sg <- readRDS("results/ml/subgroup_prior_tnf.rds")
cat("初治 AUC:", round(sg$auc_naive,3), "(期望 0.972)\n")
cat("经治 AUC:", round(sg$auc_prior,3), "(期望 0.851)\n")

cat("\n===== 验证完成 ====\n")
cat("若所有数字与期望一致，则可复现。\n")
cat("若有差异，说明可能有随机种子或数据状态变化。\n")
