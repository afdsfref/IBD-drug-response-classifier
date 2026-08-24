#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(pROC)})
set.seed(42)
dir.create("figures", showWarnings = FALSE)

## 加载校准数据
il <- readRDS("results/ml/il23_calibrated.rds")
pred <- il$pred; y <- il$y
cat("样本:", length(y), "R:", sum(y), "NR:", sum(y==0), "\n")

## 校准曲线（十分位）
breaks <- seq(0, 1, 0.1)
bin <- cut(pred, breaks, include.lowest = TRUE)
cal <- aggregate(pred ~ bin, data.frame(pred=pred, bin=bin), mean)
obs <- aggregate(y ~ bin, data.frame(y=y, bin=bin), mean)
cal_df <- data.frame(bin=cal$bin, predicted=cal$pred, observed=obs$y, n=table(bin))
cal_df$bin_mid <- (as.numeric(cal_df$bin) - 0.5) / 10
print(cal_df)

p <- ggplot(cal_df, aes(predicted, observed)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="gray40") +
  geom_point(size=3, color="steelblue") + geom_line(color="steelblue") +
  labs(title="Ustekinumab Model Calibration (Downsampled CV)",
       x="Predicted Probability", y="Observed Frequency") +
  coord_cartesian(xlim=c(0,1), ylim=c(0,1)) + theme_minimal()
ggsave("figures/calibration_ustekinumab.pdf", p, width=6, height=5)
cat("校准图已保存: figures/calibration_ustekinumab.pdf\n")

## 决策阈值表
ths <- seq(0.3, 0.7, 0.05)
tab <- data.frame(
  Threshold = ths,
  Sensitivity = sapply(ths, function(t) mean(pred[y==1] >= t)),
  Specificity = sapply(ths, function(t) mean(pred[y==0] < t)),
  PPV = sapply(ths, function(t) {
    tp <- sum(pred[y==1] >= t); fp <- sum(pred[y==0] >= t)
    tp/(tp+fp)
  }),
  NPV = sapply(ths, function(t) {
    tn <- sum(pred[y==0] < t); fn <- sum(pred[y==1] < t)
    tn/(tn+fn)
  })
)
cat("\n决策阈值表:\n"); print(round(tab, 3))
write.csv(tab, "results/ml/ust_threshold_table.csv", row.names=FALSE)
cat("阈值表已保存: results/ml/ust_threshold_table.csv\n")

cat("\nCALIBRATION FIG DONE\n")
