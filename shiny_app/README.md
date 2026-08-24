# IBD 药物选择交互式预测工具

## 运行方法

```bash
cd ~/ibd_drug_diff/scripts/shiny_app
Rscript -e 'shiny::runApp(".", host="0.0.0.0", port=3838)'
```

然后浏览器访问 `http://<服务器IP>:3838`（需在云安全组放行 3838）。

## 说明

- 当前为基于 GSE92415（戈利木单抗）联合模型（Mayo + 转录组风险评分）的演示版
- 转录组风险评分由抗 TNF 模型对患者基线表达谱输出的应答概率（0-1）
- 正式版本将接入三药模型（抗 TNF / 乌司奴 / VDZ）与 DDI 决策规则
