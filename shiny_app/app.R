library(shiny)

## 从 clinical_model.rds 提取联合模型系数
cm <- readRDS("../results/ml/clinical_model.rds")
co <- coef(cm$m_joint)
b0 <- unname(co[1]); b_mayo <- unname(co["mayo"]); b_risk <- unname(co["risk"])

ui <- fluidPage(
  titlePanel("IBD 生物制剂应答预测工具（抗 TNF vs 乌司奴演示版）"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("mayo", "基线 Mayo 评分", min = 0, max = 12, value = 9, step = 1),
      sliderInput("risk", "转录组风险评分 (0-1)", min = 0, max = 1, value = 0.5, step = 0.01),
      actionButton("go", "计算", class = "btn-primary")
    ),
    mainPanel(
      h4("联合模型（Mayo + 转录组）预测应答概率"),
      verbatimTextOutput("result"),
      h4("临床建议"),
      verbatimTextOutput("advice")
    )
  )
)

server <- function(input, output, session) {
  prob <- reactive({
    input$go
    lp <- b0 + b_mayo * input$mayo + b_risk * input$risk
    1 / (1 + exp(-lp))
  })
  output$result <- renderPrint({
    sprintf("P(抗 TNF 应答) = %.1f%%", prob() * 100)
  })
  output$advice <- renderPrint({
    p <- prob()
    if (p >= 0.7) "高应答可能性，可优先考虑抗 TNF"
    else if (p >= 0.4) "中等应答可能性，建议结合病程、病灶范围等临床因素决策"
    else "低应答可能性，可考虑乌司奴单抗等其他机制药物"
  })
}

shinyApp(ui, server)
