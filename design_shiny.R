###############################################################################
# Updated Shiny app with parallelization
###############################################################################

# Load packages
library(shiny)
library(ggplot2)
library(DT)
library(parallel)
library(doParallel)
library(foreach)

# Load helper functions
source("helper_fast.R")

#-------------------------------------------------------------
# Define UI
#-------------------------------------------------------------
ui <- fluidPage(
#   titlePanel("Optimal 2-stage single-arm phase II clinical trials for heterogeneous
# patient populations"),
  h1("Optimal 2-stage single-arm phase II clinical trials for heterogeneous patient populations", 
     style = "text-align: center;"),
  sidebarLayout(
    sidebarPanel(
      numericInput("alpha", "Type-I error (\u03B1):",
                   value = 0.1, min = 0, max = 1, step = 0.01),
      numericInput("power", "Power (\u03B2):",
                   value = 0.9, min = 0, max = 1, step = 0.01),
      numericInput("p01", "RR of population 1 under the null:",
                   value = 0.65, min = 0, max = 1, step = 0.01),
      numericInput("p02", "RR of population 2 under the null:",
                   value = 0.75, min = 0, max = 1, step = 0.01),
      numericInput("pa1", "RR of population 1 under the alternative:",
                   value = 0.8, min = 0, max = 1, step = 0.01),
      numericInput("pa2", "RR of population 2 under the alternative:",
                   value = 0.9, min = 0, max = 1, step = 0.01),
      numericInput("gam1", "Prevalence of population 1:",
                   value = 0.5, min = 0, max = 1, step = 0.01),
      numericInput("min_n", "Minimum total sample size (n):",
                   value = 10, min = 10, step = 1),
      numericInput("max_n", "Maximum total sample size (n):",
                   value = 70, min = 10, step = 1),
      numericInput("n_cores", "Number of CPU cores:",
                   value = max(1, detectCores() - 1), 
                   min = 1, max = detectCores() - 1, step = 1),
      checkboxInput("use_parallel", "Use parallel processing", value = TRUE),
      actionButton("run", "Run Design Search", class = "btn-primary"),
      hr(),
      h5("Instructions:"),
      helpText(HTML(
        "1. Enter design parameters and click 'Run Design Search'.<br>
        2. A scatter plot of n vs EN will appear.<br>
        3. Click any point to view detailed design results below."
      ))
    ),
    mainPanel(
      plotOutput("scatter", click = "plot_click", height = "450px"),
      hr(),
      uiOutput("design_summary"),
      DTOutput("cond_table")
    )
  )
)

#-------------------------------------------------------------
# Define Server Logic
#-------------------------------------------------------------
server <- function(input, output, session) {
  
  # Reactive: run the design search
  results <- eventReactive(input$run, {
    # Set up cluster before withProgress
    n_cores <- if (input$use_parallel) input$n_cores else 1
    cl <- makeCluster(n_cores)
    registerDoParallel(cl)
    
    on.exit(stopCluster(cl), add = TRUE)
    
    withProgress(message = "Searching for optimal designs...", value = 0, {
      progress <- shiny::Progress$new(session, min = 0, max = 1)
      on.exit(progress$close(), add = TRUE)
      
      res <- find_design_marg_ctrl_fast_parallel(
        alpha = input$alpha,
        my_beta = 1 - input$power,
        p01 = input$p01,
        p02 = input$p02,
        pa1 = input$pa1,
        pa2 = input$pa2,
        gam1 = input$gam1,
        max_n = input$max_n,
        min_n = input$min_n,
        cl = cl,
        progress = progress,
        n_cores = n_cores
      )
      
      progress$set(value = 1, message = "Done!")
      res
    })
  })
  
  # Plot n vs EN
  output$scatter <- renderPlot({
    req(results())
    df <- data.frame(n = results()$n, EN = results()$EN)
    
    # Find optimal design (lowest EN)
    optimal_point <- df[which.min(df$EN), ]
    
    # Find minimax design (lowest n)
    minimax_point <- df[which.min(df$n), ]
    
    max_ylim = max(df$EN) + 1
    
    ggplot(df, aes(x = n, y = EN)) +
      geom_point(size = 3, color = "#0072B2", alpha = 0.7) +
      geom_line(color = "gray60") +
      
      # Highlight optimal design (lowest EN)
      geom_point(data = optimal_point, 
                 aes(x = n, y = EN), 
                 color = "#D55E00", size = 5, shape = 16) +
      geom_text(data = optimal_point, 
                aes(label = "Optimal"), 
                color = "#D55E00", vjust = -1, fontface = "bold", size = 5) +
      
      # Highlight minimax design (lowest n)
      geom_point(data = minimax_point, 
                 aes(x = n, y = EN), 
                 color = "#009E73", size = 5, shape = 17) +
      geom_text(data = minimax_point, 
                aes(label = "Minimax"), 
                color = "#009E73", vjust = 2, fontface = "bold", size = 5) +
      
      theme_minimal(base_size = 14) +
      labs(title = "Design Plot",
           x = "Total Sample Size (n)", y = "Expected Sample Size (EN)") +
      theme(plot.title = element_text(face = "bold"))
  })
  
  # Store which point was clicked
  selected_design <- reactiveVal(NULL)
  observeEvent(input$plot_click, {
    res <- results()
    if (is.null(res)) return()
    df <- data.frame(n = res$n, EN = res$EN)
    click <- nearPoints(df, input$plot_click, threshold = 10, maxpoints = 1)
    if (nrow(click) == 1) {
      idx <- which(res$n == click$n)
      selected_design(list(
        n = res$n[idx],
        EN = res$EN[idx],
        n1 = res$n1[idx],
        marg_e1 = res$marg_e1[idx],
        marg_pow = res$marg_pow[idx],
        cond_e = res$cond_e[[idx]]
      ))
    }
  })
  
  # Display summary for selected design
  output$design_summary <- renderUI({
    des <- selected_design()
    if (is.null(des)) return(NULL)
    tagList(
      h4(sprintf("Selected Design: n = %d, EN = %.1f", des$n, des$EN)),
      fluidRow(
        column(4, strong("Stage 1 sample size (n1):"), des$n1),
        column(4, strong("Marginal type-I error:"), round(des$marg_e1, 4)),
        column(4, strong("Marginal power:"), round(des$marg_pow, 4))
      ),
      hr(),
      h5("Conditional type-I error and power table:")
    )
  })
  
  # Display cond_e table for selected design
  output$cond_table <- renderDT({
    des <- selected_design()
    if (is.null(des)) return(NULL)
    df <- des$cond_e
    colnames(df) <- c("m11", "m12", "m21", "m22",
    "a1", "a", "Conditional type-I error", "Conditional power")
    
    df <- data.frame(lapply(df, function(x) {
      if (all(x %% 1 == 0)) x else round(x, 4)
    }), check.names = FALSE)
    
    # Add row ID as first column
    df <- cbind(ID = 1:nrow(df), df)
    
    datatable(df, options = list(pageLength = 10, scrollX = TRUE),
              rownames = FALSE)
  })
}

#-------------------------------------------------------------
# Run the app
#-------------------------------------------------------------
shinyApp(ui, server)