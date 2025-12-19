## app.R
## Schottky I–V with exponential leakage, using all_data data.frame

library(shiny)
library(minpack.lm)
library(ggplot2)

q  <- 1.602176634e-19
kB <- 1.380649e-23

ui <- fluidPage(
  titlePanel("Schottky I–V Fit with Exponential Leakage (dark)"),
  sidebarLayout(
    sidebarPanel(
      selectInput("worksheet", "Worksheet",
                  choices = sort(unique(all_data$worksheet))),
      uiOutput("pixel_ui"),
      numericInput("temp", "Temperature T (K)",
                   value = 300, min = 250, max = 400),
      hr(),
      h4("Initial parameters"),
      numericInput("J0_init",    "J0 (A/cm^2)",     value = 1e-6, step = 1e-7),
      numericInput("n_init",     "n (ideality)",    value = 1.5,  step = 0.1),
      numericInput("Rsh_init",   "Rsh (Ω·cm^2)",    value = 1e4,  step = 100),
      numericInput("Jleak0_init","J_leak0 (A/cm^2)",value = 0,    step = 1e-8),
      numericInput("JL0_init",   "JL0 (A/cm^2)",    value = 1e-8, step = 1e-8),
      numericInput("beta_init",  "beta (1/V)",      value = 1,    step = 0.1),
      actionButton("guess_btn", "Estimate initial parameters"),
      hr(),
      actionButton("fit_btn", "Fit model (nlsLM)"),
      verbatimTextOutput("fit_summary")
    ),
    mainPanel(
      plotOutput("iv_plot", height = "500px"),
      verbatimTextOutput("param_display")
    )
  )
)

server <- function(input, output, session) {
  
  ## Pixel choices depend on worksheet
  output$pixel_ui <- renderUI({
    req(input$worksheet)
    pix <- sort(unique(all_data$pixel[all_data$worksheet == input$worksheet]))
    selectInput("pixel", "Pixel", choices = pix)
  })
  
  ## Subset from all_data; always reactive
  dat <- reactive({
    req(input$worksheet, input$pixel)
    df <- subset(all_data,
                 worksheet == input$worksheet & pixel == input$pixel)
    validate(
      need(nrow(df) > 0, "No data for this worksheet/pixel.")
    )
    df <- df[order(df$voltage), ]
    names(df)[names(df) == "voltage"] <- "V"
    names(df)[names(df) == "current"] <- "J"
    df
  })
  
  ## Schottky + shunt + exponential leakage
  schottky_model <- function(V, J0, n, Rsh, J_leak0, JL0, beta, T) {
    alpha  <- q / (n * kB * T)
    J_diode <- J0 * (exp(alpha * V) - 1)
    J_shunt <- V / Rsh
    J_leak  <- J_leak0 + JL0 * exp(beta * abs(V))
    J_diode + J_shunt + J_leak
  }
  
  output$param_display <- renderPrint({
    list(
      worksheet = input$worksheet,
      pixel     = input$pixel,
      T_K       = input$temp,
      J0        = input$J0_init,
      n         = input$n_init,
      Rsh       = input$Rsh_init,
      J_leak0   = input$Jleak0_init,
      JL0       = input$JL0_init,
      beta      = input$beta_init
    )
  })
  
  ## Auto-guess initial parameters from current all_data subset
  observeEvent(input$guess_btn, {
    df <- dat()
    T  <- input$temp
    
    ## Forward exponential region
    sub_fwd <- subset(df, V > 0 & J > 0)
    if (nrow(sub_fwd) >= 5) {
      qtiles  <- quantile(sub_fwd$V, c(0.3, 0.7))
      sub_sel <- subset(sub_fwd, V >= qtiles[1] & V <= qtiles[2])
      if (nrow(sub_sel) >= 3) {
        fit_lin <- lm(log(J) ~ V, data = sub_sel)
        slope   <- coef(fit_lin)[["V"]]
        n_est   <- q / (slope * kB * T)
        intc    <- coef(fit_lin)[["(Intercept)"]]
        J0_est  <- exp(intc)
      } else {
        n_est  <- 1.5
        J0_est <- max(min(sub_fwd$J, na.rm = TRUE) * 0.01, 1e-10)
      }
    } else {
      n_est  <- 1.5
      J0_est <- 1e-8
    }
    
    ## Shunt near zero bias
    sub_sh <- subset(df, abs(V) <= 0.05)
    if (nrow(sub_sh) >= 2) {
      fit_sh   <- lm(J ~ V, data = sub_sh)
      slope_sh <- coef(fit_sh)[["V"]]
      if (!is.na(slope_sh) && slope_sh != 0) {
        Rsh_est <- 1 / slope_sh
      } else {
        Rsh_est <- 1e4
      }
    } else {
      Rsh_est <- 1e4
    }
    
    ## Constant leakage near zero
    J_leak0_est <- median(sub_sh$J, na.rm = TRUE)
    J_leak0_est <- ifelse(is.finite(J_leak0_est), J_leak0_est, 0)
    
    ## Reverse region for rough exponential leakage magnitude
    sub_rev <- subset(df, V < -0.2)
    if (nrow(sub_rev) >= 3) {
      JL0_est  <- max(abs(min(sub_rev$J, na.rm = TRUE)), 1e-9) * 0.1
      beta_est <- 1
    } else {
      JL0_est  <- 1e-8
      beta_est <- 1
    }
    
    updateNumericInput(session, "J0_init",    value = signif(J0_est, 3))
    updateNumericInput(session, "n_init",     value = signif(n_est, 3))
    updateNumericInput(session, "Rsh_init",   value = signif(Rsh_est, 3))
    updateNumericInput(session, "Jleak0_init",value = signif(J_leak0_est, 3))
    updateNumericInput(session, "JL0_init",   value = signif(JL0_est, 3))
    updateNumericInput(session, "beta_init",  value = signif(beta_est, 3))
  })
  
  ## Fit model when button is pressed
  fit_result <- eventReactive(input$fit_btn, {
    df <- dat()
    T  <- input$temp
    
    start_list <- list(
      J0      = input$J0_init,
      n       = input$n_init,
      Rsh     = input$Rsh_init,
      J_leak0 = input$Jleak0_init,
      JL0     = input$JL0_init,
      beta    = input$beta_init
    )
    
    lower_bounds <- c(
      J0      = 1e-18,
      n       = 1.0,
      Rsh     = 1,
      J_leak0 = -Inf,
      JL0     = 0,
      beta    = 0
    )
    upper_bounds <- c(
      J0      = 1e-2,
      n       = 5.0,
      Rsh     = 1e8,
      J_leak0 = Inf,
      JL0     = 1,
      beta    = 100
    )
    
    try(
      nlsLM(
        J ~ schottky_model(V, J0, n, Rsh, J_leak0, JL0, beta, T),
        data   = df,
        start  = start_list,
        lower  = lower_bounds,
        upper  = upper_bounds,
        control = list(maxiter = 500)
      ),
      silent = TRUE
    )
  })
  
  output$fit_summary <- renderPrint({
    fit <- fit_result()
    if (inherits(fit, "try-error")) {
      cat("Fit failed:\n")
      cat(as.character(fit), sep = "\n")
      return()
    }
    print(summary(fit))
    
    pars <- coef(fit)
    isolate({
      updateNumericInput(session, "J0_init",    value = signif(pars["J0"], 3))
      updateNumericInput(session, "n_init",     value = signif(pars["n"], 3))
      updateNumericInput(session, "Rsh_init",   value = signif(pars["Rsh"], 3))
      updateNumericInput(session, "Jleak0_init",value = signif(pars["J_leak0"], 3))
      updateNumericInput(session, "JL0_init",   value = signif(pars["JL0"], 3))
      updateNumericInput(session, "beta_init",  value = signif(pars["beta"], 3))
    })
  })
  
  ## Plot: EXP data + model with current initial params + fitted model
  ## This is reactive, so it runs at startup and after any change
  output$iv_plot <- renderPlot({
    df <- dat()
    T  <- input$temp
    
    ## Model with current initial parameters
    df$J_model_init <- schottky_model(
      V      = df$V,
      J0     = input$J0_init,
      n      = input$n_init,
      Rsh    = input$Rsh_init,
      J_leak0= input$Jleak0_init,
      JL0    = input$JL0_init,
      beta   = input$beta_init,
      T      = T
    )
    
    ## Fitted model (if available)
    fit <- fit_result()
    if (!inherits(fit, "try-error")) {
      pars <- coef(fit)
      df$J_model_fit <- schottky_model(
        V      = df$V,
        J0     = pars["J0"],
        n      = pars["n"],
        Rsh    = pars["Rsh"],
        J_leak0= pars["J_leak0"],
        JL0    = pars["JL0"],
        beta   = pars["beta"],
        T      = T
      )
    } else {
      df$J_model_fit <- NA
    }
    
    ggplot(df, aes(x = V)) +
      geom_point(aes(y = J), color = "black", size = 2) +
      geom_line(aes(y = J_model_init), color = "red",
                linewidth = 0.8, linetype = "dashed") +
      geom_line(aes(y = J_model_fit),  color = "blue", linewidth = 1) +
      theme_bw() +
      labs(
        title   = paste("Schottky I–V with exponential leakage:",
                        input$worksheet, "pixel", input$pixel),
        x       = "Voltage V (V)",
        y       = "Current density J (A/cm^2)",
        caption = "Black: data (all_data subset); Red: model (current init); Blue: fitted"
      )
  })
  
}

shinyApp(ui = ui, server = server)
