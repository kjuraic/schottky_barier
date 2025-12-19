## app.R
## Experimental vs Schottky model I–V with Rs, Rsh, exponential directional leakage
## all_data: columns worksheet, pixel, voltage, current

library(shiny)
library(ggplot2)

## Physical constants
q  <- 1.602176634e-19   # C
kB <- 1.380649e-23      # J/K

## Newton–Raphson solver
## J = J0[exp(q(V - J Rs)/(n k T)) - 1] + (V - J Rs)/Rsh + JL0 * sign(Vd) * exp(beta*|Vd|)
schottky_NR_exp_leak <- function(
    V,
    J0, n, Rs, Rsh, JL0, beta, T,
    max_iter = 50,
    tol = 1e-9
) {
  alpha <- q / (n * kB * T)
  J_out <- numeric(length(V))
  J_prev <- 0
  
  for (i in seq_along(V)) {
    Vi <- V[i]
    J  <- J_prev
    
    for (k in 1:max_iter) {
      Vd <- Vi - J * Rs
      
      term_diode <- J0 * (exp(alpha * Vd) - 1)
      #term_shunt <- Vd / Rsh
      term_leak  <- JL0 * exp(beta * abs(Vd))
      
      F  <- term_diode + term_leak - J
      
      # dF/dJ
      dF_dJ <- -J0 * alpha * Rs * exp(alpha * Vd) -
        Rs / Rsh -
        JL0 * beta * Rs * exp(beta * abs(Vd)) * sign(Vd) -
        1
      
      if (abs(dF_dJ) < 1e-20) break
      
      J_new <- J - F / dF_dJ
      if (abs(J_new - J) < tol) {
        J <- J_new
        break
      }
      J <- J_new
    }
    
    J_out[i] <- J
    J_prev   <- J
  }
  
  J_out
}

ui <- fluidPage(
  titlePanel("Experimental vs Schottky model I–V (exponential leakage)"),
  sidebarLayout(
    sidebarPanel(
      h4("Select data"),
      selectInput("worksheet", "Worksheet",
                  choices = sort(unique(all_data$worksheet))),
      uiOutput("pixel_ui"),
      hr(),
      h4("Model parameters"),
      numericInput("T",    "Temperature T (K)",  value = 300,  step = 10),
      numericInput("J0",   "J0 (A/cm^2)",        value = 1e-6, step = 1e-7),
      numericInput("n",    "Ideality factor n",  value = 1.5,  step = 0.1),
      numericInput("Rs",   "Series Rs (Ω·cm^2)", value = 5,    step = 1),
      numericInput("Rsh",  "Shunt Rsh (Ω·cm^2)", value = 1e4,  step = 100),
      numericInput("JL0",  "Leak prefactor JL0 (A/cm^2)", value = 1e-8, step = 1e-8),
      numericInput("beta", "Leak slope beta (1/V)",       value = 1,    step = 0.1)
    ),
    mainPanel(
      plotOutput("iv_plot", height = "500px"),
      verbatimTextOutput("info_out")
    )
  )
)

server <- function(input, output, session) {
  
  ## Pixel select based on worksheet
  output$pixel_ui <- renderUI({
    req(input$worksheet)
    pix <- sort(unique(all_data$pixel[all_data$worksheet == input$worksheet]))
    selectInput("pixel", "Pixel", choices = pix)
  })
  
  ## Experimental subset
  dat <- reactive({
    req(input$worksheet, input$pixel)
    df <- subset(all_data,
                 worksheet == input$worksheet & pixel == input$pixel)
    validate(need(nrow(df) > 0, "No data for this worksheet/pixel."))
    df <- df[order(df$voltage), ]
    names(df)[names(df) == "voltage"] <- "V"
    names(df)[names(df) == "current"] <- "J"
    df
  })
  
  ## Model on experimental V, fully reactive
  model_df <- reactive({
    df <- dat()
    V  <- df$V
    T  <- input$T
    
    J_model <- schottky_NR_exp_leak(
      V    = V,
      J0   = input$J0,
      n    = input$n,
      Rs   = input$Rs,
      Rsh  = input$Rsh,
      JL0  = input$JL0,
      beta = input$beta,
      T    = T
    )
    
    data.frame(V = V, J_model = J_model)
  })
  
  output$info_out <- renderPrint({
    df <- dat()
    list(
      worksheet = input$worksheet,
      pixel     = input$pixel,
      n_points  = nrow(df),
      V_range   = range(df$V, na.rm = TRUE),
      T_K       = input$T,
      params    = c(J0 = input$J0, n = input$n,
                    Rs = input$Rs, Rsh = input$Rsh,
                    JL0 = input$JL0, beta = input$beta)
    )
  })
  
  output$iv_plot <- renderPlot({
    df  <- dat()
    mod <- model_df()
    
    ggplot() +
      geom_point(data = df, aes(x = V, y = J),
                 color = "black", size = 2) +
      geom_line(data = mod, aes(x = V, y = J_model),
                color = "blue", linewidth = 1) +
      geom_hline(yintercept = 0, linetype = "dotted") +
      theme_bw() +
      labs(
        title = paste("I–V: data vs Schottky model (exp leakage) |",
                      input$worksheet, "- pixel", input$pixel),
        x     = "Voltage V (V)",
        y     = "Current density J (A/cm^2)",
        caption = "Black: experimental (all_data); Blue: Schottky + exponential leakage"
      )
  })
}

shinyApp(ui = ui, server = server)
