## app.R
## Schottky + Rs + small Rsh + directional power-law leakage
## all_data: columns worksheet, pixel, voltage, current

library(shiny)
library(ggplot2)
library(minpack.lm)

## ---- Physical constants ----
q  <- 1.602176634e-19   # C
kB <- 1.380649e-23      # J/K

## ---- Newton–Raphson solver ----
## J = J0[exp(q(V - J Rs)/(n k T)) - 1] + (V - J Rs)/Rsh + A * sign(Vd) * |Vd|^m
schottky_NR_power <- function(
    V,
    J0, n, Rs, Rsh, A, m, T,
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
      term_shunt <- Vd / Rsh
      term_leak  <- A * sign(Vd) * abs(Vd)^m
      
      F  <- term_diode + term_shunt + term_leak - J
      
      dF_dJ <- -J0 * alpha * Rs * exp(alpha * Vd) -
        Rs / Rsh -
        A * m * Rs * abs(Vd)^(m - 1) * sign(Vd) -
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

schottky_NR_power_wrap <- function(V, J0, n, Rs, Rsh, A, m, T) {
  schottky_NR_power(V, J0, n, Rs, Rsh, A, m, T)
}

## ---- UI ----
ui <- fluidPage(
  titlePanel("Schottky I–V with Rs, Rsh, power-law leakage"),
  sidebarLayout(
    sidebarPanel(
      h4("Select data"),
      selectInput("worksheet", "Worksheet",
                  choices = sort(unique(all_data$worksheet))),
      uiOutput("pixel_ui"),
      hr(),
      h4("Voltage range for plot & fit"),
      numericInput("Vmin_fit", "Vmin_fit (V)", value = -0.5, step = 0.1),
      numericInput("Vmax_fit", "Vmax_fit (V)", value =  0.8, step = 0.1),
      hr(),
      h4("Model parameters"),
      numericInput("T",   "Temperature T (K)",  value = 300,  step = 10),
      numericInput("J0",  "J0 (A/cm^2)",        value = 1e-6, step = 1e-7),
      checkboxInput("fix_J0", "Fix J0", FALSE),
      numericInput("n",   "Ideality factor n",  value = 1.5,  step = 0.1),
      checkboxInput("fix_n", "Fix n", FALSE),
      numericInput("Rs",  "Series Rs (Ω·cm^2)", value = 5,    step = 1),
      checkboxInput("fix_Rs", "Fix Rs", FALSE),
      numericInput("Rsh", "Shunt Rsh (Ω·cm^2)", value = 1e4,  step = 100),
      checkboxInput("fix_Rsh", "Fix Rsh", FALSE),
      numericInput("A",   "Leak prefactor A (A/cm^2 / V^m)", value = 1e-8, step = 1e-8),
      checkboxInput("fix_A", "Fix A", FALSE),
      numericInput("m",   "Leak exponent m",    value = 2,    step = 0.1),
      checkboxInput("fix_m", "Fix m", FALSE),
      hr(),
      actionButton("fit_btn", "Fit data")
    ),
    mainPanel(
      plotOutput("iv_plot", height = "500px"),
      verbatimTextOutput("fit_out")
    )
  )
)

## ---- Server ----
server <- function(input, output, session) {
  
  ## Pixel selector
  output$pixel_ui <- renderUI({
    req(input$worksheet)
    pix <- sort(unique(all_data$pixel[all_data$worksheet == input$worksheet]))
    selectInput("pixel", "Pixel", choices = pix)
  })
  
  ## Full data for selected pixel
  dat_full <- reactive({
    req(input$worksheet, input$pixel)
    df <- subset(all_data,
                 worksheet == input$worksheet & pixel == input$pixel)
    validate(need(nrow(df) > 0, "No data for this worksheet/pixel."))
    df <- df[order(df$voltage), ]
    names(df)[names(df) == "voltage"] <- "V"
    names(df)[names(df) == "current"] <- "J"
    df
  })
  
  ## Data in chosen voltage window
  dat_fit <- reactive({
    df <- dat_full()
    
    vmin <- suppressWarnings(as.numeric(input$Vmin_fit))
    vmax <- suppressWarnings(as.numeric(input$Vmax_fit))
    
    if (!is.finite(vmin) || !is.finite(vmax) || vmin >= vmax) {
      vmin <- min(df$V, na.rm = TRUE)
      vmax <- max(df$V, na.rm = TRUE)
    }
    
    
    df_sub <- df[!is.na(df$V) & df$V >= vmin & df$V <= vmax, ]
    
    validate(
      need(nrow(df_sub) > 0,
           "No points in the selected V range (check Vmin_fit / Vmax_fit).")
    )
    
    df_sub
  })
  
  ## Model on full V range
  model_full <- reactive({
    df <- dat_full()
    V  <- df$V
    
    J_model <- schottky_NR_power(
      V   = V,
      J0  = input$J0,
      n   = input$n,
      Rs  = input$Rs,
      Rsh = input$Rsh,
      A   = input$A,
      m   = input$m,
      T   = input$T
    )
    
    data.frame(V = V, J_model = J_model)
  })
  
  ## Fit with nlsLM on data in [Vmin_fit, Vmax_fit]
  fit_res <- eventReactive(input$fit_btn, {
    df <- dat_fit()
    df <- df[complete.cases(df$V, df$J), ]
    
    if (nrow(df) < 5) {
      return("Not enough valid points in selected V range for fitting.")
    }
    
    T  <- input$T
    
    par_vals <- c(
      J0  = input$J0,
      n   = input$n,
      Rs  = input$Rs,
      Rsh = input$Rsh,
      A   = input$A,
      m   = input$m
    )
    
    par_fix <- c(
      J0  = isTRUE(input$fix_J0),
      n   = isTRUE(input$fix_n),
      Rs  = isTRUE(input$fix_Rs),
      Rsh = isTRUE(input$fix_Rsh),
      A   = isTRUE(input$fix_A),
      m   = isTRUE(input$fix_m)
    )
    
    free_names  <- names(par_vals)[!par_fix]
    
    if (length(free_names) == 0) {
      return("No free parameters to fit (all fixed).")
    }
    
    ## Build formula string
    form_str <- "J ~ schottky_NR_power_wrap(V,"
    for (nm in names(par_vals)) {
      if (nm %in% free_names) {
        form_str <- paste0(form_str, " ", nm, " = ", nm, ",")
      } else {
        form_str <- paste0(form_str, " ", nm, " = ", par_vals[[nm]], ",")
      }
    }
    form_str <- paste0(form_str, " T = ", T, ")")
    form <- as.formula(form_str)
    
    start_list <- as.list(par_vals[free_names])
    
    lower <- rep(-Inf, length(free_names))
    names(lower) <- free_names
    upper <- rep( Inf, length(free_names))
    names(upper) <- free_names
    
    if ("J0" %in% free_names) { lower["J0"] <- 1e-18; upper["J0"] <- 1e-2 }
    if ("n"  %in% free_names) { lower["n"]  <- 1.0;   upper["n"]  <- 30.0  }
    if ("Rs" %in% free_names) { lower["Rs"] <- 0;     upper["Rs"] <- 1e6  }
    if ("Rsh"%in% free_names) { lower["Rsh"]<- 1;     upper["Rsh"]<- 1e9  }
    if ("A"  %in% free_names) { lower["A"]  <- 0;     upper["A"]  <- 1    }
    if ("m"  %in% free_names) { lower["m"]  <- 0;     upper["m"]  <- 6    }
    
    fit <- try(
      nlsLM(
        form,
        data   = df,
        start  = start_list,
        lower  = lower,
        upper  = upper,
        control = list(maxiter = 300)
      ),
      silent = TRUE
    )
    
    if (inherits(fit, "try-error")) {
      return(paste("Fit failed:", as.character(fit)))
    }
    
    ## Update controls with fitted values
    pars <- coef(fit)
    print(fit)
    if ("J0" %in% names(pars))
      updateNumericInput(session, "J0",  value = signif(pars["J0"], 3))
    if ("n"  %in% names(pars))
      updateNumericInput(session, "n",   value = signif(pars["n"], 3))
    if ("Rs" %in% names(pars))
      updateNumericInput(session, "Rs",  value = signif(pars["Rs"], 3))
    if ("Rsh"%in% names(pars))
      updateNumericInput(session, "Rsh", value = signif(pars["Rsh"], 3))
    if ("A"  %in% names(pars))
      updateNumericInput(session, "A",   value = signif(pars["A"], 3))
    if ("m"  %in% names(pars))
      updateNumericInput(session, "m",   value = signif(pars["m"], 3))
    
    fit
  })
  
  output$fit_out <- renderPrint({
    res <- fit_res()
    if (is.character(res)) {
      cat(res, "\n")
    } else if (inherits(res, "nls")) {
      print(summary(res))
    } else {
      cat("Press 'Fit data' to run fit.\n")
    }
  })
  
  output$iv_plot <- renderPlot({
    df_full  <- dat_full()
    df_sub   <- dat_fit()
    mod_full <- model_full()
    
    ggplot() +
      geom_point(data = df_full, aes(x = V, y = J),
                 color = "grey70", size = 1.5) +
      geom_point(data = df_sub, aes(x = V, y = J),
                 color = "black", size = 2) +
      geom_line(data = mod_full, aes(x = V, y = J_model),
                color = "blue", linewidth = 1) +
      geom_hline(yintercept = 0, linetype = "dotted") +
      theme_bw() +
      labs(
        title = paste("I–V: data vs Schottky+power-law |",
                      input$worksheet, "- pixel", input$pixel),
        subtitle = paste("Fit range:", input$Vmin_fit, "to", input$Vmax_fit, "V"),
        x     = "Voltage V (V)",
        y     = "Current density J (A/cm^2)",
        caption = "Grey: all data; Black: data used for fit; Blue: model (current parameters)"
      )
  })
}

shinyApp(ui = ui, server = server)
