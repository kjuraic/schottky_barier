library(minpack.lm)
library(tidyverse)
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)


data_dir <- "../data/Control/"
list.files(path = data_dir, recursive = TRUE)

# path to your xlsx
path <- "../data/Control/Control_IV curves.xlsx"
path <- "../data/WS2_sisntetski/WS2_compact.xlsx"


# get sheet names
sheets <- excel_sheets(path)
sheets
# function to read one sheet and reshape
read_one_sheet <- function(sh) {
  read_excel(path, sheet = sh) %>%
    # assume first row has column names, first column = Voltage
    rename(voltage = 1) %>%
    pivot_longer(
      cols = -voltage,
      names_to = "pixel",
      values_to = "current"
    ) %>%
    mutate(worksheet = sh)
}

# read all sheets and bind
all_data <- sheets %>%
  map_dfr(read_one_sheet) %>%
  select(worksheet, pixel, voltage, current)

# inspect
head(all_data)


# Plot data ---------------------------------------------------------------
sheet_id <- 1
sheets[sheet_id]
plot_data <-
  all_data %>% 
  filter(worksheet == sheets[sheet_id])
  
# colorblind-friendly palette (Okabe–Ito)
cb_palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00", "#CC79A7"
)

ggplot(plot_data,
       aes(x = voltage,
           y = current,
           color = pixel)) +
  geom_line(size = 0.7) +
  geom_point(size = 1.2) +
  scale_color_manual(values = cb_palette) +
  labs(
    x = "Voltage (V)",
    y = "Current density (A cm\u207b\u00b2)",   # A cm⁻²
    color = "Sample"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.major = element_line(size = 0.2, colour = "grey85"),
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    legend.key.width = unit(0.4, "cm"),
    legend.key.height = unit(0.4, "cm"),
    legend.title = element_text(face = "bold")
  )


# Fit data to Schottky model ----------------------------------------------
sheet_to_plot <- sheets[sheet_id]
pixel_index   <- 1   # 1, 2, 3, ...

# all distinct pixels in this sheet (ordered)
pixels_in_sheet <- all_data %>%
  filter(worksheet == sheet_to_plot) %>%
  distinct(pixel) %>%
  arrange(pixel) %>%
  pull(pixel)

# guard if index is too large
if (pixel_index > length(pixels_in_sheet)) {
  stop("pixel_index exceeds number of pixels in this sheet")
}

pixel_to_plot <- pixels_in_sheet[pixel_index]
pixel_to_plot

df_pixel <- all_data %>%
  filter(worksheet == sheet_to_plot,
         pixel == pixel_to_plot)


# Estimate initial parameter values ---------------------------------------
library(shiny)
library(dplyr)
library(ggplot2)

# ---- constants ----
q  <- 1.602e-19
kB <- 1.381e-23
T  <- 300

# ---- Schottky model ----
schottky_J <- function(V, J0, n, Rs, Rsh) {
  V <- as.numeric(V)
  J <- numeric(length(V))
  for (i in seq_along(V)) {
    v  <- V[i]
    Ji <- 0
    for (iter in 1:50) {
      arg <- q * (v - Ji * Rs) / (n * kB * T)
      arg <- max(min(arg, 100), -100)
      J_new <- J0 * (exp(arg) - 1) + (v - Ji * Rs) / Rsh
      if (abs(J_new - Ji) < 1e-9) break
      Ji <- J_new
    }
    J[i] <- Ji
  }
  J
}

ui <- fluidPage(
  titlePanel("Experimental vs simulated J–V (for initial guesses)"),
  
  sidebarLayout(
    sidebarPanel(
      # choose sheet and pixel
      selectInput("sheet", "Worksheet:",
                  choices = sort(unique(all_data$worksheet))),
      uiOutput("pixel_selector"),
      
      h4("Model parameters (for simulation)"),
      numericInput("J0",  "J0 (A/cm^2)",    value = 1e-7),
      numericInput("n",   "n (ideality)",   value = 2.0),
      numericInput("Rs",  "Rs (ohm·cm^2)",  value = 10),
      numericInput("Rsh", "Rsh (ohm·cm^2)", value = 1e5),
      
      h4("Y-axis limits"),
      numericInput("ymin", "y min", value = -1e-5),
      numericInput("ymax", "y max", value =  5e-3)
    ),
    
    mainPanel(
      plotOutput("jv_plot", height = "500px"),
      verbatimTextOutput("param_echo")
    )
  )
)

server <- function(input, output, session) {
  
  # pixel selector based on sheet
  output$pixel_selector <- renderUI({
    req(input$sheet)
    pix <- all_data %>%
      filter(worksheet == input$sheet) %>%
      distinct(pixel) %>%
      arrange(pixel) %>%
      pull(pixel)
    selectInput("pixel", "Pixel:", choices = pix)
  })
  
  # experimental data for chosen pixel
  pixel_data <- reactive({
    req(input$sheet, input$pixel)
    all_data %>%
      filter(worksheet == input$sheet,
             pixel      == input$pixel, 
             voltage >= 0) %>%
      arrange(voltage)
  })
  
  # simulated curve for chosen parameters over same V range
  sim_data <- reactive({
    df <- pixel_data()
    req(nrow(df) > 0)
    V <- seq(min(df$voltage), max(df$voltage), length.out = 300)
    J <- schottky_J(V, input$J0, input$n, input$Rs, input$Rsh)
    data.frame(voltage = V, current = J)
  })
  
  output$param_echo <- renderPrint({
    cat("Current model parameters for simulation:\n")
    cat("J0  =", input$J0,  "A/cm^2\n")
    cat("n   =", input$n,   "\n")
    cat("Rs  =", input$Rs,  "ohm·cm^2\n")
    cat("Rsh =", input$Rsh, "ohm·cm^2\n")
  })
  
  output$jv_plot <- renderPlot({
    df_exp <- pixel_data()
    df_sim <- sim_data()
    
    ggplot() +
      geom_point(data = df_exp,
                 aes(x = voltage, y = current),
                 color = "black", size = 1.5, alpha = 0.8) +
      geom_line(data = df_sim,
                aes(x = voltage, y = current),
                color = "red", size = 0.9) +
      labs(
        x = "Voltage (V)",
        y = "Current density (A cm\u207b\u00b2)",
        title = paste("Sheet:", input$sheet, " | Pixel:", input$pixel)
      ) +
      coord_cartesian(ylim = c(input$ymin, input$ymax)) +
      theme_bw(base_size = 11) +
      theme(axis.title = element_text(face = "bold"))
  })
}

shinyApp(ui, server)
