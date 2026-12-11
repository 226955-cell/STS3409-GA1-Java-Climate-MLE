# ==============================================================================
# R/mod_eda_diag1.R
# Shiny Modules for:
#   1) Tab 1: Data Explorer (mod_eda_ui / mod_eda_server)
#   2) Tab 4 (Part 1): Density Overlay & ECDF Diagnostics (mod_diag1_ui / mod_diag1_server)
#
# Author: Qiu Tianshuo (Member 1)
# Required Packages: shiny, ggplot2, plotly
# ==============================================================================

library(shiny)
library(ggplot2)
library(plotly)

# Shared variable labels and monsoon colors
java_var_choices <- c(
  "Specific Humidity (g/kg)"    = "qair_g_kg",
  "Evapotranspiration (mm/day)" = "evap_mm_day",
  "Shortwave Radiation (W/m^2)" = "sw_rad_wm2"
)

java_var_labels <- setNames(names(java_var_choices), unname(java_var_choices))

java_season_levels <- c(
  "Wet Season (NW Monsoon)",
  "Transition",
  "Dry Season (SE Monsoon)"
)

java_season_colors <- c(
  "Wet Season (NW Monsoon)" = "#1f78b4",
  "Transition"              = "#7f7f7f",
  "Dry Season (SE Monsoon)" = "#e66101"
)

# Helper: sample skewness
calc_skewness <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 3 || sd(v) == 0) return(NA)
  mean(((v - mean(v)) / sd(v))^3)
}

# Helper: theoretical PDF and CDF for Normal, Gamma, or Weibull
get_dist_funs <- function(dist_name, params) {
  d <- tolower(dist_name)
  p <- unname(unlist(params))
  p_names <- tolower(names(params))

  if (d == "normal") {
    mu    <- p[1]
    sigma <- p[2]
    list(
      label = sprintf("Normal (mu = %.4f, sigma = %.4f)", mu, sigma),
      pdf   = function(z) dnorm(z, mean = mu, sd = sigma),
      cdf   = function(z) pnorm(z, mean = mu, sd = sigma)
    )
  } else if (d == "gamma") {
    shape <- p[1]
    if ("scale" %in% p_names) {
      scale <- p[2]
      list(
        label = sprintf("Gamma (shape = %.4f, scale = %.4f)", shape, scale),
        pdf   = function(z) dgamma(z, shape = shape, scale = scale),
        cdf   = function(z) pgamma(z, shape = shape, scale = scale)
      )
    } else {
      rate <- p[2]
      list(
        label = sprintf("Gamma (shape = %.4f, rate = %.4f)", shape, rate),
        pdf   = function(z) dgamma(z, shape = shape, rate = rate),
        cdf   = function(z) pgamma(z, shape = shape, rate = rate)
      )
    }
  } else if (d == "weibull") {
    shape <- p[1]
    scale <- p[2]
    list(
      label = sprintf("Weibull (shape = %.4f, scale = %.4f)", shape, scale),
      pdf   = function(z) dweibull(z, shape = shape, scale = scale),
      cdf   = function(z) pweibull(z, shape = shape, scale = scale)
    )
  } else {
    stop(paste("Unsupported distribution:", dist_name))
  }
}


# ==============================================================================
# MODULE 1: TAB 1 - DATA EXPLORER (EDA)
# ==============================================================================

mod_eda_ui <- function(id) {
  ns <- NS(id)

  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Data Explorer Controls"),
      selectInput(
        inputId  = ns("var"),
        label    = "Climate Variable:",
        choices  = java_var_choices,
        selected = "qair_g_kg"
      ),
      sliderInput(
        inputId = ns("year_range"),
        label   = "Year Range:",
        min     = 1964,
        max     = 2014,
        value   = c(1964, 2014),
        step    = 1,
        sep     = ""
      ),
      checkboxGroupInput(
        inputId  = ns("seasons"),
        label    = "Monsoon Seasons:",
        choices  = java_season_levels,
        selected = java_season_levels
      ),
      radioButtons(
        inputId  = ns("ts_freq"),
        label    = "Time-Series Resolution:",
        choices  = c("Monthly Mean (Fast)" = "monthly", "Daily Raw" = "daily"),
        selected = "monthly"
      ),
      sliderInput(
        inputId = ns("bins"),
        label   = "Histogram Bins:",
        min     = 15,
        max     = 60,
        value   = 35,
        step    = 5
      ),
      helpText("Dataset: NASA GLDAS v2.0 daily climate data for Java Island (1964-2014).")
    ),
    mainPanel(
      width = 9,
      h4("Descriptive Statistics (Overall & By Monsoon Season)"),
      tableOutput(ns("summary_table")),
      hr(),
      h4("Temporal Evolution"),
      plotlyOutput(ns("ts_plot"), height = "340px"),
      br(),
      fluidRow(
        column(
          width = 6,
          h4("Empirical Distribution"),
          plotlyOutput(ns("hist_plot"), height = "320px")
        ),
        column(
          width = 6,
          h4("Seasonal Comparison"),
          plotlyOutput(ns("box_plot"), height = "320px")
        )
      )
    )
  )
}

mod_eda_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {

    # Prepare data frame (works for both static data.frame and reactive)
    base_data <- reactive({
      df <- if (is.reactive(data)) data() else data
      req(is.data.frame(df))
      df$date   <- as.Date(df$date)
      df$season <- factor(df$season, levels = java_season_levels)
      df
    })

    # Filter data by year range and selected monsoon seasons
    filtered_df <- reactive({
      df <- base_data()
      validate(
        need(length(input$seasons) > 0, "Please select at least one monsoon season.")
      )
      keep <- df$year >= input$year_range[1] &
              df$year <= input$year_range[2] &
              as.character(df$season) %in% input$seasons
      sub_df <- df[keep, , drop = FALSE]
      validate(
        need(nrow(sub_df) > 0, "No observations match the selected filters.")
      )
      sub_df
    })

    var_label <- reactive({
      unname(java_var_labels[input$var])
    })

    # 1. Summary statistics table
    output$summary_table <- renderTable({
      df    <- filtered_df()
      v_col <- input$var

      make_row <- function(label, v) {
        data.frame(
          Subset   = label,
          N        = length(v),
          Mean     = round(mean(v), 3),
          SD       = round(sd(v), 3),
          Median   = round(median(v), 3),
          Min      = round(min(v), 3),
          Max      = round(max(v), 3),
          Skewness = round(calc_skewness(v), 3),
          stringsAsFactors = FALSE
        )
      }

      rows <- list(make_row("Selected Overall", df[[v_col]]))
      for (s in java_season_levels) {
        if (s %in% input$seasons) {
          v_s <- df[[v_col]][as.character(df$season) == s]
          if (length(v_s) > 0) {
            rows[[length(rows) + 1]] <- make_row(s, v_s)
          }
        }
      }
      do.call(rbind, rows)
    }, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")

    # 2. Time-series plot
    output$ts_plot <- renderPlotly({
      df <- filtered_df()
      plot_df <- data.frame(
        date   = df$date,
        season = df$season,
        value  = df[[input$var]]
      )

      if (input$ts_freq == "monthly") {
        plot_df$ym <- as.Date(paste0(format(plot_df$date, "%Y-%m"), "-15"))
        agg_df <- aggregate(value ~ ym + season, data = plot_df, FUN = mean)
        agg_df <- agg_df[order(agg_df$ym), ]

        p <- ggplot(agg_df, aes(x = ym, y = value))
        # Draw connecting line only when all seasons are selected to avoid jumping across gaps
        if (length(input$seasons) == 3) {
          p <- p + geom_line(color = "#636363", linewidth = 0.4, alpha = 0.65)
        }
        p <- p +
          geom_point(aes(color = season), size = 1.3, alpha = 0.85) +
          scale_color_manual(values = java_season_colors, name = "") +
          labs(x = "Date (Monthly Mean)", y = var_label()) +
          theme_minimal(base_size = 12)
      } else {
        p <- ggplot(plot_df, aes(x = date, y = value, color = season)) +
          geom_point(size = 0.45, alpha = 0.5) +
          scale_color_manual(values = java_season_colors, name = "") +
          labs(x = "Date (Daily)", y = var_label()) +
          theme_minimal(base_size = 12)
      }

      gp <- ggplotly(p)
      layout(gp, legend = list(orientation = "h", x = 0.05, y = 1.12))
    })

    # 3. Empirical histogram
    output$hist_plot <- renderPlotly({
      df <- filtered_df()
      plot_df <- data.frame(value = df[[input$var]])

      p <- ggplot(plot_df, aes(x = value)) +
        geom_histogram(bins = input$bins, fill = "#2c7fb8", color = "white", alpha = 0.85) +
        geom_vline(
          xintercept = mean(plot_df$value),
          color      = "#d95f02",
          linetype   = "dashed",
          linewidth  = 0.8
        ) +
        labs(x = var_label(), y = "Frequency (Days)") +
        theme_minimal(base_size = 12)

      ggplotly(p)
    })

    # 4. Seasonal boxplot
    output$box_plot <- renderPlotly({
      df <- filtered_df()
      plot_df <- data.frame(
        season = droplevels(df$season),
        value  = df[[input$var]]
      )

      p <- ggplot(plot_df, aes(x = season, y = value, fill = season)) +
        geom_boxplot(alpha = 0.8, outlier.alpha = 0.25, outlier.size = 0.8) +
        scale_fill_manual(values = java_season_colors) +
        labs(x = NULL, y = var_label()) +
        theme_minimal(base_size = 12) +
        theme(axis.text.x = element_text(angle = 12, hjust = 1))

      gp <- ggplotly(p)
      layout(gp, showlegend = FALSE)
    })
  })
}


# ==============================================================================
# MODULE 2: TAB 4 (PART 1) - FITTED DENSITY OVERLAY & ECDF DIAGNOSTICS
# ==============================================================================

mod_diag1_ui <- function(id) {
  ns <- NS(id)

  tagList(
    fluidRow(
      column(
        width = 6,
        h4("Fitted Density Overlay"),
        plotlyOutput(ns("density_plot"), height = "360px")
      ),
      column(
        width = 6,
        h4("Empirical vs. Theoretical CDF (ECDF)"),
        plotlyOutput(ns("ecdf_plot"), height = "360px")
      )
    ),
    div(
      style = "margin-top: 8px; color: #555; font-size: 0.9em;",
      textOutput(ns("gof_caption"))
    )
  )
}

mod_diag1_server <- function(id,
                             x_reactive,
                             dist_reactive,
                             mle_res_reactive,
                             var_label_reactive = NULL) {
  moduleServer(id, function(input, output, session) {

    diag_data <- reactive({
      validate(
        need(
          !is.null(mle_res_reactive()) && !is.null(x_reactive()),
          "Run Maximum Likelihood Estimation in Tab 2 to view diagnostics."
        )
      )

      x <- na.omit(x_reactive())
      x <- x[is.finite(x)]
      res <- mle_res_reactive()
      dist_info <- get_dist_funs(dist_reactive(), res$params)

      # Kolmogorov-Smirnov distance D (suppress tie warning on daily climate records)
      ks_d <- unname(suppressWarnings(ks.test(x, dist_info$cdf)$statistic))

      x_lab <- "Observed Climate Value"
      if (!is.null(var_label_reactive)) {
        v <- if (is.reactive(var_label_reactive)) var_label_reactive() else var_label_reactive
        if (v %in% names(java_var_labels)) {
          x_lab <- unname(java_var_labels[v])
        } else {
          x_lab <- as.character(v)
        }
      }

      list(
        x         = x,
        x_sorted  = sort(x),
        n         = length(x),
        dist_info = dist_info,
        ks_d      = ks_d,
        x_lab     = x_lab
      )
    })

    # 1. Histogram + Empirical KDE + Fitted MLE Density
    output$density_plot <- renderPlotly({
      b <- diag_data()
      n_bins <- max(12, min(45, round(sqrt(b$n) / 2)))
      grid_x <- seq(min(b$x), max(b$x), length.out = 300)

      hist_df <- data.frame(value = b$x)
      kde_obj <- density(b$x, from = min(b$x), to = max(b$x), n = 300)

      curve_df <- rbind(
        data.frame(x = grid_x,    y = b$dist_info$pdf(grid_x), Curve = "Fitted MLE PDF"),
        data.frame(x = kde_obj$x, y = kde_obj$y,               Curve = "Empirical KDE")
      )

      p <- ggplot() +
        geom_histogram(
          data  = hist_df,
          aes(x = value, y = after_stat(density)),
          bins  = n_bins,
          fill  = "#a6cee3",
          color = "white",
          alpha = 0.75
        ) +
        geom_line(
          data      = curve_df,
          aes(x = x, y = y, color = Curve),
          linewidth = 0.95
        ) +
        scale_color_manual(
          values = c("Fitted MLE PDF" = "#d7191c", "Empirical KDE" = "#1f4e78"),
          name   = ""
        ) +
        labs(title = b$dist_info$label, x = b$x_lab, y = "Density") +
        theme_minimal(base_size = 12)

      gp <- ggplotly(p)
      layout(gp, legend = list(orientation = "h", x = 0.15, y = 1.12))
    })

    # 2. Empirical CDF vs. Theoretical MLE CDF
    output$ecdf_plot <- renderPlotly({
      b <- diag_data()
      # Sample up to 500 ordered points so Plotly renders smoothly for n > 18,000
      idx   <- unique(round(seq(1, b$n, length.out = min(b$n, 500))))
      x_pts <- b$x_sorted[idx]

      ecdf_df <- rbind(
        data.frame(x = x_pts, F_val = idx / b$n,              Curve = "Empirical CDF"),
        data.frame(x = x_pts, F_val = b$dist_info$cdf(x_pts), Curve = "Theoretical MLE CDF")
      )

      p <- ggplot(ecdf_df, aes(x = x, y = F_val, color = Curve)) +
        geom_line(linewidth = 0.95) +
        scale_color_manual(
          values = c("Empirical CDF" = "#1f78b4", "Theoretical MLE CDF" = "#d7191c"),
          name   = ""
        ) +
        labs(
          title = sprintf("Max ECDF Deviation (K-S D) = %.4f", b$ks_d),
          x     = b$x_lab,
          y     = "Cumulative Probability F(x)"
        ) +
        theme_minimal(base_size = 12)

      gp <- ggplotly(p)
      layout(gp, legend = list(orientation = "h", x = 0.1, y = 1.12))
    })

    output$gof_caption <- renderText({
      b <- diag_data()
      sprintf(
        "Diagnostics based on n = %s observations | %s | Max vertical ECDF discrepancy D = %.4f.",
        format(b$n, big.mark = ","),
        b$dist_info$label,
        b$ks_d
      )
    })
  })
}
