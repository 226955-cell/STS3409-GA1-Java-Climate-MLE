# =============================================================================
# R/mod_mle_engine.R  --  MLE Engine (Tab 2) + Summary tables (Tab 4)
# Reference implementation (Member 2 owns this file and may extend it, but MUST keep the
# returned contract below because Tab 1/3/4 depend on it).
#
# mod_mle_engine_ui("mle", part = "engine" | "summary")
# mod_mle_engine_server("mle", dat)  ->  list of reactives:
#   fit()           mle_fit object (standard interface)
#   series()        data.frame(date, x) actually fitted, in time order
#   dist(), var(), var_label(), subset_label(), mode()
#   fit_fn()        the mle_* function (x, level, ci) for the chosen distribution
# =============================================================================

mod_mle_engine_ui <- function(id, part = c("engine", "summary")) {
  ns <- NS(id); part <- match.arg(part)
  if (part == "engine") {
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput(ns("var"), "Climate variable", VAR_CHOICES),
        selectInput(ns("dist"), "Distribution", DIST_CHOICES, selected = "Weibull"),
        selectInput(ns("mode"), "Data used for fitting", MODE_CHOICES),
        conditionalPanel(sprintf("input['%s'] == 'season'", ns("mode")),
                         selectInput(ns("season"), "Monsoon season", SEASON_CHOICES)),
        sliderInput(ns("level"), "Confidence level", 0.80, 0.99, 0.95, step = 0.01),
        actionButton(ns("run"), "Run MLE", class = "btn-primary w-100"),
        helpText("Daily climate series are autocorrelated and seasonal (not i.i.d.). Use a monsoon season or ",
                 "annual maxima/minima for statistically valid inference.")
      ),
      mainPanel(width = 9,
        uiOutput(ns("headline")),
        fluidRow(column(7, h5("MLE parameter estimates"), tableOutput(ns("par_tbl"))),
                 column(5, h5("Model summary"), tableOutput(ns("sum_tbl")))),
        h5("Score-function roots (should be \u2248 0 at the MLE)"), tableOutput(ns("score_tbl")),
        uiOutput(ns("eq")))
    )
  } else {
    tagList(
      uiOutput(ns("headline2")),
      fluidRow(column(5, h5("Observed Fisher information  J(\u03b8\u0302) = \u2212Hessian"), tableOutput(ns("fisher_tbl")),
                      h5("Variance\u2013covariance  J\u207b\u00b9"), tableOutput(ns("vcov_tbl"))),
               column(7, h5("Standard errors and confidence intervals"), tableOutput(ns("ci_tbl")),
                      helpText("Wald = \u03b8\u0302 \u00b1 z\u00b7SE (symmetric). Profile = all \u03b8 with \u2113p(\u03b8) \u2265 \u2113\u0302 \u2212 \u00bd\u03c7\u00b2\u2081. ",
                               "Optimizer cross-check: optim(BFGS) vs score-root estimates are shown in the model summary.")))
    )
  }
}

mod_mle_engine_server <- function(id, dat) {
  moduleServer(id, function(input, output, session) {
    observeEvent(input$var, updateSelectInput(session, "dist", selected = VAR_INFO[[input$var]]$default_dist))

    res <- eventReactive(input$run, {
      s <- get_series(dat, input$var, input$mode, input$season %||% "Wet")
      validate(need(nrow(s) >= 10, "Too few observations in this subset."))
      f <- tryCatch(get_mle_fn(input$dist)(s$x, level = input$level),
                    error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
      req(f)
      list(fit = f, series = s, dist = input$dist, var = input$var, var_label = VAR_INFO[[input$var]]$label,
           mode = input$mode, subset = subset_label(input$mode, input$season %||% "Wet"),
           fit_fn = get_mle_fn(input$dist))
    }, ignoreNULL = FALSE)

    hl <- function() renderUI({
      r <- res()
      div(class = "alert alert-success py-2", strong(r$dist), " fitted to ", strong(r$var_label), " \u2013 ", r$subset,
          " (n = ", format(nrow(r$series), big.mark = ","), ")")
    })
    output$headline <- hl(); output$headline2 <- hl()

    output$par_tbl <- renderTable({
      r <- res(); f <- r$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, MLE = unname(f$params), `Std. error` = unname(f$se), check.names = FALSE)
    }, digits = 5, striped = TRUE, bordered = TRUE)
    output$sum_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      ref <- if (!is.null(m$root_par)) m$root_par else f$params
      op <- if (length(m$optim_par) == 2 && all(is.finite(m$optim_par))) max(abs(m$optim_par - ref) / abs(ref)) else NA
      data.frame(Quantity = c("Log-likelihood", "AIC", "BIC", "optim(BFGS) vs closed-form score root (max rel. diff.)"),
                 Value = c(sprintf("%.3f", f$loglik), sprintf("%.2f", m$aic), sprintf("%.2f", m$bic),
                           if (is.na(op)) "n/a" else sprintf("%.2e", op)))
    }, striped = TRUE, bordered = TRUE)
    output$score_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, `Score at MLE` = unname(f$score), check.names = FALSE)
    }, digits = 3, striped = TRUE, bordered = TRUE, digits_format = NULL)
    output$eq <- renderUI({
      d <- res()$dist
      withMathJax(helpText(switch(d,
        Normal = "$$\\ell(\\mu,\\sigma)=-\\tfrac n2\\ln 2\\pi-n\\ln\\sigma-\\tfrac{1}{2\\sigma^2}\\sum (x_i-\\mu)^2$$",
        Gamma = "$$\\ell(\\alpha,\\beta)=n\\alpha\\ln\\beta-n\\ln\\Gamma(\\alpha)+(\\alpha-1)\\sum\\ln x_i-\\beta\\sum x_i$$",
        Weibull = "$$\\ell(k,\\lambda)=n\\ln k-nk\\ln\\lambda+(k-1)\\sum\\ln x_i-\\sum (x_i/\\lambda)^k$$")))
    })

    output$fisher_tbl <- renderTable({ f <- res()$fit; as.data.frame(f$fisher_info) }, rownames = TRUE, digits = 4, striped = TRUE, bordered = TRUE)
    output$vcov_tbl <- renderTable({ m <- attr(res()$fit, "meta"); as.data.frame(m$vcov) }, rownames = TRUE, digits = 6, striped = TRUE, bordered = TRUE)
    output$ci_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, MLE = unname(f$params), SE = unname(f$se),
                 `Wald lower` = f$wald_ci[, 1], `Wald upper` = f$wald_ci[, 2],
                 `Profile lower` = f$profile_ci[, 1], `Profile upper` = f$profile_ci[, 2],
                 `Width ratio (profile/Wald)` = (f$profile_ci[, 2] - f$profile_ci[, 1]) / (f$wald_ci[, 2] - f$wald_ci[, 1]),
                 check.names = FALSE)
    }, digits = 5, striped = TRUE, bordered = TRUE)

    list(fit = reactive(res()$fit), series = reactive(res()$series), dist = reactive(res()$dist),
         var = reactive(res()$var), var_label = reactive(res()$var_label),
         subset_label = reactive(res()$subset), mode = reactive(res()$mode), fit_fn = reactive(res()$fit_fn))
  })
}
