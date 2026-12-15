options(shiny.autoload.r = FALSE) 
suppressPackageStartupMessages({ library(shiny); library(bslib); library(plotly); library(DT) })
`%||%` <- function(a, b) if (is.null(a)) b else a

for (f in c("helpers", "mle_normal", "mle_gamma", "mle_weibull",
            "mod_eda_diag1", "mod_mle_engine", "mod_surface_diag2"))
  source(file.path("R", paste0(f, ".R")), local = FALSE, encoding = "UTF-8")

dat0 <- read.csv("data/java_climate_clean.csv", stringsAsFactors = FALSE)
dat0$date <- as.Date(dat0$date)
