# STS3409-GA1-Java-Climate-MLE
Interactive ShinyR dashboard for Maximum Likelihood Estimation (Normal, Gamma, Weibull) of NASA GLDAS daily
climate indicators over **Java, Indonesia (1964-2014)** - STS3409 Computational Statistics, Group Assignment 1.

**Live app:** `<https://group-j.shinyapps.io/java-climate-mle/>

## Data
NASA GLDAS Catchment Land Surface Model L4 daily 0.25 deg V2.0 (GES DISC, via Giovanni area-averaged time series).
18,627 daily values per variable: specific humidity (`qair_g_kg`), evapotranspiration (`evap_mm_day`),
shortwave radiation (`sw_rad_wm2`). See `data/data_dictionary.md`. Raw downloads are in `data/raw/`;
`scripts/clean_data_java.R` rebuilds `data/indonesia_java_climate_1964_2014.csv`.

## Run locally
1. Install R (>= 4.1) and, in R:
   ```r
   install.packages(c("shiny", "bslib", "plotly", "DT", "ggplot2"))
   ```
2. Set the working directory to this folder (the one containing `ui.R`, `server.R`, `global.R`) and run:
   ```r
   shiny::runApp()
   ```
   (In RStudio: open `ui.R` and click **Run App**.) No compiling is needed.
3. In the app: go to **2. MLE Engine**, choose variable / distribution / data subset and press **Run MLE**.
   Tabs 3 and 4 update from that fit.

To rebuild the data: `source("scripts/clean_data_java.R")` from this folder.

## Reproducible dependencies
`DESCRIPTION` lists the packages. For an exact lockfile run once, locally: `renv::init()` then `renv::snapshot()`,
and commit `renv.lock`.

## Deploy
```r
rsconnect::setAccountInfo(name = "...", token = "...", secret = "...")   # once
source("deploy.R")
```

## Layout
| Path | Purpose |
|---|---|
| `global.R`, `ui.R`, `server.R` | Shiny app entry points |
| `R/helpers.R` | constants, data subsetting (season / annual max / annual min), profile-likelihood tools, adapter to the module interface |
| `R/mle_normal.R`, `mle_gamma.R`, `mle_weibull.R` | `optim()` MLE, score, observed Fisher information, Wald CI |
| `R/mle_engine.R` | Tab 2 + Fisher/CI tables of Tab 4 |
| `R/mod_eda_diag1.R` | Tab 1 Data Explorer, density/ECDF overlays |
| `R/mod_eda_diag2.R` | Tab 3 likelihood surfaces, Q-Q/P-P, residuals, goodness-of-fit |

## Team
Member 1 (Qiu Tianshuo): Normal MLE, Data Explorer, density/ECDF diagnostics. Member 2 (Chow): Gamma MLE, MLE engine.
Member 3 (Amir): Weibull MLE (check), surfaces and Q-Q/residual diagnostics. 
