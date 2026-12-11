# ==============================================================================
# R/mle_normal.R
# Maximum Likelihood Estimation (MLE), Fisher Information, and
# Wald vs. Profile Likelihood Confidence Intervals for the Normal Distribution
#
# Target Variable: Atmospheric Specific Humidity (qair_g_kg)
# Author: Member 1 (Qiu Tianshuo)
#
# Standardized Return Interface (8 fields):
#   params, loglik, score, fisher_info, se, wald_ci, profile_ci, ll_func
# ==============================================================================

fit_mle_normal <- function(x, conf_level = 0.95) {
  # 1. Input validation & error handling (prevents Shiny crashes on edge cases)
  if (!is.numeric(x)) {
    stop("Input 'x' must be a numeric vector.")
  }
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) {
    stop("At least 3 finite observations are required to fit a Normal distribution.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1 || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number strictly between 0 and 1.")
  }
  
  # Precompute sufficient statistics for O(1) log-likelihood evaluation
  # (keeps 2D/3D likelihood surface plotting instantaneous in Shiny)
  x_bar <- mean(x)
  sse   <- sum((x - x_bar)^2)
  if (sse <= 0) {
    stop("Input vector has zero variance; Normal MLE is undefined.")
  }
  
  # 2. Pure Log-Likelihood function: theta = c(mu, sigma)
  ll_func <- function(theta) {
    mu    <- unname(theta[1])
    sigma <- unname(theta[2])
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
      return(-Inf)
    }
    sum_sq <- sse + n * (x_bar - mu)^2
    -0.5 * n * log(2 * pi) - n * log(sigma) - sum_sq / (2 * sigma^2)
  }
  
  # Negative log-likelihood wrapper for optim() minimization
  neg_ll <- function(theta) {
    val <- -ll_func(theta)
    if (!is.finite(val)) return(1e30)
    val
  }
  
  # 3. Numerical MLE via optim() with Hessian
  init_sigma  <- sqrt(sse / (n - 1))
  init_params <- c(mu = x_bar, sigma = init_sigma)
  step_scale  <- min(1e-5, init_sigma * 1e-3)
  
  opt <- optim(
    par     = init_params,
    fn      = neg_ll,
    method  = "L-BFGS-B",
    lower   = c(-Inf, 1e-8),
    hessian = TRUE,
    control = list(factr = 1e3, maxit = 500, ndeps = c(step_scale, step_scale))
  )
  
  if (opt$convergence != 0) {
    warning(paste("optim() did not fully converge. Code:", opt$convergence, opt$message))
  }
  
  mu_hat    <- unname(opt$par[1])
  sigma_hat <- unname(opt$par[2])
  params    <- c(mu = mu_hat, sigma = sigma_hat)
  max_ll    <- ll_func(params)
  
  # 4. Analytical Score Function evaluated at MLE (verifies roots ~ 0)
  score_mu    <- n * (x_bar - mu_hat) / (sigma_hat^2)
  score_sigma <- -n / sigma_hat + (sse + n * (x_bar - mu_hat)^2) / (sigma_hat^3)
  score       <- c(d_mu = score_mu, d_sigma = score_sigma)
  
  # 5. Observed Fisher Information Matrix (= Hessian of negative log-likelihood) & SEs
  fisher_info <- opt$hessian
  rownames(fisher_info) <- colnames(fisher_info) <- c("mu", "sigma")
  
  cov_mat <- tryCatch(
    solve(fisher_info),
    error = function(e) stop("Observed Fisher Information matrix is singular and cannot be inverted.")
  )
  se <- sqrt(diag(cov_mat))
  names(se) <- c("mu", "sigma")
  
  # 6. Symmetric Wald Confidence Intervals
  z_crit  <- qnorm(1 - (1 - conf_level) / 2)
  wald_ci <- cbind(
    lower = params - z_crit * se,
    upper = params + z_crit * se
  )
  rownames(wald_ci) <- c("mu", "sigma")
  
  # 7. Profile Likelihood Confidence Intervals
  # Cutoff: l_p(theta_i) = l(theta_hat) - 0.5 * chi^2_{1, conf_level}
  ll_cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  
  # (a) Profile log-likelihood for mu (maximizing sigma analytically for fixed mu)
  prof_ll_mu <- function(mu) {
    sigma_tilde <- sqrt((sse + n * (x_bar - mu)^2) / n)
    ll_func(c(mu, sigma_tilde))
  }
  
  step_mu <- max(2 * se["mu"], 1e-4)
  while (prof_ll_mu(mu_hat - step_mu) > ll_cutoff) step_mu <- step_mu * 2
  mu_low <- uniroot(
    function(m) prof_ll_mu(m) - ll_cutoff,
    interval = c(mu_hat - step_mu, mu_hat),
    tol = 1e-10
  )$root
  
  step_mu <- max(2 * se["mu"], 1e-4)
  while (prof_ll_mu(mu_hat + step_mu) > ll_cutoff) step_mu <- step_mu * 2
  mu_high <- uniroot(
    function(m) prof_ll_mu(m) - ll_cutoff,
    interval = c(mu_hat, mu_hat + step_mu),
    tol = 1e-10
  )$root
  
  # (b) Profile log-likelihood for sigma (conditional MLE of mu is always x_bar)
  prof_ll_sigma <- function(sigma) {
    ll_func(c(x_bar, sigma))
  }
  
  sig_low_bound <- max(sigma_hat - 2 * se["sigma"], sigma_hat * 0.5)
  while (prof_ll_sigma(sig_low_bound) > ll_cutoff) {
    sig_low_bound <- sig_low_bound * 0.5
  }
  sigma_low <- uniroot(
    function(s) prof_ll_sigma(s) - ll_cutoff,
    interval = c(sig_low_bound, sigma_hat),
    tol = 1e-10
  )$root
  
  step_sig <- max(2 * se["sigma"], 1e-4)
  while (prof_ll_sigma(sigma_hat + step_sig) > ll_cutoff) {
    step_sig <- step_sig * 2
  }
  sigma_high <- uniroot(
    function(s) prof_ll_sigma(s) - ll_cutoff,
    interval = c(sigma_hat, sigma_hat + step_sig),
    tol = 1e-10
  )$root
  
  profile_ci <- rbind(
    mu    = c(lower = mu_low,    upper = mu_high),
    sigma = c(lower = sigma_low, upper = sigma_high)
  )
  
  # 8. Return standardized 8-field list
  list(
    params      = params,
    loglik      = max_ll,
    score       = score,
    fisher_info = fisher_info,
    se          = se,
    wald_ci     = wald_ci,
    profile_ci  = profile_ci,
    ll_func     = ll_func
  )
}
