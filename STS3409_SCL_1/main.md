:::: titlepage
::: center
![image](./logo_UPM.eps){width="5in"}

**[STS3409 COMPUTATIONAL STATISTICS]{.smallcaps}**\
**[SCL 1]{.smallcaps}**\
**[]{.smallcaps}** \
**[FIRST SEMESTER]{.smallcaps}**\
**[SESI 2026/2027]{.smallcaps}**\
**[]{.smallcaps}** \
**[LECTURER: DR.AHMAD HAKIIM BIN JAMALUDDIN]{.smallcaps}** \

**GitHub Repository:**
<https://github.com/226955-cell/STS3409-GA1-Java-Climate-MLE>\
**Shiny App:** <https://group-d.shinyapps.io/java-climate-mle/>

   NO.  NAME                            METRICS NO
  ----- ------------------------------ ------------
    1   QIU TIANSHUO                      226955
    2   CHOW GUI ZHE                      228420
    3   MUHAMMAD AMIR ZARIF BIN AZMI      229425
:::
::::

# Introduction

Modeling long-term daily climate variables is essential for quantifying
regional moisture variability, solar energy availability, and extreme
weather risks in Southeast Asia. Because daily atmospheric and
land-surface records exhibit skewness, seasonality, and finite-sample
uncertainty, basic descriptive statistics alone are insufficient for
reliable inference. In this project, we apply the Maximum Likelihood
Estimation (MLE) to 51 years of daily NASA GLDAS climate data and
develop an interactive ShinyR application to perform parameter
estimation, evaluate Observed Fisher Information, compare Wald and
Profile Likelihood confidence intervals, and visually validate the model
fit. (code repository:
<https://github.com/226955-cell/STS3409-GA1-Java-Climate-MLE>).\
To avoid spatial aggregation bias from averaging across Indonesia's
diverse equatorial archipelago, our study focuses on **Java Island,
Indonesia** (query domain:
$106.00^\circ\text{E}$--$114.30^\circ\text{E}$,
$8.80^\circ\text{S}$--$6.00^\circ\text{S}$; effective GLDAS land grid:
$106.125^\circ\text{E}$--$114.125^\circ\text{E}$,
$8.625^\circ\text{S}$--$6.125^\circ\text{S}$). Situated in the Southern
Hemisphere, Java experiences a distinct tropical monsoon cycle governing
atmospheric specific humidity, land-surface evapotranspiration, and
downward shortwave radiation. Modeling these three variables with
Normal, Gamma and Weibull distributions, along with monsoon
stratification and annual maxima extraction, enables a systematic
evaluation of parameter precision, likelihood curvature, and
finite-sample interval asymmetry.\
The remainder of this report presents the theoretical MLE derivations
for the three models, outlines the data set and R implementation,
reports empirical estimates and goodness-of-fit diagnostics, and
concludes with key statistical and climatological insights.

# Derivation

## Normal Distribution

Let $x_1, x_2, \dots, x_n$ be observations from $N(\mu,\sigma^2)$,
parameterized by $\theta=(\mu,\sigma^2)$ with $\sigma>0$ to align with
R's `dnorm(x, mean = mu, sd = sigma, log = TRUE)`. The probability
density function is:
$$f(x \mid \mu, \sigma) = \frac{1}{\sqrt{2\pi}\sigma} \exp\left( -\frac{(x - \mu)^2}{2\sigma^2} \right).$$
Taking the natural logarithm of the joint likelihood gives the
log-likelihood function:
$$\ell(\mu, \sigma) = -\frac{n}{2}\ln(2\pi) - n\ln(\sigma) - \frac{1}{2\sigma^2}\sum_{i=1}^{n}(x_i - \mu)^2.$$

Differentiating $\ell(\mu, \sigma)$ with respect to and gives the Score
Function vector $U(\mu,\sigma)$:
$$\frac{\partial \ell}{\partial \mu} = \frac{1}{\sigma^2}\sum_{i=1}^{n}(x_i - \mu) \qquad
\frac{\partial \ell}{\partial \sigma} = -\frac{n}{\sigma} + \frac{1}{\sigma^3}\sum_{i=1}^{n}(x_i - \mu)^2$$

Setting both score equations to zero yields the closed-form maximum
likelihood estimators:
$$\hat{\mu} = \bar{x} = \frac{1}{n}\sum_{i=1}^{n} x_i, \qquad
\hat{\sigma} = \sqrt{\frac{1}{n}\sum_{i=1}^{n}(x_i - \bar{x})^2}.$$

## Gamma Distribution

Let $x_1,x_2,\dots,x_n$ be independent observations from a Gamma
distribution parameterized by $\theta=(\alpha,\beta)$, where $\alpha>0$
is the shape parameter and $\beta>0$ is the rate parameter, consistent
with R's `dgamma(x, shape = alpha, rate = beta, log = TRUE)`.

The probability density function is: $$f(x\mid\alpha,\beta)
=
\frac{\beta^\alpha}{\Gamma(\alpha)}
x^{\alpha-1}e^{-\beta x},
\qquad x>0.$$

Taking the natural logarithm of the joint likelihood gives the
log-likelihood function: $$\begin{aligned}
\ell(\alpha,\beta)
&=
\sum_{i=1}^{n}\ln f(x_i\mid\alpha,\beta)\\
&=
n\alpha\ln(\beta)
-n\ln\Gamma(\alpha)
+(\alpha-1)\sum_{i=1}^{n}\ln(x_i)
-\beta\sum_{i=1}^{n}x_i.
\end{aligned}$$

Differentiating $\ell(\alpha,\beta)$ with respect to $\alpha$ and
$\beta$ gives the Score Function vector $U(\alpha,\beta)$:
$$\frac{\partial\ell}{\partial\alpha}
=
n\ln(\beta)
-n\psi(\alpha)
+\sum_{i=1}^{n}\ln(x_i), \qquad
\frac{\partial\ell}{\partial\beta}
=
\frac{n\alpha}{\beta}
-\sum_{i=1}^{n}x_i,$$ where
$\psi(\alpha)=\frac{d}{d\alpha}\ln\Gamma(\alpha)$ is the digamma
function.

Setting both score equations to zero yields the maximum likelihood
estimators. From the score equation for $\beta$, we obtain:
$$\hat{\beta}
=
\frac{n\hat{\alpha}}{\sum_{i=1}^{n}x_i}
=
\frac{\hat{\alpha}}{\bar{x}}.$$

Substituting this result into the score equation for $\alpha$ gives:
$$\ln(\hat{\alpha})-\psi(\hat{\alpha})
=
\ln(\bar{x})
-\frac{1}{n}\sum_{i=1}^{n}\ln(x_i).$$

Howerver, the shape parameter $\hat{\alpha}$ does not have a closed-form
solution. It must be obtained numerically by solving the nonlinear
equation above.

## Weibull Distribution

Let $x_1,x_2,\dots,x_n$ be independent observations from a Weibull
distribution parameterized by $\theta=(k,\lambda)$, where $k>0$ is the
shape parameter and $\lambda>0$ is the scale parameter, consistent with
R's `dweibull(x, shape = k, scale = lambda, log = TRUE)`.

The probability density function is: $$f(x\mid k,\lambda)
=
\frac{k}{\lambda}
\left(\frac{x}{\lambda}\right)^{k-1}
\exp\left[-\left(\frac{x}{\lambda}\right)^k\right],
\qquad x>0.$$

Taking the natural logarithm of the joint likelihood gives the
log-likelihood function:
$$\ell(k,\lambda)={}n\ln(k)-nk\ln(\lambda)+(k-1)\sum_{i=1}^{n}\ln(x_i)-\sum_{i=1}^{n}
\left(\frac{x_i}{\lambda}\right)^k$$

Differentiating $\ell(k,\lambda)$ with respect to $k$ and $\lambda$
gives the Score Function vector $U(k,\lambda)$:
$$\frac{\partial\ell}{\partial k}
=
\frac{n}{k}-n\ln(\lambda)
+\sum_{i=1}^{n}\ln(x_i)
-\sum_{i=1}^{n}
\left(\frac{x_i}{\lambda}\right)^k
\ln\left(\frac{x_i}{\lambda}\right), \qquad
\frac{\partial\ell}{\partial\lambda}
=
-\frac{nk}{\lambda}
+\frac{k}{\lambda}
\sum_{i=1}^{n}
\left(\frac{x_i}{\lambda}\right)^k.$$

Setting both score equations to zero gives the maximum likelihood
estimators. From the score equation for $\lambda$, we obtain:
$$\sum_{i=1}^{n}
\left(\frac{x_i}{\hat{\lambda}}\right)^{\hat{k}}
=n.$$ $$\hat{\lambda}
=
\left(
\frac{1}{n}\sum_{i=1}^{n}x_i^{\hat{k}}
\right)^{1/\hat{k}}$$

Substituting this result into the score equation for $k$ gives the
nonlinear equation: $$\frac{1}{\hat{k}}
+
\frac{1}{n}\sum_{i=1}^{n}\ln(x_i)
-
\frac{\sum_{i=1}^{n}x_i^{\hat{k}}\ln(x_i)}
{\sum_{i=1}^{n}x_i^{\hat{k}}}
=0.$$

Unlike the Normal distribution, the shape parameter $\hat{k}$ does not
have a closed-form solution. It must be obtained numerically by solving
the nonlinear equation above.

# Methodology

## Data and Seasonal Stratification

Daily area-averaged climate records were obtained from the NASA Global
Land Data Assimilation System Catchment Land Surface Model L4 Daily
0.250.25 V2.0 (`GLDAS_CLSM025_D v2.0`) via NASA Giovanni (Rodell et al.,
2004; Li et al., 2018; Acker & Leptoukh, 2007). The merged dataset spans
**1 January 1964 to 30 December 2014** (51 years, n=18,627 consecutive
daily observations), exceeding the minimum requirement of 18,250 daily
points per variable. Automated quality checks in
`scripts/clean_data_java.R` confirmed zero missing calendar dates, zero
`NA` values, and strictly positive values across all three variables.

To prevent numerical instability in the Hessian matrix during `optim()`
minimization, raw evapotranspiration ($kgm^{-2}s^{-1}$) was multiplied
by 86,400 to convert to mm/day, and raw specific humidity ($kgkg^{-1}$)
was multiplied by 1,000 to convert to $g/kg$.
Table [\[tab:dataset_summary\]](#tab:dataset_summary){reference-type="ref"
reference="tab:dataset_summary"} summarizes the cleaned climate
variables and their candidate distributions. Because Java Island sits in
the Southern Hemisphere and experiences a clear tropical monsoon cycle,
the 51-year daily record is stratified into three monsoon regimes:

- **Wet Season (NW Monsoon, Nov--Mar; n=7,713 days):** Warm, moist
  northwesterly winds bring heavier cloud cover, lower surface solar
  radiation, and higher humidity and evapotranspiration.

- **Dry Season (SE Monsoon, May--Sep; n=7,803 days):** Drier
  southeasterly winds from Australia bring clearer skies, stronger solar
  radiation, and lower surface moisture.

- **Transition Months (Apr & Oct; n=3,111 days):** Intermediate periods
  between the two monsoon regimes.

Stratifying the daily series by monsoon season and extracting annual
maxima (n=51) directly addresses seasonality and daily temporal
dependence (autocorrelation), which otherwise violate the standard
i.i.d. assumption of basic MLE.

## Computational Implementation

All preprocessing, estimation, and Shiny application modules are
publicly available in the GitHub repository
(<https://github.com/226955-cell/STS3409-GA1-Java-Climate-MLE>). For the
Normal distribution module (`R/mle_normal.R`), numerical optimization is
executed via `optim(..., method = "BFGS", hessian = TRUE)` to maintain a
consistent computational framework across all three candidate
distributions, while Profile Likelihood confidence intervals are
computed using `stats4::mle()`, `profile()`, and `confint()`.
Interactive exploration (Tab 1) and goodness-of-fit diagnostics (Tab 4:
fitted density overlay and ECDF comparison) are implemented in
`R/mod_eda_diag1.R` using `shiny`, `ggplot2`, and `plotly`.\
Furthermore, the Fisher Information and hessian matrix obtained from the
fitting the distribution are also used to validate the accuracy and
suitability of the distribution. By calculating the standard error of
the estimated parameters, it can be used to construct a confidence
interval of the parameters, giving a clearer sense of the parameters.

# Findings

## Specific Humidity

**Climatological Justification:**

Unlike daily rainfall, which is zero-inflated and heavily right-skewed,
near-surface atmospheric specific humidity over a tropical maritime
island such as Java stays well above zero throughout the year. Because
daily island-averaged humidity reflects the combined effect of many
small atmospheric mixing and evaporation processes, its empirical
distribution is roughly bell-shaped with a small relative spread,
suitable using Normal distribution.

**Empirical Results:**

Stratifying by monsoon season reveals a clear physical shift. During the
Wet Season, specific humidity is higher and less variable (=17.1586g/kg,
=0.6646g/kg), reflecting steady moisture supply. During the Dry Season,
mean humidity declines to 16.9774g/kg while variability rises to
0.7603g/kg, reflecting drier air masses and larger day-to-day moisture
swings.

For the full dataset (n=18,627) and seasonal subsets $(n>7,700)$, the
95% Wald and Profile Likelihood intervals are nearly identical because
the log-likelihood surface is locally quadratic at large sample sizes.
However, when modeling the annual maxima, a clear discrepancy appears,
the Wald interval is strictly symmetric, whereas the Profile Likelihood
interval shifts noticeably to the right.

## Evapotranspiration

**Climatological Justification:**

Evapotranspiration is non-negative and may exhibit a positively skewed
distribution over a tropical maritime island such as Java. Although
evapotranspiration daily magnitude varies with seasonal meteorological
conditions. The Gamma distribution is a reasonable candidate model as it
is suitable for positive continuous observations and provides
flexibility in describing different degrees of skewness and dispersion
through its shape and rate parameters.

**Empirical Results:**

Seasonal differences reveal distinct evapotranspiration patterns. The
Wet Season has the highest estimated mean
evapotranspiration(5.05mm/day), followed by the Transition
period(4.46mm/day), while the Dry Season has the lowest(4.12mm/day). The
higher shape parameter during the Dry Season indicates a more
concentrated distribution with lower relative variability, whereas the
Transition period has the lowest shape parameter, suggesting greater
relative dispersion and stronger positive skewness.

For the full dataset and seasonal subsets, the 95% Wald and Profile
Likelihood intervals are nearly identical, indicating that the
likelihood surfaces are approximately quadratic around the MLEs. The
Profile Likelihood intervals are shifted to the right and are wider than
the corresponding Wald intervals. This reflects the asymmetry in
parameter uncertainty at smaller sample sizes, which is not fully
captured by the symmetric Wald approximation.

::: {#tab:weibull_et}
  Data set          $n$     Parameter     Estimate (SE)             Wald CI          Profile CI
  --------------- ------- ----------- ----------------- ------------------- -------------------
  All              18627     $\alpha$    15.019 (0.153)   \[14.718,15.321\]   \[14.720,15.323\]
                              $\beta$     3.291 (0.034)     \[3.224,3.359\]     \[3.225,3.359\]
  Wet Season       7713      $\alpha$    15.328 (0.244)   \[14.849,15.806\]   \[14.854,15.811\]
                              $\beta$     3.035 (0.049)     \[2.939,3.132\]     \[2.940,3.133\]
  Dry Season       7803      $\alpha$    23.325 (0.370)   \[22.598,24.052\]   \[22.606,24.060\]
                              $\beta$     5.655 (0.090)     \[5.477,5.833\]     \[5.479,5.835\]
  Transition       3111      $\alpha$    12.714 (0.318)   \[12.090,13.338\]   \[12.100,13.348\]
                              $\beta$     2.852 (0.072)     \[2.709,2.995\]     \[2.712,2.997\]
  Annual Maxima     51       $\alpha$   59.053 (11.661)   \[36.197,81.910\]   \[39.053,84.957\]
                              $\beta$     6.632 (1.315)     \[4.054,9.210\]     \[4.376,9.554\]
  Annual Minima     51       $\alpha$    34.708 (6.840)   \[21.301,48.115\]   \[22.976,49.903\]
                              $\beta$    12.864 (2.553)    \[7.858,17.869\]    \[8.484,18.536\]

  : Gamma MLE parameter estimates with standard errors and 95%
  intervals.
:::

## Shortwave Radiation

**Climatological Justification:**

Radiation is positive, limited by clear-sky insolation and reduced by
cloud, which suggested a Weibull model. The data test this expectation.

**Empirical Results:**

::: {#tab:est}
  Data set           n           Par.   Estimate (SE)              Wald CI           Profile CI
  --------------- ------- ----------- --------------- -------------------- --------------------
  All              18627            k   7.418 (0.038)     \[7.344, 7.492\]     \[7.344, 7.492\]
                            $\lambda$   219.98 (0.23)   \[219.53, 220.43\]   \[219.53, 220.43\]
  Wet Season       7713             k   7.720 (0.062)     \[7.598, 7.842\]     \[7.598, 7.842\]
                            $\lambda$   209.92 (0.33)   \[209.28, 210.56\]   \[209.28, 210.56\]
  Dry Season       7803             k   8.109 (0.064)     \[7.983, 8.235\]     \[7.983, 8.236\]
                            $\lambda$   222.98 (0.33)   \[222.33, 223.62\]   \[222.33, 223.62\]
  Transition       3111             k   7.427 (0.090)     \[7.251, 7.604\]     \[7.251, 7.604\]
                            $\lambda$   234.41 (0.60)   \[233.23, 235.59\]   \[233.23, 235.59\]
  Annual Maxima     51              k    11.05 (1.03)      \[9.04, 13.07\]      \[9.09, 13.11\]
                            $\lambda$   285.00 (3.84)   \[277.46, 292.53\]   \[277.36, 292.62\]
  Annual Minima     51              k    12.12 (1.32)      \[9.54, 14.70\]      \[9.67, 14.83\]
                            $\lambda$   149.44 (1.82)   \[145.87, 153.00\]   \[145.78, 153.05\]

  : Weibull estimates with standard errors and 95% intervals. SEs assume
  independence.
:::

Mean daily radiation is lowest in the wet season (198.4 W m$^{-2}$),
higher in the dry season (211.3 W m$^{-2}$) and highest in the April and
October transition months (221.8 W m$^{-2}$). This is consistent with
heavier cloud cover during the north-west monsoon. The higher transition
values may also reflect the higher sun near the equinoxes.

For the large seasonal samples, Wald and profile intervals are
practically identical. With n=51 they differ: the profile interval for k
shifts upward, and its upper arm is 1.05 (maxima) and 1.11 (minima)
times the lower arm. This shows the right-skewed uncertainty in the
shape that a Wald interval cannot represent.

# Discussion: Likelihood Surfaces and Goodness of Fit {#sec:disc}

## Likelihood surfaces

The solar radiation surfaces examined each show a single interior
maximum (Figure [1](#fig:surf){reference-type="ref"
reference="fig:surf"}). The tilted contours reflect a moderate positive
correlation between k and (about 0.31 to 0.34). The joint 95% region
$\{\ell\ge\hat\ell-\tfrac12\chi^2_{2,0.95}\}$ (Wilks, 1938) closely
matches the Wald ellipse for the wet season, but departs visibly from it
for the annual minima. A sharp surface shows that parameters are
precisely determined *within the assumed model*; it does not show that
the model is correct.

<figure id="fig:surf" data-latex-placement="htbp">
<img src="./fig_surface.png" style="width:58.0%" />
<figcaption>Relative log-likelihood surfaces with the MLE (cross), 95%
likelihood region (orange) and 95% Wald ellipse (white,
dashed).</figcaption>
</figure>

The Normal and Gamma examples in
Figure [2](#fig:surf2){reference-type="ref" reference="fig:surf2"} each
have one interior maximum.For the Normal, the contours are aligned with
the axes because $\hat{\mu}$ and $\hat{\sigma}$ are asymptotically
uncorrelated. For the Gamma, they form a narrow diagonal ridge
(correlation 0.98 to 0.99): $\hat{k}$ and $\hat{\theta}$ can rise
together while keeping the mean $k\theta$ almost unchanged. With $n=51$,
the likelihood region moves towards larger $k$, $\theta$ and $\sigma$
than the Wald ellipse.

<figure id="fig:surf2" data-latex-placement="H">
<img src="./fig_surface_other.png" style="width:58.0%" />
<figcaption>Log-likelihood surfaces for the Normal and Gamma fits, with
the MLE (cross), 95% likelihood region (orange) and Wald ellipse
(white).</figcaption>
</figure>

## Diagnostics for humidity and evapotranspiration

::: {#tab:gof2}
  Variable             Data set            D   Bootstrap p   $r_1$   $n_{\mathrm{eff}}$
  -------------------- ------------- ------- ------------- ------- --------------------
  Humidity             Wet             0.018         0.002    0.81                  169
  (Normal)             Dry             0.012         0.010    0.77                  168
                       Transition      0.015         0.086    0.69                   65
                       Annual max.     0.147         0.012    0.27                   32
                       Annual min.     0.082         0.513    0.03                   48
  Evapotranspiration   Wet             0.028         0.002    0.87                  252
  (Gamma)              Dry             0.027         0.002    0.87                  204
                       Transition      0.088         0.002    0.88                  188
                       Annual max.     0.075         0.671   -0.07                   51
                       Annual min.     0.075         0.681   -0.24                   51

  : Goodness of fit of the assigned models (500 bootstrap replicates).
:::

<figure data-latex-placement="htbp">
<img src="./fig_qq_other.png" style="width:82.0%" />
<figcaption>Q–Q plots for the Normal (top) and Gamma (bottom) fits;
observed against theoretical quantiles.</figcaption>
</figure>

The Normal is not rejected at the 5% level for transition-month humidity
or the annual humidity minima, but is rejected for the wet and dry
seasons and the annual maxima. The seasonal KS distances are
nevertheless small, and with thousands of days even minor departures are
detected. The Gamma shows no evidence of lack of fit for either annual
series of evapotranspiration, but is rejected for all three seasons. As
with radiation, the bootstrap assumes independence, so seasonal p-values
are only indicative.

## Diagnostics for shortwave radiation

Fit was assessed with Q--Q plots, the Kolmogorov--Smirnov (KS) distance
$D$, AIC (Akaike, 1974) and normal-score residuals
$r_i=\Phi^{-1}\{F(x_i;k,\lambda)\}$ (Dunn & Smyth, 1996). Because the
parameters are estimated from the same data, KS p-values come from a
parametric bootstrap (500 replicates).

::: {#tab:gof}
  Data set            D   Bootstrap p      AIC   $r_1$   $n_{\mathrm{eff}}$
  ------------- ------- ------------- -------- ------- --------------------
  Wet             0.052         0.002    985.5    0.77                  245
  Dry             0.068         0.002   1361.4    0.81                  225
  Transition      0.097         0.002    847.8    0.82                  162
  Annual max.     0.166         0.002     18.8    0.12                   41
  Annual min.     0.057         0.950      0.0    0.34                   10

  : Goodness of fit. AIC is Weibull AIC minus the lowest AIC among
  Normal, Gamma and Weibull. $r_1$ is the lag-1 residual autocorrelation
  and $n_{\mathrm{eff}}$ the effective sample size.
:::

<figure id="fig:qq" data-latex-placement="htbp">
<img src="./fig_qq.png" style="width:82.0%" />
<figcaption>Weibull Q–Q plots. Points on the dashed line indicate
agreement.</figcaption>
</figure>

The Weibull is **rejected** for all three seasons and for the annual
maxima, and the Gamma has the lowest AIC in each of these cases. The
reason is skewness: these samples are right-skewed (0.26, 0.41, 0.80 and
0.96 for wet, dry, transition and maxima), whereas a Weibull with
$k>3.6$ is left-skewed. The original expectation of left-skewed daily
radiation is therefore not supported. The annual minima are left-skewed
(-0.67), and here the Weibull has the lowest AIC and shows no evidence
of lack of fit.

Seasonal stratification does not remove temporal dependence. With $r_1$
near 0.8, the wet-season sample of 7713 days carries roughly the
information of 245 independent ones. A rough correction multiplies its
standard errors by $n/n_{\mathrm{eff}}=5.6$. The annual minima also show
serial dependence (Ljung--Box $p=0.002$), so their intervals are likely
too narrow as well. The bootstrap assumes independence, so its p-values
are only indicative.

# Conclusion

The best-supported uses of the assigned models are the Normal for
transition-month and annual-minimum humidity, the Gamma for annual
extremes of evapotranspiration, and the Weibull for annual minimum
radiation. "Not rejected" does not mean that a model is true, and
another candidate sometimes has a slightly lower AIC. For daily seasonal
data, the Normal (humidity) and Gamma (evapotranspiration) give small KS
distances in the wet and dry seasons, while the Weibull is a poor
description of radiation.

Profile and Wald intervals agree closely for large seasonal samples and
differ for the 51 annual values. Autocorrelation is a larger limitation
than the choice of interval. Future work could use block bootstrap or
time-series models, test for long-term trends and fit a Generalised
Extreme Value distribution to annual extremes (Coles, 2001). The results
describe area-averaged, model-based GLDAS estimates (Rodell et al.,
2004; Li et al., 2018), not station measurements.

::: singlespace
:::

- Acker, J. G., & Leptoukh, G. (2007). Online analysis enhances use of
  NASA Earth science data. *Eos, Transactions American Geophysical
  Union*, 88(2), 14--17. <https://doi.org/10.1029/2007EO020003>

- Akaike, H. (1974). A new look at the statistical model identification.
  *IEEE Transactions on Automatic Control*, 19(6), 716--723.

- Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme
  Values*. Springer.

- Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals.
  *Journal of Computational and Graphical Statistics*, 5(3), 236--244.

- Li, B., Beaudoing, H., Rodell, M., & NASA/GSFC/HSL. (2018). *GLDAS
  Catchment Land Surface Model L4 daily 0.25 x 0.25 degree V2.0*
  (GLDAS_CLSM025_D) \[Data set\]. Goddard Earth Sciences Data and
  Information Services Center (GES DISC).
  <https://doi.org/10.5067/LYHA9088MFWQ>

- Rodell, M., Houser, P. R., Jambor, U., Gottschalck, J., Mitchell, K.,
  Meng, C.-J., Arsenault, K., Cosgrove, B., Radakovich, J., Bosilovich,
  M., Entin, J. K., Walker, J. P., Lohmann, D., & Toll, D. (2004). The
  Global Land Data Assimilation System. *Bulletin of the American
  Meteorological Society*, 85(3), 381--394.
  <https://doi.org/10.1175/BAMS-85-3-381>

- Venzon, D. J., & Moolgavkar, S. H. (1988). A method for computing
  profile-likelihood-based confidence intervals. *Applied Statistics*,
  37(1), 87--94.

- Wilks, S. S. (1938). The large-sample distribution of the likelihood
  ratio for testing composite hypotheses. *Annals of Mathematical
  Statistics*, 9(1), 60--62.

# Peer Review Evaluation {#peer-review-evaluation .unnumbered}

## Individual contributions {#individual-contributions .unnumbered}

  -----------------------------------------------------------------
  Member      Contribution
  ----------- -----------------------------------------------------
  Qiu         Data acquisition, cleaning and dictionary; GitHub
  Tianshuo    setup; Normal MLE and derivation; Data Explorer and
              density/ECDF plots; introduction.

  Chow        Gamma MLE and derivation; shared data-subsetting
              helpers; MLE engine and summary tables; methodology;
              report template and compilation.

  Amir        Weibull MLE and derivation; likelihood surfaces, Q--Q
              and residual diagnostics; app integration and
              deployment; slides; findings and conclusion.
  -----------------------------------------------------------------

## Confidential peer-rating matrix {#confidential-peer-rating-matrix .unnumbered}

Scale: 1 (very little contribution) to 5 (excellent).

  Rater $\downarrow$ / Rated $\rightarrow$    Qiu   Chow   Amir
  ------------------------------------------ ----- ------ ------
  Qiu                                         --     5      5
  Chow                                         5     --     5
  Amir                                         5     5      --
