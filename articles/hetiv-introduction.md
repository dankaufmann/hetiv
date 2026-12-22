# Estimating Dynamic Causal Effects with hetiv

## Introduction

**hetiv** provides tools for measuring and identifying multi-dimensional
structural shocks in dynamic models using three approaches:

- **Heteroskedasticity-IV** (Rigobon 2003, Rigobon and Sack 2004, Lewis
  2022, Burri and Kaufmann, 2026b): exploits the higher variance of
  outcome variables on policy event days relative to control days to
  identify structural shocks without requiring external instruments.
- **Proxy-IV** (Mertens and Ravn 2013, Stock and Watson 2018): uses an
  external instrument (proxy) that is correlated with the shock of
  interest but uncorrelated with other shocks.
- **Internal instruments** (Plagborg-Møller and Wolf, C. K., 2021):
  treats the instrument as an observed shock subject to serial
  correlation.

The identification approaches are implemented as local projection
estimators following Jordà (2005), which directly produce impulse
response functions (IRFs) across multiple horizons. Inference is based
on heteroskedasticity-robust standard errors by default. Montiel Olea et
al. (2025) show that these standard errors suffice for local-projection
impulse responses under weak conditions, even though multi-step forecast
errors are typically serially correlated. Newey-West HAC standard errors
are also available via `cov_type = "NW"` as an optional robustness
check.

The package allows for multiple shocks and endogenous variables.
Weak-instrument HAR inference is implemented via the generalised minimum
eigenvalue test of Lewis and Mertens (2025).
[`gweakivtest()`](https://dankaufmann.github.io/hetiv/reference/gweakivtest.md)
is a direct port of the Matlab files by Lewis and Mertens (2025)
available on **<https://karelmertens.com/research/>**.

In addition, the package provides
[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md)
for predicting the underlying unobserved shocks based on the linear
projection, along with various accuracy measures, as suggested by Burri
and Kaufmann (2026a).

This vignette demonstrates the functionality using a simulated
four-variable VAR with two structural shocks.

## Simulated data

We simulate data from a VAR(2) with \\N = 4\\ variables, \\E = 2\\ event
(policy) shocks, \\R = 2\\ regular shocks, and \\P = 2\\ lags over \\T =
500\\ observations. The model reads:

\\y_t = \Psi \varepsilon_t + \Gamma v_t + \Phi(L) y\_{t-1} \\ \\
\text{for } t\in \mathcal{P}\\

\\y_t = \Gamma v_t + \Phi(L) y\_{t-1} \\ \\ \text{for } t\in
\mathcal{C}\\

where \\\mathcal{P}, \mathcal{C}\\ denote policy event and other days,
respectively, \\\Psi\\ is the impact matrix of \\E\\ policy event shocks
and \\\Gamma\\ the impact matrix of \\R\\ other shocks. \\\Phi(L)\\ is a
conformable lag polynomial.

Regular shocks occur on all days. A policy event occurs every 10th
period. The latter introduces heteroskedasticity in the
variance-covariance matrix of the reduced-form residuals. Shocks are
drawn from a standard normal distribution. The impact matrix is
lower-triangular, corresponding to the identifying assumption by Burri
and Kaufmann (2026b) that the first shock has a contemporaneous effect
on all variables, while the second shock has no contemporaneous effect
on the first variable. The event indicator `Ind` equals 1 on policy
event days and 0 on control days. For illustration, we cumulate the data
to show estimate the effect on non-stationary variables in levels using
lag-augmentation.

``` r

library("hetiv")

N <- 4
P <- 2
E <- 2
R <- 2
H <- 20

Phi <- array(0, dim = c(N, N, P))
Phi[, , 1] <- matrix(
  c(
    0.8, -0.10, 0.05, 0.5, 
    0.15, 0.5, -0.1, 0.2,
    0.05, 0.1, 0.6, 0.1,
    0.01, -0.3, 0.1, -0.5
  ),
  nrow = N,
  byrow = TRUE
)

Phi[, , 2] <- matrix(
  c(
    -0.0, -0.05, 0.05, 0.001,
    -0.05, -0.1, -0.1, 0.1,
    0.03, 0.05, 0.06, -0.2,
    0.01, -0.3, 0.1, -0.5
  ),
  nrow = N,
  byrow = TRUE
)

PsiE <- matrix(c(1, -0.65, 0.3, -0.2, 0, 1, 0.6, 0.2), nrow = N, ncol = E)
PsiR <- matrix(c(0.4, -0.5, 0.2, -0.1, 0.1, -0.1, -0.01, 0.2), nrow = N, ncol = R)

sim <- simulatedata(
  Phi = Phi,
  SigE = 1,
  PsiE = PsiE,
  PsiR = PsiR,
  Nobs = 500,
  Nbin = 400,
  N = N,
  R = R,
  E = E,
  Nevn = 2,
  P = P,
  eDist = 0,
  seed = 42
)

# Extract simulated data and event indicator
y_data <- sim$y
Ind    <- as.integer(sim$IndE[, 1])
Nobs   <- dim(sim$y)[1]

# Compute cumulative levels of the data
y_data   <- apply(y_data, 2, cumsum)

# Compute the theoretical IRF
irf_theory <- computeirf(Psi = PsiE, Phi = Phi, H = H, cum = TRUE)
for(e in 1:dim(PsiE)[2]){
  irf_theory[, , e] <- irf_theory[, , e]/irf_theory[1, e, e]
}
```

## Estimation

### Heteroskedasticity-IV

First, we estimate the impulse responses using heteroskedasticity-based
IV. The lag length is selected by the AIC. We see that it chooses the
correct lag length. IV imposes a unit-effect normalization on the impact
on the endogenous variable for every shock. The value of the
normalization can be chosen by `norm`. Here, we choose the normalization
that corresponds to the true impact matrix. The heteroskedasticity-based
instruments are constructed by
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md)
internally, using the event indicator `Ind` and the first `E` variables.

We build the heteroskedasticity-based instruments from the observed
data. This is done in
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md)
internally, using the event indicator `Ind`.

``` r

Z_het <- y_data[, 1:E]
```

``` r

res_het <- reciv( y = y_data, O = y_data, Z = Z_het, X = NULL, P = 12, ic = "BIC",    # Variables
                  instrument = "het", Ind = Ind, E = E, recursive = TRUE,    # Identification
                  H = H, norm = 1, cum = rep(FALSE, N), cov_type = "HC3",    # IRFs
                  shock_pred = TRUE, weak_test = TRUE, H_weak = 5            # Additional results)
)
#> Optimal lag length according to BIC: P = 3
```

### Proxy-IV

To illustrate the proxy-IV approach, we construct a noisy external
instrument for the two event shocks by adding Gaussian noise to the true
shocks. The proxy is set to zero on control days. This mirrors the
convention of the proxy-SVAR literature (Mertens and Ravn, 2013; Gertler
and Karadi, 2015), where high-frequency surprises are recorded around
policy announcement windows and set to zero otherwise. Setting the proxy
to `NA` on control days instead excludes those days from the proxy-IV
regressions and reproduces the announcement-day sample of the
event-study literature (Nakamura and Steinsson, 2018). The standard
deviation of the noise term is smaller than the standard deviation of
the shocks. But also, the proxy may load on the true shock with a
coefficient different from one. This creates an identification problem
to assess the accuracy of the shock prediction (see Burri and Kaufmann,
2026b and Plagborg-Møller and Wolf, 2022).

``` r

Z_proxy <- sim$eE
Z_proxy[, 1] <- 0.8 * Z_proxy[, 1] + rnorm(Nobs, sd = 0.8)
Z_proxy[, 2] <- 0.6 * Z_proxy[, 2] + rnorm(Nobs, sd = 0.8)
Z_proxy[Ind == 0, ] <- 0
```

Third, we use the noisy proxy as an external instrument to estimate the
model. The same lags are included as in the second model. However, the
weekday dummies are dropped due to collinearity, as only the event days
are used to identify the responses. Note that we still require `Ind` as
an input, because, in case the instrument is missing, but `Ind = 1`, we
can still predict the unobserved shock out-of-sample (see Burri and
Kaufmann, 2026a). Because the proxies are only correlated with one shock
dimension, we do not need to impose additional recursive restrictions.

``` r

res_proxy <- reciv( y = y_data, O = y_data, Z = Z_proxy, X= NULL, P = 10, ic = "BIC",        # Variables
                  instrument = "proxy", Ind = Ind, E = E, recursive = TRUE,     # Identification
                  H = H, norm = 1, cum = rep(FALSE, N), cov_type = "HC3",    # IRFs
                  shock_pred = TRUE, weak_test = TRUE, H_weak = 5            # Additional results)
)
#> Optimal lag length according to BIC: P = 3
```

## Impact matrices

The estimated impact matrix \\\Psi\\ gives the contemporaneous responses
of all \\N\\ variables to each structural shock. We can compare the
estimates across the four specifications against the true \\\Psi\\. At
first sight, the differences are small. As we will see below, there are
still some differences in terms of the accuracy of the estimates, the
predicted shocks, and the strength of the instruments. Note that we
impose the recursive zero restriction for hte Het-IV estimates. For
Proxy-IV, the non-zero impact for shock 2 on variable 1 stems from
estimation uncertainty.

``` r

tab <- round(data.frame(
  True     = PsiE[, 1],
  HET_IV   = res_het$Psi1[, 1],
  Proxy_IV = res_proxy$Psi1[, 1],
  True     = PsiE[, 2],
  HET_IV   = res_het$Psi1[, 2],
  Proxy_IV = res_proxy$Psi1[, 2]
), 2)

rownames(tab) <- paste0("Var ", 1:N)

knitr::kable(
  tab,
  row.names = TRUE,
  col.names = c(
    "True", "Het-IV", "Proxy-IV", "True", "Het-IV", "Proxy-IV"
  ),
  caption = paste(
    "Impact matrix estimates ($\\Psi$) across different",
    "specifications"
  )
) |>
  kableExtra::add_header_above(c("", "Shock 1" = 3, "Shock 2" = 3))
```

[TABLE]

Impact matrix estimates (\\\Psi\\) across different specifications
{.table}

## Impulse response functions

### Impulse responses with confidence intervals

We can assess the accuracy of the estimates, and the dynamic causal
effects, using
[`plotirf()`](https://dankaufmann.github.io/hetiv/reference/plotirf.md).
The function plots IRFs with shaded confidence bands for up to three
estimation approaches. For
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md), the
bands are computed from standard errors. By default a single 90% band is
drawn; up to two confidence levels can be chosen. Here, we show the 90%
and 95% confidence intervals for the HET-IV estimates with controls.
[`plotirf()`](https://dankaufmann.github.io/hetiv/reference/plotirf.md)
returns one panel per variable and shock;
[`arrangeirf()`](https://dankaufmann.github.io/hetiv/reference/arrangeirf.md)
arranges them into one figure per shock. For comparison, we also plot
the true IRF.

``` r

var_labels <- paste0("Variable ", 1:N)

plots_het <- plotirf(
  IRF = list(res_het, irf_theory),
  HTick  = 5,
  Labels = var_labels,
  ci     = c(0.90, 0.95),
  names  = c("Het-IV", "True IRF"),
  legend = TRUE
)

invisible(arrangeirf(
  plots_het, E = E, N = N, nRows = 2,
  title = paste0("Het-IV — Shock ", seq_len(E), " (90%, 95% CI)")
))
```

![](hetiv-introduction_files/figure-html/plotirf-1.png)![](hetiv-introduction_files/figure-html/plotirf-2.png)

### Het-IV versus Proxy-IV

Next, we compare the Het-IV estimates to the Proxy-IV estimates. We
obtain relatively similar point estimates across the two approaches. The
confidence intervals are slightly different. Which approach delivers
more precise estimates depends on the data generating process and the
measurement error in the proxy.

``` r

plots_vs_proxy <- plotirf(
  IRF    = list(res_het, res_proxy),
  HTick  = 5,
  Labels = var_labels,
  ci     = 0.90,
  names  = c("Het-IV", "Proxy-IV"),
  legend = TRUE
)

invisible(arrangeirf(
  plots_vs_proxy, E = E, N = N, nRows = 2,
  title = paste0("HET-IV vs Proxy-IV — Shock ", seq_len(E), " (90% CI)")
))
```

![](hetiv-introduction_files/figure-html/plotirf-het-proxy-1.png)![](hetiv-introduction_files/figure-html/plotirf-het-proxy-2.png)

### Proxy-SVAR with bootstrap bands

The package also supports proxy-SVARs.
[`svariv()`](https://dankaufmann.github.io/hetiv/reference/svariv.md)
estimates an SVAR identified via external instruments following Mertens
and Ravn (2013). A VAR with \\P\\ lags is estimated by OLS on the full
sample, the impact matrix of the first \\E\\ shocks is identified with
the external instruments on the sample where the proxies are observed,
and the impulse responses follow by recursion. With `nboot > 0`, the
function returns the bootstrap draws, from which
[`plotirf()`](https://dankaufmann.github.io/hetiv/reference/plotirf.md)
computes percentile bands centred on the point estimate (or raw
percentile bands with `boot_type = "percentile"`). We compare the
SVAR-IV estimates to the Proxy-IV local projections.

``` r

set.seed(42)
res_svar <- svariv(
  y     = y_data,
  Z     = Z_proxy,
  P     = P,
  H     = H,
  E     = E,
  norm  = 1,
  nboot = 200
)

plots_svar <- plotirf(
  IRF    = list(res_svar, res_proxy),
  HTick  = 5,
  Labels = var_labels,
  ci     = 0.90,
  names  = c("SVAR-IV (bootstrap)", "Proxy-IV"),
  legend = TRUE
)

invisible(arrangeirf(
  plots_svar, E = E, N = N, nRows = 2,
  title = paste0("SVAR-IV vs Proxy-IV — Shock ", seq_len(E), " (90% CI)")
))
```

![](hetiv-introduction_files/figure-html/svariv-1.png)![](hetiv-introduction_files/figure-html/svariv-2.png)

As is well known, an SVAR delivers narrower confidence bands than local
projections. However, the SVAR is more sensitive to model
misspecification.

## Shock extraction

[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md)
recovers structural shocks from reduced-form residuals via a a linear
projection. It requires the estimated impact matrix `Psi`, the residual
covariance matrices on event and control days (`SigP`, `SigC`), and the
residuals `ut`. With `predict_shocks = TRUE`, the estimators call
[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md)
automatically and return the predicted shocks as `shocks`. With the
simulated data, we can assess the accuracy of the predictions by
comparing them to the true event shocks from the underlying model.

``` r

# Shock predictions
shocks_het   <- res_het$shocks
shocks_proxy <- res_proxy$shocks

# True shocks from the simulations
true_shocks <- sim$eE

cor_df1 <- round(cor(data.frame(
  True = true_shocks[, 1],
  Proxy = Z_proxy[, 1],
  HET_IV = shocks_het[, 1],
  Proxy_IV = shocks_proxy[, 1]
), use = "complete.obs"), 2)[1, -1]

cor_df2 <- round(cor(data.frame(
  True = true_shocks[, 2],
  Proxy = Z_proxy[, 2],
  HET_IV = shocks_het[, 2],
  Proxy_IV = shocks_proxy[, 2]
), use = "complete.obs"), 2)[1, -1]

tab_all <- data.frame(
  rbind(cor_df1, cor_df2
  )
)
rownames(tab_all) <- c("Shock 1", "Shock 2")

knitr::kable(
  tab_all,
  col.names = c("Proxy", "Het-IV prediction", "Proxy-IV prediction"
  ),
  row.names = TRUE,
  caption = "Correlation of shock measures with true shocks"
)
```

|         | Proxy | Het-IV prediction | Proxy-IV prediction |
|:--------|------:|------------------:|--------------------:|
| Shock 1 |  0.77 |              0.99 |                0.97 |
| Shock 2 |  0.63 |              0.98 |                0.95 |

Correlation of shock measures with true shocks {.table}

We see that the shock predictions are relatively accurate. In comparison
to the raw proxy, the correlation with the true shock is consistently
above 0.9. Of course, this depends on the data generating process, the
number of variables used for the predictions and the measurement error
in the proxy (see Burri and Kaufmann, 2026b).

In practice, we do not observe the true shocks. However, Burri and
Kaufmann (2026b) propose to estimate this correlation exploiting the
heteroskedasticity in the data (for heteroskedasticity-IV) or to follow
Plagborg-Møller and Wolf (2021) and compute bounds for this correlation.
If the shocks are predicted, these accuracy measures are reported by
default.

``` r


cor_df <- data.frame(
  HET_IV   = sqrt(res_het$R2),
  Proxy_IV = sqrt(res_proxy$R2_lower)
)

rownames(cor_df) <- c("Shock 1", "Shock 2")

knitr::kable(
  cor_df,
  col.names = c(
    "Het-IV (point estimate)", "Proxy-IV (lower bound)"
  ),
  row.names = TRUE,
  caption = "Correlation of predicted shocks with true shocks"
)
```

|         | Het-IV (point estimate) | Proxy-IV (lower bound) |
|:--------|------------------------:|-----------------------:|
| Shock 1 |                1.011069 |              0.7647996 |
| Shock 2 |                0.994817 |              0.6029088 |

Correlation of predicted shocks with true shocks {.table}

We see that the estimated correlation of the predicted shocks is close
to the actual correlation for the heteroskedasticity-based
identification schemes. For proxy-IV, the correlation is a (sharp) lower
bound. All these measures are estimates, and subject to estimation
uncertainty however. Still, in pratice it is a useful diagnostic tool to
assess the accuracy of the prediction.

## Weak instrument test

[`gweakivtest()`](https://dankaufmann.github.io/hetiv/reference/gweakivtest.md)
implements the generalised minimum eigenvalue test of Lewis and Mertens
(2025), which is robust to heteroskedasticity and autocorrelation and
applicable to multiple endogenous regressors and multiple instruments.

With `weak_test = TRUE`,
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md) runs
the weak instrument tests automatically on the sample of every local
projection. The critical values depend on the outcome variable.
Therefore, we can perform a test for multiple horizons specifying
`H_weak` as a positive integer. Note that the weak instrument test
imposes the recursive restrictions as well and reports the test for the
target coefficient of interest. We can then look individually at the
critical values and the test statistics for each horizon and each
outcome. However, we also obtain, for every shock dimension, the share
of horizons and outcomes for which the null of weak instruments is not
rejected.

``` r

specs <- data.frame(
  "Het-IV"   = res_het$shareweak,
  "Proxy-IV" = res_proxy$shareweak
)

rownames(specs) <- paste0("Shock ", seq_len(E))

knitr::kable(
  specs,
  col.names = c("Het-IV", "Proxy-IV"),
  row.names = TRUE,
  caption = "Weak instrument test results on impact (Lewis-Mertens generalised minimum eigenvalue test)"
)
```

|         | Het-IV | Proxy-IV |
|:--------|-------:|---------:|
| Shock 1 |      0 |        0 |
| Shock 2 |      0 |        0 |

Weak instrument test results on impact (Lewis-Mertens generalised
minimum eigenvalue test) {.table}

``` r


# To see the details, look at res_het$weaktests and res_het$weakcrits, which gives test statsitics and critical values 
# for each variable and each horizon. The same applies to res_proxy$weaktests and res_proxy$weakcrits.
```

We find that all specifications pass the weak instrument tests. Of
course, this again depends on the data generating process, the precision
of the instruments, and the degree of heteroskedasticity in the data
(see Burri and Kaufmann, 2026b).

## Constructing multi-dimensional proxies from several series

In applications, the proxy is often constructed from a panel of
high-frequency surprises in several financial market series.
[`gss_pca()`](https://dankaufmann.github.io/hetiv/reference/gss_pca.md)
extracts one or two factors from such a panel, following Gurkaynak, Sack
and Swanson (2005). With two factors, the second factor (“path”) is
rotated to have no effect on the first series, so that the first factor
(“target”) is the only one that moves it. Missing values in the panel
are handled by EM principal components.

To illustrate, we simulate six surprise series on the event days. They
are driven by the two event shocks and series-specific noise. The first
series responds to the first shock only.

``` r

set.seed(42)
ev_all <- which(Ind == 1)

# Loadings of the six series on the two event shocks
L_surp <- cbind(
  c(1.0, 0.9, 0.7, 0.5, 0.3, 0.2),
  c(0.0, 0.3, 0.6, 0.8, 1.0, 0.9)
)
surprises <- sim$eE[ev_all, ] %*% t(L_surp) +
  matrix(rnorm(length(ev_all) * 6, sd = 0.5), ncol = 6)
colnames(surprises) <- paste0("s", 1:6)
surprises[c(3, 17), 5] <- NA # some missing observations

factors <- gss_pca(surprises, n_factors = 2)
factors
#> gss_pca: 2 factor(s) [target, path], 250 events x 6 series, 2 missing cells
#> var explained (PC1..PC2): 65.0%, 21.9%
#> path loading on 's1' (target restriction, should be 0): 1.54e-16
#> normalisation: target -> coef 1.000 on 's1'; path -> coef 0.852 on 's2'
#> loadings:
#>    target  path
#> s1  0.845 0.000
#> s2  0.780 0.780
#> s3  0.528 1.808
#> s4  0.377 2.088
#> s5  0.153 2.436
#> s6  0.067 2.425

# Correlation of the factors with the true event shocks
round(cor(factors$factors, sim$eE[ev_all, ]), 2)
#>        [,1]  [,2]
#> target 0.95 -0.08
#> path   0.04  0.95
```

The factors can be used as proxies in
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md):
place them in a T x 2 matrix `Z` that contains the factors on event days
and zeros on control days. For the sake of illustration, we additionally
impose the recursive zero restriction on the impact matrix.

``` r

Z_gss <- matrix(0, nrow = Nobs, ncol = 2)
Z_gss[ev_all, ] <- factors$factors

res_proxy_gss <- reciv(
  y       = y_data,
  O       = y_data,
  Z       = Z_gss,
  P       = 2,
  instrument = "proxy",
  recursive = TRUE,
  Ind     = Ind,
  H       = H,
  E       = E,
  norm    = 1
)

plots_vs_true <- plotirf(
  IRF    = list(res_proxy_gss, irf_theory),
  HTick  = 5,
  Labels = var_labels,
  ci     = 0.90,
  names  = c("Proxy-IV with using GSS factors", "True"),
  legend = TRUE
)

invisible(arrangeirf(
  plots_vs_true, E = E, N = N, nRows = 2,
  title = paste0("Proxy-IV using GSS factors vs true IRF — Shock ", seq_len(E), " (90% CI)")
))
```

![](hetiv-introduction_files/figure-html/gss-proxy-1.png)![](hetiv-introduction_files/figure-html/gss-proxy-2.png)

## References

Burri, M. and Kaufmann, D. (2026a). Measuring monetary policy shocks.
*IRENE Working Papers* 24-03, IRENE Institute of Economic Research,
University of Neuchâtel.

Burri, M. and Kaufmann, D. (2026b). Multiple monetary policy shocks from
daily data: A heteroskedasticity IV approach. *Economics Letters*, 268,
113091. <https://doi.org/10.1016/j.econlet.2026.113091>

Gertler, M. and Karadi, P. (2015). Monetary policy surprises, credit
costs, and economic activity. *American Economic Journal:
Macroeconomics*, 7(1), 44–76.

Gürkaynak, R. S., Sack, B. and Swanson, E. T. (2005). Do actions speak
louder than words? The response of asset prices to monetary policy
actions and statements. *International Journal of Central Banking*,
1(1), 55–93.

Jordà, Ò. (2005). Estimation and inference of impulse responses by local
projections. *American Economic Review*, 95(1), 161–182.

Lewis, D. J. (2022). Robust inference in models identified via
heteroskedasticity. *Review of Economics and Statistics*, 104(3),
510–524.

Lewis, D. J. and Mertens, K. (2025). A robust test for weak instruments
for 2SLS with multiple endogenous regressors. *Review of Economic
Studies*, DOI: 10.1093/restud/rdaf103.

Mertens, K. and Ravn, M. O. (2013). The dynamic effects of personal and
corporate income tax changes in the United States. *American Economic
Review*, 103(4), 1212–1247.

Montiel Olea, J. L. and Pflueger, C. E. (2013). A robust test for weak
instruments. *Journal of Business & Economic Statistics*, 31(3),
358-369.

Montiel Olea, J. L., M. Plagborg-Møller, E. Qian, C. K. Wolf (2025).
*Local projections or VARs? A primer for macroeconomists*. NBER
Macroeconomics Annual 2025, vol. 40, pp. 1-64, National Bureau of
Economic Research.

Nakamura, E. and Steinsson, J. (2018). High-frequency identification of
monetary non-neutrality: The information effect. *Quarterly Journal of
Economics*, 133(3), 1283–1330.

Rigobon, R. (2003). Identification through heteroskedasticity. *Review
of Economics and Statistics*, 85(4), 777–792.

Stock, J. H. and Watson, M. W. (2018). Identification and estimation of
dynamic causal effects in macroeconomics using external instruments.
*Economic Journal*, 128(610), 917–948.

Stock, J. H. and Yogo, M. (2005). Testing for weak instruments in linear
IV regression. In D. W. K. Andrews and J. H. Stock (Eds.),
*Identification and inference for econometric models*, pp. 80–108.
Cambridge University Press.
