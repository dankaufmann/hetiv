# Estimate impulse responses via proxy-IV or heteroskedasticity-IV local projections

Estimates impulse response functions (IRFs) by instrumental-variable
local projections (Jorda, 2005; Stock and Watson, 2018), with
identification through external instruments (`instrument = "proxy"`) or
through heteroskedasticity between policy event days and control days
(`instrument = "het"`; Rigobon and Sack, 2004) or internal instruments
(`instrument = "int"`). Optionally imposes recursive zero restrictions
across shock dimensions (Burri and Kaufmann, 2026b), predicts the shocks
and tests for weak instruments (Lewis and Mertens, 2025). All horizons
and outcome variables are estimated in one step on a common sample with
[`iv_fast()`](https://dankaufmann.github.io/hetiv/reference/iv_fast.md).

## Usage

``` r
reciv(
  y,
  O = NULL,
  Z,
  X = NULL,
  P = 1,
  ic = NULL,
  instrument = "proxy",
  Ind,
  E = 1,
  recursive = TRUE,
  H = 10,
  norm = 1,
  cum = FALSE,
  cov_type = "HC3",
  shock_pred = TRUE,
  weak_test = TRUE,
  H_weak = 2
)
```

## Arguments

- y:

  Numeric matrix of outcome variables (T x N). The first `E` columns are
  also the endogenous regressors: column `e` is instrumented by column
  `e` of `Z`, and the impact response of variable `e` to shock `e` is
  normalized to `norm[e]`.

- O:

  Numeric matrix of information set variables (T x M), or `NULL`
  (default). Included as lags 1 through `P`. For non-stationary
  variables `y`, it should at least include `y`. If `NULL` and `P > 0`,
  `O = y` is used with a warning. Not used if `P = 0`.

- Z:

  Numeric matrix of instruments (T x E), one column per shock dimension.
  For `instrument = "proxy"`: the external instruments (proxies); policy
  event days with a missing proxy are dropped from the identification
  sample. For `instrument = "int"`: the internal instruments (observed
  shocks); lags for shocks are added; policy event days with a missing
  internal instrument are dropped from the identification sample. For
  `instrument = "het"`: the variables whose change in variance between
  control and policy event days identifies the shocks, typically
  `y[, 1:E]`.

- X:

  Numeric matrix of deterministic variables (T x K), or `NULL`
  (default). May include a time trend or seasonal dummies. Included
  as-is (no lags). A constant is always included and must not be part of
  `X`.

- P:

  Integer. Lag order for the information set `O`. Default `1`. Set to
  `0` for no lags (controls are the constant and `X` only). If ic is
  specified then P is the maximum lag order.

- ic:

  Information criterion for lag order selection. Default `AIC`. Other
  options are `BIC`.

- instrument:

  Identification scheme: `"proxy"` (default) for external instruments,
  `"int"` for internal instruments or `"het"` for
  heteroskedasticity-based instruments.

- Ind:

  Integer vector of length T, event indicator:

  - `0` Control day (no event)

  - `1` Policy day (event)

  - `NA` Contaminated control day (excluded from estimation)

  With `instrument = "proxy"` or `instrument = "int"` control days are
  not used.

- E:

  Integer. Number of shock dimensions to identify. Default `1`. Must
  equal the number of columns of `Z` and cannot exceed the number of
  columns of `y`.

- recursive:

  Logical. If `TRUE`(default), imposes recursive zero restrictions
  across shock dimensions: for shock `e > 1`, the endogenous variables
  `y[, 1:(e - 1)]` are added as regressors and instrumented by the
  instruments of dimensions `1, ..., e - 1`. This implies that shock `e`
  has no impact effect on the endogenous variables of dimensions
  `1, ..., e - 1`. If `FALSE`, every instrument is assumed to be valid
  for its own shock dimension without further restrictions. With
  `instrument = "het"` and `E > 1`, `recursive = FALSE` gives a warning.

- H:

  Integer. Number of horizons: IRFs are estimated for horizons
  `0, ..., H - 1`. Default `10`.

- norm:

  Numeric scalar or vector of length `E`. Normalization of the impact
  response of variable `e` to shock `e`. A scalar is applied to all
  shock dimensions. Default `1` (unit-effect normalization).

- cum:

  Logical scalar or vector of length N. If `TRUE` for variable `i`, the
  cumulative IRF is reported. A single value is applied to all
  variables. Default `FALSE`.

- cov_type:

  Covariance estimator for local-projection standard errors: `"HC3"`
  (default), `"HC0"`, `"HC1"` or `"HC2"` for heteroskedasticity-robust
  standard errors or `"NW"` for Newey-West HAC standard errors
  (automatic lag selection, prewhitening, finite-sample adjustment; see
  [`iv_fast()`](https://dankaufmann.github.io/hetiv/reference/iv_fast.md)).
  `"HC3"` is the default because Montiel Olea et al. (2025) show that
  heteroskedasticity-robust standard errors suffice for local-projection
  impulse responses under weak conditions. Note that the observations of
  the identification sample are in general not adjacent in time, which
  `"NW"` ignores. The weak instrument tests use the Newey-West
  covariance if `cov_type = "NW"` and the Eicker-Huber-White covariance
  otherwise.

- shock_pred:

  Logical. If `TRUE` (default), the shocks are predicted and the
  accuracy of the prediction is computed.

- weak_test:

  Logical. If `TRUE` (default), the weak instrument test of Lewis and
  Mertens (2025) is computed with
  [`gweakivtest()`](https://dankaufmann.github.io/hetiv/reference/gweakivtest.md)
  for every shock dimension, outcome variable and the first `H_weak`
  horizons. This is the slowest part of the function.

- H_weak:

  Integer. Number of horizons (`0, ..., H_weak - 1`) for which the weak
  instrument test is computed. Default `2`. Values larger than `H` are
  set to `H`. Only used with `weak_test = TRUE`.

## Value

A named list. Always contains:

- `irf`:

  Array (H x N x E) of estimated impulse responses, with horizons
  `0, ..., H - 1` as row names.

- `se`:

  Array (H x N x E) of local-projection standard errors.

- `Tident`:

  Number of observations in the identification sample.

- `Psi1`:

  Matrix (N x E) of impact responses under the unit-effect normalization
  (before `norm` is applied).

- `SigP_ident`:

  Covariance matrix (N x N) of the horizon-0 residuals on policy event
  days in the identification sample.

- `instrument`:

  Character string `"proxy-IV"` or `"heteroskedasticity-IV"` or
  `"internal-IV"`.

With `instrument = "het"`, additionally contains:

- `SigC_ident`:

  Covariance matrix (N x N) of the horizon-0 residuals on control days
  in the identification sample.

- `Tp`, `Tc`:

  Numbers of policy event days and control days in the identification
  sample.

With `shock_pred = TRUE`, additionally contains:

- `shocks`:

  Matrix (T x E) of predicted shocks from
  [`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md);
  `NA` outside the prediction sample. Scaled to unit variance for
  `instrument = "het"`, not scaled for `instrument = "proxy"`.

- `SigP_pred`:

  Covariance matrix (N x N) of the horizon-0 residuals on policy event
  days in the prediction sample.

- `Tpred`:

  Number of observations in the prediction sample.

- `R2_lower`:

  `instrument = "proxy"` only. Numeric vector of length `E`: lower bound
  for the squared correlation between the predicted and the true shocks.

- `betaz_upper`:

  `instrument = "proxy"` only. Numeric vector of length `E`: standard
  deviation of the residualized instrument, an upper bound for the
  coefficient of the instrument on the shock (Plagborg-Moller and Wolf,
  2022).

- `SigC_pred`:

  `instrument = "het"` only. Covariance matrix (N x N) of the horizon-0
  residuals on control days in the prediction sample.

- `R2`:

  `instrument = "het"` only. Numeric vector of length `E`: squared
  correlation between the predicted and the true shocks implied by the
  estimates. `NA` if an estimated shock variance is negative.

- `Psi`:

  `instrument = "het"` only. Matrix (N x E) of impact responses to
  shocks with unit variance. `NA` if an estimated shock variance is
  negative.

With `weak_test = TRUE`, additionally contains:

- `weaktests`:

  Array (H_weak x N x E) of generalized minimum eigenvalue statistics of
  [`gweakivtest()`](https://dankaufmann.github.io/hetiv/reference/gweakivtest.md).
  With `recursive = TRUE` the test for shock `e` uses the first `e`
  endogenous variables and instruments and targets the coefficient on
  variable `e`. Entries at horizon 0 where the outcome is one of the
  endogenous regressors are `NA`.

- `weakcrits`:

  Array (H_weak x N x E) of the corresponding sharp critical values.

- `shareweak`:

  Numeric vector of length `E`: share of the tests for shock `e` in
  which the statistic is below the critical value, that is, in which
  weak instruments cannot be rejected.

## Details

**Samples.** Lags of `O` and the variables in `X` (plus a constant) form
the information set. Two samples are used:

- The *identification sample* contains the days on which the impulse
  responses are estimated: policy event days (`Ind == 1`) for
  `instrument = "proxy"` and `instrument = "int"`, policy event and
  control days (`Ind == 1` or `Ind == 0`) for `instrument = "het"`. A
  day enters only if the outcome variables at all horizons
  `0, ..., H - 1`, the information set and the instruments are
  available, so that the responses at all horizons are estimated on a
  common sample. The last `H - 1` observations are therefore never used.

- The *prediction sample* contains the same type of days, but requires
  only the outcome variables at horizon 0 and the information set. It is
  at least as long as the identification sample, so that shocks can be
  predicted on days without an instrument or close to the end of the
  sample.

Days with `Ind == NA` are excluded from both samples.

**Instruments.** With `instrument = "proxy"`, column `e` of `Z` is the
instrument for the endogenous variable `y[, e]`. With
`instrument = "het"`, column `e` of `Z` is first residualized with
respect to the information set on the identification sample (`zu`), and
the instrument is
`(1[Ind == 1] * Tt / Tp - 1[Ind == 0] * Tt / Tc) * zu`, where `Tp`, `Tc`
and `Tt = Tp + Tc` are the numbers of policy event days, control days
and both in the identification sample. The standard choice is
`Z = y[, 1:E]`, which gives the heteroskedasticity-based instrument
following Rigobon and Sack (2004). However, one may also use
high-frequency-based instruments and low-frequency variables as
endogenous variables. With `instrument = "int"`, column `e` of `Z` is
the internal instrument treated as an observed shock variable.

**Identification with `E > 1`.** Identification can be order-dependent:
the column order of `y` defines the endogenous variables and
normalizations, the column order of `Z` assigns instruments to shock
dimensions, and `recursive = TRUE` imposes zero restrictions in that
order. Which additional restrictions are imposed depends on the
identification scheme (see, e.g., Mertens and Ravn, 2013, Burri and
Kaufmann, 2026b).

**Shock prediction.** With `shock_pred = TRUE`, the shocks are predicted
by a linear projection on the residuals of the outcome variables at
horizon 0 with respect to the information set, using
[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).
With `instrument = "het"` the shocks are scaled to unit variance and the
accuracy of the prediction is measured by `R2`. With
`instrument = "proxy"` the scale of the shocks is not identified; the
shocks are not scaled and only a lower bound for the accuracy is
reported (`R2_lower`).

## References

Burri, M. and Kaufmann, D. (2026a). Measuring monetary policy shocks.
IRENE Working Papers 24-03, IRENE Institute of Economic Research,
University of Neuchatel.

Burri, M. and D. Kaufmann (2026b). Multiple monetary policy shocks from
daily data: A heteroskedasticity IV approach. *Economics Letters*, 268,
113091.
[doi:10.1016/j.econlet.2026.113091](https://doi.org/10.1016/j.econlet.2026.113091)

Jorda, O. (2005). Estimation and inference of impulse responses by local
projections. *American Economic Review*, 95(1), 161-182.

Lewis, D. J. and Mertens, K. (2025). A robust test for weak instruments
for 2SLS with multiple endogenous regressors. *Review of Economic
Studies*, DOI: 10.1093/restud/rdaf103

Montiel Olea, J. L., M. Plagborg-Moller, E. Qian, and C. K. Wolf (2025).
Local projections or VARs? A primer for macroeconomists. *NBER Working
Paper* No. 33871.

Plagborg-Moller, M. and Wolf, C. K. (2022). Instrumental variable
identification of dynamic variance decompositions. *Journal of Political
Economy*, 130(8), 2164-2202.

Rigobon, R. and Sack, B. (2004). The impact of monetary policy on asset
prices. *Journal of Monetary Economics*, 51(8), 1553-1575.

Stock, J. H. and Watson, M. W. (2018). Identification and estimation of
dynamic causal effects in macroeconomics using external instruments.
*Economic Journal*, 128(610), 917-948.

## Examples

``` r
set.seed(1)
y <- matrix(rnorm(400), ncol = 2)
Ind <- rep(0L, nrow(y))
Ind[seq(5, nrow(y), by = 4)] <- 1L

# Proxy-IV: external instrument for the first variable
Z <- matrix(y[, 1] + rnorm(nrow(y)), ncol = 1)
res <- reciv(y = y, O = y, Z = Z, Ind = Ind, P = 1, H = 3, H_weak = 1)
#> Error: Instrument type must be supplied.
dim(res$irf)
#> Error: object 'res' not found

# Heteroskedasticity-IV: the first variable is more volatile on event days
y[Ind == 1, 1] <- 3 * y[Ind == 1, 1]
res <- reciv(
  y = y, O = y, Z = y[, 1], Ind = Ind, P = 1, H = 3,
  instrument = "het", weak_test = FALSE
)
res$irf[, , 1]
#>             y1           y2
#> 0  1.000000000 -0.094023580
#> 1 -0.003802205  0.008651496
#> 2  0.096443301 -0.114107852
```
