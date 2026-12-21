# Fast two-stage least squares for many outcomes

Estimates two-stage least squares (2SLS) regressions for many outcome
variables that share the same regressors and instruments, together with
heteroskedasticity-robust or Newey-West standard errors. The first stage
and the QR decomposition of the fitted regressors are computed once and
reused for every outcome, which makes the function much faster than a
loop over
[`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html).
The typical use is a local projection, where the columns of `Y` are the
leads of the outcome variables at all horizons; see
[`reciv()`](https://dankaufmann.github.io/hetiv/reference/reciv.md).

## Usage

``` r
iv_fast(
  Y,
  X,
  Zmat,
  vcov_type = c("HC3", "HC0", "HC1", "HC2", "NW"),
  nw_lag = NULL,
  nw_prewhite = TRUE
)
```

## Arguments

- Y:

  Numeric matrix of outcomes (T x q), or a numeric vector for a single
  outcome. One regression is estimated per column. Must not contain
  missing values. Columns without names are labelled `y1`, ..., `yq`.

- X:

  Numeric matrix of regressors (T x k): the endogenous regressors, the
  constant and the controls. Must have column names and must not contain
  missing values.

- Zmat:

  Numeric matrix of instruments (T x l, with l \>= k): the excluded
  instruments, the constant and the controls. Must not contain missing
  values.

- vcov_type:

  Covariance estimator for the standard errors: `"HC3"` (default),
  `"HC0"`, `"HC1"` or `"HC2"` for the heteroskedasticity-robust
  estimators of
  [`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
  or `"NW"` for the Newey-West HAC estimator of
  [`sandwich::NeweyWest()`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html).

- nw_lag:

  Non-negative integer or `NULL` (default). Truncation lag of the
  Newey-West estimator. With `NULL` the lag is selected automatically by
  [`sandwich::bwNeweyWest()`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html),
  separately for every outcome. Only used with `vcov_type = "NW"`.

- nw_prewhite:

  Logical, or a non-negative integer giving the order of the
  prewhitening VAR. If `TRUE` (default, as in
  [`sandwich::NeweyWest()`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html)),
  the scores are prewhitened with a VAR(1). Only used with
  `vcov_type = "NW"`. The Newey-West estimator always uses the
  finite-sample adjustment (`adjust = TRUE`).

## Value

A named list with two k x q matrices, with rows named after the columns
of `X` and columns named after the columns of `Y`:

- `coef`:

  2SLS coefficients.

- `se`:

  Standard errors.

## Details

The function estimates, for every column `j` of `Y`,
`Y[, j] = X b_j + u_j` by 2SLS with instruments `Zmat`. The coefficients
are `b_j = (Xhat' Xhat)^{-1} Xhat' Y[, j]`, where `Xhat` is the
projection of `X` on `Zmat`. The residuals are computed with the actual
regressors, `u_j = Y[, j] - X b_j`, and the sandwich covariance matrix
uses `Xhat` as regressors (for bread, scores and leverage). The results
coincide with those of
[`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html)
combined with
[`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
or
[`sandwich::NeweyWest()`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html).

No constant is added: `X` and `Zmat` must contain a column of ones if
the regression should include an intercept. Exogenous regressors
(constant, controls) must appear in both `X` and `Zmat`. Missing values
are not allowed; restrict the sample to complete observations before
calling the function.

## Examples

``` r
set.seed(1)
n <- 200
z <- rnorm(n)
w <- rnorm(n)
x <- 0.8 * z + 0.3 * w + rnorm(n)
Y <- cbind(y1 = 1.0 * x + w + rnorm(n), y2 = 0.5 * x - w + rnorm(n))
X <- cbind(x = x, w = w, const = 1)
Zmat <- cbind(z = z, w = w, const = 1)
iv_fast(Y, X, Zmat)
#> $coef
#>                y1           y2
#> x      1.09151462  0.534004486
#> w      0.96991321 -0.947706817
#> const -0.09832957  0.004986992
#> 
#> $se
#>               y1         y2
#> x     0.10983972 0.10109852
#> w     0.08001899 0.07615055
#> const 0.07811808 0.07664808
#> 
```
