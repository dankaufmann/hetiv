# Fast OLS for many outcomes with shared regressors

Estimates \\q\\ linear regressions that share the same regressor matrix
in one matrix operation, with heteroskedasticity-robust or Newey-West
standard errors from the sandwich package. Optionally returns
system-wide information criteria for lag-length selection.

## Usage

``` r
ols_fast(
  Y,
  X,
  vcov_type = c("HC3", "HC0", "HC1", "HC2", "NW"),
  nw_lag = NULL,
  nw_prewhite = FALSE,
  se = TRUE,
  ic = FALSE,
  ic_cols = NULL
)
```

## Arguments

- Y:

  Numeric matrix (\\T \times q\\) of outcomes, e.g. all local projection
  horizons. Must not contain missing values.

- X:

  Numeric matrix (\\T \times k\\) of regressors with column names. Must
  not contain missing values and must have full column rank.

- vcov_type:

  Covariance estimator: `"HC0"`, `"HC1"`, `"HC2"`, or `"HC3"` (default)
  via
  [`vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
  or `"NW"` via
  [`NeweyWest`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html).

- nw_lag:

  Newey-West truncation lag. `NULL` (default) selects the bandwidth
  automatically. Ignored unless `vcov_type = "NW"`.

- nw_prewhite:

  Logical. Prewhiten before Newey-West estimation? Default `FALSE`.
  Ignored unless `vcov_type = "NW"`.

- se:

  Logical. Compute standard errors? Set to `FALSE` to save time when
  only coefficients or information criteria are needed.

- ic:

  Logical. Compute the system-wide log-likelihood, AIC, and BIC?

- ic_cols:

  Columns of `Y` (names or indices) that form the system for the
  information criteria. `NULL` (default) uses all columns.

## Value

A list with elements

- coef:

  \\k \times q\\ matrix of coefficients.

- se:

  \\k \times q\\ matrix of standard errors (if `se = TRUE`).

- ic:

  Named numeric vector with `logLik`, `AIC`, `BIC`, `nobs`, and `npar`
  (if `ic = TRUE`).

## Details

The QR decomposition of `X` is computed once and reused for all
outcomes. Standard errors are obtained by plugging the coefficients and
residuals of each outcome into a template `lm` object and passing it to
[`vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
or
[`NeweyWest`](https://zeileis.codeberg.page/sandwich/reference/NeweyWest.html).

No intercept is added: include a column of ones in `X` if the model has
a constant.

The information criteria follow the VAR convention. With \\T\\
observations, \\q\\ equations, \\k\\ regressors per equation, and
\\\hat\Sigma = U'U/T\\, \$\$AIC = \log\|\hat\Sigma\| + 2qk/T, \qquad BIC
= \log\|\hat\Sigma\| + \log(T)qk/T.\$\$ Criteria are only comparable
across specifications estimated on the same sample. For local
projections, restrict the system to the impact-horizon outcomes via
`ic_cols`; stacking overlapping horizons does not yield a meaningful
likelihood.

## References

Lütkepohl, H. (2005). *New Introduction to Multiple Time Series
Analysis*. Springer.

## See also

[`iv_fast`](https://dankaufmann.github.io/hetiv/reference/iv_fast.md)
for the 2SLS counterpart.

## Examples

``` r
set.seed(42)
n <- 200
X <- cbind(const = 1, x1 = rnorm(n), x2 = rnorm(n))
Y <- cbind(y1 = drop(X %*% c(1, 0.5, -0.2)) + rnorm(n),
           y2 = drop(X %*% c(0, 1.0,  0.3)) + rnorm(n))

res <- ols_fast(Y, X, vcov_type = "HC3", ic = TRUE)
res$coef
#>               y1         y2
#> const  0.9400832 -0.1296281
#> x1     0.4481410  0.9419107
#> x2    -0.1328252  0.3010788
res$se
#>               y1         y2
#> const 0.07429017 0.06588365
#> x1    0.08848009 0.06712278
#> x2    0.08268820 0.06899493
res$ic
#>        logLik           AIC           BIC          nobs          npar 
#> -558.85443601   -0.02720977    0.07173975  200.00000000    6.00000000 

# Same coefficients as lm()
all.equal(unname(res$coef[, "y1"]), unname(coef(lm(Y[, "y1"] ~ 0 + X))))
#> [1] TRUE
```
