# Deprecated: extract shocks via Kalman filter

`kfpredict()` has been renamed to
[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).
It is kept for backward compatibility, issues a deprecation warning and
will be removed in a future release.

## Usage

``` r
kfpredict(Sig, SigR, Psi, et, tol = sqrt(.Machine$double.eps), scale = TRUE)
```

## Arguments

- Sig:

  Covariance matrix of the residuals on policy event days; passed to
  `SigP` of
  [`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).

- SigR:

  Covariance matrix of the residuals on control days; passed to `SigC`
  of
  [`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).

- Psi:

  Numeric matrix (M x E) of responses of the residuals in `ut` to the E
  structural shocks (e.g. `Psi` from
  [`hetiv()`](https://dankaufmann.github.io/hetiv/reference/hetiv.md)).

- et:

  Residuals; passed to `ut` of
  [`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).

- tol:

  Numeric scalar. Tolerance for the generalized inverse
  ([`MASS::ginv()`](https://rdrr.io/pkg/MASS/man/ginv.html)). Clipped
  from below at `sqrt(.Machine$double.eps)`.

- scale:

  Logical. If `TRUE` (default), shocks are rescaled to unit variance
  using the implied shock variances recovered from `SigP` and `SigC`.
  This scaling assumes that structural shock variances are diagonal, so
  that `SigP - SigR = sum_i sigma_i Psi_i Psi_i'`. If `FALSE`, the raw
  linear projection is returned.

## Value

See
[`predict_shocks()`](https://dankaufmann.github.io/hetiv/reference/predict_shocks.md).
