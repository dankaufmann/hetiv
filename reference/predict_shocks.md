# Extract monetary policy shocks via linear projection

Extracts structural shocks from reduced-form residuals using linear
projections given the response matrix `Psi` and the covariance matrices
of residuals on event and control days, the function recovers the latent
shocks for each observation. Optionally rescales shocks to unit variance
using heteroskedasticity implied by the data.

## Usage

``` r
predict_shocks(
  SigP,
  SigC,
  Psi,
  ut,
  tol = sqrt(.Machine$double.eps),
  scale = TRUE
)
```

## Arguments

- SigP:

  Numeric matrix (N x N). Covariance matrix of the residuals in `ut` on
  policy event days (e.g. `SigP` from
  [`hetiv()`](https://dankaufmann.github.io/hetiv/reference/hetiv.md)).

- SigC:

  Numeric matrix (N x N). Covariance matrix of the residuals on control
  (non-event) days. Used to back out the implied shock variances when
  `scale = TRUE`.

- Psi:

  Numeric matrix (M x E) of responses of the residuals in `ut` to the E
  structural shocks (e.g. `Psi` from
  [`hetiv()`](https://dankaufmann.github.io/hetiv/reference/hetiv.md)).

- ut:

  Numeric matrix or data frame (T x N) of residuals on event days (e.g.
  `ut` from
  [`hetiv()`](https://dankaufmann.github.io/hetiv/reference/hetiv.md)).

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

A numeric matrix (T x E) of extracted structural shocks, with the same
number of rows as `ut` and one column per shock dimension. Rows with
missing residuals give missing shocks.

## Details

The prediction is the linear projection of the shocks on the residuals,
`eps_t = Sig_eps Psi' SigP^{-1} u_t`, up to the scaling described under
`scale`. It applies to any set of forecast errors that is linear in the
shocks:

- One horizon: `Psi` is the N x E response at horizon h and `ut` are the
  residuals `y_{t}` after projecting out time `t` information

## References

Burri, M. and Kaufmann, D. (2026a). Measuring monetary policy shocks.
IRENE Working Papers 24-03, IRENE Institute of Economic Research,
University of Neuchatel.

## Examples

``` r
SigP <- diag(2)
SigC <- diag(c(0.5, 0.5))
Psi <- matrix(c(1, 0.5), nrow = 2)
ut <- matrix(rnorm(20), ncol = 2)
predict_shocks(SigP = SigP, SigC = SigC, Psi = Psi, ut = ut)
#>              [,1]
#>  [1,]  0.41915187
#>  [2,] -0.08720511
#>  [3,]  0.13355763
#>  [4,] -0.30746878
#>  [5,] -1.13657435
#>  [6,]  0.01761954
#>  [7,]  0.55182712
#>  [8,] -0.84338832
#>  [9,] -0.92125158
#> [10,]  1.24787258
```
