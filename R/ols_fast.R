#' Fast OLS for many outcomes with shared regressors
#'
#' Estimates \eqn{q} linear regressions that share the same regressor matrix
#' in one matrix operation, with heteroskedasticity-robust or Newey-West
#' standard errors from the \pkg{sandwich} package. Optionally returns
#' system-wide information criteria for lag-length selection.
#'
#' @details
#' The QR decomposition of \code{X} is computed once and reused for all
#' outcomes. Standard errors are obtained by plugging the coefficients and
#' residuals of each outcome into a template \code{lm} object and passing it to
#' \code{\link[sandwich]{vcovHC}} or \code{\link[sandwich]{NeweyWest}}.
#'
#' No intercept is added: include a column of ones in \code{X} if the model
#' has a constant.
#'
#' The information criteria follow the VAR convention. With \eqn{T}
#' observations, \eqn{q} equations, \eqn{k} regressors per equation, and
#' \eqn{\hat\Sigma = U'U/T},
#' \deqn{AIC = \log|\hat\Sigma| + 2qk/T, \qquad
#'       BIC = \log|\hat\Sigma| + \log(T)qk/T.}
#' Criteria are only comparable across specifications estimated on the same
#' sample. For local projections, restrict the system to the impact-horizon
#' outcomes via \code{ic_cols}; stacking overlapping horizons does not yield a
#' meaningful likelihood.
#'
#' @param Y Numeric matrix (\eqn{T \times q}) of outcomes, e.g. all local
#'   projection horizons. Must not contain missing values.
#' @param X Numeric matrix (\eqn{T \times k}) of regressors with column names.
#'   Must not contain missing values and must have full column rank.
#' @param vcov_type Covariance estimator: \code{"HC0"}, \code{"HC1"},
#'   \code{"HC2"}, or \code{"HC3"} (default) via
#'   \code{\link[sandwich]{vcovHC}}, or \code{"NW"} via
#'   \code{\link[sandwich]{NeweyWest}}.
#' @param nw_lag Newey-West truncation lag. \code{NULL} (default) selects the
#'   bandwidth automatically. Ignored unless \code{vcov_type = "NW"}.
#' @param nw_prewhite Logical. Prewhiten before Newey-West estimation? Default
#'   \code{FALSE}. Ignored unless \code{vcov_type = "NW"}.
#' @param se Logical. Compute standard errors? Set to \code{FALSE} to save
#'   time when only coefficients or information criteria are needed.
#' @param ic Logical. Compute the system-wide log-likelihood, AIC, and BIC?
#' @param ic_cols Columns of \code{Y} (names or indices) that form the system
#'   for the information criteria. \code{NULL} (default) uses all columns.
#'
#' @return A list with elements
#' \describe{
#'   \item{coef}{\eqn{k \times q} matrix of coefficients.}
#'   \item{se}{\eqn{k \times q} matrix of standard errors (if
#'     \code{se = TRUE}).}
#'   \item{ic}{Named numeric vector with \code{logLik}, \code{AIC},
#'     \code{BIC}, \code{nobs}, and \code{npar} (if \code{ic = TRUE}).}
#' }
#'
#' @references
#' Lütkepohl, H. (2005). \emph{New Introduction to Multiple Time Series
#' Analysis}. Springer.
#'
#' @seealso \code{\link{iv_fast}} for the 2SLS counterpart.
#'
#' @examples
#' set.seed(42)
#' n <- 200
#' X <- cbind(const = 1, x1 = rnorm(n), x2 = rnorm(n))
#' Y <- cbind(y1 = drop(X %*% c(1, 0.5, -0.2)) + rnorm(n),
#'            y2 = drop(X %*% c(0, 1.0,  0.3)) + rnorm(n))
#'
#' res <- ols_fast(Y, X, vcov_type = "HC3", ic = TRUE)
#' res$coef
#' res$se
#' res$ic
#'
#' # Same coefficients as lm()
#' all.equal(unname(res$coef[, "y1"]), unname(coef(lm(Y[, "y1"] ~ 0 + X))))
#'
#' @importFrom stats lm
#' @export
ols_fast <- function(Y, X,
                     vcov_type = c("HC3", "HC0", "HC1", "HC2", "NW"),
                     nw_lag = NULL, nw_prewhite = FALSE,
                     se = TRUE, ic = FALSE, ic_cols = NULL) {
  vcov_type <- match.arg(vcov_type)
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  stopifnot(
    !anyNA(Y), !anyNA(X),
    !is.null(colnames(X)), nrow(Y) == nrow(X)
  )

  # Template lm on X fixes QR, bread, and leverage for all outcomes
  if(is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(ncol(Y)))
  tmpl <- lm(Y[, 1] ~ 0 + X)
  if (tmpl$rank < ncol(X)) stop("X is rank deficient.", call. = FALSE)

  # OLS coefficients and residuals for all outcomes at once
  B <- qr.coef(tmpl$qr, Y)
  U <- Y - X %*% B
  dn <- list(colnames(X), colnames(Y))
  out <- list(coef = matrix(B, nrow = ncol(X), dimnames = dn))

  # Standard errors: per outcome, plug coefficients and residuals into template
  if (se) {
    vc_fun <- if (vcov_type == "NW") {
      function(m) {
        sandwich::NeweyWest(m, lag = nw_lag, prewhite = nw_prewhite, adjust = TRUE)
      }
    } else {
      function(m) sandwich::vcovHC(m, type = vcov_type)
    }
    se_mat <- vapply(seq_len(ncol(Y)), function(j) {
      m <- tmpl
      m$coefficients[] <- B[, j]
      m$residuals[]    <- U[, j]
      sqrt(diag(vc_fun(m)))
    }, numeric(ncol(X)))
    out$se <- matrix(se_mat, nrow = ncol(X), dimnames = dn)
  }

  # System information criteria from the ML residual covariance Sigma = U'U / T
  if (ic) {
    colnames(U) <- colnames(Y)
    Uic   <- if (is.null(ic_cols)) U else U[, ic_cols, drop = FALSE]
    n_obs <- nrow(Uic)
    q     <- ncol(Uic)
    npar  <- q * ncol(X)

    ld <- determinant(crossprod(Uic) / n_obs, logarithm = TRUE)
    if (ld$sign <= 0 || !is.finite(ld$modulus)) {
      stop("Residual covariance matrix is singular; reduce ic_cols.", call. = FALSE)
    }
    logdet <- as.numeric(ld$modulus)

    out$ic <- c(
      logLik = -0.5 * n_obs * (q * (1 + log(2 * pi)) + logdet),
      AIC    = logdet + 2 * npar / n_obs,
      BIC    = logdet + log(n_obs) * npar / n_obs,
      nobs   = n_obs,
      npar   = npar
    )
  }

  out
}