#' Fast two-stage least squares for many outcomes
#'
#' Estimates two-stage least squares (2SLS) regressions for many outcome
#' variables that share the same regressors and instruments, together with
#' heteroskedasticity-robust or Newey-West standard errors. The first stage and
#' the QR decomposition of the fitted regressors are computed once and reused
#' for every outcome, which makes the function much faster than a loop over
#' [ivreg::ivreg()]. The typical use is a local projection, where the columns
#' of `Y` are the leads of the outcome variables at all horizons; see [reciv()].
#'
#' @details The function estimates, for every column `j` of `Y`,
#'   `Y[, j] = X b_j + u_j` by 2SLS with instruments `Zmat`. The coefficients
#'   are `b_j = (Xhat' Xhat)^{-1} Xhat' Y[, j]`, where `Xhat` is the projection
#'   of `X` on `Zmat`. The residuals are computed with the actual regressors,
#'   `u_j = Y[, j] - X b_j`, and the sandwich covariance matrix uses `Xhat` as
#'   regressors (for bread, scores and leverage). The results coincide with
#'   those of [ivreg::ivreg()] combined with [sandwich::vcovHC()] or
#'   [sandwich::NeweyWest()].
#'
#'   No constant is added: `X` and `Zmat` must contain a column of ones if the
#'   regression should include an intercept. Exogenous regressors (constant,
#'   controls) must appear in both `X` and `Zmat`. Missing values are not
#'   allowed; restrict the sample to complete observations before calling the
#'   function.
#'
#' @param Y Numeric matrix of outcomes (T x q), or a numeric vector for a
#'   single outcome. One regression is estimated per column. Must not contain
#'   missing values. Columns without names are labelled `y1`, ..., `yq`.
#' @param X Numeric matrix of regressors (T x k): the endogenous regressors,
#'   the constant and the controls. Must have column names and must not
#'   contain missing values.
#' @param Zmat Numeric matrix of instruments (T x l, with l >= k): the excluded
#'   instruments, the constant and the controls. Must not contain missing
#'   values.
#' @param vcov_type Covariance estimator for the standard errors: `"HC3"`
#'   (default), `"HC0"`, `"HC1"` or `"HC2"` for the heteroskedasticity-robust
#'   estimators of [sandwich::vcovHC()], or `"NW"` for the Newey-West HAC
#'   estimator of [sandwich::NeweyWest()].
#' @param nw_lag Non-negative integer or `NULL` (default). Truncation lag of
#'   the Newey-West estimator. With `NULL` the lag is selected automatically
#'   by [sandwich::bwNeweyWest()], separately for every outcome. Only used
#'   with `vcov_type = "NW"`.
#' @param nw_prewhite Logical, or a non-negative integer giving the order of
#'   the prewhitening VAR. If `TRUE` (default, as in [sandwich::NeweyWest()]),
#'   the scores are prewhitened with a VAR(1). Only used with
#'   `vcov_type = "NW"`. The Newey-West estimator always uses the finite-sample
#'   adjustment (`adjust = TRUE`).
#'
#' @return A named list with two k x q matrices, with rows named after the
#'   columns of `X` and columns named after the columns of `Y`:
#'   \describe{
#'     \item{`coef`}{2SLS coefficients.}
#'     \item{`se`}{Standard errors.}
#'   }
#'
#' @importFrom stats lm
#' @importFrom sandwich NeweyWest vcovHC
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' z <- rnorm(n)
#' w <- rnorm(n)
#' x <- 0.8 * z + 0.3 * w + rnorm(n)
#' Y <- cbind(y1 = 1.0 * x + w + rnorm(n), y2 = 0.5 * x - w + rnorm(n))
#' X <- cbind(x = x, w = w, const = 1)
#' Zmat <- cbind(z = z, w = w, const = 1)
#' iv_fast(Y, X, Zmat)
#'
#' @export
iv_fast <- function(Y, X, Zmat,
                    vcov_type = c("HC3", "HC0", "HC1", "HC2", "NW"),
                    nw_lag = NULL, nw_prewhite = TRUE) {
  # Input checks
  if (missing(vcov_type)) vcov_type <- "HC3"
  vcov_type <- .check_choice(vcov_type, "vcov_type", c("HC3", "HC0", "HC1", "HC2", "NW"))
  Y <- .as_numeric_matrix(Y, "Y", allow_na = FALSE)
  X <- .as_numeric_matrix(X, "X", nrow = nrow(Y), allow_na = FALSE)
  Zmat <- .as_numeric_matrix(Zmat, "Zmat", nrow = nrow(Y), allow_na = FALSE)
  if (is.null(colnames(X)) || anyNA(colnames(X)) || any(colnames(X) == "") ||
    anyDuplicated(colnames(X)) > 0) {
    stop("X must have unique, non-empty column names.", call. = FALSE)
  }
  if (ncol(Zmat) < ncol(X)) {
    stop("Zmat must have at least as many columns as X (order condition).",
      call. = FALSE
    )
  }
  if (nrow(Y) <= ncol(X)) {
    stop("Not enough observations: nrow(Y) must exceed ncol(X).", call. = FALSE)
  }
  if (!is.null(nw_lag)) {
    nw_lag <- .check_integerish_scalar(nw_lag, "nw_lag", min = 0)
  }
  if (is.logical(nw_prewhite)) {
    nw_prewhite <- .check_logical_scalar(nw_prewhite, "nw_prewhite")
  } else {
    nw_prewhite <- .check_integerish_scalar(nw_prewhite, "nw_prewhite", min = 0)
  }
  if (is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(ncol(Y)))

  # First stage once; template lm on Xhat fixes QR, bread, and leverage
  Xhat <- qr.fitted(qr(Zmat), X)
  tmpl <- stats::lm(Y[, 1] ~ 0 + Xhat)
  if (tmpl$rank < ncol(X)) {
    stop(
      "The regressors projected on the instruments are rank deficient: check ",
      "for collinear columns in X or Zmat and for instruments that are ",
      "missing from Zmat.",
      call. = FALSE
    )
  }

  # 2SLS coefficients for all outcomes; residuals use actual X, not Xhat
  B <- qr.coef(tmpl$qr, Y)
  U <- Y - X %*% B

  # Covariance estimator, specified explicitly
  vc_fun <- if (vcov_type == "NW") {
    function(m) {
      sandwich::NeweyWest(m, lag = nw_lag, prewhite = nw_prewhite, adjust = TRUE)
    }
  } else {
    function(m) sandwich::vcovHC(m, type = vcov_type)
  }

  # Per outcome: plug 2SLS coefficients and residuals into the template. An
  # outcome that is itself a regressor (the impact response of the endogenous
  # variable in a local projection) is fitted perfectly; the corresponding
  # warning of summary.lm(), called by sandwich, is not informative here
  se <- vapply(seq_len(ncol(Y)), function(j) {
    m <- tmpl
    m$coefficients[] <- B[, j]
    m$residuals[] <- U[, j]
    withCallingHandlers(
      sqrt(diag(vc_fun(m))),
      warning = function(w) {
        if (grepl("essentially perfect fit", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }, numeric(ncol(X)))

  dn <- list(colnames(X), colnames(Y))
  list(
    coef = matrix(B, nrow = ncol(X), dimnames = dn),
    se   = matrix(se, nrow = ncol(X), dimnames = dn)
  )
}
