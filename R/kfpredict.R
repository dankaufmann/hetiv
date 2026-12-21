#' Deprecated: extract shocks via Kalman filter
#'
#' `kfpredict()` has been renamed to [predict_shocks()]. It is kept for
#' backward compatibility, issues a deprecation warning and will be removed in
#' a future release.
#'
#' @inheritParams predict_shocks
#' @param Sig Covariance matrix of the residuals on policy event days; passed
#'   to `SigP` of [predict_shocks()].
#' @param SigR Covariance matrix of the residuals on control days; passed to
#'   `SigC` of [predict_shocks()].
#' @param et Residuals; passed to `ut` of [predict_shocks()].
#'
#' @return See [predict_shocks()].
#'
#' @keywords internal
#' @export
kfpredict <- function(Sig, SigR, Psi, et, tol = sqrt(.Machine$double.eps), scale = TRUE) {
  .Deprecated("predict_shocks", package = "hetiv")
  # Map the old argument names to those of predict_shocks()
  predict_shocks(SigP = Sig, SigC = SigR, Psi = Psi, ut = et, tol = tol, scale = scale)
}
