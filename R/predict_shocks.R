#' Extract monetary policy shocks via linear projection
#'
#' Extracts structural shocks from reduced-form residuals using linear projections
#' given the response matrix `Psi` and the covariance matrices
#' of residuals on event and control days, the function recovers the latent
#' shocks for each observation. Optionally rescales shocks to unit variance using
#' heteroskedasticity implied by the data.
#'
#' @details The prediction is the linear projection of the shocks on the
#'   residuals, `eps_t = Sig_eps Psi' SigP^{-1} u_t`, up to the scaling
#'   described under `scale`. It applies to any set of forecast errors that is
#'   linear in the shocks:
#'   \itemize{
#'     \item One horizon: `Psi` is the N x E response at horizon h and `ut`
#'       are the residuals `y_{t}` after projecting out time `t` information
#'   }
#'
#' @param SigP Numeric matrix (N x N). Covariance
#'   matrix of the residuals in `ut` on policy event days (e.g. `SigP` from
#'   [hetiv()]).
#' @param SigC Numeric matrix (N x N). Covariance matrix of the residuals on
#'   control (non-event) days. Used to back out the implied shock variances
#'   when `scale = TRUE`.
#' @param Psi Numeric matrix (M x E) of responses of the residuals in `ut` to
#'   the E structural shocks (e.g. `Psi` from [hetiv()]).
#' @param ut Numeric matrix or data frame (T x N) of residuals on event
#'   days (e.g. `ut` from [hetiv()]).
#' @param tol Numeric scalar. Tolerance for the generalized inverse
#'   ([MASS::ginv()]). Clipped from below at `sqrt(.Machine$double.eps)`.
#' @param scale Logical. If `TRUE` (default), shocks are rescaled to unit
#'   variance using the implied shock variances recovered from `SigP` and
#'   `SigC`. This scaling assumes that structural shock variances are diagonal,
#'   so that `SigP - SigR = sum_i sigma_i Psi_i Psi_i'`. If `FALSE`, the raw
#'   linear projection is returned.
#'
#' @return A numeric matrix (T x E) of extracted structural shocks, with the
#'   same number of rows as `ut` and one column per shock dimension. Rows with
#'   missing residuals give missing shocks.
#'
#' @references
#' Burri, M. and Kaufmann, D. (2026a). Measuring monetary policy shocks.
#' IRENE Working Papers 24-03, IRENE Institute of Economic Research,
#' University of Neuchatel.
#'
#' @importFrom MASS ginv
#'
#' @examples
#' SigP <- diag(2)
#' SigC <- diag(c(0.5, 0.5))
#' Psi <- matrix(c(1, 0.5), nrow = 2)
#' ut <- matrix(rnorm(20), ncol = 2)
#' predict_shocks(SigP = SigP, SigC = SigC, Psi = Psi, ut = ut)
#'
#' @export
predict_shocks <- function(SigP, SigC, Psi, ut, tol = sqrt(.Machine$double.eps), scale = TRUE) {
  SigP <- .as_numeric_matrix(SigP, "SigP", square = TRUE, allow_na = FALSE)
  scale <- .check_logical_scalar(scale, "scale")
  tol <- .check_numeric_scalar(tol, "tol", min = 0)
  tol <- max(tol, sqrt(.Machine$double.eps))
  # SigC is used (and checked) only if the shocks are scaled
  Psi <- .as_numeric_matrix(Psi, "Psi", nrow = nrow(SigP), allow_na = FALSE)
  ut <- .as_numeric_matrix(ut, "ut", ncol = nrow(SigP))
  E <- ncol(Psi)
  
  # Flag a (nearly) singular residual covariance: the projection then relies on
  # the generalized inverse and becomes very sensitive to estimation error in
  # Psi. 
  ev <- eigen(stats::cov2cor(SigP), symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < 1e-4 * max(ev)) {
    warning(
      "SigP is (nearly) singular: the smallest eigenvalue of its correlation ",
      "matrix is ", format(min(ev), digits = 2), " relative to the largest. The ",
      "generalized inverse regularizes the prediction, which is sensitive to ",
      "estimation error in Psi." ,
      call. = FALSE
    )
  }

  if (scale == TRUE) {
    SigC <- .as_numeric_matrix(SigC, "SigC", square = TRUE, allow_na = FALSE)
    if (!identical(dim(SigP), dim(SigC))) {
      stop("SigP and SigC must have the same dimensions.", call. = FALSE)
    }

    # Compute implied shock variances from the difference in covariance matrices between
    #ginvPsi <- MASS::ginv((t(Psi)%*%MASS::ginv(SigC, tol = tol)%*%Psi))%*%t(Psi)%*%MASS::ginv(SigC, tol = tol)
    ginvPsi      <- MASS::ginv((t(Psi) %*% Psi)) %*% t(Psi) 
    SigEps  <- ginvPsi%*%(SigP - SigC)%*%t(ginvPsi)
    sig <- diag(SigEps)

    # Back out implied shock variances from the difference in covariance matrices
    # between event and control days (Sig - SigR = Psi * SigEps * Psi')
    # Unit impact normalization on Psi means we need to recover the scale of
    # the shocks to renormalize them to unit variance
    # sig <- .shock_variances(SigP, SigC, Psi)

    if (any(sig < 0)) {
      warning(
        "Some estimated shock variances are negative (weak heteroskedasticity); ",
        "using absolute values for scaling."
      )
    }
    myScale <- diag(sqrt(abs(sig)), nrow = E, ncol = E)
  } else {
    myScale <- diag(E)
  }

  # Pre-compute projection matrix: scale * Psi' * SigP^{-1}
  proj <- myScale %*% t(Psi) %*% MASS::ginv(SigP, tol = tol)

  # Linear projection: eps_t = proj * u_t  (vectorised over T)
  eps <- t(proj %*% t(ut))

  return(eps)
}
