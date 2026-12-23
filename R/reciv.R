#' Estimate impulse responses via proxy-IV or heteroskedasticity-IV local projections
#'
#' Estimates impulse response functions (IRFs) by instrumental-variable local
#' projections (Jorda, 2005; Stock and Watson, 2018), with identification
#' through external instruments (`instrument = "proxy"`) or through
#' heteroskedasticity between policy event days and control days
#' (`instrument = "het"`; Rigobon and Sack, 2004) or internal instruments 
#' (`instrument = "int"`). Optionally imposes recursive
#' zero restrictions across shock dimensions (Burri and Kaufmann, 2026b),
#' predicts the shocks and tests for weak instruments (Lewis and Mertens,
#' 2025). All horizons and outcome variables are estimated in
#' one step on a common sample with [iv_fast()].
#'
#' @details
#' **Samples.** Lags of `O` and the variables in `X` (plus a constant) form the
#' information set. Two samples are used:
#' \itemize{
#'   \item The *identification sample* contains the days on which the impulse
#'     responses are estimated: policy event days (`Ind == 1`) for
#'     `instrument = "proxy"` and `instrument = "int"`, policy event and 
#'     control days (`Ind == 1` or
#'     `Ind == 0`) for `instrument = "het"`. A day enters only if the outcome
#'     variables at all horizons `0, ..., H - 1`, the information set and the
#'     instruments are available, so that the responses at all horizons are
#'     estimated on a common sample. The last `H - 1` observations are
#'     therefore never used.
#'   \item The *prediction sample* contains the same type of days, but requires
#'     only the outcome variables at horizon 0 and the information set. It is
#'     at least as long as the identification sample, so that shocks can be
#'     predicted on days without an instrument or close to the end of the
#'     sample.
#' }
#' Days with `Ind == NA` are excluded from both samples. 
#'
#' **Instruments.** With `instrument = "proxy"`, column `e` of `Z` is the
#' instrument for the endogenous variable `y[, e]`. With `instrument = "het"`,
#' column `e` of `Z` is first residualized with respect to the information
#' set on the identification sample (`zu`), and the instrument is
#' `(1[Ind == 1] * Tt / Tp - 1[Ind == 0] * Tt / Tc) * zu`, where `Tp`, `Tc`
#' and `Tt = Tp + Tc` are the numbers of policy event days, control days and
#' both in the identification sample. The standard choice is `Z = y[, 1:E]`,
#' which gives the heteroskedasticity-based instrument following Rigobon and Sack (2004). 
#' However, one may also use high-frequency-based instruments and low-frequency
#' variables as endogenous variables. With `instrument = "int"`, column `e` of `Z` is the
#' internal instrument treated as an observed shock variable.
#'
#' **Identification with `E > 1`.** Identification can be order-dependent: the
#' column order of `y` defines the endogenous variables and normalizations, the
#' column order of `Z` assigns instruments to shock dimensions, and
#' `recursive = TRUE` imposes zero restrictions in that order. Which additional
#' restrictions are imposed depends on the identification scheme (see, e.g., 
#' Mertens and Ravn, 2013, Burri and Kaufmann, 2026b).
#'
#' **Shock prediction.** With `shock_pred = TRUE`, the shocks are predicted by
#' a linear projection on the residuals of the outcome variables at horizon 0
#' with respect to the information set, using [predict_shocks()]. With
#' `instrument = "het"` the shocks are scaled to unit variance and the accuracy
#' of the prediction is measured by `R2`. With `instrument = "proxy"` the scale
#' of the shocks is not identified; the shocks are not scaled and only a lower
#' bound for the accuracy is reported (`R2_lower`).
#'
#' @param y Numeric matrix of outcome variables (T x N). The first `E` columns
#'   are also the endogenous regressors: column `e` is instrumented by column
#'   `e` of `Z`, and the impact response of variable `e` to shock `e` is
#'   normalized to `norm[e]`.
#' @param O Numeric matrix of information set variables (T x M), or `NULL`
#'   (default). Included as lags 1 through `P`. For non-stationary variables
#'   `y`, it should at least include `y`. If `NULL` and `P > 0`, `O = y` is
#'   used with a warning. Not used if `P = 0`.
#' @param Z Numeric matrix of instruments (T x E), one column per shock
#'   dimension. For `instrument = "proxy"`: the external instruments (proxies);
#'   policy event days with a missing proxy are dropped from the identification
#'   sample. For `instrument = "int"`: the internal instruments (observed shocks);
#'   lags for shocks are added; policy event days with a missing internal instrument 
#'   are dropped from the identification
#'   sample.  For `instrument = "het"`: the variables whose change in variance
#'   between control and policy event days identifies the shocks, typically
#'   `y[, 1:E]`.
#' @param X Numeric matrix of deterministic variables (T x K), or `NULL`
#'   (default). May include a time trend or seasonal dummies. Included as-is
#'   (no lags). A constant is always included and must not be part of `X`.
#' @param P Integer. Lag order for the information set `O`. Default `1`. Set to
#'   `0` for no lags (controls are the constant and `X` only). If ic is specified
#'   then P is the maximum lag order. 
#' @param ic Information criterion for lag order selection. Default `AIC`.
#'   Other options are `BIC`.
#' @param instrument Identification scheme: `"proxy"` (default) for external
#'   instruments, `"int"` for internal instruments or `"het"` for 
#'   heteroskedasticity-based instruments.
#' @param Ind Integer vector of length T, event indicator:
#'   \itemize{
#'     \item `0` Control day (no event)
#'     \item `1` Policy day (event)
#'     \item `NA` Contaminated control day (excluded from estimation)
#'   }
#'   With `instrument = "proxy"` or `instrument = "int"` control days are not used.
#' @param E Integer. Number of shock dimensions to identify. Default `1`. Must
#'   equal the number of columns of `Z` and cannot exceed the number of columns
#'   of `y`.
#' @param recursive Logical. If `TRUE`(default), imposes recursive zero restrictions
#'   across shock dimensions: for shock `e > 1`, the endogenous variables
#'   `y[, 1:(e - 1)]` are added as regressors and instrumented by the
#'   instruments of dimensions `1, ..., e - 1`. This implies that shock `e` has
#'   no impact effect on the endogenous variables of dimensions
#'   `1, ..., e - 1`. If `FALSE`, every instrument is assumed to be
#'   valid for its own shock dimension without further restrictions. With
#'   `instrument = "het"` and `E > 1`, `recursive = FALSE` gives a warning.
#' @param H Integer. Number of horizons: IRFs are estimated for horizons
#'   `0, ..., H - 1`. Default `10`.
#' @param norm Numeric scalar or vector of length `E`. Normalization of the
#'   impact response of variable `e` to shock `e`. A scalar is applied to all
#'   shock dimensions. Default `1` (unit-effect normalization).
#' @param cum Logical scalar or vector of length N. If `TRUE` for variable `i`,
#'   the cumulative IRF is reported. A single value is applied to all
#'   variables. Default `FALSE`.
#' @param cov_type Covariance estimator for local-projection standard errors:
#'   `"HC3"` (default), `"HC0"`, `"HC1"` or `"HC2"` for
#'   heteroskedasticity-robust standard errors or `"NW"` for Newey-West HAC
#'   standard errors (automatic lag selection, prewhitening, finite-sample
#'   adjustment; see [iv_fast()]). `"HC3"` is the default because Montiel Olea
#'   et al. (2025) show that heteroskedasticity-robust standard errors suffice
#'   for local-projection impulse responses under weak conditions. Note that
#'   the observations of the identification sample are in general not adjacent
#'   in time, which `"NW"` ignores. The weak instrument tests use the
#'   Newey-West covariance if `cov_type = "NW"` and the Eicker-Huber-White
#'   covariance otherwise.
#' @param shock_pred Logical. If `TRUE`, the shocks are predicted and
#'   the accuracy of the prediction is computed.
#' @param weak_test Logical. If `TRUE`, the weak instrument test of
#'   Lewis and Mertens (2025) is computed with [gweakivtest()] for every shock
#'   dimension, outcome variable and the first `H_weak` horizons. This is the
#'   slowest part of the function.
#' @param H_weak Integer. Number of horizons (`0, ..., H_weak - 1`) for which
#'   the weak instrument test is computed. Default `2`. Values larger than `H`
#'   are set to `H`. Only used with `weak_test = TRUE`.
#'
#' @return A named list. Always contains:
#'   \describe{
#'     \item{`irf`}{Array (H x N x E) of estimated impulse responses, with
#'       horizons `0, ..., H - 1` as row names.}
#'     \item{`se`}{Array (H x N x E) of local-projection standard errors.}
#'     \item{`Tident`}{Number of observations in the identification sample.}
#'     \item{`Psi1`}{Matrix (N x E) of impact responses under the unit-effect
#'       normalization (before `norm` is applied).}
#'     \item{`SigP_ident`}{Covariance matrix (N x N) of the horizon-0 residuals
#'       on policy event days in the identification sample.}
#'     \item{`instrument`}{Character string `"proxy-IV"` or
#'       `"heteroskedasticity-IV"` or `"internal-IV"`.}
#'   }
#'   With `instrument = "het"`, additionally contains:
#'   \describe{
#'     \item{`SigC_ident`}{Covariance matrix (N x N) of the horizon-0 residuals
#'       on control days in the identification sample.}
#'     \item{`Tp`, `Tc`}{Numbers of policy event days and control days in the
#'       identification sample.}
#'   }
#'   With `shock_pred = TRUE`, additionally contains:
#'   \describe{
#'     \item{`shocks`}{Matrix (T x E) of predicted shocks from
#'       [predict_shocks()]; `NA` outside the prediction sample. Scaled to unit
#'       variance for `instrument = "het"`, not scaled for
#'       `instrument = "proxy"`.}
#'     \item{`SigP_pred`}{Covariance matrix (N x N) of the horizon-0 residuals
#'       on policy event days in the prediction sample.}
#'     \item{`Tpred`}{Number of observations in the prediction sample.}
#'     \item{`R2_lower`}{`instrument = "proxy"` only. Numeric vector of length
#'       `E`: lower bound for the squared correlation between the predicted
#'       and the true shocks.}
#'     \item{`betaz_upper`}{`instrument = "proxy"` only. Numeric vector of
#'       length `E`: standard deviation of the residualized instrument, an
#'       upper bound for the coefficient of the instrument on the shock
#'       (Plagborg-Moller and Wolf, 2022).}
#'     \item{`SigC_pred`}{`instrument = "het"` only. Covariance matrix (N x N)
#'       of the horizon-0 residuals on control days in the prediction sample.}
#'     \item{`R2`}{`instrument = "het"` only. Numeric vector of length `E`:
#'       squared correlation between the predicted and the true shocks implied
#'       by the estimates. `NA` if an estimated shock variance is negative.}
#'     \item{`Psi`}{`instrument = "het"` only. Matrix (N x E) of impact
#'       responses to shocks with unit variance. `NA` if an estimated shock
#'       variance is negative.}
#'   }
#'   With `weak_test = TRUE`, additionally contains:
#'   \describe{
#'     \item{`weaktests`}{Array (H_weak x N x E) of generalized minimum
#'       eigenvalue statistics of [gweakivtest()]. With `recursive = TRUE` the
#'       test for shock `e` uses the first `e` endogenous variables and
#'       instruments and targets the coefficient on variable `e`. Entries at
#'       horizon 0 where the outcome is one of the endogenous regressors are
#'       `NA`.}
#'     \item{`weakcrits`}{Array (H_weak x N x E) of the corresponding sharp
#'       critical values.}
#'     \item{`shareweak`}{Numeric vector of length `E`: share of the tests for
#'       shock `e` in which the statistic is below the critical value, that
#'       is, in which weak instruments cannot be rejected.}
#'   }
#'
#' @references
#' Burri, M. and Kaufmann, D. (2026a). Measuring monetary policy shocks.
#' IRENE Working Papers 24-03, IRENE Institute of Economic Research,
#' University of Neuchatel.
#'
#' Burri, M. and D. Kaufmann (2026b). Multiple monetary policy shocks from
#' daily data: A heteroskedasticity IV approach. *Economics Letters*, 268,
#' 113091. \doi{10.1016/j.econlet.2026.113091}
#'
#' Jorda, O. (2005). Estimation and inference of impulse responses by local
#' projections. *American Economic Review*, 95(1), 161-182.
#'
#' Lewis, D. J. and Mertens, K. (2025). A robust test for weak instruments for
#' 2SLS with multiple endogenous regressors. *Review of Economic Studies*,
#' DOI: 10.1093/restud/rdaf103
#'
#' Montiel Olea, J. L., M. Plagborg-Moller, E. Qian, and C. K. Wolf (2025).
#' Local projections or VARs? A primer for macroeconomists. *NBER Working
#' Paper* No. 33871.
#'
#' Plagborg-Moller, M. and Wolf, C. K. (2022). Instrumental variable
#' identification of dynamic variance decompositions. *Journal of Political
#' Economy*, 130(8), 2164-2202.
#'
#' Rigobon, R. and Sack, B. (2004). The impact of monetary policy on asset
#' prices. *Journal of Monetary Economics*, 51(8), 1553-1575.
#'
#' Stock, J. H. and Watson, M. W. (2018). Identification and estimation of
#' dynamic causal effects in macroeconomics using external instruments.
#' *Economic Journal*, 128(610), 917-948.
#'
#' @importFrom dplyr lag lead
#' @importFrom MASS ginv
#' @importFrom stats complete.cases cov na.omit
#'
#' @examples
#' set.seed(1)
#' y <- matrix(rnorm(400), ncol = 2)
#' Ind <- rep(0L, nrow(y))
#' Ind[seq(5, nrow(y), by = 4)] <- 1L
#'
#' # Proxy-IV: external instrument for the first variable
#' Z <- matrix(y[, 1] + rnorm(nrow(y)), ncol = 1)
#' res <- reciv(y = y, O = y, Z = Z, instrument = "proxy", Ind = Ind, P = 1, H = 3, 
#'              shock_pred = TRUE, weak_test = TRUE, H_weak = 5)
#' dim(res$irf)
#'
#' # Heteroskedasticity-IV: the first variable is more volatile on event days
#' y[Ind == 1, 1] <- 3 * y[Ind == 1, 1]
#' res <- reciv(
#'   y = y, O = y, Z = y[, 1], Ind = Ind, P = 1, H = 3,
#'   instrument = "het"
#' )
#' res$irf[, , 1]
#'
#' @export
reciv <- function(y, O = NULL, Z, X = NULL, P = 1, ic = NULL,           # Variables
                  instrument, Ind, E = 1, recursive = TRUE,             # Identification
                  H = 10, norm = 1, cum = FALSE, cov_type = "HC3",      # IRFs
                  shock_pred = FALSE, weak_test = FALSE, H_weak = 2     # Additional results
                  ) {

  # --------------------------------------------------------------------------------
  # 0) Do input checks and issue warnings
  # --------------------------------------------------------------------------------
  if (missing(Z)) {
    stop("Z must be supplied (one instrument per shock dimension).", call. = FALSE)
  }
  if (missing(Ind)) {
    stop("Ind must be supplied.", call. = FALSE)
  }
  if (missing(instrument)) {
    stop("Instrument type must be supplied.", call. = FALSE)
  }

  # Scalars and options
  P <- .check_integerish_scalar(P, "P", min = 0)
  H <- .check_integerish_scalar(H, "H", min = 1)
  E <- .check_integerish_scalar(E, "E", min = 1)
  instrument <- .check_choice(instrument, "instrument", c("proxy", "het", "int"))
  cov_type <- .check_choice(cov_type, "cov_type", c("HC3", "HC0", "HC1", "HC2", "NW"))
  recursive <- .check_logical_scalar(recursive, "recursive")
  shock_pred <- .check_logical_scalar(shock_pred, "shock_pred")
  weak_test <- .check_logical_scalar(weak_test, "weak_test")

  # Data
  y <- .as_numeric_matrix(y, "y")
  Z <- .as_numeric_matrix(Z, "Z", nrow = nrow(y))
  if (!is.null(X)) {
    X <- .as_numeric_matrix(X, "X", nrow = nrow(y))
  }
  Ind <- .check_indicator(Ind, nrow(y))
  cum <- .check_cum(cum, ncol(y))

  if (is.null(O) && P > 0) {
    warning("At least one control variable is required if P > 0. Setting O = y as default.",
      call. = FALSE
    )
    O <- y
  }
  if (!is.null(O)) {
    O <- .as_numeric_matrix(O, "O", nrow = nrow(y))
  }

  # We need as many instruments as shocks we aim to identify
  if (E > ncol(y)) {
    stop("E cannot exceed the number of columns in y.", call. = FALSE)
  }
  if (ncol(Z) != E) {
    stop("Z must have E columns (one instrument per shock dimension).",
      call. = FALSE
    )
  }
  if (nrow(y) <= P + H) {
    stop("Not enough observations: nrow(y) must exceed P + H.", call. = FALSE)
  }

  # Normalization: a scalar applies to all shock dimensions
  if (!is.numeric(norm) || !(length(norm) %in% c(1, E)) || any(!is.finite(norm))) {
    stop("norm must be a finite numeric scalar or a numeric vector of length E.",
      call. = FALSE
    )
  }
  if (length(norm) == 1) {
    norm <- rep(norm, E)
  }

  # Horizons of the weak instrument test cannot exceed the estimated horizons
  if (weak_test) {
    H_weak <- .check_integerish_scalar(H_weak, "H_weak", min = 1)
    H_weak <- min(H_weak, H)
  }

  if (instrument == "het" && !recursive && E > 1) {
    warning("Multiple shock dimensions (E > 1) identified via heteroskedasticity-based instruments without recursive identification.",
      call. = FALSE
    )
  }

  # Missing values in y, O and X propagate because of leads and lags. Issue a warning
  if (anyNA(y)) warning("Missing values in y", call. = FALSE)
  if (!is.null(O) && P > 0 && anyNA(O)) warning("Missing values in O", call. = FALSE)
  if (!is.null(X) && anyNA(X)) warning("Missing values in X", call. = FALSE)

  # --------------------------------------------------------------------------------
  # 1) Create variables and matrices used everywhere
  # --------------------------------------------------------------------------------
  Nobs <- dim(y)[1]
  N    <- dim(y)[2]
  M    <- if (!is.null(O)) dim(O)[2] else 0
  K    <- if (!is.null(X)) dim(X)[2] else 0

  # Labels for the data
  ivVars <- paste0("z", seq_len(E))
  yVars  <- paste0("y", seq_len(N))
  oVars  <- if (M > 0) paste0("o", seq_len(M)) else character(0)
  xVars  <- if (K > 0) paste0("x", seq_len(K)) else character(0)

  # Build main data frame (O and X only if supplied)
  Data <- data.frame(y)
  if (M > 0) Data <- data.frame(Data, O)
  if (K > 0) Data <- data.frame(Data, X)
  Data <- data.frame(Data, Ind, Z)
  colnames(Data) <- c(yVars, oVars, xVars, "Ind", ivVars)

  # Build information set: lags of O. The constant is not part of infoVars; it
  # is added explicitly to every regressor matrix below
  infoVars <- c()
  if (P > 0) {
    for (j in seq_len(M)) {
      for (p in seq_len(P)) {
        Data[, paste0("o", j, ".l", p)] <- dplyr::lag(Data[, paste0("o", j)], p)
        infoVars <- c(infoVars, paste0("o", j, ".l", p))
      }
    }
  }
  
  intVars <- c()
  if(instrument == "int") {
    if (P > 0) {
      for (e in seq_len(E)) {
        for (p in seq_len(P)) {
          Data[, paste0("zint", e, ".l", p)] <- dplyr::lag(Data[, paste0("z", e)], p)
          intVars <- c(intVars, paste0("zint", e, ".l", p))
        }
      }
    }
  }

  # Add deterministic variables (X) without lags (they are already in data frame)
  infoVars <- c(infoVars, xVars, intVars)

  # Generate dependent variables for every horizon and outcome variable
  depVars <- c()
  for (i in seq_len(N)) {
    y_i <- Data[[paste0("y", i)]]
    for (h in seq_len(H)) {
      y_lead <- dplyr::lead(y_i, h - 1)
      Data[[paste0("y", i, ".h", h)]] <- if (cum[i] && h > 1) {
        Data[[paste0("y", i, ".h", h - 1)]] + y_lead
      } else {
        y_lead
      }
      depVars <- c(depVars, paste0("y", i, ".h", h))
    }
  }

  # --------------------------------------------------------------------------------
  # 2) Limit sample to effective sample size
  # --------------------------------------------------------------------------------
  # Missing values in Ind are neither policy event nor control days
  IndP <- Data$Ind %in% 1      # Policy event days
  IndC <- Data$Ind %in% 0      # Control days

  # Days that can be used for estimation: Policy event and control days. This excludes
  # days with missing values in Ind
  IndUse <- IndP | IndC

  # Sample for predictions: We can only compute those for event days and if
  # there are no missings in the outcome variables and the controls (y, O, X)
  smpl_pred <- IndUse & complete.cases(Data[, c(yVars, infoVars), drop = FALSE])
  Tpred <- sum(smpl_pred)

  # Sample for identification: We can only identify the impact matrix on a sample
  # for event days, if we have the instrument and if there are no missings in the
  # outcome variables and the controls. Note that we use all horizons in y (depVars)
  # to ensure that all dynamic causal effects are estimated on a common sample
  smpl_ident <- IndUse & complete.cases(Data[, c(yVars, depVars, infoVars, ivVars), drop = FALSE])
  Tident <- sum(smpl_ident)
  
  # Sample for lag length selection. Select the entire data set, not only policy events
  smpl_select <- IndUse & complete.cases(Data[, c(yVars, depVars, infoVars, ivVars), drop = FALSE])
 
  # Number of policy event and control days in the identification sample
  Tp <- sum(IndP[smpl_ident])
  Tc <- sum(IndC[smpl_ident])
  Tt <- Tp + Tc

  if (instrument == "het" && (Tp < 2 || Tc < 2)) {
    stop(
      "At least two event days (Ind == 1) and two control days (Ind == 0) ",
      "with complete observations are required.",
      call. = FALSE
    )
  }

  # The largest regression has the endogenous variables (E if recursive, one
  # otherwise), the information set and a constant as regressors
  Kmax <- (if (recursive) E else 1) + length(infoVars) + 1
  if (Tident <= Kmax) {
    stop(
      "Not enough observations: the identification sample has ", Tident,
      " complete observations (",
      if (instrument == "proxy") "policy event days" else "policy event and control days",
      ") for ", Kmax, " regressors.",
      call. = FALSE
    )
  }

  # --------------------------------------------------------------------------------
  # 3) Determine optimal lag length if information criterion is specified
  # --------------------------------------------------------------------------------
  # Determined optimal lag-length on the entire sample (potentially different
  # from identification and prediction sample)
  if(!is.null(ic) && P > 0){ 
    ic    <- .check_choice(ic, "ic", c("AIC", "BIC"))
    crit  <- numeric(P)
    Ydep  <- as.matrix(Data[smpl_select, yVars, drop = FALSE])
    
    for(p in 1:P){

      # Get correct number of lags of control variables and instruments (if internal instruments are used)
      lagVars <- paste0("o", rep(seq_len(M), each = p), ".l", rep(seq_len(p), times = M))
      if(instrument == "int") {
        lagVars <- c(lagVars, paste0("zint", rep(seq_len(E), each = p), ".l", rep(seq_len(p), times = E)))
      }
      Xctrl   <- cbind(as.matrix(Data[smpl_select, c(xVars, lagVars), drop = FALSE]), const = 1)

      res_ols <- ols_fast(Ydep, Xctrl, se = FALSE, ic = TRUE, ic_cols = NULL)

      crit[p] <- res_ols$ic[[ic]]
      
    }

    # Find minimum of the information criterion and set P accordingly
    P_max    <- P
    P_opt    <- which.min(crit)
    P        <- P_opt

    # Save new variable names for estimation
    if(instrument == "int") {
      intVars  <- c(paste0("zint", rep(seq_len(E), each = P), ".l", rep(seq_len(P), times = E)))
    } else {
      intVars  <- character(0)
    }
    infoVars <- c(paste0("o", rep(seq_len(M), each = P), ".l", rep(seq_len(P), times = M)), xVars, intVars)

    message(paste0("Optimal lag length according to ", ic, ": P = ", P_opt))
    
  }


  # --------------------------------------------------------------------------------
  # 4) Create auxiliary variables used for instruments, predictions and R2
  # --------------------------------------------------------------------------------
  if(instrument != "int") {
    # Residuals and instruments are only needed for proxy-IV and heteroskedasticity-IV
    # W = [1, O, X]; residualise outcomes and instruments on the information set
    W0 <- cbind(const = 1, as.matrix(Data[, infoVars, drop = FALSE]))

    # Residuals ui = yi - Proj[yi | 1, O, X], for i = 1,..,N on prediction sample.
    # Longer sample because we may want to do out-of-sample predictions.
    uVars <- paste0("u", seq_len(N))
    U <- matrix(NA_real_, nrow(Data), N, dimnames = list(NULL, uVars))
    U[smpl_pred, ] <- qr.resid(
      qr(W0[smpl_pred, , drop = FALSE]),
      as.matrix(Data[smpl_pred, yVars, drop = FALSE])
    )

    # Instruments zu = z - Proj[z | 1, O, X] on identification sample. Used for
    # computing R2 and constructing heteroskedasticity-based instruments
    zuVars <- paste0("zu", seq_len(E))
    Zu <- matrix(NA_real_, nrow(Data), E, dimnames = list(NULL, zuVars))
    Zu[smpl_ident, ] <- qr.resid(
      qr(W0[smpl_ident, , drop = FALSE]),
      as.matrix(Data[smpl_ident, ivVars, drop = FALSE])
    )

    # Compute SigmaP for Ind == 1 (and SigmaC for Ind == 0) on prediction sample
    # for out-of-sample predictions if instrument is not available
    SigP_pred <- cov(U[smpl_pred & IndP, , drop = FALSE])
    if (instrument == "het") {
      SigC_pred <- cov(U[smpl_pred & IndC, , drop = FALSE])
    }

    # Compute SigmaP for Ind == 1 (and SigmaC for Ind == 0) on identification
    # sample for computing in-sample R2
    SigP_ident <- cov(U[smpl_ident & IndP, , drop = FALSE])
    if (instrument == "het") {
      SigC_ident <- cov(U[smpl_ident & IndC, , drop = FALSE])
    }

    # Compute Covariance between instrument and residuals on identification sample
    # and variance of residualized instrument for computing in-sample R2. Do this only
    # for policy event days
    if (instrument == "proxy") {
      CovZu_ident <- cov(cbind(
        U[smpl_ident & IndP, seq_len(E), drop = FALSE],
        Zu[smpl_ident & IndP, , drop = FALSE]
      ))
    }
  }

  # --------------------------------------------------------------------------------
  # 5) Create instruments
  # --------------------------------------------------------------------------------
  # Nothing to do here for proxy-IV. Create heteroskedasticity-based instruments
  if (instrument == "het") {
    # Construct instrument based on Zu and overwrite instruments
    Zhet <- (IndP * Tt / Tp - IndC * Tt / Tc) * Zu
    Data[ivVars] <- Zhet
  }

  # --------------------------------------------------------------------------------
  # 6) Estimate IRFs for e = 1,...,E and h = 1,...,H
  # --------------------------------------------------------------------------------
  irf <- array(NA_real_, dim = c(H, N, E), dimnames = list(0:(H - 1), yVars, seq_len(E)))
  se  <- array(NA_real_, dim = c(H, N, E), dimnames = list(0:(H - 1), yVars, seq_len(E)))

  # Outcomes at all horizons and controls are the same for every shock dimension
  Ydep  <- as.matrix(Data[smpl_ident, depVars, drop = FALSE])
  Xctrl <- cbind(as.matrix(Data[smpl_ident, infoVars, drop = FALSE]), const = 1)

  for (e in seq_len(E)) {

    endoVar <- paste0("y", e)
    instVar <- paste0("z", e)

    # Recursive identification: add the endogenous variables and instruments of
    # the previously identified shock dimensions
    if (recursive && e > 1) {
      endoVar <- c(endoVar, paste0("y", seq_len(e - 1)))
      instVar <- c(instVar, paste0("z", seq_len(e - 1)))
    }

    # Newey-West settings only relevant if cov_type = "NW". Prewhetening and other settings
    # follow default in sandwich package
    if(instrument != "int") {

      Xreg  <- cbind(as.matrix(Data[smpl_ident, endoVar, drop = FALSE]), Xctrl)
      Zinst <- cbind(as.matrix(Data[smpl_ident, instVar, drop = FALSE]), Xctrl)
      
      iv_est <- iv_fast(Ydep, Xreg, Zinst, vcov_type = cov_type, nw_prewhite = TRUE)

      # Collect the results: coefficient on the endogenous variable of dimension e
      for (i in seq_len(N)) {
        cols <- paste0("y", i, ".h", seq_len(H))
        irf[, i, e] <- iv_est$coef[endoVar[1], cols]
        se[, i, e]  <- iv_est$se[endoVar[1], cols]
      }
    }else{

      # Internal instruments. Treat the instrument as observed shock
      Xreg  <- cbind(as.matrix(Data[smpl_ident, instVar, drop = FALSE]), Xctrl)
      
      for (i in seq_len(N)) {
        cols <- paste0("y", i, ".h", seq_len(H))
        ols_est <- ols_fast(Ydep[, cols], Xreg, se = TRUE, vcov_type = cov_type)
        irf[, i, e] <- ols_est$coef[instVar[1], ]
        se[, i, e]  <- ols_est$se[instVar[1], ]
      }
    }
  }

  # Save unit-effect impact vector (Psi1) for every shock
  Psi1 <- matrix(irf[1, , ], nrow = N, ncol = E, dimnames = list(yVars, seq_len(E)))

  # Impose user-defined normalization on the irfs
  for (e in seq_len(E)) {
    irf1ee     <- irf[1, e, e]
    irf[, , e] <- irf[, , e] / irf1ee * norm[e]
    se[, , e]  <- se[, , e] / abs(irf1ee) * abs(norm[e])
  }

  # --------------------------------------------------------------------------------
  # 7) Perform weak instrument tests
  # --------------------------------------------------------------------------------
  if (weak_test & instrument != "int") {

    # Default setting inference type. Default is EHW if HC0,...HC3
    cov_weak <- if (cov_type == "NW") "NW" else "EHW"

    weaktests <- array(NA_real_, dim = c(H_weak, N, E), dimnames = list(0:(H_weak - 1), yVars, seq_len(E)))
    weakcrits <- array(NA_real_, dim = c(H_weak, N, E), dimnames = list(0:(H_weak - 1), yVars, seq_len(E)))
    shareweak <- array(NA_real_, dim = E, dimnames = list(ivVars))

    # Controls (gweakivtest() adds the constant)
    Xweak <- as.matrix(Data[smpl_ident, infoVars, drop = FALSE])

    # Handle case with no controls (Xweak is empty) to avoid errors in gweakivtest()
    storage.mode(Xweak) <- "double"

    for (e in seq_len(E)) {
      if (recursive) {
        # System with the first e endogenous variables and instruments,
        # targeting the coefficient on variable e
        endo_e <- seq_len(e)
        target <- e
      } else {
        endo_e <- e
        target <- 1
      }
      Yweak <- as.matrix(Data[smpl_ident, yVars[endo_e], drop = FALSE])
      Zweak <- as.matrix(Data[smpl_ident, ivVars[endo_e], drop = FALSE])

      for (i in seq_len(N)) {
        # Do for every outcome

        for (h in seq_len(H_weak)) {
          # Do for every horizon specified. Skip the impact horizon if the
          # outcome is one of the endogenous regressors
          if (h > 1 || !(i %in% endo_e)) {
            weaktest <- gweakivtest(
              y = Data[smpl_ident, paste0("y", i, ".h", h)],
              Y = Yweak, X = Xweak, Z = Zweak,
              cov_type = cov_weak, target = target, crit = "abs"
            )
            weaktests[h, i, e] <- weaktest$gmin_generalized
            weakcrits[h, i, e] <- weaktest$gmin_generalized_critical_value
          }
        }
      }
      shareweak[e] <- mean(na.omit(as.vector(weaktests[, , e] - weakcrits[, , e])) < 0)
    }
  }

  # --------------------------------------------------------------------------------
  # 8) Compute predictions and R2
  # --------------------------------------------------------------------------------
  if (shock_pred & instrument != "int") {
    # Only predict shocks for the prediction sample and for policy events
    Upred <- U
    Upred[!smpl_pred | !IndP, ] <- NA

    if (instrument == "proxy") {

      # Predict shocks using linear projection. SigC is not used without
      # scaling; SigP is passed as a placeholder
      predictions <- predict_shocks(SigP_pred, SigP_pred, Psi = Psi1, ut = Upred, scale = FALSE)

      # Lower bound for R2 following BK (2026) and PMW (2022)
      R2_tilde    <- array(NA_real_, dim = E, dimnames = list(ivVars))
      psi_betaz   <- array(NA_real_, dim = E, dimnames = list(ivVars))
      R2_lower    <- array(NA_real_, dim = E, dimnames = list(ivVars))
      betaz_upper <- array(NA_real_, dim = E, dimnames = list(ivVars))

      for (e in seq_len(E)) {
        betaz_upper[e] <- sqrt(CovZu_ident[E + e, E + e])     # From PMW (2022). Square-root of variance of instrument
        psi_betaz[e]   <- CovZu_ident[e, E + e]               # From BK (2026). Consistent estimate of psi_1*betaz
        R2_tilde[e]    <- t(Psi1[, e]) %*% MASS::ginv(SigP_ident) %*% Psi1[, e]
        R2_lower[e]    <- psi_betaz[e]^2 / (betaz_upper[e]^2) * R2_tilde[e]
      }
    }
    if (instrument == "het") {

      # Predict shocks using linear projection
      predictions <- predict_shocks(SigP_pred, SigC_pred, Psi = Psi1, ut = Upred, scale = TRUE)

      # Compute R2 based on heteroskedasticity following BK (2026)
      tol <- sqrt(.Machine$double.eps)
      ginvPsi      <- MASS::ginv((t(Psi1) %*% MASS::ginv(SigC_ident, tol = tol) %*% Psi1)) %*% t(Psi1) %*% MASS::ginv(SigC_ident, tol = tol)
      #ginvPsi      <- MASS::ginv((t(Psi1) %*% Psi1)) %*% t(Psi1) 
      SigEps_tilde <- ginvPsi %*% (SigP_ident - SigC_ident) %*% t(ginvPsi)
      var_tilde    <- diag(SigEps_tilde)

      if (any(!is.finite(var_tilde)) || any(var_tilde < 0)) {
        warning(
          "Some estimated shock variances are negative (weak heteroskedasticity); ",
          "shock accuracy (R2) and unit-variance impact vector (Psi) not computed.",
          call. = FALSE
        )
        Psi <- array(NA_real_, dim = c(N, E), dimnames = list(yVars, ivVars))
        R2  <- array(NA_real_, dim = E, dimnames = list(ivVars))
      } else {
        sig_tilde <- diag(sqrt(var_tilde), nrow = E, ncol = E)
        Psi <- Psi1 %*% sig_tilde
        dimnames(Psi) <- list(yVars, ivVars)
        R2  <- array(diag(t(Psi) %*% MASS::ginv(SigP_ident) %*% Psi), dim = E, dimnames = list(ivVars))
      }
    }
  }

  # --------------------------------------------------------------------------------
  # 9) Return results
  # --------------------------------------------------------------------------------
  # Results that are always returned
  results <- list(irf = irf, se = se, Tident = Tident, Psi1 = Psi1, instrument = "proxy-IV")

  if(instrument == "int") {
    results$instrument <- "internal-IV"
  }else{
    results$SigP_ident <- SigP_ident
  }

  # Add results for hetiv
  if (instrument == "het") {
    results$SigC_ident <- SigC_ident
    results$Tp <- Tp
    results$Tc <- Tc
    results$instrument <- "heteroskedasticity-IV"
  }

  # Add results for shock predictions
  if (shock_pred & instrument != "int") {
    results$shocks    <- predictions
    results$SigP_pred <- SigP_pred
    results$Tpred     <- Tpred

    if (instrument == "proxy") {
      results$R2_lower    <- R2_lower
      results$betaz_upper <- betaz_upper
    }

    if (instrument == "het") {
      results$SigC_pred <- SigC_pred
      results$R2        <- R2
      results$Psi       <- Psi
    }
  }

  # Add results for weak-instrument tests
  if (weak_test & instrument != "int") {
    results$weaktests <- weaktests
    results$weakcrits <- weakcrits
    results$shareweak <- shareweak
  }

  # Add results optimal lag length
  if(!is.null(ic) && P > 0){
    results$P_max <- P_max
    results$P_opt <- P_opt
    results$ic    <- ic
    results$crit  <- crit
  }else{
    results$P <- P
  }

  return(results)
  }
