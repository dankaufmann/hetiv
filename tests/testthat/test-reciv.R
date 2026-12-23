# Tests for iv_fast() and reciv()

make_reciv_data <- function(Tobs = 400, H = 4, seed = 7) {
  Phi <- array(0.3 * diag(3), c(3, 3, 1))
  d <- simulatedata(
    Phi = Phi, SigE = 1, PsiE = matrix(c(1, 0.5, -0.3), 3), PsiR = diag(3),
    Nobs = Tobs, Nbin = 50, N = 3, R = 3, E = 1, Nevn = 10, P = 1,
    eDist = 0, seed = seed
  )
  Ind <- as.integer(d$IndE[, 1])
  # No event in the last H observations, so that the common sample of reciv()
  # equals the horizon-specific samples of proxyiv()
  Ind[(Tobs - H):Tobs] <- 0L
  set.seed(42)
  Z <- d$eE + rnorm(Tobs)
  Z[Ind == 0] <- NA
  list(y = d$y, Ind = Ind, Z = Z, H = H)
}

make_iv_data <- function(n = 200) {
  set.seed(42)
  z <- rnorm(n)
  w <- rnorm(n)
  x <- 0.8 * z + 0.3 * w + rnorm(n)
  list(
    Y = cbind(a = x + w + rnorm(n), b = 0.5 * x - w + rnorm(n) * abs(z)),
    X = cbind(x = x, w = w, const = 1),
    Zmat = cbind(z = z, w = w, const = 1),
    x = x, w = w, z = z
  )
}

test_that("iv_fast reproduces ivreg coefficients and sandwich standard errors", {
  d <- make_iv_data()
  for (j in 1:2) {
    yj <- d$Y[, j]
    mod <- ivreg::ivreg(yj ~ x + w | z + w, data = data.frame(yj = yj, x = d$x, w = d$w, z = d$z))
    for (type in c("HC0", "HC1", "HC2", "HC3")) {
      fit <- iv_fast(d$Y, d$X, d$Zmat, vcov_type = type)
      expect_equal(unname(fit$coef[c("const", "x", "w"), j]), unname(coef(mod)))
      expect_equal(
        unname(fit$se[c("const", "x", "w"), j]),
        unname(sqrt(diag(sandwich::vcovHC(mod, type = type))))
      )
    }
    for (pw in c(TRUE, FALSE)) {
      fit <- iv_fast(d$Y, d$X, d$Zmat, vcov_type = "NW", nw_prewhite = pw)
      expect_equal(
        unname(fit$se[c("const", "x", "w"), j]),
        unname(sqrt(diag(sandwich::NeweyWest(mod, prewhite = pw, adjust = TRUE))))
      )
    }
    fit <- iv_fast(d$Y, d$X, d$Zmat, vcov_type = "NW", nw_lag = 3, nw_prewhite = FALSE)
    expect_equal(
      unname(fit$se[c("const", "x", "w"), j]),
      unname(sqrt(diag(sandwich::NeweyWest(mod, lag = 3, prewhite = FALSE, adjust = TRUE))))
    )
  }
})

test_that("iv_fast returns labelled matrices and accepts a vector outcome", {
  d <- make_iv_data()
  fit <- iv_fast(d$Y, d$X, d$Zmat)
  expect_equal(dimnames(fit$coef), list(c("x", "w", "const"), c("a", "b")))
  expect_equal(dimnames(fit$se), dimnames(fit$coef))
  fit1 <- iv_fast(d$Y[, 1], d$X, d$Zmat)
  expect_equal(colnames(fit1$coef), "y1")
  expect_equal(unname(fit1$coef[, 1]), unname(fit$coef[, 1]))
})

test_that("iv_fast checks its inputs", {
  d <- make_iv_data()
  Yna <- d$Y
  Yna[1, 1] <- NA
  expect_error(iv_fast(Yna, d$X, d$Zmat), "Y must not contain missing values")
  expect_error(iv_fast(d$Y, d$X[-1, ], d$Zmat), "X must have 200 rows")
  expect_error(iv_fast(d$Y, d$X, d$Zmat[-1, ]), "Zmat must have 200 rows")
  expect_error(iv_fast(d$Y, unname(d$X), d$Zmat), "column names")
  expect_error(iv_fast(d$Y, d$X, d$Zmat[, 2:3]), "order condition")
  expect_error(iv_fast(d$Y, d$X, d$Zmat, vcov_type = "HC4"), "vcov_type must be one of")
  expect_error(iv_fast(d$Y, d$X, d$Zmat, vcov_type = "NW", nw_lag = -1), "nw_lag")
  expect_error(iv_fast(d$Y, d$X, d$Zmat, nw_prewhite = NA), "nw_prewhite")
  expect_error(iv_fast(matrix("a", 200, 1), d$X, d$Zmat), "Y must be numeric")
  # Excluded instrument missing from Zmat: order condition holds, rank fails
  Zbad <- cbind(w = d$w, w2 = 2 * d$w, const = 1)
  expect_error(iv_fast(d$Y, d$X, Zbad), "rank deficient")
})

test_that("reciv with proxies reproduces proxyiv on the event-day sample", {
  d <- make_reciv_data()
  for (ct in c("HC3", "NW")) {
    a <- reciv(d$y, O = d$y, Z = d$Z, instrument = "proxy", Ind = d$Ind, P = 2, H = d$H,
      cov_type = ct, weak_test = FALSE)
    b <- suppressWarnings(proxyiv(d$y, O = d$y, Z = d$Z, Ind = d$Ind, P = 2,
      H = d$H, cov_type = ct))
    expect_equal(unname(a$irf), unname(b$irf))
    expect_equal(unname(a$se), unname(b$se))
  }
})

test_that("reciv with heteroskedasticity reproduces hetiv on impact", {
  d <- make_reciv_data()
  a <- reciv(d$y, O = d$y, Z = d$y[, 1], Ind = d$Ind, P = 2, H = 1,
    instrument = "het", weak_test = FALSE)
  b <- suppressWarnings(hetiv(d$y, O = d$y, Ind = d$Ind, P = 2, H = 1))
  expect_equal(unname(a$irf), unname(b$irf))
  expect_equal(unname(a$se), unname(b$se))
  expect_equal(a$instrument, "heteroskedasticity-IV")
  expect_equal(a$Tp + a$Tc, a$Tident)
})

test_that("reciv returns the documented elements", {
  d <- make_reciv_data()
  r <- reciv(d$y, O = d$y, Z = d$Z, instrument = "proxy", Ind = d$Ind, P = 1, H = d$H, shock_pred = TRUE, weak_test = TRUE, H_weak = 2)
  expect_equal(dim(r$irf), c(d$H, 3, 1))
  expect_equal(dimnames(r$irf)[[1]], as.character(0:(d$H - 1)))
  expect_equal(dim(r$Psi1), c(3, 1))
  expect_equal(unname(r$Psi1[1, 1]), 1)
  expect_equal(dim(r$shocks), c(nrow(d$y), 1))
  expect_true(all(is.na(r$shocks[d$Ind == 0, 1])))
  expect_equal(dim(r$weaktests), c(2, 3, 1))
  expect_true(is.na(r$weaktests[1, 1, 1]))
  expect_false(anyNA(r$weaktests[2, , 1]))
  expect_length(r$R2_lower, 1)
  expect_true(r$R2_lower >= 0 && r$R2_lower <= 1)
  expect_equal(r$instrument, "proxy-IV")

  h <- reciv(d$y, O = d$y, Z = d$y[, 1], Ind = d$Ind, P = 1, H = d$H,
    instrument = "het", shock_pred = TRUE, weak_test = FALSE)
  expect_true(all(c("SigC_ident", "Tp", "Tc", "SigC_pred", "R2", "Psi") %in% names(h)))
  expect_length(h$R2, 1)
  expect_equal(dim(h$Psi), c(3, 1))
})

test_that("reciv handles defaults and options that failed before", {
  d <- make_reciv_data()
  # Scalar cum and norm with several variables and shock dimensions
  Z2 <- cbind(d$Z, d$Z + d$y[, 2])
  r <- reciv(d$y, O = d$y, Z = Z2, instrument = "proxy", Ind = d$Ind, E = 2, recursive = TRUE,
    H = 3, shock_pred = TRUE, weak_test = FALSE)
  expect_equal(dim(r$irf), c(3, 3, 2))
  expect_equal(unname(r$irf[1, 1, 2]), 0)
  expect_length(r$R2_lower, 2)

  # Normalization and cumulation
  a <- reciv(d$y, O = d$y, Z = d$Z, instrument = "proxy", Ind = d$Ind, H = 3, weak_test = FALSE)
  b <- reciv(d$y, O = d$y, Z = d$Z, instrument = "proxy", Ind = d$Ind, H = 3, norm = -2,
    cum = c(FALSE, TRUE, FALSE), weak_test = FALSE)
  expect_equal(b$irf[, 1, 1], -2 * a$irf[, 1, 1])
  expect_equal(b$se[, 1, 1], 2 * a$se[, 1, 1])
  expect_equal(b$Psi1, a$Psi1)
  expect_false(isTRUE(all.equal(b$irf[3, 2, 1], -2 * a$irf[3, 2, 1])))

  # No shock prediction, no lags, no information set
  r <- reciv(d$y, Z = d$y[, 1], Ind = d$Ind, P = 0, H = 3, instrument = "het",
    shock_pred = FALSE, weak_test = FALSE)
  expect_false("shocks" %in% names(r))
  expect_equal(dim(r$SigP_ident), c(3, 3))

  # One outcome variable, deterministic variable, H_weak larger than H
  r <- reciv(d$y[, 1, drop = FALSE], O = d$y, Z = d$Z, instrument = "proxy", X = seq_len(nrow(d$y)),
    Ind = d$Ind, P = 1, H = 3, weak_test = TRUE, H_weak = 5)
  expect_equal(dim(r$weaktests), c(3, 1, 1))

  # Missing values in Ind are excluded like contaminated days
  IndNA <- d$Ind
  IndNA[which(d$Ind == 0)[1:5]] <- NA
  Ind2 <- replace(IndNA, is.na(IndNA), 2L)
  a <- reciv(d$y, O = d$y, Z = d$y[, 1], Ind = IndNA, H = 3, instrument = "het", weak_test = FALSE)
  b <- reciv(d$y, O = d$y, Z = d$y[, 1], Ind = Ind2, H = 3, instrument = "het", weak_test = FALSE)
  expect_equal(a$irf, b$irf)
})

test_that("reciv checks its inputs", {
  d <- make_reciv_data()
  f <- function(...) {
    args <- utils::modifyList(
      list(y = d$y, O = d$y, Z = d$Z, Ind = d$Ind, P = 1, H = 3, weak_test = FALSE, instrument = "proxy"),
      list(...)
    )
    do.call(reciv, args)
  }
  expect_error(reciv(d$y, O = d$y, Ind = d$Ind, instrument = "proxy"), "Z must be supplied")
  expect_error(reciv(d$y, O = d$y, Z = d$Z, instrument = "proxy"), "Ind must be supplied")
  expect_error(f(Z = cbind(d$Z, d$Z)), "Z must have E columns")
  expect_error(f(Z = d$Z[-1]), "Z must have 400 rows")
  expect_error(f(E = 4), "E cannot exceed")
  expect_error(f(P = -1), "P must be an integer")
  expect_error(f(H = 0), "H must be an integer")
  expect_error(f(H = 400), "Not enough observations")
  expect_error(f(instrument = "ols"), "instrument must be one of")
  expect_error(f(cov_type = "HAC"), "cov_type must be one of")
  expect_error(f(recursive = NA), "recursive must be TRUE or FALSE")
  expect_error(f(shock_pred = "yes"), "shock_pred must be TRUE or FALSE")
  expect_error(f(norm = c(1, 2)), "norm must be")
  expect_error(f(cum = c(TRUE, FALSE)), "cum must be")
  expect_error(f(Ind = d$Ind[-1]), "same length")
  expect_error(f(Ind = replace(d$Ind, 1, 3L)), "Ind must contain only")
  expect_error(f(X = matrix(1, 3, 1)), "X must have 400 rows")
  expect_error(f(weak_test = TRUE, H_weak = 0), "H_weak must be an integer")
  # expect_error(f(Ind = rep(0L, 400)), "identification sample has 0")
  expect_error(f(instrument = "het", Z = d$y[, 1], Ind = rep(1L, 400)), "two control days")
  expect_warning(f(O = NULL), "Setting O = y")
 
})
