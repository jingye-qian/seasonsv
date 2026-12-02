# Internal functions. The same code as R/00_functions.R of the application in
# the replication package, so the package gives the estimates of the paper.

# OLS with classical and Newey-West (Bartlett kernel) covariance.
ols_hac <- function(y, X, lag) {
  n <- nrow(X)
  k <- ncol(X)
  XtX_inv <- chol2inv(chol(crossprod(X)))
  b <- drop(XtX_inv %*% crossprod(X, y))
  names(b) <- colnames(X)
  e <- drop(y - X %*% b)
  V_ols <- sum(e^2) / (n - k) * XtX_inv
  U <- X * e
  S <- crossprod(U)
  if (lag > 0) {
    for (l in seq_len(min(lag, n - 1L))) {
      G <- crossprod(U[(l + 1):n, , drop = FALSE], U[1:(n - l), , drop = FALSE])
      S <- S + (1 - l / (lag + 1)) * (G + t(G))
    }
  }
  V_hac <- XtX_inv %*% S %*% XtX_inv * n / (n - k)
  dimnames(V_hac) <- dimnames(V_ols) <- list(colnames(X), colnames(X))
  list(b = b, V_ols = V_ols, V_hac = V_hac, df = n - k, n = n,
       sigma = sqrt(sum(e^2) / (n - k)), XtX_inv = XtX_inv, e = e)
}

# Rubin's rules with the Barnard-Rubin (1999) small-sample degrees of freedom.
rubin_combine <- function(est, var_within, df_complete) {
  M <- length(est)
  qbar <- mean(est)
  W <- mean(var_within)
  B <- if (M > 1L) stats::var(est) else 0
  Tv <- W + (1 + 1 / M) * B
  if (M < 2L || B <= 0) {
    df <- df_complete
  } else {
    lam <- (1 + 1 / M) * B / Tv
    df_old <- (M - 1) / lam^2
    df_obs <- (df_complete + 1) / (df_complete + 3) * df_complete * (1 - lam)
    df <- 1 / (1 / df_old + 1 / df_obs)
  }
  list(est = qbar, se = sqrt(Tv), df = df, W = W, B = B,
       frac_missing = if (Tv > 0) (1 + 1 / M) * B / Tv else 0)
}

# E[g | a, weather parameters] by a linear projection of the Stan draws of g on
# transformed weather parameters (Section S1). Used for the between-draw
# variance of the interval.
theta_features <- function(par) {
  f <- cbind(theta = atanh(pmin(pmax(par[, "theta"], -0.999), 0.999)),
             h = par[, "h"], mu1 = par[, "mu1"],
             log_sigma_eta = log(par[, "sigma_eta"]), phi = par[, "phi"])
  four <- c("rho[1]", "rho[2]", "alpha[1]", "alpha[2]")
  if (all(four %in% colnames(par))) f <- cbind(f, par[, four, drop = FALSE])
  f
}
conditional_projection <- function(par, G, g_mean) {
  F <- theta_features(par)
  f_bar <- colMeans(F)
  Fc <- sweep(F, 2, f_bar)
  Gc <- sweep(G, 2, g_mean)
  B <- solve(crossprod(Fc), crossprod(Fc, Gc))
  r2 <- colSums((Fc %*% B)^2) / pmax(colSums(Gc^2), 1e-300)
  list(B = B, f_bar = f_bar, r2 = r2)
}
conditional_g <- function(g_mean, cond, par) {
  F <- sweep(theta_features(par), 2, cond$f_bar)
  matrix(g_mean, nrow(par), length(g_mean), byrow = TRUE) + F %*% cond$B
}

# A posterior draws_matrix as a base R matrix.
plain_matrix <- function(x) {
  matrix(as.numeric(x), nrow(x), ncol(x), dimnames = list(NULL, colnames(x)))
}

# Seasonal log-variance s_m for each draw (rows) and month (columns).
seasonal_matrix <- function(par, month) {
  if (!all(c("rho[1]", "rho[2]", "alpha[1]", "alpha[2]") %in% colnames(par))) {
    return(matrix(0, nrow(par), length(month)))
  }
  col <- function(v) as.numeric(par[, v])
  col("rho[1]") %o% cos(2 * pi * month / 12) +
    col("alpha[1]") %o% sin(2 * pi * month / 12) +
    col("rho[2]") %o% cos(4 * pi * month / 12) +
    col("alpha[2]") %o% sin(4 * pi * month / 12)
}

# Fixed-b critical values (Kiefer and Vogelsang 2005, Table I, Bartlett kernel),
# linearly interpolated in b = (lag + 1) / n.
kv_b <- seq(0.02, 1, by = 0.02)
kv_q95 <- c(
    1.690, 1.731, 1.772, 1.813, 1.861, 1.902, 1.944, 1.988, 2.030, 2.081,
    2.124, 2.179, 2.222, 2.274, 2.324, 2.367, 2.412, 2.459, 2.505, 2.556,
    2.601, 2.651, 2.696, 2.739, 2.781, 2.828, 2.872, 2.913, 2.956, 3.007,
    3.048, 3.082, 3.124, 3.162, 3.198, 3.245, 3.291, 3.330, 3.367, 3.408,
    3.444, 3.494, 3.537, 3.579, 3.616, 3.654, 3.692, 3.727, 3.764, 3.764)
kv_q975 <- c(
    2.018, 2.072, 2.125, 2.179, 2.235, 2.296, 2.355, 2.417, 2.481, 2.553,
    2.617, 2.678, 2.736, 2.805, 2.878, 2.930, 2.999, 3.067, 3.129, 3.192,
    3.253, 3.318, 3.382, 3.447, 3.514, 3.567, 3.636, 3.684, 3.740, 3.783,
    3.834, 3.880, 3.934, 3.995, 4.054, 4.101, 4.153, 4.208, 4.260, 4.312,
    4.367, 4.417, 4.470, 4.524, 4.568, 4.617, 4.664, 4.713, 4.764, 4.771)

#' Fixed-b critical value of the Newey-West t test
#'
#' Two-sided critical value of the t statistic with the Newey-West (Bartlett)
#' variance under fixed-b asymptotics (Kiefer and Vogelsang 2005, Table I),
#' interpolated linearly in \eqn{b = (lag + 1) / n}.
#'
#' @param lag Newey-West lag.
#' @param n Number of observations.
#' @param alpha Level of the test: 0.10 or 0.05.
#' @return The critical value.
#' @examples
#' fixedb_cv(12, 311, 0.10)   # 1.735
#' @export
fixedb_cv <- function(lag, n, alpha = 0.10) {
  b <- (lag + 1) / n
  if (b < 0.02) warning("b = ", round(b, 4), " is below the Table I grid; using b = 0.02")
  b <- min(max(b, 0.02), 1)
  q <- switch(sprintf("%.2f", alpha), "0.10" = kv_q95, "0.05" = kv_q975,
              stop("fixed-b: alpha must be 0.10 or 0.05"))
  stats::approx(kv_b, q, xout = b)$y
}
