# Filtered variant of step 3: the volatility state given the anomalies up to t only.

# Bootstrap particle filter for draws of the weather parameters: row m holds
# E[g_t | a_1, ..., a_t] for the parameters in row m of P (Q particles). The
# same code as application/R/17_filtered_g.R and montecarlo_main/functions_checks.R.
pf_filter_g <- function(a, d, month, P, Q) {
  N <- length(a)
  M <- nrow(P)
  phi <- P[, "phi"]; th <- P[, "theta"]; h <- P[, "h"]
  mu1 <- P[, "mu1"]; se <- P[, "sigma_eta"]
  S <- matrix(0, M, 12)
  if (all(c("rho[1]", "rho[2]", "alpha[1]", "alpha[2]") %in% colnames(P))) {
    for (m in 1:12) {
      S[, m] <- P[, "rho[1]"] * cos(2 * pi * m / 12) + P[, "alpha[1]"] * sin(2 * pi * m / 12) +
        P[, "rho[2]"] * cos(4 * pi * m / 12) + P[, "alpha[2]"] * sin(4 * pi * m / 12)
    }
  }
  out <- matrix(NA_real_, M, N)
  min_ess <- rep(Inf, M)
  sd0 <- se / sqrt(pmax((1 - th) * (1 + th), 1e-12))
  G <- h + sd0 * matrix(stats::rnorm(M * Q), M, Q)
  out[, 1] <- h
  rows <- seq_len(M)
  lo <- rep((rows - 1L) * Q + 1L, each = Q)
  hi <- rep(rows * Q, each = Q)
  start <- rep(rows - 1, each = Q)
  jj <- rep(seq_len(Q) - 1, M)
  for (t in 2:N) {
    G <- (1 - th) * h + mu1 * d[t] + th * G + se * matrix(stats::rnorm(M * Q), M, Q)
    lv <- S[, month[t]] + G
    r2 <- (a[t] - phi * a[t - 1])^2
    L <- -0.5 * (lv + r2 * exp(-lv))
    L <- L - L[cbind(rows, max.col(L, ties.method = "first"))]
    W <- exp(L)
    W <- W / rowSums(W)
    out[, t] <- rowSums(W * G)
    min_ess <- pmin(min_ess, 1 / rowSums(W^2))
    cw <- cumsum(as.vector(t(W)))
    pos <- start + (jj + rep(stats::runif(M), each = Q)) / Q
    idx <- findInterval(pos, cw) + 1L
    idx <- pmin(pmax(idx, lo), hi)
    G <- matrix(as.vector(t(G))[idx], M, Q, byrow = TRUE)
  }
  if (any(!is.finite(out))) stop("Non-finite particle filter output")
  attr(out, "min_ess") <- min_ess
  out
}

#' Filtered volatility state
#'
#' The filtered posterior mean of the volatility state,
#' \eqn{E[g_t \mid a_1, \dots, a_t]}, from a bootstrap particle filter run for
#' posterior draws of the weather parameters (the parameters and the hot-month
#' indicator are those of the full-sample fit). Unlike the smoothed mean
#' (\code{g_mean} of \code{\link{fit_weather}}), it does not use later
#' anomalies, so it is the regressor to prefer when the current value of the
#' series can affect the outcome. \code{\link{two_step}} uses it with
#' \code{regressor = "filtered"}.
#'
#' @param weather The weather fit, from \code{\link{fit_weather}}.
#' @param draws Number of posterior draws of the weather parameters (100 in the paper).
#' @param particles Number of particles for each draw (2000 in the paper).
#' @param seed Seed for the choice of the draws (\code{NULL}: not set); with the
#'   same seed, the draws are those of \code{\link{two_step}}.
#' @param filter_seed Seed of the particle filter (\code{NULL}: not set).
#' @return A list with \code{g} (the filtered state: the mean over the draws),
#'   \code{draws} (one row of filtered means per draw), \code{draw_index} and
#'   \code{min_ess} (the smallest effective number of particles, by draw).
#' @export
filter_g <- function(weather, draws = 100L, particles = 2000L, seed = NULL, filter_seed = NULL) {
  if (!inherits(weather, "seasonsv_weather")) stop("weather must come from fit_weather()")
  if (!is.null(seed)) set.seed(seed)
  idx <- sort(sample.int(nrow(weather$par), min(draws, nrow(weather$par))))
  if (!is.null(filter_seed)) set.seed(filter_seed)
  G <- pf_filter_g(weather$a, weather$d, weather$month, weather$par[idx, , drop = FALSE], as.integer(particles))
  list(g = colMeans(G), draws = G, draw_index = idx, min_ess = attr(G, "min_ess"))
}
