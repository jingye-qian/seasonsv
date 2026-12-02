# Steps 4 to 6 of Algorithm 1: second-step regression, test and interval.

#' Two-step estimate of the volatility-in-mean effect (steps 4 to 6 of Algorithm 1)
#'
#' Regresses the outcome \eqn{y_t} on \eqn{\hat g_{t-1}} (the posterior mean
#' of the volatility state of the previous month, from \code{\link{fit_weather}}),
#' the controls and monthly intercepts (or one intercept) by least squares;
#' tests \eqn{\lambda = 0} with the Newey-West variance and the fixed-b
#' critical value; and gives an interval that adds the uncertainty of the
#' first step by Rubin's rules: the regression is repeated with the state
#' recomputed for \code{draws} posterior draws of the weather parameters.
#'
#' @param y Outcome \eqn{y_t}.
#' @param controls Matrix (or data frame) of the other regressors, one row per
#'   element of \code{y}, with column names (in the paper: \eqn{y_{t-1}},
#'   \eqn{a_{t-1}}, \eqn{a_{t-1}^2}, \eqn{d_t} and the lagged world food price
#'   change). \code{NULL} for none.
#' @param weather The weather fit, from \code{\link{fit_weather}}.
#' @param t_index For each element of \code{y}, the position of month \eqn{t}
#'   in the weather sample: the regressor is \code{g_mean[t_index - 1]}.
#' @param month Calendar month of each element of \code{y}, for the monthly
#'   intercepts (default: the month of \code{t_index} in the weather sample).
#' @param intercepts \code{"monthly"} (twelve intercepts) or \code{"one"}.
#' @param lag Newey-West lag (Bartlett kernel).
#' @param draws Number of posterior draws of the weather parameters for the
#'   interval.
#' @param level Level of the interval.
#' @param seed Seed for the choice of the draws (\code{NULL}: not set).
#' @param regressor \code{"smoothed"} (the posterior mean given all months, as in
#'   Algorithm 1) or \code{"filtered"} (given the months up to \eqn{t-1} only;
#'   see \code{\link{filter_g}}): then the regressor is the mean of the filtered
#'   states over the draws, and each draw uses its own filtered state.
#' @param particles Number of particles of the filter (\code{"filtered"} only).
#' @param filter_seed Seed of the particle filter (\code{"filtered"} only).
#' @return An object of class \code{seasonsv_twostep}: \code{lambda}, a
#'   one-row data frame with the estimate per unit of \eqn{g} and per standard
#'   deviation of \eqn{g}, the Newey-West standard error and t statistic, the
#'   fixed-b critical values and tests, and the interval; \code{coefficients},
#'   all coefficients with Newey-West standard errors; \code{lambda_draws},
#'   the estimates for the posterior draws; and \code{g}, the state used as
#'   regressor (smoothed or filtered).
#' @examples
#' \donttest{
#' # A made-up example: monthly temperature for 1979-2025 whose variance is
#' # larger in winter, and an outcome for 2000-2025 that does not depend on
#' # the temperature (so lambda should be close to 0). Any monthly temperature
#' # series and any outcome can be used in the same way.
#' set.seed(1)
#' date <- seq(as.Date("1979-01-01"), by = "month", length.out = 564)
#' m <- rep_len(1:12, 564)
#' temperature <- 10 - 8 * cos(2 * pi * m / 12) + 0.002 * (1:564) +
#'   rnorm(564, sd = 1.5 + 0.5 * cos(2 * pi * m / 12))
#' an <- temperature_anomaly(temperature, date)           # step 1
#' h <- hot_indicator(an$anomaly, an$month, 0.90)
#' wf <- fit_weather(an$anomaly, an$month, h$d, seed = 1)  # steps 2-3 (Stan, a few minutes)
#' wf
#' tt <- 253:564               # position of each outcome month (2000-2025) in the temperature series
#' y <- 0.2 + rnorm(length(tt), sd = 0.5)
#' two_step(y, NULL, wf, tt, seed = 1)                     # steps 4-6
#' }
#' @export
two_step <- function(y, controls = NULL, weather, t_index, month = NULL,
                     intercepts = c("monthly", "one"), lag = 12L, draws = 100L,
                     level = 0.90, seed = NULL, regressor = c("smoothed", "filtered"),
                     particles = 2000L, filter_seed = NULL) {
  if (!inherits(weather, "seasonsv_weather")) stop("weather must come from fit_weather()")
  intercepts <- match.arg(intercepts)
  regressor <- match.arg(regressor)
  y <- as.numeric(y)
  n0 <- length(y)
  t_index <- as.integer(t_index)
  if (length(t_index) != n0) stop("t_index must have one element per element of y")
  if (any(t_index < 2L | t_index > length(weather$g_mean))) stop("t_index outside 2..", length(weather$g_mean))
  if (is.null(month)) month <- weather$month[t_index]
  month <- as.integer(month)
  if (!is.null(controls)) {
    controls <- as.matrix(controls)
    if (nrow(controls) != n0) stop("controls must have one row per element of y")
    if (is.null(colnames(controls))) colnames(controls) <- paste0("x", seq_len(ncol(controls)))
  }
  keep <- is.finite(y) & !is.na(month)
  if (!is.null(controls)) keep <- keep & apply(is.finite(controls), 1, all)
  prev <- t_index - 1L
  make_X <- function(g) {
    D <- if (intercepts == "monthly") {
      m <- outer(month, 1:12, "==") * 1
      colnames(m) <- sprintf("c[%d]", 1:12)
      m
    } else matrix(1, n0, 1, dimnames = list(NULL, "c"))
    X <- cbind(D, controls, lambda = g[prev])
    X[keep, , drop = FALSE]
  }
  yk <- y[keep]
  # posterior draws of the weather parameters for the interval
  if (!is.null(seed)) set.seed(seed)
  idx <- sort(sample.int(nrow(weather$par), min(draws, nrow(weather$par))))
  if (regressor == "smoothed") {
    Gc <- conditional_g(weather$g_mean, weather$cond, weather$par[idx, , drop = FALSE])
    g_point <- weather$g_mean
  } else {
    if (!is.null(filter_seed)) set.seed(filter_seed)
    Gc <- pf_filter_g(weather$a, weather$d, weather$month, weather$par[idx, , drop = FALSE], as.integer(particles))
    g_point <- colMeans(Gc)
  }
  X <- make_X(g_point)
  fit <- ols_hac(yk, X, lag)
  se <- sqrt(diag(fit$V_hac))
  coefficients <- data.frame(Parameter = names(fit$b), Estimate = fit$b, SE_HAC = se,
                             t_HAC = fit$b / se, p_HAC = 2 * stats::pt(-abs(fit$b / se), fit$df),
                             row.names = NULL)

  # interval: the same regression for posterior draws of the weather parameters
  lam_m <- vapply(seq_along(idx), function(m) ols_hac(yk, make_X(Gc[m, ]), 0L)$b[["lambda"]], numeric(1))
  M <- length(idx)
  sg_m <- weather$sigma_g[idx]
  sg_bar <- mean(weather$sigma_g)
  est <- fit$b[["lambda"]]
  v_hac <- fit$V_hac["lambda", "lambda"]
  rb <- rubin_combine(lam_m, rep(v_hac, M), fit$df)
  v_rub <- v_hac + (1 + 1 / M) * rb$B
  rs <- rubin_combine(lam_m * sg_m, rep(v_hac * sg_bar^2, M), fit$df)
  v_rub_std <- v_hac * sg_bar^2 + (1 + 1 / M) * rs$B
  q <- function(df) stats::qt(1 - (1 - level) / 2, df)
  cv10 <- fixedb_cv(lag, fit$n, 0.10)
  cv5 <- fixedb_cv(lag, fit$n, 0.05)
  lambda <- data.frame(
    N = fit$n, Estimate = est, SE_HAC = sqrt(v_hac), t_HAC = est / sqrt(v_hac),
    p_HAC = 2 * stats::pt(-abs(est / sqrt(v_hac)), fit$df),
    b_FixedB = (lag + 1) / fit$n, CV10_FixedB = cv10, CV5_FixedB = cv5,
    Reject10_FixedB = abs(est / sqrt(v_hac)) > cv10, Reject5_FixedB = abs(est / sqrt(v_hac)) > cv5,
    SE_Rubin = sqrt(v_rub), DF_Rubin = rb$df,
    Lower_Rubin = est - q(rb$df) * sqrt(v_rub), Upper_Rubin = est + q(rb$df) * sqrt(v_rub),
    SigmaG = sg_bar, Estimate_perSD = est * sg_bar, SE_Rubin_perSD = sqrt(v_rub_std),
    DF_Rubin_perSD = rs$df,
    Lower_perSD = est * sg_bar - q(rs$df) * sqrt(v_rub_std),
    Upper_perSD = est * sg_bar + q(rs$df) * sqrt(v_rub_std),
    FracFirstStep = (1 + 1 / M) * rs$B / v_rub_std,
    Level = level, Draws = M, Lag = lag, Regressor = regressor)
  structure(list(lambda = lambda, coefficients = coefficients, lambda_draws = lam_m,
                 draw_index = idx, g = g_point, fit = fit),
            class = "seasonsv_twostep")
}

#' @export
print.seasonsv_twostep <- function(x, ...) {
  l <- x$lambda
  cat(sprintf("lambda = %.4f per unit of g, %.4f per sd of g (n = %d, %s state)\n",
              l$Estimate, l$Estimate_perSD, l$N, l$Regressor))
  cat(sprintf("Test of lambda = 0: t = %.3f (Newey-West, lag %d); fixed-b critical value %.3f at 10%%: %s\n",
              l$t_HAC, l$Lag, l$CV10_FixedB,
              if (l$Reject10_FixedB) "reject" else "do not reject"))
  cat(sprintf("%g%% interval (Rubin, %d draws): per unit [%.4f, %.4f]; per sd [%.4f, %.4f]\n",
              100 * l$Level, l$Draws, l$Lower_Rubin, l$Upper_Rubin, l$Lower_perSD, l$Upper_perSD))
  invisible(x)
}
