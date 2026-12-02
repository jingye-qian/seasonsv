# Step 1 of Algorithm 1: temperature anomaly and hot-month indicator.

#' Temperature anomaly
#'
#' Residual of a regression of monthly temperature on twelve calendar-month
#' intercepts and twelve calendar-month linear trends (step 1 of Algorithm 1).
#'
#' @param temperature Monthly temperature, consecutive months.
#' @param date Dates of the months (class \code{Date}), same length.
#' @return A list with \code{anomaly} (the residuals), \code{month} (calendar
#'   month, 1 to 12) and \code{coefficients} (the 24 regression coefficients).
#' @export
temperature_anomaly <- function(temperature, date) {
  if (!inherits(date, "Date")) stop("date must be of class Date")
  if (length(temperature) != length(date)) stop("temperature and date have different lengths")
  if (anyNA(temperature)) stop("temperature has missing values")
  mo <- as.integer(format(date, "%m"))
  yr <- as.integer(format(date, "%Y"))
  if (any(diff(yr * 12L + mo) != 1L)) stop("the months must be consecutive")
  yrs <- (yr - yr[1L]) + (mo - 1L) / 12
  yrs <- yrs - mean(yrs)
  reg <- data.frame(Temperature = as.numeric(temperature),
                    Month = factor(mo, levels = 1:12), TimeYears = yrs)
  fit <- stats::lm(Temperature ~ 0 + Month + Month:TimeYears, data = reg)
  if (anyNA(stats::coef(fit)) || stats::df.residual(fit) <= 0) {
    stop("the detrending regression is not identified")
  }
  list(anomaly = as.numeric(stats::residuals(fit)), month = mo,
       coefficients = stats::coef(fit))
}

#' Hot-month indicator
#'
#' \eqn{d_t = 1\{a_{t-1} \ge q_{m(t-1)}\}}, where \eqn{q_m} is the sample
#' quantile (type 7) of the anomaly in calendar month \eqn{m}. \eqn{d_1 = 0}
#' (not used by the model).
#'
#' @param a Temperature anomaly.
#' @param month Calendar month of each anomaly (1 to 12).
#' @param prob Quantile defining a hot month (0.90 in the paper).
#' @param reference Logical vector selecting the months used for the quantiles
#'   (default: all).
#' @return A list with \code{d} (integer 0/1) and \code{threshold} (the twelve
#'   monthly quantiles).
#' @export
hot_indicator <- function(a, month, prob = 0.90, reference = rep(TRUE, length(a))) {
  month <- as.integer(month)
  if (length(a) != length(month)) stop("a and month have different lengths")
  q <- vapply(1:12, function(m) {
    as.numeric(stats::quantile(a[reference & month == m], probs = prob, type = 7L, names = FALSE))
  }, numeric(1L))
  N <- length(a)
  d <- integer(N)
  d[2:N] <- as.integer(a[1:(N - 1L)] >= q[month[1:(N - 1L)]])
  list(d = d, threshold = q)
}
