# Anomaly standardized by calendar month (the "standardized" specification).

#' Anomaly standardized by calendar month
#'
#' Divides the anomaly by its standard deviation in each calendar month (sample
#' standard deviation, divisor \eqn{n - 1}). In the paper, the "standardized"
#' specification fits the standard model (\code{seasonal = FALSE} in
#' \code{\link{fit_weather}}) to this anomaly. The hot-month indicator does
#' not change, because the monthly quantiles are divided by the same values.
#'
#' @param a Temperature anomaly, from \code{\link{temperature_anomaly}}.
#' @param month Calendar month of each anomaly (1 to 12).
#' @return A list with \code{anomaly} (the standardized anomaly) and \code{sd}
#'   (the twelve monthly standard deviations).
#' @examples
#' a <- rnorm(120, sd = rep(c(2, 1), each = 6, times = 10))
#' s <- standardize_anomaly(a, rep_len(1:12, 120))
#' tapply(s$anomaly, rep_len(1:12, 120), sd)   # all 1
#' @export
standardize_anomaly <- function(a, month) {
  month <- as.integer(month)
  if (length(a) != length(month)) stop("a and month have different lengths")
  if (!all(1:12 %in% month)) stop("every calendar month must appear")
  sds <- vapply(1:12, function(m) stats::sd(a[month == m]), numeric(1))
  if (any(!is.finite(sds) | sds <= 0)) stop("a calendar month has no variation")
  list(anomaly = as.numeric(a) / sds[month], sd = sds)
}
