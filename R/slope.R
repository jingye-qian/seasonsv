# Check of the seasonal correction: slope of the corrected state on the uncorrected one.

#' Slope of the corrected state on the uncorrected one
#'
#' The partial slope \eqn{b} of the state of the seasonal model,
#' \eqn{\hat g_{t-1}}, on the state of the standard model, \eqn{\hat h_{t-1}},
#' given the other regressors of the second step (the controls and the
#' intercepts), in the months of the regression of \code{\link{two_step}}. If
#' the outcome responds to \eqn{\hat g_{t-1}} with slope \eqn{\lambda}, the
#' standard model estimates about \eqn{b\lambda}; a slope well below 1
#' indicates that the standard state mixes in the seasonal pattern of the
#' variance. The two fits must use the same anomaly.
#'
#' @param seasonal The fit of the seasonal model (\code{fit_weather(..., seasonal = TRUE)}).
#' @param standard The fit of the standard model (\code{fit_weather(..., seasonal = FALSE)}).
#' @inheritParams two_step
#' @return A named vector: \code{b} (the partial slope), \code{partial_correlation}
#'   and \code{n} (the number of months).
#' @export
state_slope <- function(seasonal, standard, y, controls = NULL, t_index, month = NULL,
                        intercepts = c("monthly", "one")) {
  if (!inherits(seasonal, "seasonsv_weather") || !inherits(standard, "seasonsv_weather"))
    stop("seasonal and standard must come from fit_weather()")
  if (!isTRUE(seasonal$seasonal) || isTRUE(standard$seasonal))
    stop("seasonal must be a seasonal fit and standard a fit with seasonal = FALSE")
  if (length(seasonal$a) != length(standard$a) || max(abs(seasonal$a - standard$a)) > 1e-10)
    stop("the two fits must use the same anomaly")
  intercepts <- match.arg(intercepts)
  y <- as.numeric(y)
  n0 <- length(y)
  t_index <- as.integer(t_index)
  if (length(t_index) != n0) stop("t_index must have one element per element of y")
  if (any(t_index < 2L | t_index > length(seasonal$g_mean))) stop("t_index outside 2..", length(seasonal$g_mean))
  if (is.null(month)) month <- seasonal$month[t_index]
  month <- as.integer(month)
  if (!is.null(controls)) {
    controls <- as.matrix(controls)
    if (nrow(controls) != n0) stop("controls must have one row per element of y")
  }
  keep <- is.finite(y) & !is.na(month)
  if (!is.null(controls)) keep <- keep & apply(is.finite(controls), 1, all)
  D <- if (intercepts == "monthly") outer(month, 1:12, "==") * 1 else matrix(1, n0, 1)
  B <- cbind(D, controls)[keep, , drop = FALSE]
  prev <- t_index[keep] - 1L
  q <- qr(B)
  rg <- qr.resid(q, seasonal$g_mean[prev])
  rh <- qr.resid(q, standard$g_mean[prev])
  c(b = sum(rh * rg) / sum(rh^2), partial_correlation = stats::cor(rh, rg), n = sum(keep))
}
