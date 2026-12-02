\name{two_step}
\alias{two_step}
\title{Two-step estimate of the volatility-in-mean effect (steps 4 to 6 of Algorithm 1)}
\usage{
two_step(y, controls = NULL, weather, t_index, month = NULL, intercepts = c("monthly", "one"), lag = 12L, draws = 100L, level = 0.90, seed = NULL, regressor = c("smoothed", "filtered"), particles = 2000L, filter_seed = NULL)
}
\arguments{
\item{y}{Outcome \eqn{y_t}.}
\item{controls}{Matrix (or data frame) of the other regressors, one row per element of \code{y}, with column names (in the paper: \eqn{y_{t-1}}, \eqn{a_{t-1}}, \eqn{a_{t-1}^2}, \eqn{d_t} and the lagged world food price change). \code{NULL} for none.}
\item{weather}{The weather fit, from \code{\link{fit_weather}}.}
\item{t_index}{For each element of \code{y}, the position of month \eqn{t} in the weather sample: the regressor is \code{g_mean[t_index - 1]}.}
\item{month}{Calendar month of each element of \code{y}, for the monthly intercepts (default: the month of \code{t_index} in the weather sample).}
\item{intercepts}{\code{"monthly"} (twelve intercepts) or \code{"one"}.}
\item{lag}{Newey-West lag (Bartlett kernel).}
\item{draws}{Number of posterior draws of the weather parameters for the interval.}
\item{level}{Level of the interval.}
\item{seed}{Seed for the choice of the draws (\code{NULL}: not set).}
\item{regressor}{\code{"smoothed"} (the posterior mean given all months, as in Algorithm 1) or \code{"filtered"} (given the months up to \eqn{t-1} only; see \code{\link{filter_g}}): then the regressor is the mean of the filtered states over the draws, and each draw uses its own filtered state.}
\item{particles}{Number of particles of the filter (\code{"filtered"} only).}
\item{filter_seed}{Seed of the particle filter (\code{"filtered"} only).}
}
\description{
Regresses the outcome \eqn{y_t} on \eqn{\hat g_{t-1}} (the posterior mean of the volatility state of the previous month, from \code{\link{fit_weather}}), the controls and monthly intercepts (or one intercept) by least squares; tests \eqn{\lambda = 0} with the Newey-West variance and the fixed-b critical value; and gives an interval that adds the uncertainty of the first step by Rubin's rules: the regression is repeated with the state recomputed for \code{draws} posterior draws of the weather parameters.
}
\value{
An object of class \code{seasonsv_twostep}: \code{lambda}, a one-row data frame with the estimate per unit of \eqn{g} and per standard deviation of \eqn{g}, the Newey-West standard error and t statistic, the fixed-b critical values and tests, and the interval; \code{coefficients}, all coefficients with Newey-West standard errors; \code{lambda_draws}, the estimates for the posterior draws; and \code{g}, the state used as regressor (smoothed or filtered).
}
\examples{
\donttest{
# A made-up example: monthly temperature for 1979-2025 whose variance is
# larger in winter, and an outcome for 2000-2025 that does not depend on
# the temperature (so lambda should be close to 0). Any monthly temperature
# series and any outcome can be used in the same way.
set.seed(1)
date <- seq(as.Date("1979-01-01"), by = "month", length.out = 564)
m <- rep_len(1:12, 564)
temperature <- 10 - 8 * cos(2 * pi * m / 12) + 0.002 * (1:564) +
  rnorm(564, sd = 1.5 + 0.5 * cos(2 * pi * m / 12))
an <- temperature_anomaly(temperature, date)           # step 1
h <- hot_indicator(an$anomaly, an$month, 0.90)
wf <- fit_weather(an$anomaly, an$month, h$d, seed = 1)  # steps 2-3 (Stan, a few minutes)
wf
tt <- 253:564               # position of each outcome month (2000-2025) in the temperature series
y <- 0.2 + rnorm(length(tt), sd = 0.5)
two_step(y, NULL, wf, tt, seed = 1)                     # steps 4-6
}
}
