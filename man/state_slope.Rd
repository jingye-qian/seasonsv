\name{state_slope}
\alias{state_slope}
\title{Slope of the corrected state on the uncorrected one}
\usage{
state_slope(seasonal, standard, y, controls = NULL, t_index, month = NULL, intercepts = c("monthly", "one"))
}
\arguments{
\item{seasonal}{The fit of the seasonal model (\code{fit_weather(..., seasonal = TRUE)}).}
\item{standard}{The fit of the standard model (\code{fit_weather(..., seasonal = FALSE)}).}
\item{y}{Outcome \eqn{y_t}.}
\item{controls}{Matrix (or data frame) of the other regressors, one row per element of \code{y}, with column names (in the paper: \eqn{y_{t-1}}, \eqn{a_{t-1}}, \eqn{a_{t-1}^2}, \eqn{d_t} and the lagged world food price change). \code{NULL} for none.}
\item{t_index}{For each element of \code{y}, the position of month \eqn{t} in the weather sample: the regressor is \code{g_mean[t_index - 1]}.}
\item{month}{Calendar month of each element of \code{y}, for the monthly intercepts (default: the month of \code{t_index} in the weather sample).}
\item{intercepts}{\code{"monthly"} (twelve intercepts) or \code{"one"}.}
}
\description{
The partial slope \eqn{b} of the state of the seasonal model, \eqn{\hat g_{t-1}}, on the state of the standard model, \eqn{\hat h_{t-1}}, given the other regressors of the second step (the controls and the intercepts), in the months of the regression of \code{\link{two_step}}. If the outcome responds to \eqn{\hat g_{t-1}} with slope \eqn{\lambda}, the standard model estimates about \eqn{b\lambda}; a slope well below 1 indicates that the standard state mixes in the seasonal pattern of the variance. The two fits must use the same anomaly.
}
\value{
A named vector: \code{b} (the partial slope), \code{partial_correlation} and \code{n} (the number of months).
}
