\name{weather_data}
\alias{weather_data}
\title{Data of the weather model}
\usage{
weather_data(a, month, d, seasonal = TRUE, fourier_sd = 1, h_prior_sd = 1.5)
}
\arguments{
\item{a}{Temperature anomaly.}
\item{month}{Calendar month (1 to 12).}
\item{d}{Hot-month indicator, from \code{\link{hot_indicator}}.}
\item{seasonal}{\code{TRUE} for the seasonal model, \code{FALSE} for the standard model (\eqn{s_m = 0}).}
\item{fourier_sd,h_prior_sd}{Prior standard deviations of the Fourier coefficients and of \eqn{\bar h}.}
}
\description{
The data list passed to Stan for the weather model (equations (1)-(3) of the paper): anomaly, hot-month indicator, Fourier terms of the seasonal log-variance and the prior centre of \eqn{\bar h} (log of the residual variance of an AR(1) without intercept fitted to the anomaly).
}
\value{
A list for \code{cmdstanr}.
}
