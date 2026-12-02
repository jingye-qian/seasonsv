\name{standardize_anomaly}
\alias{standardize_anomaly}
\title{Anomaly standardized by calendar month}
\usage{
standardize_anomaly(a, month)
}
\arguments{
\item{a}{Temperature anomaly, from \code{\link{temperature_anomaly}}.}
\item{month}{Calendar month of each anomaly (1 to 12).}
}
\description{
Divides the anomaly by its standard deviation in each calendar month (sample standard deviation, divisor \eqn{n - 1}). In the paper, the "standardized" specification fits the standard model (\code{seasonal = FALSE} in \code{\link{fit_weather}}) to this anomaly. The hot-month indicator does not change, because the monthly quantiles are divided by the same values.
}
\value{
A list with \code{anomaly} (the standardized anomaly) and \code{sd} (the twelve monthly standard deviations).
}
\examples{
a <- rnorm(120, sd = rep(c(2, 1), each = 6, times = 10))
s <- standardize_anomaly(a, rep_len(1:12, 120))
tapply(s$anomaly, rep_len(1:12, 120), sd)   # all 1
}
