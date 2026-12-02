\name{temperature_anomaly}
\alias{temperature_anomaly}
\title{Temperature anomaly}
\usage{
temperature_anomaly(temperature, date)
}
\arguments{
\item{temperature}{Monthly temperature, consecutive months.}
\item{date}{Dates of the months (class \code{Date}), same length.}
}
\description{
Residual of a regression of monthly temperature on twelve calendar-month intercepts and twelve calendar-month linear trends (step 1 of Algorithm 1).
}
\value{
A list with \code{anomaly} (the residuals), \code{month} (calendar month, 1 to 12) and \code{coefficients} (the 24 regression coefficients).
}
