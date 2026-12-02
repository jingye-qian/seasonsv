\name{hot_indicator}
\alias{hot_indicator}
\title{Hot-month indicator}
\usage{
hot_indicator(a, month, prob = 0.90, reference = rep(TRUE, length(a)))
}
\arguments{
\item{a}{Temperature anomaly.}
\item{month}{Calendar month of each anomaly (1 to 12).}
\item{prob}{Quantile defining a hot month (0.90 in the paper).}
\item{reference}{Logical vector selecting the months used for the quantiles (default: all).}
}
\description{
\eqn{d_t = 1\{a_{t-1} \ge q_{m(t-1)}\}}, where \eqn{q_m} is the sample quantile (type 7) of the anomaly in calendar month \eqn{m}. \eqn{d_1 = 0} (not used by the model).
}
\value{
A list with \code{d} (integer 0/1) and \code{threshold} (the twelve monthly quantiles).
}
