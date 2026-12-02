\name{fixedb_cv}
\alias{fixedb_cv}
\title{Fixed-b critical value of the Newey-West t test}
\usage{
fixedb_cv(lag, n, alpha = 0.10)
}
\arguments{
\item{lag}{Newey-West lag.}
\item{n}{Number of observations.}
\item{alpha}{Level of the test: 0.10 or 0.05.}
}
\description{
Two-sided critical value of the t statistic with the Newey-West (Bartlett) variance under fixed-b asymptotics (Kiefer and Vogelsang 2005, Table I), interpolated linearly in \eqn{b = (lag + 1) / n}.
}
\value{
The critical value.
}
\examples{
fixedb_cv(12, 311, 0.10)   # 1.735
}
