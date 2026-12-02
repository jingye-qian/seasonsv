\name{filter_g}
\alias{filter_g}
\title{Filtered volatility state}
\usage{
filter_g(weather, draws = 100L, particles = 2000L, seed = NULL, filter_seed = NULL)
}
\arguments{
\item{weather}{The weather fit, from \code{\link{fit_weather}}.}
\item{draws}{Number of posterior draws of the weather parameters (100 in the paper).}
\item{particles}{Number of particles for each draw (2000 in the paper).}
\item{seed}{Seed for the choice of the draws (\code{NULL}: not set); with the same seed, the draws are those of \code{\link{two_step}}.}
\item{filter_seed}{Seed of the particle filter (\code{NULL}: not set).}
}
\description{
The filtered posterior mean of the volatility state, \eqn{E[g_t \mid a_1, \dots, a_t]}, from a bootstrap particle filter run for posterior draws of the weather parameters (the parameters and the hot-month indicator are those of the full-sample fit). Unlike the smoothed mean (\code{g_mean} of \code{\link{fit_weather}}), it does not use later anomalies, so it is the regressor to prefer when the current value of the series can affect the outcome. \code{\link{two_step}} uses it with \code{regressor = "filtered"}.
}
\value{
A list with \code{g} (the filtered state: the mean over the draws), \code{draws} (one row of filtered means per draw), \code{draw_index} and \code{min_ess} (the smallest effective number of particles, by draw).
}
