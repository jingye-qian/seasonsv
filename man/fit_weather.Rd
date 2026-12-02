\name{fit_weather}
\alias{fit_weather}
\title{Fit the weather model (steps 2 and 3 of Algorithm 1)}
\usage{
fit_weather(a, month, d, seasonal = TRUE, fourier_sd = 1, h_prior_sd = 1.5, chains = 4L, warmup = 3000L, sampling = 3000L, adapt_delta = 0.995, refit_adapt_delta = 0.999, max_treedepth = 12L, seed = 1L, parallel_chains = chains, rhat_max = 1.01, ess_min = 400, ebfmi_min = 0.30, refresh = 0L, output_dir = NULL)
}
\arguments{
\item{a}{Temperature anomaly.}
\item{month}{Calendar month (1 to 12).}
\item{d}{Hot-month indicator, from \code{\link{hot_indicator}}.}
\item{seasonal}{\code{TRUE} for the seasonal model, \code{FALSE} for the standard model (\eqn{s_m = 0}).}
\item{fourier_sd,h_prior_sd}{Prior standard deviations of the Fourier coefficients and of \eqn{\bar h}.}
\item{chains,warmup,sampling}{Number of chains and of warm-up and sampling iterations per chain.}
\item{adapt_delta,refit_adapt_delta,max_treedepth}{Sampler settings; the second \code{adapt_delta} is used if the first fit fails the check.}
\item{seed}{Seed of the sampler (the refit uses \code{seed + 50000}).}
\item{parallel_chains}{Chains run at the same time.}
\item{rhat_max,ess_min,ebfmi_min}{Convergence check (Section S9): every parameter must have R-hat below \code{rhat_max} and bulk and tail ESS of at least \code{ess_min}, with no divergent transition, no transition at the maximum tree depth and E-BFMI of at least \code{ebfmi_min} in every chain.}
\item{refresh,output_dir}{Passed to \code{cmdstanr}.}
}
\description{
Fits the threshold stochastic volatility model of the temperature anomaly in Stan, checks convergence and computes the posterior mean of the volatility state \eqn{g_t} (smoothed: it uses all months). A fit that fails the convergence check is run again once with a higher \code{adapt_delta}. The defaults are the settings of the paper.
}
\value{
An object of class \code{seasonsv_weather}: the posterior draws of the parameters (\code{par}), the posterior mean of \eqn{g_t} (\code{g_mean}), the projection used for the interval (\code{cond}), the posterior draws of \eqn{\sigma_g} (\code{sigma_g}), the data (\code{a}, \code{month}, \code{d}), the parameter summary (\code{parameters}) and the convergence check (\code{diagnostics}, \code{passed}).
}
