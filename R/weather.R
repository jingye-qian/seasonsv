# Steps 2 and 3 of Algorithm 1: weather fit in Stan and posterior mean of g.

# Compiled model, cached per R session; the executable is built in the user
# cache directory, because the installed package folder may not be writable.
.seasonsv <- new.env(parent = emptyenv())

weather_model <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("The weather fit needs the R package cmdstanr and CmdStan: ",
         "install.packages(\"cmdstanr\", repos = c(\"https://stan-dev.r-universe.dev\", getOption(\"repos\"))); ",
         "cmdstanr::install_cmdstan()")
  }
  if (!is.null(.seasonsv$model)) return(.seasonsv$model)
  src <- system.file("stan", "weather_sv.stan", package = "seasonsv", mustWork = TRUE)
  dir <- file.path(tools::R_user_dir("seasonsv", "cache"), "stan")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dst <- file.path(dir, paste0("weather_sv_", unname(tools::md5sum(src)), ".stan"))
  if (!file.exists(dst) && !file.copy(src, dst)) stop("Cannot copy the Stan model to ", dir)
  .seasonsv$model <- cmdstanr::cmdstan_model(dst, quiet = TRUE)
  .seasonsv$model
}

#' Data of the weather model
#'
#' The data list passed to Stan for the weather model (equations (1)-(3) of the
#' paper): anomaly, hot-month indicator, Fourier terms of the seasonal
#' log-variance and the prior centre of \eqn{\bar h} (log of the residual
#' variance of an AR(1) without intercept fitted to the anomaly).
#'
#' @param a Temperature anomaly.
#' @param month Calendar month (1 to 12).
#' @param d Hot-month indicator, from \code{\link{hot_indicator}}.
#' @param seasonal \code{TRUE} for the seasonal model, \code{FALSE} for the
#'   standard model (\eqn{s_m = 0}).
#' @param fourier_sd,h_prior_sd Prior standard deviations of the Fourier
#'   coefficients and of \eqn{\bar h}.
#' @return A list for \code{cmdstanr}.
#' @export
weather_data <- function(a, month, d, seasonal = TRUE, fourier_sd = 1, h_prior_sd = 1.5) {
  a <- as.numeric(a); month <- as.integer(month); d <- as.integer(d)
  N <- length(a)
  if (length(month) != N || length(d) != N) stop("a, month and d must have the same length")
  if (anyNA(a) || anyNA(month) || anyNA(d)) stop("missing values in a, month or d")
  X <- cbind(cos(2 * pi * month / 12), sin(2 * pi * month / 12),
             cos(4 * pi * month / 12), sin(4 * pi * month / 12))
  a_lag <- a[seq_len(N - 1L)]
  a_now <- a[2:N]
  phi_ols <- sum(a_lag * a_now) / sum(a_lag^2)
  h_prior_mean <- log(stats::var(a_now - phi_ols * a_lag))
  checkpoints <- as.integer(sort(unique(c(2L, as.integer(round(N / 2)), N))))
  list(N = N, a = a, d = d, X = X, use_seasonality = as.integer(isTRUE(seasonal)),
       fourier_sd = fourier_sd, h_prior_mean = h_prior_mean, h_prior_sd = h_prior_sd,
       K = length(checkpoints), checkpoints = checkpoints)
}

#' Fit the weather model (steps 2 and 3 of Algorithm 1)
#'
#' Fits the threshold stochastic volatility model of the temperature anomaly
#' in Stan, checks convergence and computes the posterior mean of the
#' volatility state \eqn{g_t} (smoothed: it uses all months). A fit that fails
#' the convergence check is run again once with a higher \code{adapt_delta}.
#' The defaults are the settings of the paper.
#'
#' @inheritParams weather_data
#' @param chains,warmup,sampling Number of chains and of warm-up and sampling
#'   iterations per chain.
#' @param adapt_delta,refit_adapt_delta,max_treedepth Sampler settings; the
#'   second \code{adapt_delta} is used if the first fit fails the check.
#' @param seed Seed of the sampler (the refit uses \code{seed + 50000}).
#' @param parallel_chains Chains run at the same time.
#' @param rhat_max,ess_min,ebfmi_min Convergence check (Section S9): every
#'   parameter must have R-hat below \code{rhat_max} and bulk and tail ESS of
#'   at least \code{ess_min}, with no divergent transition, no transition at
#'   the maximum tree depth and E-BFMI of at least \code{ebfmi_min} in every chain.
#' @param refresh,output_dir Passed to \code{cmdstanr}.
#' @return An object of class \code{seasonsv_weather}: the posterior draws of
#'   the parameters (\code{par}), the posterior mean of \eqn{g_t}
#'   (\code{g_mean}), the projection used for the interval (\code{cond}), the
#'   posterior draws of \eqn{\sigma_g} (\code{sigma_g}), the data
#'   (\code{a}, \code{month}, \code{d}), the parameter summary
#'   (\code{parameters}) and the convergence check (\code{diagnostics},
#'   \code{passed}).
#' @export
fit_weather <- function(a, month, d, seasonal = TRUE, fourier_sd = 1, h_prior_sd = 1.5,
                        chains = 4L, warmup = 3000L, sampling = 3000L,
                        adapt_delta = 0.995, refit_adapt_delta = 0.999, max_treedepth = 12L,
                        seed = 1L, parallel_chains = chains,
                        rhat_max = 1.01, ess_min = 400, ebfmi_min = 0.30,
                        refresh = 0L, output_dir = NULL) {
  dat <- weather_data(a, month, d, seasonal, fourier_sd, h_prior_sd)
  model <- weather_model()
  pnames <- c("phi", "theta", "h", "mu0", "mu1", "sigma_eta", "sigma2_eta",
              if (seasonal) c("rho[1]", "rho[2]", "alpha[1]", "alpha[2]"))
  plan <- c(adapt_delta, refit_adapt_delta)
  for (attempt in seq_along(plan)) {
    fit <- model$sample(
      data = dat, seed = seed + 50000L * (attempt - 1L),
      chains = chains, parallel_chains = parallel_chains,
      iter_warmup = warmup, iter_sampling = sampling,
      adapt_delta = plan[attempt], max_treedepth = max_treedepth,
      refresh = refresh, save_warmup = FALSE, output_dir = output_dir,
      show_messages = refresh > 0, show_exceptions = refresh > 0)
    if (any(fit$return_codes() != 0L)) stop("CmdStan failed")
    sm <- as.data.frame(fit$summary(variables = pnames, "mean", "sd", "rhat", "ess_bulk", "ess_tail"))
    sm <- sm[match(pnames, sm$variable), , drop = FALSE]
    dg <- fit$diagnostic_summary(quiet = TRUE)
    diagnostics <- data.frame(
      Attempt = attempt, AdaptDelta = plan[attempt],
      MaxRhat = max(sm$rhat), MinESSbulk = min(sm$ess_bulk), MinESStail = min(sm$ess_tail),
      Divergences = sum(dg$num_divergent), MaxTreedepthHits = sum(dg$num_max_treedepth),
      MinEBFMI = min(dg$ebfmi))
    dd <- diagnostics
    diagnostics$PassedStrict <- all(is.finite(c(dd$MaxRhat, dd$MinESSbulk, dd$MinESStail))) &&
      dd$MaxRhat < rhat_max && dd$MinESSbulk >= ess_min && dd$MinESStail >= ess_min &&
      dd$Divergences == 0 && dd$MaxTreedepthHits == 0 && dd$MinEBFMI >= ebfmi_min
    if (diagnostics$PassedStrict) break
  }
  if (!diagnostics$PassedStrict) warning("The weather fit fails the convergence check (see $diagnostics)")

  vars <- c("phi", "theta", "h", "mu1", "sigma_eta", if (seasonal) c("rho", "alpha"))
  pn <- c("phi", "theta", "h", "mu1", "sigma_eta", if (seasonal) c("rho[1]", "rho[2]", "alpha[1]", "alpha[2]"))
  par <- plain_matrix(posterior::as_draws_matrix(fit$draws(variables = vars)))[, pn, drop = FALSE]
  N <- dat$N
  lv <- plain_matrix(posterior::as_draws_matrix(fit$draws(variables = "log_variance")))
  lv <- lv[, sprintf("log_variance[%d]", seq_len(N)), drop = FALSE]
  G <- lv - seasonal_matrix(par, as.integer(month))   # g = log variance - s_m, draw by draw
  g_mean <- colMeans(G)
  cond <- conditional_projection(par, G, g_mean)
  parameters <- data.frame(Parameter = pnames, Mean = sm$mean, SD = sm$sd, Rhat = sm$rhat,
                           ESS_bulk = sm$ess_bulk, ESS_tail = sm$ess_tail, row.names = NULL)
  structure(list(par = par, g_mean = g_mean, cond = cond,
                 sigma_g = par[, "sigma_eta"] / sqrt(1 - par[, "theta"]^2),
                 a = as.numeric(a), month = as.integer(month), d = as.integer(d),
                 seasonal = isTRUE(seasonal), parameters = parameters,
                 diagnostics = diagnostics, passed = diagnostics$PassedStrict,
                 stan_data = dat),
            class = "seasonsv_weather")
}

#' @export
print.seasonsv_weather <- function(x, ...) {
  cat(if (x$seasonal) "Seasonal" else "Standard", " weather model, ", length(x$a), " months, ",
      nrow(x$par), " posterior draws; convergence check ",
      if (x$passed) "passed" else "FAILED", "\n", sep = "")
  print(x$parameters, row.names = FALSE, digits = 3)
  invisible(x)
}
