test_that("fixed-b critical value matches Table I of Kiefer and Vogelsang (2005)", {
  expect_equal(fixedb_cv(12, 311, 0.10), 1.731 + (13 / 311 - 0.04) / 0.02 * (1.772 - 1.731), tolerance = 1e-12)
  expect_equal(round(fixedb_cv(12, 311, 0.10), 3), 1.735)
  expect_error(fixedb_cv(12, 311, 0.01))
})

test_that("OLS coefficients equal lm() and the Newey-West variance with lag 0 is the White variance", {
  set.seed(1)
  n <- 200
  X <- cbind(c = 1, x = rnorm(n))
  y <- drop(X %*% c(1, 0.5)) + rnorm(n)
  f <- seasonsv:::ols_hac(y, X, 0L)
  expect_equal(unname(f$b), unname(stats::coef(stats::lm(y ~ X - 1))), tolerance = 1e-10)
  e <- f$e
  white <- solve(crossprod(X)) %*% crossprod(X * e) %*% solve(crossprod(X)) * n / (n - 2)
  expect_equal(unname(f$V_hac), unname(white), tolerance = 1e-10)
})

test_that("Rubin's rules add (1 + 1/M) times the between-draw variance", {
  r <- seasonsv:::rubin_combine(c(1, 2, 3), rep(0.5, 3), 100)
  expect_equal(r$est, 2)
  expect_equal(r$se^2, 0.5 + (1 + 1 / 3) * 1)
})

test_that("anomaly and hot-month indicator", {
  date <- seq(as.Date("1990-01-01"), by = "month", length.out = 240)
  mo <- as.integer(format(date, "%m"))
  temp <- 10 + 8 * cos(2 * pi * mo / 12) + 0.01 * seq_along(mo) + rnorm(240)
  an <- temperature_anomaly(temp, date)
  expect_length(an$anomaly, 240)
  expect_equal(tapply(an$anomaly, mo, mean), stats::setNames(rep(0, 12), 1:12), tolerance = 1e-10, ignore_attr = TRUE)
  h <- hot_indicator(an$anomaly, mo)
  expect_equal(h$d[1], 0L)
  expect_equal(h$d[2], as.integer(an$anomaly[1] >= h$threshold[mo[1]]))
})


test_that("the standardized anomaly has standard deviation 1 in every calendar month", {
  set.seed(2)
  mo <- rep_len(1:12, 240)
  a <- rnorm(240, sd = 1 + mo / 6)
  s <- standardize_anomaly(a, mo)
  expect_equal(as.numeric(tapply(s$anomaly, mo, stats::sd)), rep(1, 12), tolerance = 1e-12)
  expect_equal(s$sd, as.numeric(tapply(a, mo, stats::sd)), tolerance = 1e-12)
})

test_that("the slope b is the coefficient of the standard state in a regression with the other regressors", {
  set.seed(3)
  N <- 300
  mo <- rep_len(1:12, N)
  a <- rnorm(N)
  h <- rnorm(N); g <- 0.4 * h + rnorm(N)
  fake <- function(gm, seas) structure(list(g_mean = gm, a = a, month = mo, seasonal = seas), class = "seasonsv_weather")
  tt <- 13:N
  ctrl <- cbind(x1 = rnorm(length(tt)), x2 = rnorm(length(tt)))
  y <- rnorm(length(tt))
  r <- state_slope(fake(g, TRUE), fake(h, FALSE), y, ctrl, tt, intercepts = "monthly")
  D <- outer(mo[tt], 1:12, "==") * 1
  b_lm <- unname(stats::coef(stats::lm(g[tt - 1] ~ 0 + h[tt - 1] + D + ctrl))[1])
  expect_equal(unname(r["b"]), b_lm, tolerance = 1e-10)
  expect_equal(unname(r["n"]), length(tt))
})

test_that("the particle filter is reproducible and finite", {
  set.seed(4)
  N <- 120
  mo <- rep_len(1:12, N)
  a <- rnorm(N)
  d <- c(0L, as.integer(a[-N] > 1.2))
  P <- cbind(phi = c(0.1, 0.2), theta = c(0.8, 0.7), h = c(0, 0.1), mu1 = c(0.2, 0),
             sigma_eta = c(0.3, 0.2), "rho[1]" = 0.3, "rho[2]" = 0, "alpha[1]" = 0.1, "alpha[2]" = 0)
  set.seed(5); G1 <- seasonsv:::pf_filter_g(a, d, mo, P, 200L)
  set.seed(5); G2 <- seasonsv:::pf_filter_g(a, d, mo, P, 200L)
  expect_identical(G1, G2)
  expect_equal(dim(G1), c(2L, N))
  expect_true(all(is.finite(G1)))
  expect_equal(unname(G1[, 1]), unname(P[, "h"]))
})
