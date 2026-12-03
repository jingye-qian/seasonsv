# seasonsv

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)
[![R >= 4.1](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3.svg)](https://www.r-project.org/)
[![Stan](https://img.shields.io/badge/Stan-CmdStan%202.37-B2001D.svg)](https://mc-stan.org/cmdstanr/)
[![Replication package](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24719521-1682D4.svg)](https://doi.org/10.5281/zenodo.24719521)

**Two-step volatility-in-mean regressions with seasonal variance.**

In a two-step volatility-in-mean regression, the estimated volatility state of one series (for example temperature) enters the mean of another (for example inflation). With monthly data the variance is often seasonal. A volatility model without a seasonal term then mixes the seasonal cycle into the state: the in-mean coefficient is attenuated and can pick up a spurious seasonal term, and the test of no effect rejects too often.

`seasonsv` implements the corrected estimator of Qian, Marín and Veiga, *Seasons in the noise: seasonal variance in two-step volatility-in-mean regressions* (Algorithm 1):

- a threshold stochastic volatility model with a seasonal (Fourier) log-variance, fitted in Stan;
- the second-step regression with monthly intercepts;
- the test of no effect with Newey–West standard errors and fixed-*b* critical values;
- an interval that adds the uncertainty of the first step by Rubin's rules;
- the standard (uncorrected) model, the anomaly standardized by calendar month, the filtered state and a check of how much the correction matters.

## Installation

```r
# Stan, through cmdstanr (not on CRAN)
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan(version = "2.37.0")      # the version used in the paper

# seasonsv
install.packages("remotes")
remotes::install_github("jingye-qian/seasonsv")
```

The package is also in the Zenodo record of the replication package ([doi:10.5281/zenodo.24719521](https://doi.org/10.5281/zenodo.24719521)); to install that file, first `install.packages("posterior")`, then `install.packages("seasonsv_0.1.0.tar.gz", repos = NULL, type = "source")`.

## Usage

The functions take plain vectors, so any monthly series can be used. The full estimator in four lines:

```r
library(seasonsv)

an <- temperature_anomaly(temperature, date)          # anomaly: monthly intercepts and trends removed
h  <- hot_indicator(an$anomaly, an$month, 0.90)       # hot months: above the monthly 90% quantile
wf <- fit_weather(an$anomaly, an$month, h$d)          # first step: seasonal SV model in Stan
two_step(y, controls, wf, tt)                         # second step: estimate, test, interval
```

Here `y` is the outcome, `controls` a matrix of other regressors (or `NULL`), and `tt <- match(<dates of y>, date)` the position of each outcome month in the temperature series.

A complete example with simulated data, which runs in a few minutes:

```r
library(seasonsv)
set.seed(1)
date <- seq(as.Date("1979-01-01"), by = "month", length.out = 564)
m <- rep_len(1:12, 564)
temperature <- 10 - 8 * cos(2 * pi * m / 12) + 0.002 * (1:564) +
  rnorm(564, sd = 1.5 + 0.5 * cos(2 * pi * m / 12))      # variance larger in winter

an <- temperature_anomaly(temperature, date)
h  <- hot_indicator(an$anomaly, an$month, 0.90)
wf <- fit_weather(an$anomaly, an$month, h$d, seed = 1)
tt <- 253:564                                             # outcome observed in 2000-2025
y  <- 0.2 + rnorm(length(tt), sd = 0.5)                   # no effect of temperature volatility
two_step(y, NULL, wf, tt, seed = 1)                       # estimate, fixed-b test, interval
```

## Functions

| Purpose | Function |
|---|---|
| Temperature anomaly and hot-month indicator | `temperature_anomaly()`, `hot_indicator()` |
| First step: seasonal SV model in Stan, with a convergence check | `fit_weather()` |
| Second step: estimate, Newey–West test with fixed-*b* critical value, Rubin interval | `two_step()`, `fixedb_cv()` |
| Standard model (no seasonal term, one intercept) | `fit_weather(..., seasonal = FALSE)`, `two_step(..., intercepts = "one")` |
| Anomaly standardized by calendar month | `standardize_anomaly()` |
| Filtered state: the months up to *t* − 1, with the parameters and quantiles of the full-sample fit | `filter_g()`, `two_step(..., regressor = "filtered")` |
| How much the correction matters: slope of the corrected state on the uncorrected one | `state_slope()` |

With the objects of the example:

```r
ws <- fit_weather(an$anomaly, an$month, h$d, seasonal = FALSE, seed = 2)
two_step(y, NULL, ws, tt, intercepts = "one", seed = 1)                       # standard model
state_slope(wf, ws, y, NULL, tt)                                              # slope b
two_step(y, NULL, wf, tt, seed = 1, regressor = "filtered", filter_seed = 2)  # filtered state
```

## Reproducing the paper

With the data of the replication package, `inst/validation/validate_all_countries.R` reruns the estimator for the 24 countries of the paper with their seeds and compares every number with the published results: the country estimates (Table S13), the filtered state (Table S40) and the slope of Table S26. `inst/validation/validate_germany.R` does the same for Germany. For Germany, by hand:

```r
app <- "<path>/replication_seasons_in_the_noise/application"
w <- read.csv(file.path(app, "data/prepared_data/Weather_1979_2025_24EU.csv")); w$Date <- as.Date(w$Date)
food <- read.csv(file.path(app, "data/prepared_data/Food_2000_2025_24EU.csv")); food$Date <- as.Date(food$Date)
fao <- read.csv(file.path(app, "data/monthly_data/FAO_Food_Price_Index.csv")); fao$Date <- as.Date(fao$Date)
wd <- w[w$Country == "Germany", ]; wd <- wd[order(wd$Date), ]
fd <- food[food$Country == "Germany", ]; fd <- fd[order(fd$Date), ]

a  <- wd$Temp_Anomaly
mo <- as.integer(format(wd$Date, "%m"))
h  <- hot_indicator(a, mo, 0.90)
wf <- fit_weather(a, mo, h$d, seasonal = TRUE, seed = 1010100)
tt <- match(fd$Date, wd$Date)
controls <- cbind(beta_y = fd$Food_Inflation_Lag1, beta_a = a[tt - 1], beta_a2 = a[tt - 1]^2,
                  beta_hot = h$d[tt], psi = fao$FAO_Change[match(wd$Date[tt - 1], fao$Date)])
two_step(fd$Food_Inflation, controls, wf, tt, intercepts = "monthly", seed = 20271156)
```

## Citation

```bibtex
@unpublished{QianMarinVeiga,
  author = {Qian, Jingye and Mar{\'\i}n, J. M. and Veiga, Helena},
  title  = {Seasons in the noise: seasonal variance in two-step volatility-in-mean regressions},
  note   = {Replication package: doi:10.5281/zenodo.24719521}
}
```

## Licence

MIT © 2026 Jingye Qian, Juan Miguel Marín and Helena Veiga
