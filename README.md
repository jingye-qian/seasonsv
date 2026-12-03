# seasonsv

Two-step volatility-in-mean regressions with seasonal variance: the estimator of Algorithm 1 in Qian, Marín and Veiga, "Seasons in the noise: seasonal variance in two-step volatility-in-mean regressions".

| Step of Algorithm 1 | Function |
|---|---|
| 1. Anomaly and hot-month indicator | `temperature_anomaly()`, `hot_indicator()` |
| 2. Weather model with seasonal log-variance, in Stan, with the convergence check | `fit_weather()` |
| 3. Volatility state: smoothed posterior mean | `fit_weather()` (element `g_mean`) |
| 4-6. Second step, test of λ = 0 (Newey-West, fixed-b critical value) and interval (Rubin's rules) | `two_step()`, `fixedb_cv()` |
| Standard model (no seasonal term, one intercept) | `fit_weather(..., seasonal = FALSE)`, `two_step(..., intercepts = "one")` |
| Anomaly standardized by calendar month | `standardize_anomaly()`, then `fit_weather(..., seasonal = FALSE)` |
| Filtered state (the state given the months up to t − 1 only) | `filter_g()`, `two_step(..., regressor = "filtered")` |
| Check of the correction: slope b of the corrected state on the uncorrected one | `state_slope()` |

## Installation

The package needs posterior (from CRAN) and, for the weather fit, Stan through cmdstanr (not on CRAN). Installing from a file does not install them, so install them first:

```r
install.packages("posterior")
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::check_cmdstan_toolchain(fix = TRUE)   # on macOS the Xcode command line tools: xcode-select --install
cmdstanr::install_cmdstan(version = "2.37.0")   # the version used in the paper
# then the package, from the file seasonsv_0.1.0.tar.gz:
install.packages("seasonsv_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick example

Any monthly temperature series and any outcome can be used: the functions take plain vectors. With made-up data (no file needed; a few minutes):

```r
library(seasonsv)
set.seed(1)
date <- seq(as.Date("1979-01-01"), by = "month", length.out = 564)   # 1979-2025
m <- rep_len(1:12, 564)
temperature <- 10 - 8 * cos(2 * pi * m / 12) + 0.002 * (1:564) +
  rnorm(564, sd = 1.5 + 0.5 * cos(2 * pi * m / 12))                  # variance larger in winter
an <- temperature_anomaly(temperature, date)            # step 1: anomaly
h  <- hot_indicator(an$anomaly, an$month, 0.90)         #         hot months
wf <- fit_weather(an$anomaly, an$month, h$d, seed = 1)  # steps 2-3: weather model in Stan
wf
tt <- 253:564                              # position of each outcome month (2000-2025) in the temperature series
y  <- 0.2 + rnorm(length(tt), sd = 0.5)    # an outcome that does not depend on the temperature
two_step(y, NULL, wf, tt, seed = 1)        # steps 4-6: estimate, test of lambda = 0, interval
```

The outcome does not depend on the temperature, so the test does not reject and the interval contains 0. For your own data, replace `temperature`, `date` and `y`, set `tt <- match(<dates of y>, date)`, and add the controls as a matrix with column names.

The other specifications and the check, with the same objects:

```r
ws <- fit_weather(an$anomaly, an$month, h$d, seasonal = FALSE, seed = 2)   # standard model
two_step(y, NULL, ws, tt, intercepts = "one", seed = 1)
state_slope(wf, ws, y, NULL, tt)       # b well below 1: the standard state mixes in the seasonal pattern
two_step(y, NULL, wf, tt, seed = 1, regressor = "filtered", filter_seed = 2)   # filtered state
sa <- standardize_anomaly(an$anomaly, an$month)                              # standardized anomaly
wz <- fit_weather(sa$anomaly, an$month, h$d, seasonal = FALSE, seed = 3)
two_step(y, NULL, wz, tt, seed = 1)
```

## Example: Germany (Table S13 of the paper)

With the data of the replication package (doi:10.5281/zenodo.24719521):

```r
library(seasonsv)
app <- "<path>/replication_seasons_in_the_noise/application"
w <- read.csv(file.path(app, "data/prepared_data/Weather_1979_2025_24EU.csv")); w$Date <- as.Date(w$Date)
food <- read.csv(file.path(app, "data/prepared_data/Food_2000_2025_24EU.csv")); food$Date <- as.Date(food$Date)
fao <- read.csv(file.path(app, "data/monthly_data/FAO_Food_Price_Index.csv")); fao$Date <- as.Date(fao$Date)
wd <- w[w$Country == "Germany", ]; wd <- wd[order(wd$Date), ]
fd <- food[food$Country == "Germany", ]; fd <- fd[order(fd$Date), ]

a  <- wd$Temp_Anomaly                        # = temperature_anomaly(wd$Temperature, wd$Date)$anomaly
mo <- as.integer(format(wd$Date, "%m"))
h  <- hot_indicator(a, mo, 0.90)
wf <- fit_weather(a, mo, h$d, seasonal = TRUE, seed = 1010100)   # seed of the paper
tt <- match(fd$Date, wd$Date)                # months t of the regression
controls <- cbind(beta_y = fd$Food_Inflation_Lag1, beta_a = a[tt - 1], beta_a2 = a[tt - 1]^2,
                  beta_hot = h$d[tt], psi = fao$FAO_Change[match(wd$Date[tt - 1], fao$Date)])
two_step(fd$Food_Inflation, controls, wf, tt, intercepts = "monthly", seed = 20271156)
```

The standard model of the paper is `fit_weather(..., seasonal = FALSE)` with `two_step(..., intercepts = "one")`.

## Check against the paper

`inst/validation/validate_all_countries.R` reruns the estimator for the 24 countries of the paper with their data and seeds, and compares every number with the results of the replication package (doi:10.5281/zenodo.24719521): steps 1 to 6, the filtered state (Table S40) and the slope b; `validate_germany.R` does it for Germany only.

## Licence

MIT.
