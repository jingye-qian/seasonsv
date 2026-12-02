# =============================================================================
# validate_germany.R | Checks the package against the paper: reruns Algorithm 1
# for Germany with the functions of seasonsv, with the data and the seeds of the
# application, and compares every number with the results saved in the
# replication package (application/results). About 3 minutes (two weather fits).
#
#   app <- "<path>/replication_seasons_in_the_noise/application"
#   source(system.file("validation", "validate_germany.R", package = "seasonsv"))
# =============================================================================
library(seasonsv)
if (!exists("app")) stop("Set app to the application folder of the replication package")
P <- function(...) file.path(app, ...)
ct <- "Germany"
res <- data.frame(Check = character(0), MaxAbsDiff = numeric(0))
check <- function(name, a, b) {
  d <- max(abs(as.numeric(a) - as.numeric(b)))
  res[nrow(res) + 1L, ] <<- list(name, d)
  cat(sprintf("%-58s max |diff| = %.3g\n", name, d))
}

# ---- data of the application -------------------------------------------------------------
w <- utils::read.csv(P("data", "prepared_data", "Weather_1979_2025_24EU.csv"), stringsAsFactors = FALSE)
w$Date <- as.Date(w$Date)
wd <- w[w$Country == ct, ]; wd <- wd[order(wd$Date), ]
food <- utils::read.csv(P("data", "prepared_data", "Food_2000_2025_24EU.csv"), stringsAsFactors = FALSE)
food$Date <- as.Date(food$Date)
fao <- utils::read.csv(P("data", "monthly_data", "FAO_Food_Price_Index.csv"), stringsAsFactors = FALSE)
fao$Date <- as.Date(fao$Date)
wt <- function(season, f) utils::read.csv(P("results", "weather_tsv", "weather_1979_2025", ct, "weather_sv", season, f),
                                          stringsAsFactors = FALSE)

# ---- step 1: anomaly and hot-month indicator ------------------------------------------------
an <- temperature_anomaly(wd$Temperature, wd$Date)
check("Step 1: anomaly (against the prepared data)", an$anomaly, wd$Temp_Anomaly)
a <- wd$Temp_Anomaly          # the application fits the anomaly as saved in the CSV file
month <- an$month
h <- hot_indicator(a, month, 0.90)
thr <- wt("seasonal", "threshold_indicators.csv")
check("Step 1: hot-month indicator d_t", h$d[-1], thr$HotRegime[-1])

# ---- steps 2-3: weather fits (seeds of 04_weather_fit.R) ------------------------------------
k <- match(ct, unique(w$Country))
fits <- list()
for (s in c("seasonal", "nonseasonal")) {
  cat("Fitting the", s, "weather model ...\n")
  fits[[s]] <- fit_weather(a, month, h$d, seasonal = (s == "seasonal"),
                           seed = 999999L + 1000L * k + 100L + match(s, c("seasonal", "nonseasonal")))
  p <- wt(s, "parameters.csv")
  i <- match(p$Parameter, fits[[s]]$parameters$Parameter)
  check(sprintf("Step 2 (%s): posterior means of the parameters", s), fits[[s]]$parameters$Mean[i], p$Mean)
  check(sprintf("Step 2 (%s): R-hat", s), fits[[s]]$parameters$Rhat[i], p$Rhat)
  check(sprintf("Step 3 (%s): posterior mean of g_t (564 months)", s), fits[[s]]$g_mean, wt(s, "monthly_uncertainty.csv")$LatentG_Mean)
}

# ---- steps 4-6: second step (seeds of 06_inflation_two_step.R) --------------------------------
fd <- food[food$Country == ct, ]; fd <- fd[order(fd$Date), ]
t_index <- match(fd$Date, wd$Date)
prev <- t_index - 1L
controls <- cbind(beta_y = fd$Food_Inflation_Lag1, beta_a = a[prev], beta_a2 = a[prev]^2,
                  beta_hot = h$d[t_index], psi = fao$FAO_Change[match(wd$Date[prev], fao$Date)])
all_24 <- c("Austria", "Belgium", "Bulgaria", "Croatia", "Czechia", "Denmark", "Estonia", "Finland",
            "France", "Germany", "Greece", "Hungary", "Ireland", "Italy", "Latvia", "Lithuania",
            "Netherlands", "Poland", "Portugal", "Romania", "Slovakia", "Slovenia", "Spain", "Sweden")
lam <- utils::read.csv(P("results", "inflation_two_step", "two_step_v1", "lambda_results.csv"), stringsAsFactors = FALSE)
coefs <- utils::read.csv(P("results", "inflation_two_step", "two_step_v1", "coefficients.csv"), stringsAsFactors = FALSE)
specs <- list(list(name = "Seasonal + intercepts", fit = "seasonal", intercepts = "monthly", j = 1L),
              list(name = "Standard", fit = "nonseasonal", intercepts = "one", j = 5L))
for (sp in specs) {
  r <- two_step(fd$Food_Inflation, controls, fits[[sp$fit]], t_index, intercepts = sp$intercepts,
                seed = as.integer((20261029L + 1009L * match(ct, all_24) + 37L * sp$j) %% 2147483000L))
  print(r)
  sv <- lam[lam$Country == ct & lam$Spec == sp$name & lam$Target == "lambda", ]
  l <- r$lambda
  check(sprintf("Steps 4-5 (%s): estimate, SE, t, fixed-b", sp$name),
        c(l$Estimate, l$SE_HAC, l$t_HAC, l$CV10_FixedB, l$Reject10_FixedB),
        c(sv$Estimate, sv$SE_HAC, sv$t_HAC, sv$CV10_FixedB, sv$Reject10_FixedB))
  check(sprintf("Step 6 (%s): Rubin interval per unit", sp$name),
        c(l$SE_Rubin, l$DF_Rubin, l$Lower_Rubin, l$Upper_Rubin),
        c(sv$SE_Rubin, sv$DF_Rubin, sv$Low90_Rubin, sv$High90_Rubin))
  check(sprintf("Step 6 (%s): per sd of g (Table S13)", sp$name),
        c(l$Estimate_perSD, l$Lower_perSD, l$Upper_perSD),
        c(sv$Estimate_perSD, sv$Low90_perSD, sv$High90_perSD))
  sc <- coefs[coefs$Country == ct & coefs$Spec == sp$name, ]
  i <- match(sc$Parameter, r$coefficients$Parameter)
  check(sprintf("Step 4 (%s): all coefficients and SEs", sp$name),
        c(r$coefficients$Estimate[i], r$coefficients$SE_HAC[i]), c(sc$Estimate, sc$SE_HAC))
}

cat("\n==== Result ====\n")
res$Status <- ifelse(res$MaxAbsDiff < 1e-8, "same", "DIFFERENT")
print(res, row.names = FALSE, digits = 3)
cat(if (all(res$Status == "same")) "\nThe package reproduces the saved results for Germany.\n"
    else "\nSome numbers differ: send this output.\n")
