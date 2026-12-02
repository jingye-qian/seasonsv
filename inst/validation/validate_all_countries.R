# =============================================================================
# validate_all_countries.R | Checks the package against the paper for all 24
# countries: reruns Algorithm 1 with the functions of seasonsv, with the data
# and the seeds of the application, and compares every number with the results
# saved in the replication package (application/results; only read).
# 48 weather fits and 48 particle filters, three countries at a time: about 25 minutes.
# Checks: steps 1-6 (smoothed state), the filtered state (Table S40) and the
# slope b of the standard state (seasonal_contamination.csv).
#
#   app <- "<path>/replication_seasons_in_the_noise/application"
#   source(system.file("validation", "validate_all_countries.R", package = "seasonsv"))
# Result: printed, and saved in out_csv (default ~/Desktop/seasonsv_validation.csv)
# =============================================================================
library(seasonsv)
if (!exists("app")) stop("Set app to the application folder of the replication package")
P <- function(...) file.path(app, ...)
cores <- if (exists("cores")) cores else 3L
if (.Platform$OS.type == "windows") cores <- 1L          # mclapply runs in parallel only on macOS and Linux
out_csv <- if (exists("out_csv")) out_csv else path.expand("~/Desktop/seasonsv_validation.csv")

w <- utils::read.csv(P("data", "prepared_data", "Weather_1979_2025_24EU.csv"), stringsAsFactors = FALSE)
w$Date <- as.Date(w$Date)
food <- utils::read.csv(P("data", "prepared_data", "Food_2000_2025_24EU.csv"), stringsAsFactors = FALSE)
food$Date <- as.Date(food$Date)
fao <- utils::read.csv(P("data", "monthly_data", "FAO_Food_Price_Index.csv"), stringsAsFactors = FALSE)
fao$Date <- as.Date(fao$Date)
lam <- utils::read.csv(P("results", "inflation_two_step", "two_step_v1", "lambda_results.csv"), stringsAsFactors = FALSE)
coefs <- utils::read.csv(P("results", "inflation_two_step", "two_step_v1", "coefficients.csv"), stringsAsFactors = FALSE)
lamf <- utils::read.csv(P("results", "filtered_g", "lambda_filtered.csv"), stringsAsFactors = FALSE)
contam <- utils::read.csv(P("results", "figures_tables", "two_step_v1", "seasonal_contamination.csv"), stringsAsFactors = FALSE)
countries <- unique(w$Country)                       # order of 04_weather_fit.R
all_24 <- c("Austria", "Belgium", "Bulgaria", "Croatia", "Czechia", "Denmark", "Estonia", "Finland",
            "France", "Germany", "Greece", "Hungary", "Ireland", "Italy", "Latvia", "Lithuania",
            "Netherlands", "Poland", "Portugal", "Romania", "Slovakia", "Slovenia", "Spain", "Sweden")
specs <- list(list(name = "Seasonal + intercepts", model = "Seasonal", fit = "seasonal", intercepts = "monthly", j = 1L),
              list(name = "Standard", model = "Standard", fit = "nonseasonal", intercepts = "one", j = 5L))

validate_country <- function(ct) {
  out <- data.frame(Country = character(0), Check = character(0), MaxAbsDiff = numeric(0))
  check <- function(name, a, b) {
    a <- as.numeric(a); b <- as.numeric(b)
    d <- if (length(a) != length(b)) Inf else max(abs(a - b))
    out[nrow(out) + 1L, ] <<- list(ct, name, d)
  }
  wt <- function(season, f) utils::read.csv(P("results", "weather_tsv", "weather_1979_2025", ct, "weather_sv", season, f),
                                            stringsAsFactors = FALSE)
  wd <- w[w$Country == ct, ]; wd <- wd[order(wd$Date), ]
  # step 1
  an <- temperature_anomaly(wd$Temperature, wd$Date)
  check("1 anomaly", an$anomaly, wd$Temp_Anomaly)
  a <- wd$Temp_Anomaly
  month <- an$month
  h <- hot_indicator(a, month, 0.90)
  check("1 hot-month indicator", h$d[-1], wt("seasonal", "threshold_indicators.csv")$HotRegime[-1])
  # steps 2-3
  k <- match(ct, countries)
  fits <- list()
  for (s in c("seasonal", "nonseasonal")) {
    fits[[s]] <- suppressWarnings(fit_weather(a, month, h$d, seasonal = (s == "seasonal"),
                   seed = 999999L + 1000L * k + 100L + match(s, c("seasonal", "nonseasonal"))))
    p <- wt(s, "parameters.csv")
    i <- match(p$Parameter, fits[[s]]$parameters$Parameter)
    check(paste0("2 ", s, ": parameter means"), fits[[s]]$parameters$Mean[i], p$Mean)
    check(paste0("2 ", s, ": R-hat"), fits[[s]]$parameters$Rhat[i], p$Rhat)
    check(paste0("3 ", s, ": posterior mean of g"), fits[[s]]$g_mean, wt(s, "monthly_uncertainty.csv")$LatentG_Mean)
  }
  # steps 4-6
  fd <- food[food$Country == ct, ]; fd <- fd[order(fd$Date), ]
  t_index <- match(fd$Date, wd$Date)
  prev <- t_index - 1L
  controls <- cbind(beta_y = fd$Food_Inflation_Lag1, beta_a = a[prev], beta_a2 = a[prev]^2,
                    beta_hot = h$d[t_index], psi = fao$FAO_Change[match(wd$Date[prev], fao$Date)])
  for (sp in specs) {
    rubin_seed <- as.integer((20261029L + 1009L * match(ct, all_24) + 37L * sp$j) %% 2147483000L)
    r <- two_step(fd$Food_Inflation, controls, fits[[sp$fit]], t_index, intercepts = sp$intercepts, seed = rubin_seed)
    sv <- lam[lam$Country == ct & lam$Spec == sp$name & lam$Target == "lambda", ]
    l <- r$lambda
    check(paste0("4-5 ", sp$name, ": estimate, SE, t, fixed-b"),
          c(l$Estimate, l$SE_HAC, l$t_HAC, l$CV10_FixedB, l$Reject10_FixedB),
          c(sv$Estimate, sv$SE_HAC, sv$t_HAC, sv$CV10_FixedB, sv$Reject10_FixedB))
    check(paste0("6 ", sp$name, ": interval per unit"),
          c(l$SE_Rubin, l$DF_Rubin, l$Lower_Rubin, l$Upper_Rubin),
          c(sv$SE_Rubin, sv$DF_Rubin, sv$Low90_Rubin, sv$High90_Rubin))
    check(paste0("6 ", sp$name, ": per sd of g (Table S13)"),
          c(l$Estimate_perSD, l$Lower_perSD, l$Upper_perSD), c(sv$Estimate_perSD, sv$Low90_perSD, sv$High90_perSD))
    sc <- coefs[coefs$Country == ct & coefs$Spec == sp$name, ]
    i <- match(sc$Parameter, r$coefficients$Parameter)
    check(paste0("4 ", sp$name, ": all coefficients and SEs"),
          c(r$coefficients$Estimate[i], r$coefficients$SE_HAC[i]), c(sc$Estimate, sc$SE_HAC))
    # filtered state (Table S40): the same draws, and the particle filter with its seed
    rf <- two_step(fd$Food_Inflation, controls, fits[[sp$fit]], t_index, intercepts = sp$intercepts, seed = rubin_seed,
                   regressor = "filtered", particles = 2000L,
                   filter_seed = as.integer((20261122L + 1009L * match(ct, all_24) + 37L * sp$j) %% 2147483000L))
    fv <- lamf[lamf$Country == ct & lamf$Model == sp$model & lamf$Regressor == "Filtered", ]
    lf <- rf$lambda
    check(paste0("F ", sp$name, ": filtered state (Table S40)"),
          c(lf$N, lf$Estimate, lf$Estimate_perSD, lf$SE_HAC * lf$SigmaG, lf$SE_Rubin_perSD),
          c(fv$N, fv$Estimate, fv$Estimate_perSD, fv$SE_HAC_perSD, fv$SE_Rubin_perSD))
  }
  # slope b of the seasonal state on the standard state (recommendation 4)
  cs <- contam[contam$Country == ct, ]
  b1 <- state_slope(fits$seasonal, fits$nonseasonal, fd$Food_Inflation, controls, t_index, intercepts = "one")
  b2 <- state_slope(fits$seasonal, fits$nonseasonal, fd$Food_Inflation, controls, t_index, intercepts = "monthly")
  check("b slope and partial correlation, one intercept", b1[c("b", "partial_correlation")],
        c(cs$Attenuation_Std, cs$PartialCorr_Std))
  check("b slope and partial correlation, monthly intercepts", b2[c("b", "partial_correlation")],
        c(cs$Attenuation_StdInt, cs$PartialCorr_StdInt))
  out
}

cat("Compiling the Stan model ...\n")
invisible(seasonsv:::weather_model())                # compile once before the parallel runs
t0 <- Sys.time()
cat("Rerunning Algorithm 1 for", length(all_24), "countries,", cores, "at a time ...\n")
res_list <- parallel::mclapply(all_24, function(ct) {
  tryCatch(validate_country(ct),
           error = function(e) data.frame(Country = ct, Check = paste("ERROR:", conditionMessage(e)), MaxAbsDiff = Inf))
}, mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res_list)
res$Status <- ifelse(res$MaxAbsDiff < 1e-8, "same", "DIFFERENT")
utils::write.csv(res, out_csv, row.names = FALSE)

cat(sprintf("\n==== Result: %d countries, %d checks, %.1f minutes ====\n", length(unique(res$Country)), nrow(res),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
by_country <- aggregate(MaxAbsDiff ~ Country, res, max)
by_country$Checks <- as.integer(table(res$Country)[by_country$Country])
by_country$Status <- ifelse(by_country$MaxAbsDiff < 1e-8, "same", "DIFFERENT")
print(by_country, row.names = FALSE, digits = 3)
bad <- res[res$Status != "same", ]
if (nrow(bad)) { cat("\nChecks that differ:\n"); print(bad, row.names = FALSE, digits = 3) }
cat(if (!nrow(bad)) "\nThe package reproduces the saved results for all 24 countries.\n"
    else "\nSome numbers differ: send this output.\n")
cat("All checks:", out_csv, "\n")
