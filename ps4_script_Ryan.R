library(tidyverse)
library(progressr)
library(fpp3)
library(BVAR)

## 2.1: The Data
liquor_raw <- read_csv(
  "data/MRTSSM4453USN.csv",
  na = ".",
  col_types = cols(
    observation_date = col_date(format = "%Y-%m-%d"),
    MRTSSM4453USN = col_double()
  )
)

liquor <- liquor_raw |>
  transmute(Month = yearmonth(observation_date), sales = MRTSSM4453USN) |>
  as_tsibble(index = Month) |>
  filter(Month <= yearmonth("2019 Dec"))

has_gaps(liquor)

liquor |> autoplot(sales) + labs(
  title = "US Liquor Sales", x = NULL, y = "Millions of Dollars")

liquor |> gg_season(sales) + labs(
  title = "Seasonal Pattern in US Liquor Sales", 
  y = "Millions of Dollars") + theme_minimal()

The high months appear to be December and the summer months
of July and August, while the lower months are January and February.
The seasonal swings definitely grow  with the level of the series. 
I believe logarithms would work very well here and make
the seasonal swings more consistent over time. 

## 2.2: Fit Both Models

liquor_fit <- liquor |>
  model(arima = ARIMA(log(sales)),
        ets   = ETS(log(sales)))

liquor_fit |> select(arima) |> report()
liquor_fit |> select(ets) |> report()

The chosen model was an ARIMA(1,0,2)(2,1,1)[12] with drift. 
The model doesnt have nonseasonal differencing but differences 
the series once on a seasonal basis to address
annual seasonality. 

The ETS model is an ETS(A,A,A) meaning it has additive
errors, an additive trend and additive seasonality. 

liquor_fit |> select(arima) |> gg_tsresiduals()

liquor_fit |>
  select(arima) |>
  augment() |>
  features(.innov, ljung_box, lag = 24, dof = 6)

Since the p-value for the Ljung-Box test  is less than 
0.05 we reject the null hypothesis that the residuals 
are uncorrelated, suggesting they are not white noise
and there is still some structure in sales that the ARIMA
didnt capture. 

## 2.3: The Horse Race
  
liquor_cv <- liquor |>
  stretch_tsibble(.init = 120, .step = 1) |>
  filter(.id < max(.id))

with_progress({
  liquor_cv_fit <- liquor_cv |>
    model(
      snaive = SNAIVE(sales),
      ets    = ETS(log(sales)),
      arima  = ARIMA(log(sales))
    )
})

saveRDS(liquor_cv_fit, "results/liquor_cv_fit.rds")

There are 216 different forecast origins in this TS-CV.

liquor_cv_fc <- liquor_cv_fit |>
  forecast(h = 1)

liquor_cv_fc |>
  accuracy(liquor, measures = list(RMSE = RMSE, MAE = MAE))

The firts forecast is in January 2002 and the last 
forecast is in December 2019. The ARIMA forecasts
the most accurately with an RMSE of 81.4 and an
MAE of 65.7. Both metrics agree, with ARIMA performing
the best both times. 

## 2.4: Are the Differences Significant?

liquor_errs <- liquor_cv_fc |>
  as_tibble() |>
  left_join(as_tibble(liquor) |> select(Month, actual = sales),
            by = "Month") |>
  mutate(e = actual - .mean) |>
  select(Month, .model, e) |>
  pivot_wider(names_from = .model, values_from = e)

forecast::dm.test(liquor_errs$arima, liquor_errs$ets, 
                  h = 1, power = 2)

forecast::dm.test(liquor_errs$arima, liquor_errs$snaive,
                  h = 1, power = 2)

Both Diebold-Mariano tests produced statistically 
significant results indicating that the ARIMA forecasts
more accurately than the ETS and SNAIVE. If I were the 
liquor chain I would choose the ARIMA as it has demonstrated
the strongest out-of-sample Performance.

## Part 3: Forecast Combination

liquor_combo_fc <- liquor_cv_fit |>
  mutate(combo = (arima + ets) / 2) |>
  forecast(h = 1)

liquor_combo_fc |>
  accuracy(liquor, measures = list(RMSE = RMSE, MAE = MAE))

The equal weight performs better than the ETS and SNAIVe
but worse than the ARIMA according to the RMSE and MAE.
This might be because it gives equal weight to the 
less accurate ETS. 

cor(liquor_errs$arima, liquor_errs$ets)

The correlation is .8783 indicating a strong positive
correlation meaning the two models
make similar errors and therefore the combination 
of the two models is not very helpful. Also the 
Diebold Mariano Test showed that the ARiMA is significantly
more accurate than the ETS, meaning giving equal weight 
to the ETS just reduces accuracy.

## 4.1: The Data

qd_raw <- read_csv("data/fredqd_2026-09.csv", show_col_types = FALSE) |>
  slice(-(1:2))

growth <- function(x) 100 * difference(log(x))

qd <- qd_raw |>
  mutate(date = as.Date(sasdate, "%m/%d/%Y")) |>
  transmute(date,
            gdp    = growth(GDPC1),     # real GDP
            cons   = growth(PCECC96),   # real consumption
            inv    = growth(GPDIC1),    # real investment
            emp    = growth(PAYEMS),    # payroll employment
            infl   = growth(GDPCTPI),   # GDP price index
            unrate = difference(UNRATE),     # unemployment rate
            ffr    = difference(FEDFUNDS),   # federal funds rate
            gs10   = difference(GS10)) |>    # 10-year Treasury yield
  filter(date >= as.Date("1960-03-01"), date <= as.Date("2019-12-01"))

y <- qd |> select(-date) |> as.matrix()

nrow(y)
head(y)

N <- nrow(y)
origins <- 120:(N - 1)
actual <- y[121:N, ]

The expanding TS-CV will produce 120 one quarter ahead
forecasts. The first forecast is for 1990 Q1 and the 
last forecast is for 2019 Q4. 


## 4.2: OlS VARs

var_ols_fc <- function(z, p) {
  e <- embed(z, p + 1)            # columns: y_t, then its lags 1 to p
  M <- ncol(z)                    # number of variables
  B <- coef(lm(e[, 1:M] ~ e[, -(1:M)]))
  x <- c(1, t(z[nrow(z):(nrow(z) - p + 1), ]))   # constant, latest p lags
  x %*% B
}

fc_var1 <- NULL
fc_var4 <- NULL
for (T in origins) {
  fc_var1 <- rbind(fc_var1, var_ols_fc(y[1:T, ], 1))
  fc_var4 <- rbind(fc_var4, var_ols_fc(y[1:T, ], 4))
}

rmse_by_var <- function(f) sqrt(colMeans((actual - f)^2))

rmse_by_var(fc_var1)
rmse_by_var(fc_var4)

The VAR(1) forecasts more accuractely than the VAR(4)
for seven of the eight variables. The VAR(4) only outperforms
the VAR(1) for inflation. The smaller VAR(1) forecasts
better as it sacrifices flexibility for lower estimate variance
which results in better out-of-sample performance. The VAR(4)
also has more parameters to estimate which can lead to overfitting 
and worse out-of-sample performance.

## 4.3: A BVAR

bvar_cv <- function(lambda) {
  pr <- bv_priors(hyper = "lambda",
                  mn = bv_mn(lambda = bv_lambda(mode = lambda, sd = 0.4,
                                                min = 0.999 * lambda,
                                                max = 1.001 * lambda),
                             b = 0))
  fc <- NULL
  
  p <- progressr::progressor(steps = length(origins)) # ADD THIS
  
  for (T in origins) {
    fit_T <- bvar(y[1:T, ], lags = 4, priors = pr,
                  n_draw = 2000, n_burn = 1000, verbose = TRUE)
    x <- c(1, t(y[T:(T - 3), ]))         # constant and 4 lags of each variable
    fc <- rbind(fc, x %*% coef(fit_T))   # forecast of y_{T+1}
  }
  fc
}

set.seed(422)
system.time(fc_bvar_03 <- bvar_cv(0.3))
saveRDS(fc_bvar_03, "results/fc_bvar_03.rds")

set.seed(422)
system.time(fc_bvar_005 <- bvar_cv(0.05))

var_results <- tibble(
  Variable = colnames(y),
  `VAR(1)` = rmse_by_var(fc_var1),
  `VAR(4)` = rmse_by_var(fc_var4),
  `BVAR(4), lambda = 0.3` = rmse_by_var(fc_bvar_03),
  `BVAR(4), lambda = 0.05` = rmse_by_var(fc_bvar_005)
)

saveRDS(var_results, "results/var_results.rds")

var_results |> knitr::kable(digits = 3)

The BVAR(4) with lambda = 0.3 outperforms the OLS VAR(4)
for all eight variables. The BVAR shrinks the coefficients towards zero
reducing estimate error and the risk of overfitting which
improves accuracy.

The BVAR(4) with λ = 0.3 outperforms the VAR(1) for three of the eight variables: investment, inflation, and the 10-year Treasury yield. 
The VAR(1) performs better for the remaining five variables. 
This suggests that including additional lags with shrinkage can improve forecasts for some variables, 
but the smaller VAR(1) remains competitive.

Reducing λ to 0.05 worsens forecasting accuracy for seven of the eight variables compared to λ = 0.3, 
with the federal funds rate being the only exception. 
This suggests that excessive shrinkage can introduce too much bias by shrinking useful coefficients too close to zero.
Moderate shrinkage appears to provide a better balance between bias and variance for most variables.

No. If we use these results to select the best forecasting model, we are using the same sample for both model selection and model evaluation. 
This introduces model selection bias, 
meaning the winning models RMSE may be overly optimistic because it was selected partly based on its performance in this particular sample. 
A separate, untouched test sample would provide a fairer estimate of its future forecasting accuracy.

e_var4 <- actual[, "gdp"] - fc_var4[, 1]
e_bvar <- actual[, "gdp"] - fc_bvar_03[, 1]

forecast::dm.test(e_var4, e_bvar, h = 1, power = 2)

Since the p-value is below 0.05 we reject the null
hypothesis of equal forecasting accuracy at the 5% 
significance level. Therefore the BVAR(4) forecasts
GDP growth more accurately than the OLS VAR(4)

e_var4_ffr <- actual[, "ffr"] - fc_var4[, 7]
e_bvar_ffr <- actual[, "ffr"] - fc_bvar_03[, 7]

forecast::dm.test(e_var4_ffr, e_bvar_ffr, h = 1, power = 2)

For federal funds rate, the p-value is below .05 suggesting
the BVAR(4) forecasts the federal funds rate more
accurately than the OLs(4) for this variable. The results 
strenghten these findings by showing that shrinkage improves forecasting accuracy
as it reduces overfitting. 

## 5.1: The Data

md_raw <- read_csv("data/fredmd_2026-09.csv", show_col_types = FALSE)
tcode <- unlist(md_raw[1, -1])
md <- md_raw[-1, ] |> mutate(date = as.Date(sasdate, "%m/%d/%Y"))

transform_series <- function(x, code) {
  d <- function(v) c(NA, diff(v))
  switch(as.character(code),
         "1" = x,                      # level
         "2" = d(x),                   # first difference
         "3" = d(d(x)),                # second difference
         "4" = log(x),                 # log
         "5" = 100 * d(log(x)),        # growth rate
         "6" = 100 * d(d(log(x))),     # change in the growth rate
         "7" = d(x / dplyr::lag(x) - 1))
}

fm <- map2_dfc(md[names(tcode)], tcode, transform_series) |>
  mutate(date = md$date, .before = 1) |>
  filter(date >= as.Date("1960-03-01"), date <= as.Date("2019-12-01"))

fm <- fm[, colSums(is.na(fm)) == 0]

dim(fm)

tcode[c("INDPRO", "PAYEMS", "CPIAUCSL", "FEDFUNDS")]

Industrial Production is transformed by giving its approximate montly growth rate
Payroll is given its approxmately monthly growth rate.
The consumer price index is transformed by taking 100 times the second difference of its logarithm, giving the approximate monthly change in the inflation rate.
FEDFUNDS: The federal funds rate is transformed by taking its first difference, giving the monthly change in the interest rate in percentage points.
The federal funds rate is already expressed as a percentage, so taking its first difference measures changes in the interest rate in percentage points. Industrial production is measured as an index that generally grows over time, so taking the first difference of its logarithm measures its percentage growth rate.

## 5.2: Estimate the Factors

Z <- fm |> select(-date) |> as.matrix()

pc <- prcomp(scale(Z))

summary(pc)$importance[, 1:5]

The first 3 factors explain 29.45% of the total variation
across all 121 series. 

F1 <- pc$x[, 1] * sign(cor(pc$x[, 1], fm$INDPRO))

tibble(date = fm$date, F1 = F1) |>
  ggplot(aes(date, F1)) +
  geom_line() +
  labs(title = "First Factor from FRED-MD", x = NULL, y = NULL) +
  theme_minimal()

sort(abs(cor(pc$x[, 1], Z))[1, ], decreasing = TRUE)[1:8]
sort(abs(cor(pc$x[, 2], Z))[1, ], decreasing = TRUE)[1:8]

## 5.3: Replicate the Horse Race from Class

ip <- fm$INDPRO
n <- nrow(Z)
init <- which(fm$date == as.Date("1989-12-01"))

e_ar <- NULL
e_fa <- NULL
for (T in init:(n - 1)) {
  F_T <- prcomp(scale(Z[1:T, ]))$x[, 1:3]         # factors using data through T
  d <- data.frame(y_next = ip[2:T], y = ip[1:(T - 1)], F_T[1:(T - 1), ])
  new <- data.frame(y = ip[T], t(F_T[T, ]))
  e_ar <- c(e_ar, ip[T + 1] - predict(lm(y_next ~ y, d), new))
  e_fa <- c(e_fa, ip[T + 1] - predict(lm(y_next ~ ., d), new))
}

c(RMSE_AR = sqrt(mean(e_ar^2)), RMSE_FA = sqrt(mean(e_fa^2)))

The RMSE of the AR(1) model is 0.617, while the RMSE of the AR(1) with three factors is 0.589, matching the results from class. Estimating the factors once using the full sample would introduce information leakage because we would be using future information to make past forecasts.

## 5.4: A Direct Forecast of Inflation

direct_race <- function(series, h = 12, r = 3) {
  lv <- md |>
    mutate(log_x = log(.data[[series]]),
           g = 100 * (log_x - lag(log_x))) |>
    filter(date >= as.Date("1960-03-01"), date <= as.Date("2019-12-01"))
  yh <- 100 * (lead(lv$log_x, h) - lv$log_x)      # growth over the next h months
  g  <- lv$g                                      # growth over the latest month
  
  e_ar <- NULL
  e_fa <- NULL
  for (T in init:(n - h)) {
    F_T <- prcomp(scale(Z[1:T, ]))$x[, 1:r, drop = FALSE]
    i <- 1:(T - h)
    d <- data.frame(yh = yh[i], g = g[i], F_T[i, , drop = FALSE])
    new <- data.frame(g = g[T], F_T[T, , drop = FALSE])
    e_ar <- c(e_ar, yh[T] - predict(lm(yh ~ g, d), new))
    e_fa <- c(e_fa, yh[T] - predict(lm(yh ~ ., d), new))
  }
  tibble(series, forecasts = length(e_ar),
         RMSE_AR = sqrt(mean(e_ar^2)), RMSE_FA = sqrt(mean(e_fa^2)),
         MAE_AR = mean(abs(e_ar)), MAE_FA = mean(abs(e_fa)),
         DM_pvalue = forecast::dm.test(e_ar, e_fa, h = h, power = 2,
                                       varestimator = "bartlett")$p.value)
}

direct_race("CPIAUCSL")

Adding the three factors improves the forecast of 12-month CPI inflation. The RMSE decreases from 2.11 to 1.89. The MAE also decreases from 1.58 to 1.35.

The Diebold-Mariano test produces a p-value of 0.000443, which is below both the 5% and 1% significance levels. Therefore, we reject the null hypothesis of equal forecasting accuracy and conclude that the improvement from adding the factors is statistically significant.

