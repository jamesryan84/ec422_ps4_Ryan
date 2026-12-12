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


  
)
