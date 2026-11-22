library(tidyverse)
library(progressr)
library(fpp3)
library(BVAR)

## Section 2.1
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

# The high months appear to be December and the summer months
# of July and August, while the lower months are January and February.
# The seasonal swings definitely grow 
# with the level of the series. I believe logarithms would
# work very well here. 

##Section 2.2

liquor_fit <- liquor |>
  model(arima = ARIMA(log(sales)),
        ets   = ETS(log(sales)))

liquor_fit |> select(arima) |> report()
liquor_fit |> select(ets) |> report()

#There was one seasonal differnce taken in the ARIMA model

liquor_fit |> select(arima) |> gg_tsresiduals()

liquor_fit |>
  select(arima) |>
  augment() |>
  features(.innov, ljung_box, lag = 24, dof = 6)

#resiuals do look like white noise. 

##Section 2.3
  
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

liquor_cv_fc <- liquor_cv_fit |>
  forecast(h = 1)

liquor_cv_fc |>
  accuracy(liquor, measures = list(RMSE = RMSE, MAE = MAE))




