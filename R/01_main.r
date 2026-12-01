#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' UHI‑related temperature‑attributable deaths for 49 cities, with 95% CIs
#' Uses per‑city ERFs recentered to MMT (one CSV per city)
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

library(tidyverse)
library(lubridate)
library(ggpubr)
library(dlnm)
library(readxl)
library(zoo)
library(patchwork)
library(stringr)

options(mc.cores = parallel::detectCores())
options(warn = 1)

# Set path to model
library(rstan)
library(cmdstanr)
library(shinystan)

# make sure it compiles on your system
stan_model <- cmdstan_model("stan/find_se.stan", force_recompile = T)

#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' read in city ERFS, temps, and mortality
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

source("R/00_functions.R")
source("R/02_readCityErfs.R")
source("R/03_readTemp.R")
source("R/04_readMortality.R")

#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' get AF
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

get_AN_city <- function(i) {
  
  # ******
  # i = 1
  # ******
  
  city_key_arg = city_info$city_key[i] 
  fips5 = city_info$fips5[i]
  
  cat(city_key_arg, '\t')
  
  this_info <- city_info %>%
    filter(city_key == !!city_key_arg) %>%
    slice(1)
  
  if (nrow(this_info) == 0) {
    stop("City key not found in city_info: ", city_key_arg)
  }
  
  this_city <- this_info$city
  
  this_erf <- erfs %>%
    filter(city_key == !!city_key_arg)
  
  if(any(is.na(this_erf))) {
   stop('erf not cleaned')
  }

  if (nrow(this_erf) == 0) {
    stop("No ERF data for city: ", this_city)
  }
  
  if (any(this_erf$rr < 1.0, na.rm = TRUE)) {
    warning("Some RR values < 1 for ", this_city,
            ". Attributable numbers will be negative for protective ranges.")
  }
  
  this_temp <- temp_df %>%
    filter(city_key == !!city_key_arg)
  
  if (nrow(this_temp) == 0) {
    stop("No temperature data for city: ", this_city)
  }
  
  this_county5 <- pad5(fips5)
  
  wk_df <- weekly_mortality_clean %>%
    filter(StCoFIPS == this_county5) %>%
    rename(weekly_deaths = deaths_num)
  
  if (nrow(wk_df) == 0) {
    warning("No weekly mortality rows for FIPS ", this_county5,
            " (", this_city, "). Results will be NA.")
  }
  
  temp_min <- (min(this_temp$date, na.rm = TRUE))
  temp_max <- (max(this_temp$date, na.rm = TRUE))
  
  if ("week_end" %in% names(wk_df) && any(!is.na(wk_df$week_end))) {
    wk_min <- (min(wk_df$week_end, na.rm = TRUE) - 6)
    wk_max <- (max(wk_df$week_end, na.rm = TRUE))
  } else {
    wk_min <- as.Date(paste0(min(wk_df$year, na.rm = TRUE), "-01-01"))
    wk_max <- as.Date(paste0(max(wk_df$year, na.rm = TRUE), "-12-31"))
  }
  
  cal_start <- (min(temp_min, wk_min, na.rm = TRUE))
  cal_end   <- (max(temp_max, wk_max, na.rm = TRUE))
  
  calendar <- tibble(
    date   = seq(cal_start, cal_end, by = "day"),
    year   = lubridate::year(date),
    X_week = lubridate::epiweek(date),
    month  = lubridate::month(date)
  )
  
  # get full df
  this_temp2 <- this_temp %>%
    dplyr::select(date, tmean_obs, tmean_noUHI) %>%
    right_join(calendar, by = "date") %>%
    mutate(
      city     = this_city,
      city_key = city_key_arg
    )
  
  sub_full_df <- this_temp2 %>%
    left_join(wk_df, by = c("year","X_week")) %>%
    group_by(year, X_week) %>%
    mutate(days_in_week = n()) %>%
    ungroup() %>%
    mutate(
      weekly_deaths = tidyr::replace_na(weekly_deaths, 0),
      daily_deaths  = if_else(days_in_week > 0, weekly_deaths / days_in_week, 0)
    ) %>% arrange(date)
  
  # add back in the code to na.approx the 
  sub_full_df$tmean_obs <- na.approx( sub_full_df$tmean_obs)
  sub_full_df$tmean_noUHI <- na.approx( sub_full_df$tmean_noUHI)
  
  # Quick check that daily deaths sum back to weekly totals
  chk <- sub_full_df %>%
    group_by(year, X_week) %>%
    summarise(
      n = n(),
      sum_daily = sum(daily_deaths),
      weekly    = first(weekly_deaths),
      .groups   = "drop"
    )

  stopifnot(all(abs(chk$sum_daily - chk$weekly) < 1e-6))

  if(nrow(sub_full_df) == 0 ) stop("City key not found in full_df")
  
  # Checks
  stopifnot(!any(is.na(sub_full_df$date)))
  stopifnot(!any(is.na(sub_full_df$daily_deaths)))
  stopifnot(!any(is.na(sub_full_df$tmean_obs)))
  stopifnot(!any(is.na(sub_full_df$tmean_noUHI)))
  
  
  # Inputs
  x_values    <- round(this_erf$temp, 1)
  x_cen       <- round(unique(this_erf$mmt))
  x_fun       <- "bs"
  x_degree    <- 4
  x_knots     <- stats::quantile(this_temp2$tmean_obs,
                                 probs = c(0.10, 0.75, 0.90),
                                 na.rm = TRUE)
  x_intercept <- FALSE
  
  # updated to include the expanded boundary conditions
  # this should also include x_values
  x_Boundary  <- range(sub_full_df$tmean_obs, 
                       sub_full_df$tmean_noUHI,
                       x_values)
  
  
  # huh it seems like noUHI is both lower and higher
  
  RRfit       = this_erf$rr
  RRlo        = this_erf$rr_lo
  RRhi        = this_erf$rr_hi
  MMT         = unique(this_erf$mmt)
  
  # update x_degree so there are slightly fewer variables
  # x_degree = 2
  
  # AN comparison
  AN_comparison <- get_AN_comparison(
    RRfit       = this_erf$rr,
    RRlo        = this_erf$rr_lo,
    RRhi        = this_erf$rr_hi,
    date_vec    = sub_full_df$date,
    deaths      = sub_full_df$daily_deaths,
    MMT         = unique(this_erf$mmt),
    temp_base   = sub_full_df$tmean_obs,
    temp_noUHI  = sub_full_df$tmean_noUHI, 
    x_values    = x_values,
    x_fun       = x_fun,
    x_degree    = x_degree,
    x_cen       = x_cen,
    x_knots     = x_knots,
    x_intercept = x_intercept,
    x_Boundary  = x_Boundary
  )
  
  # outputs
  xbase       <- AN_comparison$base
  xbase$type  <- 'base'
  xnoUHI      <- AN_comparison$noUHI
  xnoUHI$type <- 'noUHI'
  xdiff       <- AN_comparison$diff
  xdiff$type  <- 'diff'
  
  all_out <- rbind(xbase, xnoUHI, xdiff)
  
  # city, city_key, state, region,
  all_out$city     <- this_info$city
  all_out$city_key <- this_info$city_key
  all_out$state    <- this_info$state
  all_out$fips5    <- this_info$fips5
  all_out$region   <- this_info$region
  all_out$total_deaths <- sum(sub_full_df$daily_deaths)
  
  #
  new_erf <- AN_comparison$plot_df_test
  new_erf$city     <- this_info$city
  new_erf$city_key <- this_info$city_key
  new_erf$state    <- this_info$state
  new_erf$fips5    <- this_info$fips5
  new_erf$region   <- this_info$region
  new_erf$total_deaths <- sum(sub_full_df$daily_deaths)
  
  # output
  list(
    new_erf     = new_erf,
    city_totals = all_out,
    xcoef = AN_comparison$xcoef,
    xvcov = AN_comparison$xvcov
  )
  
}

# ---- Run for all 49 cities --------------------------------------------------

# this should be robust to seed
set.seed(12345)
#set.seed(12346)

# get_AN_city("portland", "41051")
nn = nrow(city_info)
# nn = 1
results_list <- lapply(1:nn, function(i) {
  get_AN_city(i)
})

new_erfs_all      <- purrr::map_dfr(results_list, "new_erf")
city_totals_all  <- purrr::map_dfr(results_list, "city_totals")

# Optional: save the summary table for later use
readr::write_csv(new_erfs_all, "outputs/efs_all.csv")
readr::write_csv(city_totals_all, "outputs/UHI_49cities_AN_with_95CI.csv")

save(list = objects(), file= 'outputs/session.RData')

