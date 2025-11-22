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

source("00_functions.R")
options(warn = 2)

#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' read in city ERFS, temps, and mortality
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

source("02_readCityErfs.R")
source("03_readTemp.R")
source("04_readMortality.R")

#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' get AF
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

# ---- AF helper: rebuild AF from ERF (same logic as before) -----------------

get_AN <- function(
    RRfit,
    date_vec,
    deaths,
    temp,
    x_values,
    x_cen,
    x_degree,
    x_fun,
    x_knots,
    x_intercept,
    x_Boundary) {
  
  # get logRR fit
  log_RRfit <- log(RRfit)
  
  # get a recentered basis
  newbasis <- onebasis(x = x_values, fun = x_fun, knots = x_knots,
                       degree = x_degree, intercept = x_intercept,
                       Boundary.knots = x_Boundary)
  
  basiscen <- onebasis(x = x_cen, fun = x_fun, knots = x_knots,
                       degree = x_degree, intercept = x_intercept,
                       Boundary.knots = x_Boundary)
  
  newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
  
  # get coefficients
  newcoef <- MASS::ginv(newbasis) %*% log_RRfit
  
  # get vcov by inverting Fisher information matrix for 
  # a quasipoisson regression
  beta_x <- newbasis %*% newcoef
  exp_beta_x <- exp(beta_x)
  
  mu_X <- matrix(NA, ncol = ncol(newbasis), nrow = nrow(newbasis))
  for(i in 1:nrow(newbasis)) {
    mu_X[i, ] = exp_beta_x[i] * newbasis[i, ]
  }
  
  # MINVERSE(MMULT(TRANSPOSE(AH8:AV130),R8:AF130))
  test_vcov <- MASS::ginv(t(mu_X) %*% newbasis)
  
  ### -------------------------
  # Now calculate AN
  
  newbasis2 <- onebasis(x = temp, 
                        ## same otherwise
                        fun = x_fun,
                        knots = x_knots, 
                        degree = x_degree,
                        intercept = x_intercept)
  
  newbasis2 <- scale(newbasis2, center = basiscen, scale = FALSE)
  
  ##
  nsim = 1000
  coefsim <- MASS::mvrnorm(nsim,newcoef,test_vcov)
  
  AN_SIM <- vector("list", nsim)
  
  for(s in seq(nsim)) {
    
    # COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
    AN_SIM[[s]] <- (1-exp(-newbasis2%*%coefsim[s,]))*deaths
  }
  
  AN_SIM_mat <- do.call(cbind, AN_SIM)
  
  AN_med = apply(AN_SIM_mat, 1, median)
  AN_lb  = apply(AN_SIM_mat, 1, \(x) quantile(x, probs = 0.025))
  AN_ub  = apply(AN_SIM_mat, 1, \(x) quantile(x, probs = 0.975))
  
  out <- data.frame(
    date = date_vec,
    AN_med, AN_lb, AN_ub
  )
  
  return(out)
  
}

# ---- Core function: one city -> daily AN + yearly totals with 95% CI -------

get_AN_city <- function(city_key_arg, fips5) {
  
  # ******
  # city_key_arg = 'portland'
  # fips5 =  '41051'
  # ******
  
  cat(city_key_arg, '\t')
  
  this_info <- city_info %>%
    filter(city_key == !!city_key_arg) %>%
    slice(1)
  
  if (nrow(this_info) == 0) {
    stop("City key not found in city_info: ", city_key_arg)
  }
  
  this_city <- this_info$city
  
  this_erf <- erfs %>%
    filter(city_key == !!city_key_arg) %>%
    mutate(temp = round(temp, 5)) %>%
    data.frame()
  
  # this_erf[440:445,]
  # this_erf$temp[441] == this_erf$temp[442]
  # this_erf$temp[441]
  # this_erf$temp[442]
  
  if(any(is.na(this_erf))) {
   # warning("erf cleaned")
    this_erf[is.na(this_erf)] <- NA
    
    this_erf <- this_erf %>%
      ungroup() %>%
      group_by(city, temp, mmt) %>%
      summarize(
        .groups = 'keep',
        rr    = mean(rr, na.rm = T),
        rr_lo = mean(rr_lo, na.rm  = T),
        rr_hi = mean(rr_hi, na.rm = T)
      ) 
    this_erf <- subset(this_erf, !is.na(rr))
  }

  if(any(is.na(this_erf))) stop()
  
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
    filter(StCoFIPS == this_county5)
  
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
  
  
  # --- get full df --------------------------
  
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
  
  stopifnot(!any(is.na(sub_full_df$date)))
  stopifnot(!any(is.na(sub_full_df$daily_deaths)))
  stopifnot(!any(is.na(sub_full_df$tmean_obs)))
  stopifnot(!any(is.na(sub_full_df$tmean_noUHI)))
  
  
  # --- Build AF curves (mean, lo, hi) from the ERF --------------------------
  x_values    <- round(this_erf$temp, 1)
  x_cen       <- round(unique(this_erf$mmt))
  x_fun       <- "bs"
  x_degree    <- 4
  x_knots     <- stats::quantile(this_temp2$tmean_obs,
                                 probs = c(0.10, 0.75, 0.90),
                                 na.rm = TRUE)
  x_intercept <- FALSE
  x_Boundary  <- range(x_values, na.rm = TRUE)
  
  # AN baseline
  AN_baseline <- get_AN(
    RRfit       = this_erf$rr,
    date_vec    = sub_full_df$date,
    deaths      = sub_full_df$daily_deaths,
    temp        = sub_full_df$tmean_obs,
    x_values    = x_values,
    x_fun       = x_fun,
    x_degree    = x_degree,
    x_cen       = x_cen,
    x_knots     = x_knots,
    x_intercept = x_intercept,
    x_Boundary  = x_Boundary
  )
  
  # AN no UHI
  AN_noUHI <- get_AN(
    RRfit       = this_erf$rr,
    date_vec    = sub_full_df$date,
    deaths      = sub_full_df$daily_deaths,
    temp        = sub_full_df$tmean_noUHI,
    x_values    = x_values,
    x_fun       = x_fun,
    x_degree    = x_degree,
    x_cen       = x_cen,
    x_knots     = x_knots,
    x_intercept = x_intercept,
    x_Boundary  = x_Boundary
  )
  
  names(AN_baseline)[2:4] <- c("AN_obs_mean", "AN_obs_lo", "AN_obs_hi")
  names(AN_noUHI)[2:4] <- c("AN_noUHI_mean", "AN_noUHI_lo", "AN_noUHI_hi")
  
  head(sub_full_df)
  
  sub_full_df <- left_join(sub_full_df, AN_baseline, by = join_by(date))
  sub_full_df <- left_join(sub_full_df, AN_noUHI, by = join_by(date))
  sub_full_df$MMT <- unique(this_erf$mmt)
  
  # --- Apply AF curves to daily temperatures ---------------------------------

  sub_full_df <- sub_full_df %>%
    mutate(
      delta_AN_mean = AN_obs_mean   - AN_noUHI_mean,
      delta_AN_lo   = AN_obs_lo     - AN_noUHI_lo,
      delta_AN_hi   = AN_obs_hi     - AN_noUHI_hi,
      MMT           = MMT,
      obs_type      = ifelse(tmean_obs   > MMT, "HOT","COLD"),
      noUHI_type    = ifelse(tmean_noUHI > MMT, "HOT","COLD")
    )
  
  # Yearly totals for this city (Observed, No‑UHI, and Net) with CI
  city_totals <- sub_full_df %>%
    summarise(
      obs_total_mean   = sum(AN_obs_mean),
      obs_total_lo     = sum(AN_obs_lo),
      obs_total_hi     = sum(AN_obs_hi),
      noUHI_total_mean = sum(AN_noUHI_mean),
      noUHI_total_lo   = sum(AN_noUHI_lo),
      noUHI_total_hi   = sum(AN_noUHI_hi),
      net_total_mean   = sum(delta_AN_mean),
      net_total_lo     = sum(delta_AN_lo),
      net_total_hi     = sum(delta_AN_hi),
      .groups = "drop"
    ) %>%
    mutate(
      city      = this_city,
      city_key  = city_key_arg,
      state     = this_info$state,
      region    = this_info$region
    ) %>%
    dplyr::select(
      city, city_key, state, region,
      obs_total_mean, obs_total_lo, obs_total_hi,
      noUHI_total_mean, noUHI_total_lo, noUHI_total_hi,
      net_total_mean, net_total_lo, net_total_hi
    )
  
  list(
    full_df     = sub_full_df,
    city_totals = city_totals
  )
}

# ---- Run for all 49 cities --------------------------------------------------

results_list <- purrr::map2(
  .x = city_info$city_key,
  .y = city_info$fips5,
  .f = ~ get_AN_city(city_key_arg = .x, fips5 = .y)
)

full_ts_all      <- purrr::map_dfr(results_list, "full_df")
city_totals_all  <- purrr::map_dfr(results_list, "city_totals")

# Optional: save the summary table for later use
readr::write_csv(city_totals_all, "UHI_49cities_AN_with_95CI.csv")

# ---- Bar chart: net UHI‑attributable deaths with 95% CI --------------------

plot_df <- city_totals_all %>%
  mutate(city = reorder(city, net_total_mean))

p_bar <- ggplot(plot_df,
                aes(x = city, y = net_total_mean, fill = region)) +
  geom_col() +
  geom_errorbar(aes(ymin = net_total_lo, ymax = net_total_hi), width = 0.3) +
  # mean as a dot
  geom_point(aes(y = net_total_mean),
             colour = "black",
             size   = 1.8) +
  coord_flip() +
  facet_grid(region ~ ., scales = "free_y") +  # <-- facet by region (one column, many rows)
  theme_classic() +
  labs(
    x    = NULL,
    y    = "Net UHI-attributable deaths (Observed − No-UHI, 2023)",
    fill = "Region"
  )

print(p_bar)



ggsave("UHI_49cities_net_AN_with_95CI.png",
       plot   = p_bar,
       width  = 12,
       height = 10,
       dpi    = 600)
