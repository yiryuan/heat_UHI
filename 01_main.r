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
  test_vcov <- ginv(t(mu_X) %*% newbasis)
  
  ### -------------------------
  # Now calculate AN
  
  newbasis2 <- onebasis(x = temp, 
                        ## same otherwise
                        fun = x_fun,
                        knots = x_knots, 
                        degree = x_degree,
                        intercept = x_intercept)
  
  newbasis2 <- scale(newbasis2, center = basiscen, scale = FALSE)

  coefsim <- MASS::mvrnorm(nsim,xcoef,xvcov)
  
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
  # city_key_arg = 'arlington'
  # fips5 =  '48439'
  # ******
  
  this_info <- city_info %>%
    filter(city_key == !!city_key_arg) %>%
    slice(1)
  
  if (nrow(this_info) == 0) {
    stop("City key not found in city_info: ", city_key_arg)
  }
  
  this_city <- this_info$city
  
  this_erf <- erfs %>%
    filter(city_key == !!city_key_arg)
  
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
  
  # --- Build AF curves (mean, lo, hi) from the ERF --------------------------
  x_values    <- round(this_erf$temp, 1)
  x_cen       <- round(unique(this_erf$mmt))
  x_fun       <- "bs"
  x_degree    <- 4
  x_knots     <- stats::quantile(this_temp$tmean_obs,
                                 probs = c(0.10, 0.75, 0.90),
                                 na.rm = TRUE)
  x_intercept <- FALSE
  x_Boundary  <- range(x_values, na.rm = TRUE)
  
  # AF from mean RR
  af_mean <- get_AF(
    RRfit       = this_erf$rr,
    x_values    = x_values,
    x_fun       = x_fun,
    x_degree    = x_degree,
    x_cen       = x_cen,
    x_knots     = x_knots,
    x_intercept = x_intercept,
    x_Boundary  = x_Boundary
  )
  
  # Force AF = 0 at the MMT
  MMT <- this_erf$mmt[1]
  
  fix_mmt_zero <- function(af_tbl, MMT) {
    idx <- which.min(abs(af_tbl$x_values - MMT))
    if (length(idx) == 1) {
      af_tbl$AF[idx] <- 0
    }
    af_tbl
  }
  
  af_mean <- fix_mmt_zero(af_mean, MMT)
  af_lo   <- fix_mmt_zero(af_lo,   MMT)
  af_hi   <- fix_mmt_zero(af_hi,   MMT)
  
  # Interpolate AF for arbitrary daily temperatures
  eval_AF <- function(temp_ts, af_tbl) {
    x <- af_tbl$x_values
    y <- af_tbl$AF
    
    # keep only finite pairs
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]; y <- y[ok]
    
    # if for some reason we have too few points, just return zeros
    if (length(x) < 2L) {
      return(rep(0, length(temp_ts)))
    }
    
    # approx() does linear interpolation; rule = 2 clamps outside the range
    stats::approx(
      x    = x,
      y    = y,
      xout = temp_ts,
      rule = 2,
      ties = "ordered"
    )$y
  }
  
  
  # --- Weekly deaths -> daily deaths calendar --------------------------------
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
  
  this_temp2 <- this_temp %>%
    select(date, tmean_obs, tmean_noUHI) %>%
    right_join(calendar, by = "date") %>%
    mutate(
      city     = this_city,
      city_key = city_key_arg
    )
  
  full_df <- this_temp2 %>%
    left_join(wk_df, by = c("year","X_week")) %>%
    group_by(year, X_week) %>%
    mutate(days_in_week = n()) %>%
    ungroup() %>%
    mutate(
      weekly_deaths = tidyr::replace_na(weekly_deaths, 0),
      daily_deaths  = if_else(days_in_week > 0, weekly_deaths / days_in_week, 0)
    )
  
  # Quick check that daily deaths sum back to weekly totals
  chk <- full_df %>%
    group_by(year, X_week) %>%
    summarise(
      sum_daily = sum(daily_deaths),
      weekly    = first(weekly_deaths),
      .groups   = "drop"
    )
  stopifnot(all(abs(chk$sum_daily - chk$weekly) < 1e-6))
  
  # --- Apply AF curves to daily temperatures ---------------------------------
  full_df$AF_obs_mean   <- eval_AF(full_df$tmean_obs,   af_mean)
  full_df$AF_obs_lo     <- eval_AF(full_df$tmean_obs,   af_lo)
  full_df$AF_obs_hi     <- eval_AF(full_df$tmean_obs,   af_hi)
  
  full_df$AF_noUHI_mean <- eval_AF(full_df$tmean_noUHI, af_mean)
  full_df$AF_noUHI_lo   <- eval_AF(full_df$tmean_noUHI, af_lo)
  full_df$AF_noUHI_hi   <- eval_AF(full_df$tmean_noUHI, af_hi)
  
  
  full_df <- full_df %>%
    mutate(
      AN_obs_mean   = AF_obs_mean   * daily_deaths,
      AN_obs_lo     = AF_obs_lo     * daily_deaths,
      AN_obs_hi     = AF_obs_hi     * daily_deaths,
      AN_noUHI_mean = AF_noUHI_mean * daily_deaths,
      AN_noUHI_lo   = AF_noUHI_lo   * daily_deaths,
      AN_noUHI_hi   = AF_noUHI_hi   * daily_deaths,
      delta_AN_mean = AN_obs_mean   - AN_noUHI_mean,
      delta_AN_lo   = AN_obs_lo     - AN_noUHI_lo,
      delta_AN_hi   = AN_obs_hi     - AN_noUHI_hi,
      MMT           = MMT,
      obs_type      = ifelse(tmean_obs   > MMT, "HOT","COLD"),
      noUHI_type    = ifelse(tmean_noUHI > MMT, "HOT","COLD")
    )
  
  # Yearly totals for this city (Observed, No‑UHI, and Net) with CI
  city_totals <- full_df %>%
    summarise(
      obs_total_mean   = sum(AN_obs_mean,   na.rm = TRUE),
      obs_total_lo     = sum(AN_obs_lo,     na.rm = TRUE),
      obs_total_hi     = sum(AN_obs_hi,     na.rm = TRUE),
      noUHI_total_mean = sum(AN_noUHI_mean, na.rm = TRUE),
      noUHI_total_lo   = sum(AN_noUHI_lo,   na.rm = TRUE),
      noUHI_total_hi   = sum(AN_noUHI_hi,   na.rm = TRUE),
      net_total_mean   = sum(delta_AN_mean, na.rm = TRUE),
      net_total_lo     = sum(delta_AN_lo,   na.rm = TRUE),
      net_total_hi     = sum(delta_AN_hi,   na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      city      = this_city,
      city_key  = city_key_arg,
      state     = this_info$state,
      region    = this_info$region
    ) %>%
    select(
      city, city_key, state, region,
      obs_total_mean, obs_total_lo, obs_total_hi,
      noUHI_total_mean, noUHI_total_lo, noUHI_total_hi,
      net_total_mean, net_total_lo, net_total_hi
    )
  
  list(
    full_df     = full_df,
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
