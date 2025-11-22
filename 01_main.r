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

get_AN_comparison <- function(
    RRfit,
    date_vec,
    deaths,
    MMT,
    temp_base,
    temp_noUHI,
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
  
  newbasis2 <- onebasis(x = temp_base, 
                        ## same otherwise
                        fun = x_fun,
                        knots = x_knots, 
                        degree = x_degree,
                        intercept = x_intercept)
  
  newbasis2 <- scale(newbasis2, center = basiscen, scale = FALSE)
  
  ##
  newbasis2_noUHI <- onebasis(x = temp_noUHI, 
                        ## same otherwise
                        fun = x_fun,
                        knots = x_knots, 
                        degree = x_degree,
                        intercept = x_intercept)
  
  newbasis2_noUHI <- scale(newbasis2_noUHI, center = basiscen, scale = FALSE)
  
  ##
  nsim = 1000
  coefsim <- MASS::mvrnorm(nsim,newcoef,test_vcov)
  
  AN_SIM_base  <- vector("list", nsim)
  AN_SIM_noUHI <- vector("list", nsim)
  AN_SIM_diff  <- vector("list", nsim)
  
  for(s in seq(nsim)) {
    
    # COMPUTE THE DAILY CONTRIBUTIONS OF ATTRIBUTABLE DEATHS
    AN_SIM_base[[s]] <- (1-exp(-newbasis2%*%coefsim[s,]))*deaths
    AN_SIM_noUHI[[s]] <- (1-exp(-newbasis2_noUHI%*%coefsim[s,]))*deaths
    AN_SIM_diff[[s]] <- AN_SIM_base[[s]] - AN_SIM_noUHI[[s]]
  }
  
  AN_SIM_mat_base  <- do.call(cbind, AN_SIM_base)
  AN_SIM_mat_noUHI <- do.call(cbind, AN_SIM_noUHI)
  AN_SIM_mat_diff  <- do.call(cbind, AN_SIM_diff)
  
  is_hot <- temp_base > MMT
  
  get_AN_metrics <- function(AN_MAT, is_hot, lab) {
    
    # first sum to annual
    AN_MAT_sum      <- matrix(apply(AN_MAT, 2, sum),nrow = 1)
    AN_MAT_hot_sum  <- matrix(apply(AN_MAT[is_hot,], 2, sum), nrow = 1)
    AN_MAT_cold_sum <- matrix(apply(AN_MAT[!is_hot,], 2, sum), nrow = 1)
    stopifnot(dim(AN_MAT_sum) == c(1, nsim))
    
    # then get stats
    # print(AN_MAT_sum)
    AN_med = apply(AN_MAT_sum, 1, median)
    AN_lb  = apply(AN_MAT_sum, 1, \(x) quantile(x, probs = 0.025))
    AN_ub  = apply(AN_MAT_sum, 1, \(x) quantile(x, probs = 0.975))
    
    hot_AN_med = apply(AN_MAT_hot_sum, 1, median)
    hot_AN_lb  = apply(AN_MAT_hot_sum, 1, \(x) quantile(x, probs = 0.025))
    hot_AN_ub  = apply(AN_MAT_hot_sum, 1, \(x) quantile(x, probs = 0.975))
    
    cold_AN_med = apply(AN_MAT_cold_sum, 1, median)
    cold_AN_lb  = apply(AN_MAT_cold_sum, 1, \(x) quantile(x, probs = 0.025))
    cold_AN_ub  = apply(AN_MAT_cold_sum, 1, \(x) quantile(x, probs = 0.975))
    
    out <- data.frame(
      label = lab,
      AN_med, AN_lb, AN_ub,
      hot_AN_med, hot_AN_lb, hot_AN_ub,
      cold_AN_med, cold_AN_lb, cold_AN_ub
    )
    
    return(out)
    
  }
  

  AN_base_metrics <- get_AN_metrics(AN_SIM_mat_base, is_hot, 'base')
  AN_noUHI_metrics <- get_AN_metrics(AN_SIM_mat_noUHI, is_hot, 'noUHI')
  AN_diff_metrics <- get_AN_metrics(AN_SIM_mat_diff, is_hot, 'diff')

  return(list(base = AN_base_metrics, 
              noUHI = AN_noUHI_metrics, 
              diff = AN_diff_metrics))
  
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
  
  this_info
  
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
  
  any(is.na(sub_full_df))
  
  # add back in the code to na.approx the 
  sub_full_df$tmean_obs <- na.approx( sub_full_df$tmean_obs)
  sub_full_df$tmean_noUHI <- na.approx( sub_full_df$tmean_noUHI)
  
  any(is.na(sub_full_df))
  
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
  
  # AN comparison
  AN_comparison <- get_AN_comparison(
    RRfit       = this_erf$rr,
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
  
  AN_comparison
  
  xbase <- AN_comparison$base
  xbase$type <- 'base'
  xnoUHI <- AN_comparison$noUHI
  xnoUHI$type <- 'noUHI'
  xdiff <- AN_comparison$diff
  xdiff$type <- 'diff'
  
  all_out <- rbind(xbase, xnoUHI, xdiff)
  
  # city, city_key, state, region,
  all_out$city     <- this_info$city
  all_out$city_key <- this_info$city_key
  all_out$state    <- this_info$state
  all_out$fips5    <- this_info$fips5
  all_out$region   <- this_info$region
  
  # head(sub_full_df)
  # head(AN_comparison)
  # 
  # sub_full_df <- left_join(sub_full_df, AN_comparison, by = join_by(date))
  # sub_full_df$MMT <- unique(this_erf$mmt)
  # 
  # # --- Apply AF curves to daily temperatures ---------------------------------
  # 
  # sub_full_df <- sub_full_df %>%
  #   mutate(
  #     delta_AN_mean = AN_obs_mean   - AN_noUHI_mean,
  #     delta_AN_lo   = AN_obs_lo     - AN_noUHI_lo,
  #     delta_AN_hi   = AN_obs_hi     - AN_noUHI_hi,
  #     MMT           = MMT,
  #     obs_type      = ifelse(tmean_obs   > MMT, "HOT","COLD"),
  #     noUHI_type    = ifelse(tmean_noUHI > MMT, "HOT","COLD")
  #   )
  # 
  # # Yearly totals for this city (Observed, No‑UHI, and Net) with CI
  # city_totals <- sub_full_df %>%
  #   summarise(
  #     obs_total_mean   = sum(AN_obs_mean),
  #     obs_total_lo     = sum(AN_obs_lo),
  #     obs_total_hi     = sum(AN_obs_hi),
  #     noUHI_total_mean = sum(AN_noUHI_mean),
  #     noUHI_total_lo   = sum(AN_noUHI_lo),
  #     noUHI_total_hi   = sum(AN_noUHI_hi),
  #     net_total_mean   = sum(delta_AN_mean),
  #     net_total_lo     = sum(delta_AN_lo),
  #     net_total_hi     = sum(delta_AN_hi),
  #     .groups = "drop"
  #   ) %>%
  #   mutate(
  #     city      = this_city,
  #     city_key  = city_key_arg,
  #     state     = this_info$state,
  #     region    = this_info$region
  #   ) %>%
    # dplyr::select(
    #   city, city_key, state, region,
    #   obs_total_mean, obs_total_lo, obs_total_hi,
    #   noUHI_total_mean, noUHI_total_lo, noUHI_total_hi,
    #   net_total_mean, net_total_lo, net_total_hi
    # )
  
  list(
    # full_df     = sub_full_df,
    city_totals = all_out
  )
}

# ---- Run for all 49 cities --------------------------------------------------

results_list <- purrr::map2(
  .x = city_info$city_key,
  .y = city_info$fips5,
  .f = ~ get_AN_city(city_key_arg = .x, fips5 = .y)
)

# full_ts_all      <- purrr::map_dfr(results_list, "full_df")
city_totals_all  <- purrr::map_dfr(results_list, "city_totals")

# Optional: save the summary table for later use
readr::write_csv(city_totals_all, "UHI_49cities_AN_with_95CI.csv")

# ---- Bar chart: net UHI‑attributable deaths with 95% CI --------------------

plot_df <- city_totals_all %>%
  filter(label == 'diff') %>%
  mutate(city = reorder(city, -AN_ub))

dim(plot_df)

#
annotate_df <- data.frame(
  x = c(400, -400),
  y = 'St. Louis',
  txt = c('Avoided\ndeaths', 'Additional\ndeaths'),
  region = 'MW'
)

p_bar <- ggplot(plot_df,aes(y = city, x = AN_med)) +
  geom_vline(xintercept = 0, linetype = '11') +
  geom_errorbar(aes(xmin = AN_lb, xmax = AN_ub), width = 0.3,
                linewidth = 0.25) +
  geom_point(shape = 23, size =1.5, fill = 'pink', color = 'black') +
  # mean as a dot
  # geom_point(aes(y = net_total_mean),
  #            colour = "black",
  #            size   = 1.8) +
  facet_grid(region ~ ., scales = "free_y", space = 'free',
             switch = 'y') +  # <-- facet by region (one column, many rows)
  theme_classic() +
  labs(
    y    = NULL,
    x    = "Change in annual deaths following\nremoval of Urban Heat Island\n(Observed - NoUHI)"
  ) +
  geom_text(data = annotate_df,
            aes(x = x, y = y, label = txt), size = 3,
            color = 'grey', hjust = 0.1, vjust = 1) +
  theme(axis.text.y = element_text(size = 5),
        strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        strip.placement = 'outside')

print(p_bar)

ggsave("UHI_49cities_net_AN_with_95CI.png",
       plot   = p_bar,
       width  = 6,
       height = 6,
       dpi    = 600)


