# =============================================================================
# /////////////////////////////////////////////////////////////////////////////
#
# Estimating UHI-changes in temperature-attributable deaths by City
#
# ToDos:
#   - need to make the knots based on a historical dataset, not 1 year
# 
# /////////////////////////////////////////////////////////////////////////////
# =============================================================================

library(tidyverse)
library(lubridate)
library(ggpubr)
library(dlnm)

source('00_functions.R')

erfs  <- read_csv("erfs.csv")
temp_df <- read_csv("daily_2022.csv")

get_AN <- function(this_city, this_county, this_state) {
  
  # ***********
  # DEBUG PARAMS
  # this_city   <- 'Phoenix'
  # this_county <- '04013'
  # this_state  <- 'ARIZONA'
  # ***********
  
  # ===========================================================================
  # ///////////////////////////////////////////////////////////////////////////
  # (1) GET THE MODEL COEFFICIENTS AND AF 
  # ///////////////////////////////////////////////////////////////////////////
  # ===========================================================================
  
  # first, load the ERF
  this_erf  <- erfs %>% filter(city == this_city)
  if(any(this_erf$rr < 1.0)) {
    warning('Some ERF RR values < 1.0, which means there will be negative AN')
  }
  
  this_temp <- temp_df %>% filter(city == this_city)

  # These need to match the Gasp. 2015 manuscript
  # "specifically, we modelled the exposure-response curve with a quadratic B-spline 
  # with three internal knots placed at the 10th, 75th, and 90th 
  # percentiles of location-specific temperature distributions"
  x_values    <- round(this_erf$temp, 1)
  x_cen       <- round(unique(this_erf$mmt))
  x_fun       <- 'bs'
  x_degree    <- 4
  # NOTE: the knots are a problem somewhat because they aren't for the range
  #       that is covered in the ERF. probably will match if the ts is longer
  #       So, update these knots to be from a longer historical profile
  x_knots     <- quantile(this_temp$tmean_obs, probs = c(0.10, 0.75, 0.90))
  x_intercept <- FALSE
  x_Boundary  <- range(x_values)
  
  this_AF <- get_AF(RRfit = this_erf$rr,
                    x_values = x_values,
                    x_fun = x_fun,
                    x_degree = x_degree,
                    x_cen = x_cen,
                    x_knots = x_knots,
                    x_intercept = x_intercept,
                    x_Boundary = x_Boundary)
  this_AF
  
  # expand inbetween points using linear interpolation
  library(zoo)
  expanded_AF <- data.frame(x_values = seq(from = x_Boundary[1],
                                           to = x_Boundary[2],
                                           by = 0.1))
  expanded_AF <- left_join(expanded_AF, this_AF)
  
  # update MMT to be 0
  mmt_row <- which(abs(expanded_AF$x_values - this_erf$mmt[1]) < 0.001)
  stopifnot(length(mmt_row) == 1)
  expanded_AF$AF[mmt_row] <- 0.0
  
  # now fill in the rest using linear interpolation
  expanded_AF$AF <- na.approx(expanded_AF$AF)
  expanded_AF
  
  # ===========================================================================
  # ///////////////////////////////////////////////////////////////////////////
  # (2) Create full time-series with deaths 
  # ///////////////////////////////////////////////////////////////////////////
  # ===========================================================================
  
  # Annual
  CDC_county_annual_deaths <- read.csv("data/CDC Wonder Mortality 2016.csv",
                                       colClasses = 'character')
  
  CDC_county_annual_deaths <- CDC_county_annual_deaths %>%
    filter(County.Code == this_county)
  
  CDC_county_annual_deaths$Deaths <- as.numeric(CDC_county_annual_deaths$Deaths)
  
  # Monthly
  CDC_cdc_monthly <- read.csv("data/CDC monthly deaths 2023.csv")
  
  CDC_cdc_monthly <- CDC_cdc_monthly %>%
    filter(State == this_state) %>% 
    pivot_longer(
      cols = January:December,
      names_to = "Month",
      values_to = "Value"
    ) %>%
    mutate(Value = as.numeric(gsub(",", "", Value, fixed = T)),
           month = 1:12)
  
  CDC_cdc_monthly$month_weight = CDC_cdc_monthly$Value / sum(CDC_cdc_monthly$Value)
  
  # attach to temperature time-series
  this_temp <- this_temp %>%
    mutate(month = month(this_temp$date)) %>%
    group_by(month) %>%
    mutate(n = n(),
           day_weight = 1/n)
  
  full_df <- left_join(this_temp, CDC_cdc_monthly)
  full_df$total_deaths = CDC_county_annual_deaths$Deaths
  full_df$daily_deaths = full_df$total_deaths * 
    (full_df$day_weight * full_df$month_weight)
  stopifnot(sum(full_df$daily_deaths) - CDC_county_annual_deaths$Deaths < 0.01)
  
  # ===========================================================================
  # ///////////////////////////////////////////////////////////////////////////
  # (3) Match with AF and calculate AN
  # ///////////////////////////////////////////////////////////////////////////
  # ===========================================================================
  
  get_matched_AF <- function(temp_ts, AF_df, round_lvl = 1) {
    AF_ts <- vector("numeric", length(temp_ts))
    rounded_t <- round(temp_ts, round_lvl)
    for(i in 1:length(temp_ts)) {
      af_match <- which(abs(AF_df$x_values - rounded_t[i]) < 0.001)
      if(length(af_match) != 1) {
        print(rounded_t[i])
        print(af_match)
        stop()
      }
      AF_ts[i] = AF_df$AF[af_match]
    }
    return(AF_ts)
  }
  
  # get full time-series of AF
  full_df$AF_obs   <- get_matched_AF(full_df$tmean_obs, expanded_AF)
  full_df$AF_noUHI <- get_matched_AF(full_df$tmean_noUHI, expanded_AF)
  
  # get full times-eris of AN
  full_df$AN_obs   <- full_df$AF_obs * full_df$daily_deaths
  full_df$AN_noUHI <- full_df$AF_noUHI * full_df$daily_deaths
  
  # show heat and cold attributable
  MMT <- this_erf$mmt[1]
  full_df$obs_type   <- ifelse(full_df$tmean_obs > MMT, 'HOT', 'COLD')
  full_df$noUHI_type <- ifelse(full_df$tmean_noUHI > MMT, 'HOT', 'COLD')
  
  # summarize
  OBS <- full_df %>% 
    group_by(obs_type) %>%
    summarize(
      .groups = 'keep',
      AN_obs = sum(AN_obs)
    ) %>%
    mutate(type = 'obs')
  colnames(OBS) = c("obs_type","AN" , "type"  )
  
  noUHI <- full_df %>% 
    group_by(noUHI_type) %>%
    summarize(
      .groups = 'keep',
      AN_noUHI = sum(AN_noUHI)
    ) %>%
    mutate(type = 'noUHI')
  colnames(noUHI) = c("obs_type","AN" , "type"  )
  
  final_plot_df <- rbind(OBS, noUHI)
  final_plot_df$city <- this_city

  return(list(full_df = full_df, final_plot_df = final_plot_df))

}

##
this_city   <- 'Baton Rouge'
this_county <- '22033'
this_state  <- 'LOUISIANA'
x1 <- get_AN(this_city, this_county, this_state)

##
this_city <- 'Boston'
this_county <- '25025'
this_state <- 'MASSACHUSETTS'
x2 <- get_AN(this_city, this_county, this_state)

##
this_city   <- 'Phoenix'
this_county <- '04013'
this_state  <- 'ARIZONA'
x3 <- get_AN(this_city, this_county, this_state)

## 
full_AN_df <- rbind(x1$final_plot_df, x2$final_plot_df, x3$final_plot_df)
full_ts_df <- rbind(x1$full_df, x2$full_df, x3$full_df)

library(patchwork)

##
p0 <- ggplot(full_ts_df %>% group_by(city, month) %>% summarize(month_deaths = sum(daily_deaths))) +
  theme_classic2() +
  geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') + 
  geom_text(aes(x = factor(month), y = month_deaths, label = round(month_deaths*0.9)), 
            size = 2) + 
  facet_wrap(~city, scales = 'free_y') + 
  xlab('Month') + ylab('N Monthly deaths') + 
  theme(strip.background = element_blank())

##
p1 <- ggplot(full_AN_df) +
  theme_classic2() +
  geom_col(aes(x = paste0(type,"\n",obs_type) , y = AN, fill = obs_type)) + 
  geom_text(aes(x = paste0(type,"\n",obs_type) , y = abs(AN * 0.9), 
                label = round(AN)), size = 3) +
  facet_wrap(~city, scales = 'free_y') + xlab(NULL) + 
  ylab('N attributable\nannual deaths') + 
  theme(strip.background = element_blank())

##
p2 <- ggplot(erfs %>% 
               mutate(AN_type = rr >= 1.0) %>%
               filter(city %in% c('Boston', 'Phoenix', 'Baton Rouge'))) + 
  theme_classic2() +
  coord_cartesian(ylim = c(0.8, 2.0)) +
  geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
  geom_line(aes(x = temp, y = rr), color = 'grey') + 
  geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.25) + 
  geom_point(aes(x = mmt, y = 1), color = 'grey', size = .5, shape = 21,
             fill = 'white') + 
  scale_y_continuous(transform = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
  facet_wrap(~city) + 
  theme(strip.background = element_blank()) +
  ylab("Relative Risk") + xlab("Daily Mean Temperature (degC)")

p3 <- ggplot(temp_df %>% filter(city %in% c('Boston', 'Phoenix', 'Baton Rouge')) %>% 
                                  pivot_longer(cols = c('tmean_obs', 'tmean_noUHI'))) +
  theme_classic2() +
  geom_histogram(aes(x = value, fill = name), 
                 position = position_dodge2(preserve = 'single')) + 
  facet_wrap(~city) + 
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c('lightgreen', 'pink')) +
  xlab("Daily Mean Temperature (degC)") + ylab('N days per year')


p0 / p3 / p2 / p1

ggsave("demo1.png", width = 10, height = 8, dpi = 600)
