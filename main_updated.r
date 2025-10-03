# =============================================================================
# Estimating UHI-changes in temperature-attributable deaths by City
# Version: weekly county deaths -> distribute to days; robust to missing data
# =============================================================================


library(tidyverse)
library(lubridate)
library(ggpubr)      
library(dlnm)        
library(readxl)
library(zoo)        
library(patchwork)

# ---- Helpers ----
pad5 <- function(x) stringr::str_pad(as.character(x), width = 5, pad = "0")

to_date_safe <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))  # Excel serial
  d <- suppressWarnings(lubridate::ymd(x))
  d[is.na(d)] <- suppressWarnings(as.Date(x[is.na(d)]))
  d
}

# ---- Read ERFs ----
erfs <- readr::read_csv("erfs_fixed.csv", show_col_types = FALSE)
stopifnot(all(c("city","temp","rr","mmt") %in% names(erfs)))

# ---- Read temperature table (city daily temps with/without UHI) ----
temp_raw <- readxl::read_excel("ghsl_uhii092425.xlsx")
stopifnot(all(c("City","urban_mean_temp","reference_mean_temp","date") %in% names(temp_raw)))

temp_df <- temp_raw %>%
  dplyr::mutate(
    urban_mean_temp     = suppressWarnings(readr::parse_number(as.character(urban_mean_temp))),
    reference_mean_temp = suppressWarnings(readr::parse_number(as.character(reference_mean_temp))),
    date                = to_date_safe(date)
  ) %>%
  dplyr::rename(
    city         = City,
    tmean_obs    = urban_mean_temp,
    tmean_noUHI  = reference_mean_temp
  )

# ---- 用 Baton Rouge 完全替代 New Orleans 的温度 ----
# 放在 temp_df 构建完成之后

library(stringr)

# 找出 Baton Rouge 在 temp_df 的名字
all_cities <- unique(temp_df$city)
donor_label <- all_cities[str_detect(str_to_lower(all_cities), "baton") &
                            str_detect(str_to_lower(all_cities), "rouge")]

if (length(donor_label) == 0) {
  stop("温度表里找不到 Baton Rouge 的城市名称，请检查 City 列的写法。")
} else if (length(donor_label) > 1) {
  stop("检测到多个可能的 Baton Rouge 名称：",
       paste(donor_label, collapse = ", "),
       "；请手动指定一个。")
}

# 取 Baton Rouge 全部温度数据，改成 city = "New Orleans"
br_as_no <- temp_df %>%
  dplyr::filter(city == donor_label) %>%
  dplyr::mutate(city = "New Orleans")

# 删除掉原来的 New Orleans 行，并用 Baton Rouge 替代
temp_df <- temp_df %>%
  dplyr::filter(city != "New Orleans") %>%
  dplyr::bind_rows(br_as_no)
#------------

# ---- Read weekly mortality and clean ----
# Expect columns at least: StCoFIPS, X_week, year; optionally X_week_end_date, deaths, X_deaths
weekly_mortality <- readxl::read_excel("weekly_mortality_23.xlsx")
stopifnot(all(c("StCoFIPS","X_week","year") %in% names(weekly_mortality)))

weekly_mortality_clean <- weekly_mortality %>%
  dplyr::mutate(
    StCoFIPS = pad5(StCoFIPS),
    year     = as.integer(year),
    X_week   = as.integer(X_week),
    week_end = to_date_safe(dplyr::coalesce(.data$X_week_end_date, NA)),
    deaths_num = suppressWarnings(as.numeric(.data$X_deaths)),
    deaths_num = dplyr::coalesce(deaths_num, readr::parse_number(.data$deaths))
  ) %>%
  dplyr::group_by(StCoFIPS, year, X_week) %>%
  dplyr::summarise(
    weekly_deaths = suppressWarnings(as.numeric(dplyr::first(deaths_num))),
    week_end      = dplyr::first(week_end),
    .groups = "drop"
  ) %>%
  dplyr::arrange(StCoFIPS, year, X_week) %>%
  dplyr::group_by(StCoFIPS, year) %>%
  dplyr::mutate(
    weekly_deaths = zoo::na.approx(weekly_deaths, na.rm = FALSE),  # interior gaps only
    weekly_deaths = tidyr::replace_na(weekly_deaths, 0)            # leading/trailing NA -> 0 (conservative)
  ) %>%
  dplyr::ungroup()

# ---- AF function (explicit MASS::ginv to avoid namespace masking) ----
get_AF <- function(
    RRfit,
    x_values,
    x_cen,
    x_degree,
    x_fun,
    x_knots,
    x_intercept,
    x_Boundary) {
  
  log_RRfit <- log(RRfit)
  
  newbasis <- onebasis(x = x_values, fun = x_fun, knots = x_knots,
                       degree = x_degree, intercept = x_intercept,
                       Boundary.knots = x_Boundary)
  
  basiscen <- onebasis(x = x_cen, fun = x_fun, knots = x_knots,
                       degree = x_degree, intercept = x_intercept,
                       Boundary.knots = x_Boundary)
  
  newbasis <- scale(newbasis, center = basiscen, scale = FALSE)
  
  newcoef <- MASS::ginv(newbasis) %*% log_RRfit
  
  AF <- data.frame(AF = as.vector((1 - exp(-newbasis %*% newcoef))))
  AF$x_values <- x_values
  AF
}

# ---- Core function: compute AN given city + county FIPS + state ----
# Uses weekly county deaths -> distribute to days within each epiweek, then match AF
get_AN <- function(this_city, this_county, this_state) {
  # (1) ERF + AF
  this_erf  <- dplyr::filter(erfs, city == this_city)
  if (nrow(this_erf) == 0) stop("No ERF for city: ", this_city)
  if (any(this_erf$rr < 1.0)) {
    warning('Some ERF RR values < 1.0, which means there will be negative AN')
  }
  
  this_temp <- dplyr::filter(temp_df, city == this_city)
  if (nrow(this_temp) == 0) stop("No temperature rows for city: ", this_city)
  
  x_values    <- round(this_erf$temp, 1)
  x_cen       <- round(unique(this_erf$mmt))
  x_fun       <- 'bs'
  x_degree    <- 4
  x_knots     <- stats::quantile(this_temp$tmean_obs, probs = c(0.10, 0.75, 0.90), na.rm = TRUE)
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
  
  expanded_AF <- tibble::tibble(x_values = seq(from = x_Boundary[1],
                                               to   = x_Boundary[2], by = 0.1)) %>%
    dplyr::left_join(this_AF, by = "x_values")
  
  # Force AF=0 at MMT, then linearly interpolate missing points
  mmt_row <- which(abs(expanded_AF$x_values - this_erf$mmt[1]) < 0.001)
  stopifnot(length(mmt_row) == 1)
  expanded_AF$AF[mmt_row] <- 0.0
  expanded_AF$AF <- zoo::na.approx(expanded_AF$AF)
  
  # (2) Weekly deaths -> daily distribution via epiweek calendar
  this_county5 <- pad5(this_county)
  wk_df <- weekly_mortality_clean %>% dplyr::filter(StCoFIPS == this_county5)
  
  temp_min <- suppressWarnings(min(this_temp$date, na.rm = TRUE))
  temp_max <- suppressWarnings(max(this_temp$date, na.rm = TRUE))
  
  # Prefer week_end from weekly data; otherwise fall back to year bounds
  if ("week_end" %in% names(wk_df) && any(!is.na(wk_df$week_end))) {
    wk_min <- suppressWarnings(min(wk_df$week_end, na.rm = TRUE) - 6)  # approx start-of-week
    wk_max <- suppressWarnings(max(wk_df$week_end, na.rm = TRUE))
  } else {
    wk_min <- as.Date(paste0(min(wk_df$year, na.rm = TRUE), "-01-01"))
    wk_max <- as.Date(paste0(max(wk_df$year, na.rm = TRUE), "-12-31"))
  }
  
  cal_start <- suppressWarnings(min(temp_min, wk_min, na.rm = TRUE))
  cal_end   <- suppressWarnings(max(temp_max, wk_max, na.rm = TRUE))
  
  calendar <- tibble::tibble(
    date   = seq(cal_start, cal_end, by = "day"),
    year   = lubridate::year(date),
    X_week = lubridate::epiweek(date),
    month  = lubridate::month(date)
  )
  
  
  # Right-join temperatures onto a complete date calendar; keep city label
  this_temp2 <- this_temp %>%
    dplyr::select(date, tmean_obs, tmean_noUHI) %>%
    dplyr::right_join(calendar, by = "date") %>%
    dplyr::mutate(city = this_city)
  
  # Join weekly deaths and evenly distribute within each (year, X_week)
  full_df <- this_temp2 %>%
    dplyr::left_join(wk_df, by = c("year", "X_week")) %>%
    dplyr::group_by(year, X_week) %>%
    dplyr::mutate(days_in_week = dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      weekly_deaths = tidyr::replace_na(weekly_deaths, 0),
      daily_deaths  = dplyr::if_else(days_in_week > 0, weekly_deaths / days_in_week, 0)
    )
  
  # Consistency check: sum of daily deaths per week equals that week's deaths
  chk <- full_df %>%
    dplyr::group_by(year, X_week) %>%
    dplyr::summarise(sum_daily = sum(daily_deaths),
                     weekly    = dplyr::first(weekly_deaths),
                     .groups = "drop")
  stopifnot(all(abs(chk$sum_daily - chk$weekly) < 1e-6))
  
  # (3) Match AF & compute AN (NA temps -> AF=0; out-of-range temps -> clamp to boundary)
  get_matched_AF <- function(temp_ts, AF_df, round_lvl = 1) {
    AF_ts <- rep(NA_real_, length(temp_ts))
    rounded_t <- round(temp_ts, round_lvl)
    for (i in seq_along(rounded_t)) {
      t <- rounded_t[i]
      if (is.na(t)) { AF_ts[i] <- 0; next }
      if (t < min(AF_df$x_values)) {
        idx <- which.min(AF_df$x_values)
      } else if (t > max(AF_df$x_values)) {
        idx <- which.max(AF_df$x_values)
      } else {
        idx <- which.min(abs(AF_df$x_values - t))
      }
      AF_ts[i] <- AF_df$AF[idx]
    }
    AF_ts
  }
  
  full_df$AF_obs   <- get_matched_AF(full_df$tmean_obs,   expanded_AF)
  full_df$AF_noUHI <- get_matched_AF(full_df$tmean_noUHI, expanded_AF)
  
  full_df$AN_obs   <- full_df$AF_obs   * full_df$daily_deaths
  full_df$AN_noUHI <- full_df$AF_noUHI * full_df$daily_deaths
  
  # HOT/COLD classification relative to MMT
  MMT <- this_erf$mmt[1]
  full_df$obs_type   <- ifelse(full_df$tmean_obs   > MMT, 'HOT', 'COLD')
  full_df$noUHI_type <- ifelse(full_df$tmean_noUHI > MMT, 'HOT', 'COLD')
  
  # Summaries for panel 4 (net excess) and for optional panel with both series
  full_df$delta_AN <- full_df$AN_obs - full_df$AN_noUHI
  

  OBS <- full_df %>%
    dplyr::group_by(obs_type) %>%
    dplyr::summarise(AN = sum(AN_obs), .groups = "drop") %>%
    dplyr::mutate(type = "obs")
  
  noUHI <- full_df %>%
    dplyr::group_by(noUHI_type) %>%
    dplyr::summarise(AN = sum(AN_noUHI), .groups = "drop") %>%
    dplyr::rename(obs_type = noUHI_type) %>%
    dplyr::mutate(type = "noUHI")
  
  final_plot_df <- dplyr::bind_rows(OBS, noUHI) %>%
    dplyr::mutate(city = this_city)
  

  net_excess_df <- full_df %>%
    dplyr::group_by(obs_type) %>%
    dplyr::summarise(net_excess = sum(delta_AN), .groups = "drop") %>%
    dplyr::mutate(city = this_city) %>%
    dplyr::mutate(label_y = ifelse(net_excess >= 0, net_excess * 0.9, net_excess * 1.1))
  
  list(full_df = full_df, final_plot_df = final_plot_df, net_excess_df = net_excess_df)
}

# ---- Run for the three cities ----
x1 <- get_AN(this_city = "New Orleans", this_county = "22071", this_state = "LOUISIANA")
x2 <- get_AN(this_city = 'Boston',       this_county = '25025', this_state = 'MASSACHUSETTS')
x3 <- get_AN(this_city = 'Phoenix',      this_county = '04013', this_state = 'ARIZONA')

full_AN_df      <- dplyr::bind_rows(x1$final_plot_df, x2$final_plot_df, x3$final_plot_df)
full_ts_df      <- dplyr::bind_rows(x1$full_df,       x2$full_df,       x3$full_df)
net_excess_all  <- dplyr::bind_rows(x1$net_excess_df, x2$net_excess_df, x3$net_excess_df)

# ---- Data for new Panel 4: totals of obs / noUHI / net by HOT vs COLD ----
panel4_all <- dplyr::bind_rows(x1$full_df, x2$full_df, x3$full_df) %>%
  dplyr::group_by(city, obs_type) %>%
  dplyr::summarise(
    obs   = sum(AN_obs,   na.rm = TRUE),
    noUHI = sum(AN_noUHI, na.rm = TRUE),
    net   = noUHI - obs,                    
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(c(obs, noUHI, net), names_to = "series", values_to = "value") %>%
  dplyr::mutate(
    label_y = dplyr::if_else(value >= 0, value * 0.9, value * 1.1),
    obs_type = factor(obs_type, levels = c("COLD", "HOT"))
  )


# Panel 1: Monthly deaths (from weekly -> daily -> monthly aggregation)
p1 <- full_ts_df %>%
  dplyr::group_by(city, month) %>%
  dplyr::summarise(month_deaths = sum(daily_deaths), .groups = "drop") %>%
  ggplot() +
  theme_classic2() +
  geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') + 
  geom_text(aes(x = factor(month), y = month_deaths, label = round(month_deaths*0.9)),
            size = 2) +
  facet_wrap(~city, scales = 'free_y') +
  xlab('Month') + ylab('Monthly deaths (N)') +
  theme(strip.background = element_blank())


# Panel 2: Temperature distributions (Observed vs noUHI)
p2 <- temp_df %>%
  dplyr::filter(city %in% c('Boston','New Orleans','Phoenix')) %>%
  tidyr::pivot_longer(cols = c('tmean_obs', 'tmean_noUHI')) %>%
  ggplot() +
  theme_classic2() +
  geom_histogram(aes(x = value, fill = name),
                 position = position_dodge2(preserve = 'single')) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  scale_fill_manual(
    values = c(tmean_obs   = "grey50",   
               tmean_noUHI = "skyblue"),  
    labels = c(tmean_obs   = "Observed",
               tmean_noUHI = "No-UHI"),
    name = NULL
  ) +
  xlab("Daily mean temperature (°C)") +
  ylab("Days per year (N)")





# Panel 3: ERFs (with MMT marker)
p3 <- erfs %>%
  dplyr::mutate(AN_type = rr >= 1.0) %>%
  dplyr::filter(city %in% c('Boston','New Orleans', 'Phoenix')) %>%
  ggplot() +
  theme_classic2() +
  coord_cartesian(ylim = c(0.8, 2.0)) +
  geom_hline(yintercept = 1, linetype = '41', color = "#999999") +
  geom_line(aes(x = temp, y = rr), color = "#999999") +
  geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.8) +
  geom_point(aes(x = mmt, y = 1), color = "#999999", size = 1.2, shape = 21, fill = 'white') +
  scale_y_continuous(trans = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
  scale_color_manual(
    values = c(`TRUE` = "#D55E00",   # 橙红
               `FALSE` = "#0072B2"), # 蓝色
    labels = c(`TRUE` = "RR ≥ 1", `FALSE` = "RR < 1"),
    name = NULL
  ) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  ylab("Relative risk") +
  xlab("Daily mean temperature (°C)")




# Panel 4: Totals of obs / noUHI / net by HOT vs COLD
panel4_all_clean <- panel4_all %>%
  dplyr::filter(!is.na(obs_type), !is.na(series), !is.na(value)) %>%
  dplyr::mutate(series = factor(series, levels = c("obs","noUHI","net")))

p4 <- panel4_all_clean %>%
  ggplot(aes(x = obs_type, y = value, fill = series)) +
  theme_classic2() +
  geom_hline(yintercept = 0, color = "#999999") +
  geom_col(position = position_dodge(width = 0.7), na.rm = TRUE) +
  geom_text(
    data = dplyr::filter(panel4_all_clean, value != 0),  
    aes(y = ifelse(value >= 0, value * 0.9, value * 1.1),
        group = series, label = round(value)),
    position = position_dodge(width = 0.7),
    size = 3,
    na.rm = TRUE
  ) +
  facet_wrap(~city, scales = "free_y") +
  xlab(NULL) +
  ylab("Attributable deaths") +
  scale_fill_manual(
    values = c(obs   = "grey50", # 灰色
               noUHI = "skyblue", # 蓝色
               net   = "tomato"  # 绿色
    ),
    breaks = c("obs", "noUHI", "net"),
    labels = c("Observed", "No-UHI", "Net (No-UHI − Obs)"),
    name = NULL,
    na.translate = FALSE
  ) +
  theme(strip.background = element_blank())


p <- p1/ p3 / p2 / p4
print(p)

ggsave("demo4092525.png", plot = p, width = 10, height = 8, dpi = 600)




# ---- Run for the three cities ----
x1 <- get_AN(this_city = "Chicago",      this_county = "17031", this_state = "ILLINOIS")      # Cook County
x2 <- get_AN(this_city = "Los Angeles",  this_county = "06037", this_state = "CALIFORNIA")    # Los Angeles County
x3 <- get_AN(this_city = "New York City",     this_county = "36061", this_state = "NEW YORK")      # New York County (Manhattan)

full_AN_df      <- dplyr::bind_rows(x1$final_plot_df, x2$final_plot_df, x3$final_plot_df)
full_ts_df      <- dplyr::bind_rows(x1$full_df,       x2$full_df,       x3$full_df)
net_excess_all  <- dplyr::bind_rows(x1$net_excess_df, x2$net_excess_df, x3$net_excess_df)

# ---- Data for new Panel 4: totals of obs / noUHI / net by HOT vs COLD ----
panel4_all <- dplyr::bind_rows(x1$full_df, x2$full_df, x3$full_df) %>%
  dplyr::group_by(city, obs_type) %>%                           # use observed HOT/COLD classification
  dplyr::summarise(
    obs   = sum(AN_obs,   na.rm = TRUE),
    noUHI = sum(AN_noUHI, na.rm = TRUE),
    net   = obs - noUHI,
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(c(obs, noUHI, net), names_to = "series", values_to = "value") %>%
  dplyr::mutate(
    label_y = dplyr::if_else(value >= 0, value * 0.9, value * 1.1),
    obs_type = factor(obs_type, levels = c("COLD", "HOT"))
  )

# Panel 1: Monthly deaths (from weekly -> daily -> monthly aggregation)
p1 <- full_ts_df %>%
  dplyr::group_by(city, month) %>%
  dplyr::summarise(month_deaths = sum(daily_deaths), .groups = "drop") %>%
  ggplot() +
  theme_classic2() +
  geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') +
  geom_text(aes(x = factor(month), y = month_deaths, label = round(month_deaths*0.9)),
            size = 2) +
  facet_wrap(~city, scales = 'free_y') +
  xlab('Month') + ylab('Monthly deaths (N)') +
  theme(strip.background = element_blank())

# Panel 2: Temperature distributions (Observed vs noUHI)
p2 <- temp_df %>%
  dplyr::filter(city %in% c('Chicago','Los Angeles','New York City')) %>%
  tidyr::pivot_longer(cols = c('tmean_obs', 'tmean_noUHI')) %>%
  ggplot() +
  theme_classic2() +
  geom_histogram(aes(x = value, fill = name),
                 position = position_dodge2(preserve = 'single')) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c('lightgreen', 'pink')) +
  xlab("Daily mean temperature (°C)") + ylab('Days per year (N)')

# Panel 3: ERFs (with MMT marker)
p3 <- erfs %>%
  dplyr::mutate(AN_type = rr >= 1.0) %>%
  dplyr::filter(city %in% c('Chicago','Los Angeles','New York City')) %>%
  ggplot() +
  theme_classic2() +
  coord_cartesian(ylim = c(0.8, 2.0)) +
  geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
  geom_line(aes(x = temp, y = rr), color = 'grey') +
  geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.25) +
  geom_point(aes(x = mmt, y = 1), color = 'grey', size = .5, shape = 21, fill = 'white') +
  scale_y_continuous(trans = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  ylab("Relative risk") + xlab("Daily mean temperature (°C)")

# Panel 4: Totals of obs / noUHI / net by HOT vs COLD
panel4_all_clean <- panel4_all %>%
  dplyr::filter(!is.na(obs_type), !is.na(series), !is.na(value))%>%
  dplyr::mutate(series = factor(series, levels = c("obs","noUHI","net")))

p4 <- panel4_all_clean %>%
  ggplot(aes(x = obs_type, y = value, fill = series)) +
  theme_classic2() +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_col(position = position_dodge(width = 0.7), na.rm = TRUE) +
  geom_text(
    data = dplyr::filter(panel4_all_clean, value != 0),  
    aes(y = ifelse(value >= 0, value * 0.9, value * 1.1),
        group = series, label = round(value)),
    position = position_dodge(width = 0.7),
    size = 3,
    na.rm = TRUE
  ) +
  facet_wrap(~city, scales = "free_y") +
  xlab(NULL) +
  ylab("Attributable deaths") +
  scale_fill_manual(
    values = c(obs = "grey50", noUHI = "skyblue", net = "tomato"),
    name = NULL,
    breaks = c("obs", "noUHI", "net"),
    labels = c("Observed", "No-UHI", "Net (Obs − No-UHI)"),
    na.translate = FALSE
  ) +
  theme(strip.background = element_blank())

# Combine panels and export
p <- p1 / p3 / p2 / p4
print(p)



# ---- Run for the three cities ----
x1 <- get_AN(this_city = "San Francisco", this_county = "06075", this_state = "CALIFORNIA")
x2 <- get_AN(this_city = "Hartford",      this_county = "09003", this_state = "CONNECTICUT")
x3 <- get_AN(this_city = "Denver",        this_county = "08031", this_state = "COLORADO")

full_AN_df     <- dplyr::bind_rows(x1$final_plot_df, x2$final_plot_df, x3$final_plot_df)
full_ts_df     <- dplyr::bind_rows(x1$full_df,       x2$full_df,       x3$full_df)
net_excess_all <- dplyr::bind_rows(x1$net_excess_df, x2$net_excess_df, x3$net_excess_df)

# ---- Data for new Panel 4: totals of obs / noUHI / net by HOT vs COLD ----
panel4_all <- dplyr::bind_rows(x1$full_df, x2$full_df, x3$full_df) %>%
  dplyr::group_by(city, obs_type) %>%                           # use observed HOT/COLD classification
  dplyr::summarise(
    obs   = sum(AN_obs,   na.rm = TRUE),
    noUHI = sum(AN_noUHI, na.rm = TRUE),
    net   = obs - noUHI,
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(c(obs, noUHI, net), names_to = "series", values_to = "value") %>%
  dplyr::mutate(
    label_y = dplyr::if_else(value >= 0, value * 0.9, value * 1.1),
    obs_type = factor(obs_type, levels = c("COLD", "HOT"))
  )

# Panel 1: Monthly deaths (from weekly -> daily -> monthly aggregation)
p1 <- full_ts_df %>%
  dplyr::group_by(city, month) %>%
  dplyr::summarise(month_deaths = sum(daily_deaths), .groups = "drop") %>%
  ggplot() +
  theme_classic2() +
  geom_col(aes(x = factor(month), y = month_deaths), fill = 'lightgrey') +
  geom_text(aes(x = factor(month), y = month_deaths, label = round(month_deaths*0.9)),
            size = 2) +
  facet_wrap(~city, scales = 'free_y') +
  xlab('Month') + ylab('Monthly deaths (N)') +
  theme(strip.background = element_blank())

# Panel 2: Temperature distributions (Observed vs noUHI)
p2 <- temp_df %>%
  dplyr::filter(city %in% c('San Francisco','Hartford','Denver')) %>%
  tidyr::pivot_longer(cols = c('tmean_obs', 'tmean_noUHI')) %>%
  ggplot() +
  theme_classic2() +
  geom_histogram(aes(x = value, fill = name),
                 position = position_dodge2(preserve = 'single')) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c('lightgreen', 'pink')) +
  xlab("Daily mean temperature (°C)") + ylab('Days per year (N)')

# Panel 3: ERFs (with MMT marker)
p3 <- erfs %>%
  dplyr::mutate(AN_type = rr >= 1.0) %>%
  dplyr::filter(city %in% c('San Francisco','Hartford','Denver')) %>%
  ggplot() +
  theme_classic2() +
  coord_cartesian(ylim = c(0.8, 2.0)) +
  geom_hline(yintercept = 1, linetype = '41', color = 'grey') +
  geom_line(aes(x = temp, y = rr), color = 'grey') +
  geom_point(aes(x = temp, y = rr, color = AN_type), size = 0.25) +
  geom_point(aes(x = mmt, y = 1), color = 'grey', size = .5, shape = 21, fill = 'white') +
  scale_y_continuous(trans = 'log2', breaks = seq(0.8, 2.0, 0.4)) +
  facet_wrap(~city) +
  theme(strip.background = element_blank()) +
  ylab("Relative risk") + xlab("Daily mean temperature (°C)")

# Panel 4: Totals of obs / noUHI / net by HOT vs COLD
# 1) clean panel4_all to remove na
panel4_all_clean <- panel4_all %>%
<<<<<<< HEAD
  dplyr::filter(!is.na(obs_type), !is.na(series), !is.na(value))%>%
=======
  dplyr::filter(!is.na(obs_type), !is.na(series), !is.na(value)) %>%
>>>>>>> 91b7dfa (保存本地修改)
  dplyr::mutate(series = factor(series, levels = c("obs","noUHI","net")))

# 2) plot
p4 <- panel4_all_clean %>%
  ggplot(aes(x = obs_type, y = value, fill = series)) +
  theme_classic2() +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_col(position = position_dodge(width = 0.7), na.rm = TRUE) +
  geom_text(
    data = dplyr::filter(panel4_all_clean, value != 0),  
    aes(y = ifelse(value >= 0, value * 0.9, value * 1.1),
        group = series, label = round(value)),
    position = position_dodge(width = 0.7),
    size = 3,
    na.rm = TRUE
  ) +
  facet_wrap(~city, scales = "free_y") +
  xlab(NULL) +
  ylab("Attributable deaths") +
  scale_fill_manual(
    values = c(obs = "grey50", noUHI = "skyblue", net = "tomato"),
    name = NULL,
    breaks = c("obs", "noUHI", "net"),
    labels = c("Observed", "No-UHI", "Net (Obs − No-UHI)"),
    na.translate = FALSE
  ) +
  theme(strip.background = element_blank())

# Combine panels and export
p <- p1 / p3 / p2 / p4
print(p)
<<<<<<< HEAD

ggsave("demo2092425.png", plot = p, width = 10, height = 8, dpi = 600)
=======
>>>>>>> 91b7dfa (保存本地修改)
