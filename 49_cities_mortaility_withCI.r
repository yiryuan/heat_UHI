# =============================================================================
# UHI‑related temperature‑attributable deaths for 49 cities, with 95% CIs
# Uses per‑city ERFs recentered to MMT (one CSV per city)
# =============================================================================

library(tidyverse)
library(lubridate)
library(ggpubr)
library(dlnm)
library(readxl)
library(zoo)
library(patchwork)
library(stringr)

# ---- Small helpers ----------------------------------------------------------

# FIPS padding
pad5 <- function(x) stringr::str_pad(as.character(x), width = 5, pad = "0")

# Try to turn whatever Excel throws at us into a Date
to_date_safe <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  d <- suppressWarnings(lubridate::ymd(x))
  d[is.na(d)] <- suppressWarnings(as.Date(x[is.na(d)]))
  d
}

# Simple key to match city names across files
unify_key <- function(x) {
  x %>%
    stringr::str_trim() %>%
    stringr::str_to_lower() %>%
    stringr::str_replace_all("\\s+", " ") %>%      # squash multiple spaces
    stringr::str_replace_all("[[:punct:]]", "") %>%# drop punctuation
    stringr::str_trim()
}

# ---- City list + FIPS + region ---------------------------------------------

city2fips <- tribble(
  ~state,          ~city,                        ~StCoFIPS, ~region,
  "Texas",         "Arlington",                  "48439",   "SGP",
  "Georgia",       "Atlanta",                    "13121",   "SE",
  "Texas",         "Austin",                     "48453",   "SGP",
  "Maryland",      "Baltimore",                  "24510",   "NE",
  "Massachusetts", "Boston",                     "25025",   "NE",
  "Colorado",      "Boulder",                    "08013",   "SW",
  "Illinois",      "Chicago",                    "17031",   "MW",
  "Ohio",          "Cleveland",                  "39035",   "MW",
  "Colorado",      "Colorado Springs",           "08041",   "SW",
  "California",    "Concord",                    "06013",   "SW",
  "Texas",         "Dallas",                     "48113",   "SGP",
  "Colorado",      "Denver",                     "08031",   "SW",
  "Michigan",      "Detroit",                    "26163",   "MW",
  "California",    "Escondido",                  "06073",   "SW",
  "California",    "Hemet",                      "06065",   "SW",
  "Texas",         "Houston",                    "48201",   "SGP",
  "Nevada",        "Las Vegas",                  "32003",   "SW",
  "Colorado",      "Longmont",                   "08013",   "SW",
  "California",    "Los Angeles",                "06037",   "SW",
  "Kentucky",      "Louisville",                 "21111",   "SE",
  "Arizona",       "Mesa",                       "04013",   "SW",
  "Florida",       "Miami",                      "12086",   "SE",
  "Wisconsin",     "Milwaukee",                  "55079",   "MW",
  "Minnesota",     "Minneapolis [Saint Paul]",   "27053",   "MW",
  "New York",      "New York City",              "36061",   "NE",
  "Virginia",      "Norfolk",                    "51710",   "SE",
  "Florida",       "Orlando",                    "12095",   "SE",
  "Pennsylvania",  "Philadelphia",               "42101",   "NE",
  "Arizona",       "Phoenix",                    "04013",   "SW",
  "Pennsylvania",  "Pittsburgh",                 "42003",   "NE",
  "Oregon",        "Portland",                   "41051",   "NW",
  "California",    "Poway",                      "06073",   "SW",
  "California",    "Riverside",                  "06065",   "SW",
  "California",    "Sacramento",                 "06067",   "SW",
  "Utah",          "Salt Lake City",             "49035",   "SW",
  "Texas",         "San Antonio",                "48029",   "SGP",
  "California",    "San Diego",                  "06073",   "SW",
  "California",    "San Francisco",              "06075",   "SW",
  "California",    "Santa Barbara",              "06083",   "SW",
  "Washington",    "Seattle",                    "53033",   "NW",
  "California",    "Simi Valley",                "06111",   "SW",
  "Washington",    "Spokane",                    "53063",   "NW",
  "Missouri",      "St. Louis",                  "29510",   "MW",
  "Florida",       "Tampa",                      "12057",   "SE",
  "Texas",         "The Woodlands",              "48339",   "SGP",
  "California",    "Thousand Oaks",              "06111",   "SW",
  "Arizona",       "Tucson",                     "04019",   "SW",
  "Oklahoma",      "Tulsa",                      "40143",   "SGP",
  "District of Columbia", "Washington",          "11001",   "NE"
) %>%
  mutate(
    city_key = vapply(city, unify_key, FUN.VALUE = character(1)),
    fips5    = pad5(StCoFIPS)
  ) %>%
  distinct(city_key, .keep_all = TRUE) %>%
  select(city, city_key, fips5, state, region)

# ---- ERF donor mapping (13 cities borrow another city's ERF) ---------------

erf_donors <- tribble(
  ~city,               ~erf_city,
  "Boulder",           "Denver",
  "Colorado Springs",  "Denver",
  "Hemet",             "Denver",
  "Longmont",          "Denver",
  "Concord",           "San Francisco",
  "Escondido",         "San Diego",
  "Poway",             "San Diego",
  "Mesa",              "Phoenix",
  "Norfolk",           "Virginia Beach",
  "Santa Barbara",     "Los Angeles",
  "Simi Valley",       "Los Angeles",
  "Thousand Oaks",     "Los Angeles",
  "The Woodlands",     "Houston",
  "Minneapolis [Saint Paul]", "Minneapolis",
  "New York City",            "New York"
) %>%
  mutate(city_key = vapply(city, unify_key, FUN.VALUE = character(1)))


# Attach which ERF file each analysis city should use
city_info <- city2fips %>%
  left_join(erf_donors %>% select(city_key, erf_city),
            by = "city_key") %>%
  mutate(
    # If a city is not in the donor table, it uses its own ERF
    erf_city = if_else(is.na(erf_city), city, erf_city)
  )

# ---- Read temperature data (urban vs reference) ----------------------------

temp_raw <- readxl::read_excel("ghsl_uhii_1015.xlsx")
stopifnot(all(c("City","urban_mean_temp","reference_mean_temp","date") %in% names(temp_raw)))

temp_df <- temp_raw %>%
  mutate(
    urban_mean_temp     = suppressWarnings(readr::parse_number(as.character(urban_mean_temp))),
    reference_mean_temp = suppressWarnings(readr::parse_number(as.character(reference_mean_temp))),
    date                = to_date_safe(date)
  ) %>%
  rename(
    city        = City,
    tmean_obs   = urban_mean_temp,
    tmean_noUHI = reference_mean_temp
  ) %>%
  mutate(
    city_key = vapply(city, unify_key, FUN.VALUE = character(1))
  ) %>%
  filter(year(date) == 2023)

# ---- Read weekly mortality and clean ---------------------------------------

weekly_mortality <- readxl::read_excel("weekly_mortality_23.xlsx")
stopifnot(all(c("StCoFIPS","X_week","year") %in% names(weekly_mortality)))

weekly_mortality_clean <- weekly_mortality %>%
  mutate(
    StCoFIPS = pad5(StCoFIPS),
    year     = as.integer(year),
    X_week   = as.integer(X_week),
    week_end = to_date_safe(coalesce(.data$X_week_end_date, NA)),
    deaths_num = suppressWarnings(as.numeric(.data$X_deaths)),
    deaths_num = coalesce(deaths_num, readr::parse_number(.data$deaths))
  ) %>%
  group_by(StCoFIPS, year, X_week) %>%
  summarise(
    weekly_deaths = suppressWarnings(as.numeric(first(deaths_num))),
    week_end      = first(week_end),
    .groups = "drop"
  ) %>%
  arrange(StCoFIPS, year, X_week) %>%
  group_by(StCoFIPS, year) %>%
  mutate(
    weekly_deaths = zoo::na.approx(weekly_deaths, na.rm = FALSE),  # fill interior gaps
    weekly_deaths = tidyr::replace_na(weekly_deaths, 0)            # leading / trailing NAs -> 0
  ) %>%
  ungroup()

# ---- MMT lookup table (for ERF base cities) -------------------------------

mmt_df <- readr::read_csv("mmt.csv", show_col_types = FALSE) %>%
  dplyr::mutate(
    city     = stringr::str_trim(city),
    city_key = vapply(city, unify_key, FUN.VALUE = character(1))
  )

# helper: first non‑NA value
first_non_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  x[1]
}


# ---- Read ERF files (one CSV per city, recentered to MMT) ------------------

erf_dir <- "~/Desktop/heat_mortaility_UHI/Recentered_to_MMT"

# erf_city_name = which file to read (e.g. "Arlington" or "Denver")
# city_label    = analysis city name (what we want to label results with)
# city_key      = unified key for analysis city

read_erf_for_city <- function(erf_city_name, city_label, city_key) {
  
  file_path <- file.path(erf_dir, paste0(erf_city_name, "_recentered_to_MMT.csv"))
  if (!file.exists(file_path)) {
    stop("ERF file not found: ", file_path)
  }
  
  erf_raw <- readr::read_csv(file_path, show_col_types = FALSE)
  
  # Base city that the ERF actually comes from (Fort Worth, Denver, etc.)
  # In the Arlington example, this is "Fort Worth"
  base_city <- erf_raw$city[which(!is.na(erf_raw$city))[1]]
  base_key  <- unify_key(base_city)
  
  # Look up that base city's MMT in mmt.csv
  this_mmt <- mmt_df %>%
    dplyr::filter(city_key == base_key) %>%
    dplyr::pull(mmt)
  
  if (length(this_mmt) == 0 || is.na(this_mmt[1])) {
    stop("No MMT in mmt.csv for base city '", base_city,
         "' (used by analysis city ", city_label, ")")
  }
  this_mmt <- this_mmt[1]
  
  # Clean up ERF:
  #   - two rows per temp (one with lo/hi, one with rr_blue/rr_red)
  #   - lo  = lower curve, hi = upper curve
  #   - rr_blue and rr_red are mean curves (we average if both exist)
  erf_clean <- erf_raw %>%
    dplyr::mutate(
      temp    = as.numeric(temp),
      lo      = suppressWarnings(as.numeric(lo)),
      hi      = suppressWarnings(as.numeric(hi)),
      rr_blue = suppressWarnings(as.numeric(rr_blue)),
      rr_red  = suppressWarnings(as.numeric(rr_red))
    ) %>%
    dplyr::group_by(temp) %>%
    dplyr::summarise(
      rr = {
        x <- c(rr_blue, rr_red)
        x <- x[!is.na(x)]
        if (length(x) == 0) NA_real_ else mean(x)
      },
      rr_lo = first_non_na(lo),
      rr_hi = first_non_na(hi),
      .groups = "drop"
    ) %>%
    dplyr::arrange(temp)
  
  # Standardised ERF table we use later
  tibble::tibble(
    city      = city_label,    # analysis city (Arlington, Boulder, etc.)
    city_key  = city_key,
    erf_city  = base_city,     # base city whose ERF/MMT we borrowed
    temp      = erf_clean$temp,
    rr        = erf_clean$rr,
    rr_lo     = erf_clean$rr_lo,
    rr_hi     = erf_clean$rr_hi,
    mmt       = this_mmt
  )
}


# Read ERFs for all 49 cities (with borrowing)
erfs_list <- purrr::map(seq_len(nrow(city_info)), function(i) {
  row <- city_info[i, ]
  read_erf_for_city(
    erf_city_name = row$erf_city,
    city_label    = row$city,
    city_key      = row$city_key
  )
})

erfs <- bind_rows(erfs_list)

# ---- AF helper: rebuild AF from ERF (same logic as before) -----------------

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

# ---- Core function: one city -> daily AN + yearly totals with 95% CI -------

get_AN_city <- function(city_key_arg, fips5) {
  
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
  
  # AF from lower CI
  af_lo <- get_AF(
    RRfit       = this_erf$rr_lo,
    x_values    = x_values,
    x_fun       = x_fun,
    x_degree    = x_degree,
    x_cen       = x_cen,
    x_knots     = x_knots,
    x_intercept = x_intercept,
    x_Boundary  = x_Boundary
  )
  
  # AF from upper CI
  af_hi <- get_AF(
    RRfit       = this_erf$rr_hi,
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
  
  temp_min <- suppressWarnings(min(this_temp$date, na.rm = TRUE))
  temp_max <- suppressWarnings(max(this_temp$date, na.rm = TRUE))
  
  if ("week_end" %in% names(wk_df) && any(!is.na(wk_df$week_end))) {
    wk_min <- suppressWarnings(min(wk_df$week_end, na.rm = TRUE) - 6)
    wk_max <- suppressWarnings(max(wk_df$week_end, na.rm = TRUE))
  } else {
    wk_min <- as.Date(paste0(min(wk_df$year, na.rm = TRUE), "-01-01"))
    wk_max <- as.Date(paste0(max(wk_df$year, na.rm = TRUE), "-12-31"))
  }
  
  cal_start <- suppressWarnings(min(temp_min, wk_min, na.rm = TRUE))
  cal_end   <- suppressWarnings(max(temp_max, wk_max, na.rm = TRUE))
  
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
