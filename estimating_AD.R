
# =========================
# ERF → AF/AD → UHI impact | One-click scenarios (A/B/C)
# =========================
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(lubridate)
  library(tidyr)
  library(stringr)
})

# ---------- INPUTS ----------


erf_base <- read_csv("erfs.csv", col_types = cols())
daily0   <- read_csv("daily_2022.csv", col_types = cols()) %>% mutate(date = as_date(date))
totals   <- read_csv("total_deaths.csv", col_types = cols()) %>% mutate(year = as.integer(year))

# ---------- ERF Clean ----------
clean_erf <- function(erf_tbl) {
  erf_tbl %>%
    filter(is.finite(temp), is.finite(rr)) %>%
    arrange(city, temp) %>%
    group_by(city, temp) %>%
    summarise(
      rr  = median(rr, na.rm = TRUE),
      mmt = suppressWarnings(first(na.omit(mmt))),
      .groups = "drop"
    ) %>%
    arrange(city, temp)
}

# ---------- borrow a proxy ERF ----------
proxy_erf <- function(erf_tbl, proxy_city, target_city = "New Orleans") {
  proxy_curve <- erf_tbl %>% filter(city == proxy_city)
  if (nrow(proxy_curve) == 0) stop("ERF 中找不到代理城市：", proxy_city)
  bind_rows(
    erf_tbl %>% filter(city != target_city),
    proxy_curve %>% mutate(city = target_city)
  )
}

# ---------- Build RR(T)：log-spline, and clamp temp ----------
build_rr_fun <- function(df_city, clamp = TRUE) {
  df_city <- df_city %>%
    arrange(temp) %>%
    filter(is.finite(temp), is.finite(rr)) %>%
    group_by(temp) %>%
    summarise(rr = median(rr), .groups = "drop")
  
  x <- df_city$temp
  y <- log(pmax(df_city$rr, 1e-9))
  
  f_logrr <- if (length(unique(x)) < 3) {
    approxfun(x, y, rule = 2, ties = mean)        # 线性插值
  } else {
    splinefun(x, y, method = "natural")            # 自然样条
  }
  
  Tmin <- min(x); Tmax <- max(x)
  rr_raw <- function(T) {
    if (clamp) T <- pmax(Tmin, pmin(T, Tmax))
    exp(f_logrr(T))
  }
  list(rr = rr_raw, trange = c(Tmin, Tmax))
}

make_rr_bank <- function(erf_tbl) {

  fun_bank <- erf_tbl %>%
    group_by(city) %>%
    reframe(rr_fun = list(build_rr_fun(cur_data_all(), clamp = TRUE))) %>%
    ungroup()
  mmt_tbl <- erf_tbl %>% group_by(city) %>% summarise(mmt = first(na.omit(mmt)), .groups = "drop")
  left_join(fun_bank, mmt_tbl, by = "city")
}

# ---------- Daily deaths allocation ----------
ensure_daily_deaths <- function(daily_df, totals_df,
                                weighting = c("monthly","uniform"),
                                no_proxy_total = NULL) {
  weighting <- match.arg(weighting)
  if ("deaths" %in% names(daily_df)) return(daily_df)
  
  monthly_weights <- c(
    Jan=1.15, Feb=1.10, Mar=1.05, Apr=1.00, May=0.95, Jun=0.90,
    Jul=0.90, Aug=0.92, Sep=0.95, Oct=1.00, Nov=1.05, Dec=1.13
  )
  
  df <- daily_df %>%
    mutate(year = year(date), month = month(date)) %>%
    left_join(totals_df, by = c("city","year")) %>%
    group_by(city, year)
  
  if (!is.null(no_proxy_total)) {
    df <- df %>%
      mutate(total_deaths = ifelse(city == "New Orleans" & is.na(total_deaths),
                                   totals_df$total_deaths[
                                     match(paste0(no_proxy_total,"_", year),
                                           paste0(totals_df$city,"_", totals_df$year))
                                   ],
                                   total_deaths))
  }
  
  df <- df %>%
    mutate(
      w = if (weighting == "uniform") {
        1 / n()
      } else {
        mw = monthly_weights[month]
        mw / sum(mw, na.rm = TRUE)
      }
    ) %>%
    mutate(deaths = total_deaths * (w / sum(w, na.rm = TRUE))) %>%
    ungroup() %>%
    select(-year, -month, -w, -total_deaths)
  
  df
}

# ---------- Attributable deaths (AD) calculation ----------
compute_AF_AD <- function(df, rr_bank, temp_col, label) {
  get_rr  <- function(cty, T) rr_bank$rr_fun[[match(cty, rr_bank$city)]]$rr(T)
  get_mmt <- function(cty)    rr_bank$mmt[match(cty, rr_bank$city)]
  tvec <- df[[temp_col]]
  df %>%
    mutate(
      MMT  = map_dbl(city, get_mmt),
      RR   = map2_dbl(city, tvec, get_rr),
      AF   = pmax(0, 1 - 1/RR),
      AD   = AF * deaths,
      band = case_when(
        tvec <  MMT ~ "cold",
        tvec >  MMT ~ "heat",
        TRUE        ~ "neutral"
      ),
      scenario = label
    )
}

# ---------- DFW combine ----------
maybe_combine_dfw <- function(all_out, combine_dfw = TRUE) {
  if (!combine_dfw) return(all_out)
  all_out %>%
    mutate(city = ifelse(city %in% c("Dallas","Fort Worth"), "Dallas–Fort Worth", city)) %>%
    group_by(city, date, scenario, band) %>%
    summarise(
      deaths = sum(deaths, na.rm = TRUE),
      AD     = sum(AD, na.rm = TRUE),
      AF     = ifelse(sum(deaths, na.rm = TRUE) > 0,
                      sum(AD, na.rm = TRUE) / sum(deaths, na.rm = TRUE), NA_real_),
      .groups = "drop"
    )
}

# ---------- summary ----------
make_summaries <- function(all_out) {
  sum_city <- all_out %>%
    group_by(city, scenario) %>%
    summarise(
      deaths_total = sum(deaths, na.rm = TRUE),
      AD_total     = sum(AD,     na.rm = TRUE),
      AD_heat      = sum(AD[band=="heat"], na.rm = TRUE),
      AD_cold      = sum(AD[band=="cold"], na.rm = TRUE),
      AF_total     = AD_total / deaths_total,
      .groups = "drop"
    )
  
  uhi_impact <- sum_city %>%
    select(city, scenario, AD_total, AD_heat, AD_cold, AF_total, deaths_total) %>%
    pivot_wider(names_from = scenario,
                values_from = c(AD_total, AD_heat, AD_cold, AF_total, deaths_total)) %>%
    mutate(
      dAD_total = AD_total_observed - AD_total_noUHI,
      dAD_heat  = AD_heat_observed  - AD_heat_noUHI,
      dAD_cold  = AD_cold_observed  - AD_cold_noUHI,
      dAF_total = AF_total_observed - AF_total_noUHI
    )
  
  sum_city_side <- all_out %>%
    filter(band %in% c("heat","cold")) %>%
    group_by(city, scenario, band) %>%
    summarise(AD = sum(AD, na.rm = TRUE),
              deaths = sum(deaths, na.rm = TRUE),
              AF = AD / deaths,
              .groups = "drop") %>%
    pivot_wider(names_from = scenario, values_from = c(AD, AF, deaths), names_sep = "_") %>%
    mutate(
      dAD = AD_observed - AD_noUHI,
      dAF = AF_observed - AF_noUHI
    )
  
  list(sum_city = sum_city, uhi_impact = uhi_impact, sum_city_side = sum_city_side)
}

# ---------- Sensitivity analysis  for proxy ----------
run_scenario <- function(name,
                         proxy_city_for_NO = c("Shreveport","Baton Rouge"),
                         combine_dfw = TRUE,
                         daily0, erf_base, totals) {
  proxy_city_for_NO <- match.arg(proxy_city_for_NO)
  
  # 1) replace missing
  erf_now <- proxy_erf(erf_base, proxy_city_for_NO, target_city = "New Orleans")
  erf_now_clean <- clean_erf(erf_now)
  
  
  rr_bank <- make_rr_bank(erf_now_clean)
  
  # 2) daily death
  daily <- ensure_daily_deaths(daily0, totals,
                               weighting = "monthly",
                               no_proxy_total = proxy_city_for_NO)
  
  # 3) uhi and withou uhi
  out_obs   <- compute_AF_AD(daily, rr_bank, "tmean_obs",   "observed")
  out_noUHI <- compute_AF_AD(daily, rr_bank, "tmean_noUHI", "noUHI")
  all_out   <- bind_rows(out_obs, out_noUHI)
  
  # 4) DFW combine
  all_out2 <- maybe_combine_dfw(all_out, combine_dfw = combine_dfw)
  
  # 5) summary+output
  sums <- make_summaries(all_out2)
  dir.create("scenario_outputs", showWarnings = FALSE)
  write_csv(all_out2, file.path("scenario_outputs", paste0(name, "_daily_all_out.csv")))
  write_csv(sums$sum_city,      file.path("scenario_outputs", paste0(name, "_summary_by_city.csv")))
  write_csv(sums$uhi_impact,    file.path("scenario_outputs", paste0(name, "_UHI_impact_by_city.csv")))
  write_csv(sums$sum_city_side, file.path("scenario_outputs", paste0(name, "_UHI_impact_by_city_heat_cold.csv")))
  message("Finished: ", name)
  invisible(list(all_out = all_out2, sums = sums))
}

# ---------- 3 scenarios ----------
res_A <- run_scenario(
  name = "A_NO_Shreveport_DFW_combined",
  proxy_city_for_NO = "Shreveport",
  combine_dfw = TRUE,
  daily0 = daily0, erf_base = erf_base, totals = totals
)

res_B <- run_scenario(
  name = "B_NO_BatonRouge_DFW_combined",
  proxy_city_for_NO = "Baton Rouge",
  combine_dfw = TRUE,
  daily0 = daily0, erf_base = erf_base, totals = totals
)

res_C <- run_scenario(
  name = "C_NO_Shreveport_DFW_separate",
  proxy_city_for_NO = "Shreveport",
  combine_dfw = FALSE,   # 不合并 DFW
  daily0 = daily0, erf_base = erf_base, totals = totals
)

message("All scenarios saved under ./scenario_outputs")
