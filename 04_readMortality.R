# ---- Read weekly mortality and clean ---------------------------------------

weekly_mortality <- readxl::read_excel("weekly_mortality_23.xlsx")
stopifnot(all(c("StCoFIPS","X_week","year") %in% names(weekly_mortality)))

data.frame(head(weekly_mortality))

unique(weekly_mortality$deaths)

weekly_mortality_clean <- weekly_mortality %>%
  mutate(
    StCoFIPS = pad5(StCoFIPS),
    year     = as.integer(year),
    X_week   = as.integer(X_week),
    week_end = to_date_safe(coalesce(.data$X_week_end_date, NA)))

deaths_chr <- weekly_mortality_clean$deaths
deaths_chr[deaths_chr == 'Suppressed'] <- NA
deaths_num <- as.numeric(deaths_chr)
weekly_mortality_clean$deaths_num <- deaths_num

weekly_mortality_clean <- weekly_mortality_clean%>%
  group_by(StCoFIPS, year, X_week) %>%
  summarise(
    weekly_deaths = (as.numeric(first(deaths_num))), ## ?
    week_end      = first(week_end),
    .groups = "drop"
  ) %>%
  arrange(StCoFIPS, year, X_week) %>%
  group_by(StCoFIPS, year) %>%
  mutate(
    weekly_deaths = zoo::na.approx(weekly_deaths, na.rm = FALSE)#,  # fill interior gaps
    #weekly_deaths = tidyr::replace_na(weekly_deaths, 0)            # leading / trailing NAs -> 0
  ) %>%
  ungroup()


head(weekly_mortality_clean)

# --- Weekly deaths -> daily deaths calendar --------------------------------


